!> \brief Common physical source assembly entry points.
!> \details Assembles physical source rates and their coupled limiters.
!> Spatial finite-volume operators belong exclusively to spatial modules.
!> The Lie executor applies the resulting limited rates and publishes
!> fluid/substrate candidates at group boundaries.
MODULE source_terms_2d
    USE parameters_2d, ONLY : idx_h
    USE mass_injection_2d, ONLY : eval_mass_injection_explicit
    USE mass_injection_coefficients_2d, ONLY : injection_material_set_type
    USE mass_injection_coefficients_2d
    USE parameters_2d
    USE thermal_parameters_2d, ONLY : thermal_config_type
    USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type, pore_pressure_cache_type
    USE constitutive_parameters_2d
    USE state_types, ONLY : physical_state_real, physical_state_complex,                                           &
        initialize_physical_state_real, initialize_physical_state_complex
    USE state_physical, ONLY : build_physical_state_from_q, build_physical_state_from_qp, evaluate_temperature_from_q
    USE profile_configuration_2d, ONLY : layer_profiles,has_nonuniform_profiles
    USE biagioli_profiles, ONLY : biagioli_moments,biagioli_temperature_integral
    USE table_moments, ONLY : thin_layer_weight,profile_is_finite
    USE substrate_parameters_2d, ONLY : substrate
    USE state_mixture, ONLY : evaluate_mixture_heat_capacity
    USE thermal_laws_2d, ONLY : eval_thermal_explicit, eval_thermal_implicit,                                          &
            eval_thermal_implicit_real, eval_thermal_analytic, eval_thermal_implicit_temperature
    USE thermal_laws_2d, ONLY : eval_lava_thermal_rate,eval_lava_thermal_analytic_rate
    USE pore_pressure_2d, ONLY : eval_pore_pressure_analytic
    USE mass_exchange_2d, ONLY : eval_mass_exchange_explicit,mass_exchange_scratch_type
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE rheology_2d, ONLY : curvature_acceleration, eval_rheology_analytic,                                            &
            eval_rheology_implicit_id, eval_rheology_semi_implicit_id,                                                 &
            eval_rheology_implicit_real_id, eval_rheology_explicit
    USE diagnostics_2d, ONLY : fatal_error
    USE state_composition, ONLY : conservative_mass_admissible
    USE source_catalog_2d, ONLY : SOURCE_METHOD_NEWTON
    USE source_catalog_2d, ONLY : SOURCE_METHOD_EXPLICIT, SOURCE_METHOD_ANALYTIC
    USE source_registry_2d, ONLY : source_group_type, SOURCE_SCOPE_L1
    USE source_catalog_2d, ONLY : SOURCE_ID_GEOMETRY_CURVATURE, SOURCE_ID_BOTTOM_CIRCULAR_INJECTION,                   &
        SOURCE_ID_BOTTOM_FISSURAL_INJECTION, SOURCE_ID_RADIAL_INJECTION, SOURCE_ID_THERMAL_COOLING,                    &
        SOURCE_ID_THERMAL_BASAL_CONDUCTION
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_source_explicit
    PUBLIC :: limit_explicit_source_rates,assemble_lie_explicit_transaction
    ! Explicit physical-source evaluation provides distinct cell/geometry
    ! and mass-exchange signatures, independent of time-integration stages.
    INTERFACE eval_source_explicit
        MODULE PROCEDURE eval_geometry_cell_source_explicit, eval_mass_exchange_source_explicit
    END INTERFACE
    PUBLIC :: eval_source_semi_implicit, eval_source_implicit, eval_source_implicit_real, eval_source_analytic
    PUBLIC :: source_cell_context_type
    PUBLIC :: eval_geometry_curvature_explicit
    PUBLIC :: bottom_coeff_step, bottom_vel_step, lateral_coeff_step, fissure_coeff_step
    ! Cell-local geometry and stochastic context for analytic source solves.
    !> @brief Frozen cell-local geometry and stochastic inputs for source evaluation.
    TYPE :: source_cell_context_type
        !> Bed first derivatives in x and y (dimensionless slopes).
        REAL(wp) :: Bprime_x=0.0_wp, Bprime_y=0.0_wp
        !> Bed second derivatives xx, xy and yy [1/m].
        REAL(wp) :: Bsecond_xx=0.0_wp, Bsecond_xy=0.0_wp, Bsecond_yy=0.0_wp
        !> Local gravitational geometry factor and stochastic rheology perturbation.
        REAL(wp) :: grav_coeff=0.0_wp, Zij=0.0_wp
        !> Frozen local deposit depth [m] and derived mean temperature [K] at group entry.
        REAL(wp) :: deposit_depth=0.0_wp,deposit_temperature=0.0_wp
        !> Fraction of cell area occupied by an active bottom injection source.
        REAL(wp) :: injection_fraction=0.0_wp
        !> Physical exposure at the mobile layer's lower and upper boundaries.
        LOGICAL :: terrain_exposed=.TRUE.,atmosphere_exposed=.TRUE.
    END TYPE source_cell_context_type

    !> @brief Choose the REAL or COMPLEX thermal group evaluator.
    INTERFACE eval_lava_group_rate
        MODULE PROCEDURE eval_lava_group_rate_real,eval_lava_group_rate_complex
    END INTERFACE eval_lava_group_rate
CONTAINS

    !> @brief Evaluate a registered analytic-lava thermal group using its frozen contact.
    !> @param[in] group Validated Lie source descriptor.
    !> @param[in] h Current mobile thickness [m].
    !> @param[in] temperature Depth-mean mobile temperature [K].
    !> @param[in] thermal Canonical layer thermal settings.
    !> @param[in] context Frozen cell-local contact and exposure; required for analytic lava.
    !> @param[out] rate Total selected thermal energy source [W/m2].
    !> @param[out] accepted Whether the local closure is admissible.
    !> @param[out] basal_rate Optional separate signed mobile basal energy rate [W/m2].
    SUBROUTINE eval_lava_group_rate_real(group,h,temperature,thermal,context,rate,accepted,basal_rate)
        TYPE(source_group_type), INTENT(IN) :: group
        REAL(wp), INTENT(IN) :: h,temperature
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context
        REAL(wp), INTENT(OUT) :: rate
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp), OPTIONAL, INTENT(OUT) :: basal_rate

        INCLUDE 'inc/lava_group_rate.inc'

    END SUBROUTINE eval_lava_group_rate_real

    !> @brief Evaluate a registered analytic-lava thermal group using its frozen contact.
    !> @param[in] group Validated Lie source descriptor.
    !> @param[in] h Current mobile thickness [m].
    !> @param[in] temperature Depth-mean mobile temperature [K].
    !> @param[in] thermal Canonical layer thermal settings.
    !> @param[in] context Frozen cell-local contact and exposure; required for analytic lava.
    !> @param[out] rate Total selected thermal energy source [W/m2].
    !> @param[out] accepted Whether the local closure is admissible.
    !> @param[out] basal_rate Optional separate signed mobile basal energy rate [W/m2].
    SUBROUTINE eval_lava_group_rate_complex(group,h,temperature,thermal,context,rate,accepted,basal_rate)
        TYPE(source_group_type), INTENT(IN) :: group
        COMPLEX(wp), INTENT(IN) :: h,temperature
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context
        COMPLEX(wp), INTENT(OUT) :: rate
        LOGICAL, INTENT(OUT) :: accepted
        COMPLEX(wp), OPTIONAL, INTENT(OUT) :: basal_rate

        INCLUDE 'inc/lava_group_rate.inc'

    END SUBROUTINE eval_lava_group_rate_complex



    !> @brief Scale every coupled substrate/mass-exchange rate by the same accepted factor.
    !> @details Apply a uniform physical factor to all coupled exchange rates.
    !> @param[in,out] transfer Collected mass, carrier, solid, thermal and bed-rate workspace.
    !> @param[in] scale Common multiplicative factor applied to every physical component.
    SUBROUTINE scale_mass_exchange_transfer(transfer,scale)
        TYPE(mass_exchange_rates_type), INTENT(INOUT) :: transfer
        REAL(wp), INTENT(IN) :: scale
        transfer%solid_deposition_rate=scale*transfer%solid_deposition_rate
        transfer%solid_erosion_rate=scale*transfer%solid_erosion_rate
        transfer%solid_mass_rate=scale*transfer%solid_mass_rate
        transfer%add_gas_mass_rate=scale*transfer%add_gas_mass_rate
        transfer%mixture_mass_rate=scale*transfer%mixture_mass_rate
        transfer%energy_rate=scale*transfer%energy_rate
        transfer%carrier_erosion_rate=scale*transfer%carrier_erosion_rate
        transfer%carrier_deposition_rate=scale*transfer%carrier_deposition_rate
        transfer%carrier_withdrawal_volume_rate=scale*transfer%carrier_withdrawal_volume_rate
        transfer%lava_deposit_rate=scale*transfer%lava_deposit_rate
        transfer%lava_deposit_energy_rate=scale*transfer%lava_deposit_energy_rate
        transfer%dB_dt=scale*transfer%dB_dt
    END SUBROUTINE scale_mass_exchange_transfer

    !> @brief Assemble and limit one explicit Lie source group without committing state.
    !> @details Assemble and limit a complete explicit Lie group, without committing state.
    !> @param[in] qp_eval Primitive source-evaluation snapshot for this cell.
    !> @param[in] q_recipient Current conservative state providing admissibility bounds.
    !> @param[in] dt Positive Lie substep duration [s].
    !> @param[in] t Simulation time used by time-dependent injection laws [s].
    !> @param[in] group Registered Lie source group being evaluated.
    !> @param[in] inventory Erodible substrate solid mass/volume inventory by class.
    !> @param[out] rate Accepted conservative rate for the complete group.
    !> @param[in,out] transfer Coupled substrate exchange rates associated with this candidate.
    !> @param[out] has_exchange True if a physical terrain/atmosphere exchange was assembled.
    !> @param[out] valid False when a proposed source violates availability or admissibility.
    !> @param[in] stochastic_value Cell-local stochastic rheology coefficient.
    !> @param[in] B_zone_cell Substrate zone identifier at this cell.
    !> @param[in] context Immutable geometric and gravity data for source evaluation.
    !> @param[in] cell_fract Fraction covered by the lateral injection sector.
    !> @param[in] cell_fissure_fract Per-fissure cell coverage fractions.
    !> @param[in] arc_perim Exposed lateral arc perimeter for boundary injection.
    !> @param[in] arc_n_x Horizontal x component of exposed lateral normal.
    !> @param[in] arc_n_y Horizontal y component of exposed lateral normal.
    !> @param[in] cell_area Horizontal cell area [m2].
    !> @param[in] non_exchange_mask Mask of sources that do not exchange with terrain or air.
    !> @param[in] exchange_selected Whether group metadata activates mass exchange.
    !> @param[in,out] physical_scratch Optional caller-owned physical state workspace.
    !> @param[in,out] exchange_scratch Optional caller-owned mass-exchange workspace.
    !> @param[in] q_preexisting Optional pre-source conservative state for donor limits.
    !> @param[in] materials Prepared material data for prescribed injection sources.
    !> @param[in] thermal Immutable thermal source configuration.
    !> @param[in] rheology Immutable rheology source configuration.
    !> @param[in] mass_config Immutable terrain/atmosphere exchange configuration.
    !> @param[in] transport_stochastic Whether the stochastic scalar follows mass transfer.
    !> @param[in] pore_enabled Whether pore-pressure scalar transport is active.
    !> @param[in] stochastic_enabled Whether stochastic rheology is active.
    !> @param[in] terrain_exposed True if this layer can exchange with the ground.
    !> @param[in] atmosphere_exposed True if this layer contacts ambient air.
    !> @param[out] basal_energy Optional integrated signed accepted mobile basal contribution [J/m2].
    !> @param[out] q_after Accepted conservative candidate, including exact complete lava immobilization.
    !> @param[out] lava_depth_increment Accepted integrated lava deposition thickness [m].
    !> @param[out] lava_energy_increment Accepted integrated lava deposition energy [J/m2].
    SUBROUTINE assemble_lie_explicit_transaction(qp_eval,q_recipient,dt,t,group,                                       &
            inventory,rate,transfer,has_exchange,valid,stochastic_value,                                               &
            B_zone_cell,context,cell_fract,cell_fissure_fract,arc_perim,arc_n_x,arc_n_y,cell_area,                     &
            non_exchange_mask,exchange_selected,physical_scratch,exchange_scratch,q_preexisting,materials, &
            thermal,rheology,mass_config,transport_stochastic,pore_enabled,stochastic_enabled, &
            terrain_exposed,atmosphere_exposed,basal_energy,q_after,lava_depth_increment,lava_energy_increment)
        INTEGER, INTENT(IN) :: B_zone_cell
        TYPE(source_cell_context_type), INTENT(IN) :: context
        REAL(wp), INTENT(IN) :: cell_fract,cell_fissure_fract(:)
        REAL(wp), INTENT(IN) :: arc_perim,arc_n_x,arc_n_y,cell_area
        REAL(wp), INTENT(IN) :: qp_eval(n_vars),q_recipient(n_eqns),dt,t
        TYPE(source_group_type), INTENT(IN) :: group
        ! The Lie executor precomputes the exchange-free mask during initialization.
        INTEGER, INTENT(IN) :: non_exchange_mask
        LOGICAL, INTENT(IN) :: exchange_selected
        TYPE(physical_state_real), INTENT(INOUT), OPTIONAL :: physical_scratch
        TYPE(mass_exchange_scratch_type), INTENT(INOUT), OPTIONAL :: exchange_scratch
        TYPE(injection_material_set_type), INTENT(IN) :: materials
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config
        LOGICAL, INTENT(IN) :: transport_stochastic,pore_enabled,stochastic_enabled
        LOGICAL, INTENT(IN) :: terrain_exposed,atmosphere_exposed
        ! Inventory at the beginning of the timestep: exchange cannot consume
        ! source mass introduced by preceding groups during this same step.
        REAL(wp), INTENT(IN), OPTIONAL :: q_preexisting(n_eqns)
        REAL(wp), INTENT(IN) :: inventory(n_solid)
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        ! Retain allocations in the thread-owned transfer record across cells.
        TYPE(mass_exchange_rates_type), INTENT(INOUT) :: transfer
        LOGICAL, INTENT(OUT) :: has_exchange,valid
        REAL(wp), OPTIONAL, INTENT(OUT) :: basal_energy
        REAL(wp), INTENT(OUT) :: q_after(n_eqns),lava_depth_increment,lava_energy_increment
        REAL(wp) :: physical(n_eqns),exchange(n_eqns),coverage,scale,basal_rate
        REAL(wp) :: h,temperature,depth,omega,bulk(4),ends(4),flux,integral,energy_before_removal
        REAL(wp) :: remaining_fraction,ramp_fraction
        LOGICAL :: physical_ready,source_ok,synchronized_deposition,complete_deposition
        has_exchange=exchange_selected
        valid=.FALSE.
        physical=0.0_wp
        exchange=0.0_wp
        rate=0.0_wp
        physical_ready=.FALSE.
        coverage=1.0_wp
        synchronized_deposition=.FALSE.
        complete_deposition=.FALSE.
        basal_rate=0.0_wp
        q_after=q_recipient
        lava_depth_increment=0.0_wp
        lava_energy_increment=0.0_wp
        IF (PRESENT(basal_energy)) basal_energy=0.0_wp
        ! Partitioned immutable metadata comes from the Lie registry/executor.
        ! Never copy allocatable group members or PACK source names inside cells.
        IF (non_exchange_mask/=0) THEN
            CALL eval_source_explicit(context%Bprime_x,context%Bprime_y,                                               &
                context%Bsecond_xx,context%Bsecond_xy,context%Bsecond_yy,                                              &
                context%grav_coeff,qp_eval,physical,t,cell_fract,cell_fissure_fract,                                   &
                arc_perim,arc_n_x,arc_n_y,cell_area,group,stochastic_value,physical_scratch,              &
                physical_ready,materials,thermal,rheology,pore_enabled,stochastic_enabled,                            &
                non_exchange_mask=non_exchange_mask,context=context,source_accepted=source_ok,basal_rate=basal_rate)
            IF (.NOT.source_ok) RETURN
        END IF

        IF (has_exchange) THEN
            ! The registry already identifies L1; no second contact representation
            ! is needed to restrict static substrate deposition to that layer.
            CALL eval_source_explicit(qp_eval,B_zone_cell,                                                             &
                context%Bprime_x,context%Bprime_y,inventory,dt,                                                        &
                group%source_mask,transfer,exchange,physical_scratch,exchange_scratch,physical_ready,rheology, &
                mass_config,transport_stochastic,pore_enabled,terrain_exposed,atmosphere_exposed, &
                group%scope==SOURCE_SCOPE_L1)

            IF (layer_profiles(group%scope)%analytic_lava) THEN
                coverage=1.0_wp-context%injection_fraction
            ELSE IF (bottom_radial_source_flag .OR. bottom_fissural_source_flag) THEN
                coverage=1.0_wp-cell_fract
            END IF
            IF (coverage<0.0_wp .OR. coverage>1.0_wp) RETURN
            IF (coverage/=1.0_wp) THEN
                exchange=coverage*exchange
                CALL scale_mass_exchange_transfer(transfer,coverage)
            END IF

        END IF

        rate=physical+exchange

        ! In a deposition-only positive Lie group, the evaluation state is
        ! the current recipient. Identify physical saturation before the
        ! common rate limiter can reserve a fictitious roundoff remainder.
        ! No mass introduced by transport may evade the pre-existing cap.
        IF (has_exchange) THEN
            synchronized_deposition=layer_profiles(group%scope)%analytic_lava .AND.                                    &
                group%id>0 .AND. non_exchange_mask==0 .AND. transfer%lava_deposit_rate>0.0_wp
            IF (synchronized_deposition) THEN
                IF (dt<=0.0_wp .OR. q_recipient(idx_totMassEqn)<=0.0_wp) RETURN
                complete_deposition=coverage==1.0_wp .AND. transfer%lava_deposit_rate>=qp_eval(idx_h)/dt
                IF (PRESENT(q_preexisting)) THEN
                    complete_deposition=complete_deposition .AND.                                                      &
                        q_preexisting(idx_totMassEqn)>=q_recipient(idx_totMassEqn)
                END IF
            END IF
        END IF

        IF (complete_deposition) THEN
            ! Integrated full withdrawal is bounded exactly by the recipient
            ! and the pre-existing cap. There is no rate-product subtraction
            ! to protect with the generic rate limiter's safety margin.
            scale=1.0_wp
            valid=.TRUE.
        ELSE IF (has_exchange) THEN
            CALL limit_explicit_source_rates(q_recipient,inventory,dt,rate,                                            &
                transfer%solid_erosion_rate,scale,valid,q_preexisting)
        ELSE
            CALL limit_explicit_source_rates(q_recipient,[REAL(wp)::],dt,rate,                                         &
                [REAL(wp)::],scale,valid)

        END IF

        IF (.NOT.valid) RETURN
        rate=scale*rate
        q_after=q_recipient+dt*rate
        IF (PRESENT(basal_energy)) basal_energy=dt*(scale*basal_rate)
        IF (has_exchange) THEN
            CALL scale_mass_exchange_transfer(transfer,scale)
            lava_depth_increment=dt*transfer%lava_deposit_rate
            lava_energy_increment=dt*transfer%lava_deposit_energy_rate

            ! The common limiter has fixed the actual removed depth. For pure
            ! analytic lava, replace the provisional uniform energy sink with
            ! the integral over that lower portion, never a scaled integral
            ! of the originally requested depth. The paired gain travels in
            ! the same accepted exchange record.
            IF (layer_profiles(group%scope)%analytic_lava .AND. transfer%lava_deposit_rate>0.0_wp) THEN
                valid=.FALSE.
                h=qp_eval(idx_h)
                temperature=qp_eval(idx_T)
                ! The deposited thickness is averaged over the entire cell.
                ! Integrate the removed column on the uncovered area only.
                IF (coverage<=0.0_wp) RETURN
                depth=lava_depth_increment
                IF (coverage/=1.0_wp) depth=depth/coverage
                IF (complete_deposition) depth=h
                ! Roundoff at complete removal must not create a depth outside the donor.
                IF (depth>h) THEN
                    IF (depth-h>8.0_wp*EPSILON(1.0_wp)*h) RETURN
                    depth=h
                END IF
                ASSOCIATE (profile=>layer_profiles(group%scope))
                    IF (h>profile%h_max) RETURN
                    omega=thin_layer_weight(h,profile%h_min,profile%transition_ratio)
                    CALL biagioli_moments(h,temperature,context%deposit_depth,context%deposit_temperature,             &
                        substrate%T_ground,thermal%enne,thermal%emme,thermal%thermal_conductivity,                     &
                        substrate%thermal_conductivity,omega,bulk,ends,flux,source_ok)
                END ASSOCIATE
                IF (.NOT.source_ok) RETURN
                CALL biagioli_temperature_integral(h,depth,temperature,thermal%enne,ends,integral,source_ok)
                IF (.NOT.source_ok) RETURN
                IF (coverage/=1.0_wp) integral=coverage*integral
                transfer%lava_deposit_energy_rate=rho_l*sp_heat_l*integral/dt
                IF (.NOT.profile_is_finite(transfer%lava_deposit_energy_rate)) RETURN
                ! No other mass-exchange family is supported for analytic pure lava.
                transfer%energy_rate=-transfer%lava_deposit_energy_rate
                rate(idx_engyEqn)=scale*physical(idx_engyEqn)+transfer%energy_rate
                lava_energy_increment=dt*transfer%lava_deposit_energy_rate
                q_after=q_recipient+dt*rate
                IF (.NOT.ALL(profile_is_finite(q_after))) RETURN
                IF (.NOT.complete_deposition) THEN
                    IF (.NOT.conservative_mass_admissible(q_after)) RETURN
                END IF

                IF (complete_deposition .OR. q_after(idx_totMassEqn)==0.0_wp) THEN
                    ! The accepted mass transfer exhausts the recipient. Use its
                    ! conservative energy directly, including any independently
                    ! accepted physical source contribution in this group.
                    ! Do not reconstruct a full integral from rounded primitives
                    ! or subtract a divide/multiply round trip to obtain zero.
                    energy_before_removal=q_recipient(idx_engyEqn)+dt*(scale*physical(idx_engyEqn))
                    IF (.NOT.profile_is_finite(energy_before_removal)) RETURN
                    IF (energy_before_removal<=0.0_wp) RETURN
                    ! A genuine mismatch with the evaluation snapshot is not
                    ! a rounding residual and must still reject the transaction.
                    IF (ABS(energy_before_removal-lava_energy_increment)>                                              &
                        64.0_wp*EPSILON(1.0_wp)*MAX(ABS(energy_before_removal),ABS(lava_energy_increment))) RETURN

                    lava_depth_increment=q_recipient(idx_totMassEqn)/rho_l
                    lava_energy_increment=energy_before_removal
                    ! The complete removal has no remaining mobile momentum.
                    ! Rates remain available for the existing diagnostics/bed
                    ! bookkeeping, but the integrated transfer is authoritative.
                    rate=-q_recipient/dt
                    transfer%mixture_mass_rate=rate(idx_totMassEqn)
                    transfer%carrier_deposition_rate=lava_depth_increment/dt
                    transfer%lava_deposit_rate=transfer%carrier_deposition_rate
                    transfer%dB_dt=transfer%lava_deposit_rate
                    transfer%lava_deposit_energy_rate=lava_energy_increment/dt
                    transfer%energy_rate=-transfer%lava_deposit_energy_rate
                    q_after=0.0_wp
                ELSE
                    IF (synchronized_deposition) THEN
                        ! A genuinely limited withdrawal can leave a positive
                        ! trace mass. Integrate the upper remainder directly
                        ! when it is small, instead of subtracting nearly
                        ! equal thermal inventories. This is the complement
                        ! of the same piecewise-linear blended profile.
                        remaining_fraction=q_after(idx_totMassEqn)/q_recipient(idx_totMassEqn)
                        IF (remaining_fraction<=0.5_wp) THEN
                            IF (coverage==1.0_wp) THEN
                                ramp_fraction=MAX(0.0_wp,remaining_fraction-(1.0_wp-1.0_wp/thermal%enne))
                                q_after(idx_engyEqn)=q_recipient(idx_engyEqn)*(ends(4)*remaining_fraction-             &
                                    0.5_wp*thermal%enne*(ends(4)-ends(3))*ramp_fraction**2)
                            ELSE
                                ! The vent portion retains its entire uniform-temperature
                                ! column; only the uncovered upper remainder is profiled.
                                depth=MAX(0.0_wp,(remaining_fraction-context%injection_fraction)/coverage)
                                ramp_fraction=MAX(0.0_wp,depth-(1.0_wp-1.0_wp/thermal%enne))
                                q_after(idx_engyEqn)=q_recipient(idx_engyEqn)*(remaining_fraction+coverage*            &
                                    ((ends(4)-1.0_wp)*depth-0.5_wp*thermal%enne*(ends(4)-ends(3))*ramp_fraction**2))
                            END IF
                            lava_energy_increment=q_recipient(idx_engyEqn)-q_after(idx_engyEqn)
                            transfer%lava_deposit_energy_rate=lava_energy_increment/dt
                            transfer%energy_rate=-transfer%lava_deposit_energy_rate
                            rate(idx_engyEqn)=transfer%energy_rate
                        END IF

                        ! The state converter's dry primitive threshold is
                        ! not a license to discard a positive inventory.
                        IF (.NOT.profile_is_finite(q_after(idx_engyEqn))) RETURN
                        IF (q_after(idx_engyEqn)<=0.0_wp) RETURN
                    ELSE IF (q_after(idx_totMassEqn)>EPSILON(1.0_wp)) THEN
                        IF (q_after(idx_engyEqn)<=0.0_wp) RETURN
                    ELSE
                        IF (ABS(q_after(idx_engyEqn))>64.0_wp*EPSILON(1.0_wp)*                                         &
                            MAX(1.0_wp,ABS(q_recipient(idx_engyEqn)))) RETURN
                    END IF
                END IF

                valid=.TRUE.
            END IF
        END IF
    END SUBROUTINE assemble_lie_explicit_transaction

    !> @brief Limit the complete explicit source using the current conservative inventories.
    !> @details Scale a complete cell-local physical source transaction only after
    !> @details assembling all explicit source rates. Reference inventories belong to
    !> @details the post-spatial Lie state; group zero rate evaluation stays at q^n.
    !> @param[in] q_reference Conservative recipient state for nonnegativity bounds.
    !> @param[in] inventory Available erodible substrate inventory by solid class.
    !> @param[in] dt Lie substep duration [s].
    !> @param[in] rate Proposed conservative source-rate vector.
    !> @param[in] solid_erosion_rate Proposed substrate withdrawal per solid class.
    !> @param[out] limiter Largest admissible common source scaling factor in [0,1].
    !> @param[out] valid True only when the limited conservative candidate is admissible.
    !> @param[in] q_preexisting Optional pre-source state used for paired withdrawal protection.
    SUBROUTINE limit_explicit_source_rates(q_reference,inventory,dt,rate,                                              &
            solid_erosion_rate,limiter,valid,q_preexisting)
        REAL(wp), INTENT(IN) :: q_reference(n_eqns),inventory(:),dt
        REAL(wp), INTENT(IN) :: rate(n_eqns),solid_erosion_rate(:)
        REAL(wp), INTENT(IN), OPTIONAL :: q_preexisting(n_eqns)
        REAL(wp), INTENT(OUT) :: limiter
        LOGICAL, INTENT(OUT) :: valid
        REAL(wp) :: available_carrier,carrier_consumption
        REAL(wp) :: subnormal_reserve,withdrawal
        REAL(wp) :: candidate(n_eqns)
        INTEGER :: solid_eq,i,gas_eq
        limiter=1.0_wp
        valid=.FALSE.
        IF (dt<=0.0_wp) RETURN
        IF (SIZE(inventory)/=SIZE(solid_erosion_rate)) RETURN
        IF (rate(idx_totMassEqn)<0.0_wp) limiter=MIN(limiter,                                                          &
            MAX(0.0_wp,q_reference(idx_totMassEqn)/(-dt*rate(idx_totMassEqn))))
        ! Additional gases belong to the gas carrier, whose withdrawal is
        ! limited as a whole. Their deposition rates follow gas composition.
        DO solid_eq=idx_solidEqn_first,idx_solidEqn_last
            IF (rate(solid_eq)<0.0_wp) limiter=MIN(limiter,                                                            &
                MAX(0.0_wp,q_reference(solid_eq)/(-dt*rate(solid_eq))))

        END DO

        ! Gas species also have separate nonnegative conservative budgets.
        DO gas_eq=idx_addGasEqn_first,idx_addGasEqn_last
            IF (rate(gas_eq)<0.0_wp) limiter=MIN(limiter, &
                MAX(0.0_wp,q_reference(gas_eq)/(-dt*rate(gas_eq))))
        END DO

        DO i=1,SIZE(inventory)
            IF (solid_erosion_rate(i)>0.0_wp) THEN
                withdrawal=dt*solid_erosion_rate(i)
                limiter=MIN(limiter,MAX(0.0_wp,inventory(i)/withdrawal))
                ! A fully depleted erodible species can round the limiting
                ! quotient to 1.0 even though the fused substrate update is
                ! slightly negative. Enter the existing rate safety margin,
                ! without clipping the substrate or changing the erosion law.
                IF (limiter==1.0_wp .AND. &
                    inventory(i)<=withdrawal*(1.0_wp+64.0_wp*EPSILON(1.0_wp))) &
                    limiter=NEAREST(limiter,-1.0_wp)
            END IF

        END DO

        available_carrier=q_reference(idx_totMassEqn)-                                                                 &
            SUM(q_reference(idx_solidEqn_first:idx_solidEqn_last))
        carrier_consumption=SUM(rate(idx_solidEqn_first:idx_solidEqn_last))-rate(idx_totMassEqn)
        IF (carrier_consumption>0.0_wp) limiter=MIN(limiter,                                                           &
            MAX(0.0_wp,available_carrier/(dt*carrier_consumption)))
        ! Preserve the historical source-splitting withdrawal inventory,
        ! but verify the resulting rate against the actual updated recipient.
        ! This prevents settling from consuming newly injected solids within
        ! the same step while avoiding the old stale-recipient D19 failure.
        IF (PRESENT(q_preexisting)) THEN
            IF (rate(idx_totMassEqn)<0.0_wp) limiter=MIN(limiter, &
                MAX(0.0_wp,q_preexisting(idx_totMassEqn)/(-dt*rate(idx_totMassEqn))))
            DO solid_eq=idx_solidEqn_first,idx_solidEqn_last
                IF (rate(solid_eq)<0.0_wp) limiter=MIN(limiter, &
                    MAX(0.0_wp,q_preexisting(solid_eq)/(-dt*rate(solid_eq))))
            END DO
            DO gas_eq=idx_addGasEqn_first,idx_addGasEqn_last
                IF (rate(gas_eq)<0.0_wp) limiter=MIN(limiter, &
                    MAX(0.0_wp,q_preexisting(gas_eq)/(-dt*rate(gas_eq))))
            END DO
            available_carrier=q_preexisting(idx_totMassEqn)- &
                SUM(q_preexisting(idx_solidEqn_first:idx_solidEqn_last))
            IF (carrier_consumption>0.0_wp) limiter=MIN(limiter, &
                MAX(0.0_wp,available_carrier/(dt*carrier_consumption)))
        END IF
        ! When one or more mobile or substrate species balances are saturated,
        ! reserve a small relative buffer before the floating-point candidate check. A bound
        ! with zero remaining species is susceptible to reassociation/FMA
        ! differences between this routine and the caller (observed in TAAL
        ! as -1.4293E-20 kg/m2 after the rate was reported admissible).
        ! This is a numerical safety margin on source rates, not clipping q.
        IF (limiter<1.0_wp .AND. limiter>0.0_wp) &
            limiter=limiter*(1.0_wp-4096.0_wp*EPSILON(1.0_wp))
        ! For subnormal inventories, the relative margin above can round
        ! entirely away: 4096*epsilon times ~1E-313 is below the smallest
        ! representable positive real. Reserve a few representable quanta
        ! of a depleted species before computing its withdrawal bound.
        ! This adjusts only the already-existing explicit source limiter,
        ! never the candidate state or the strict admissibility predicate.
        DO i=1,n_eqns
            IF (i/=idx_totMassEqn .AND.                                                              &
                (i<idx_solidEqn_first .OR. i>idx_solidEqn_last) .AND.                                &
                (i<idx_addGasEqn_first .OR. i>idx_addGasEqn_last)) CYCLE
            IF (q_reference(i)<=0.0_wp .OR. q_reference(i)>=TINY(1.0_wp)) CYCLE
            IF (rate(i)>=0.0_wp) CYCLE
            withdrawal=-dt*rate(i)
            IF (withdrawal<=0.0_wp) CYCLE
            subnormal_reserve=MIN(q_reference(i),32.0_wp*SPACING(q_reference(i)))
            limiter=MIN(limiter,MAX(0.0_wp,(q_reference(i)-subnormal_reserve)/withdrawal))
        END DO
        ! Verify the exact floating-point update applied by the Lie executor:
        ! q_candidate=q_reference+dt*(limiter*rate). The analytical ratio can
        ! round up to 1, or leave a negative component at machine precision.
        ! Move the physical rate limiter toward zero by representable steps,
        ! never modifying the conservative candidate or its admissibility test.
        IF (limiter>=0.0_wp .AND. limiter<=1.0_wp) THEN
            DO i=1,256
                candidate=q_reference+dt*(limiter*rate)
                ! A wet conservative state requires strictly positive energy.
                ! Complete carrier depletion can round the energy to exactly
                ! zero while leaving a representable wet mass (Etna lava D19).
                ! Back off the *coupled rate*, never clip q or invent energy.
                IF (conservative_mass_admissible(candidate)) THEN
                    IF (q_reference(idx_engyEqn)<=0.0_wp .OR. rate(idx_engyEqn)>=0.0_wp) EXIT
                    IF (candidate(idx_totMassEqn)<=EPSILON(1.0_wp)) EXIT
                    IF (candidate(idx_engyEqn)>0.0_wp) EXIT
                END IF
                IF (limiter<=0.0_wp) EXIT
                limiter=NEAREST(limiter,-1.0_wp)
            END DO
            candidate=q_reference+dt*(limiter*rate)
        END IF
        valid=limiter>=0.0_wp .AND. limiter<=1.0_wp
        IF (valid) valid=conservative_mass_admissible(candidate)
        IF (valid .AND. q_reference(idx_engyEqn)>0.0_wp .AND. rate(idx_engyEqn)<0.0_wp) THEN
            IF (candidate(idx_totMassEqn)>EPSILON(1.0_wp)) &
                valid=candidate(idx_engyEqn)>0.0_wp
        END IF
    END SUBROUTINE limit_explicit_source_rates

    !> @brief Return a conservative mean rate from an exact analytic Lie substep.
    !> @details Return the conservative equivalent rate of the exact source substep.
    !> @details The interval is supplied by the selected Lie group operator.
    !> @param[in] group Resolved Lie group describing the active analytic sources.
    !> @param[in] q_before Conservative state before the analytic substep.
    !> @param[in] context Local geometry and gravity coefficients.
    !> @param[in] interval Duration over which the exact state change is divided [s].
    !> @param[out] rate Mean conservative rate from the exact state increment.
    !> @param[out] status Zero on success; nonzero for rejected or unsupported states.
    !> @param[in,out] physical_scratch Optional physical-state workspace owned by the caller.
    !> @param[in] thermal Immutable thermal source configuration.
    !> @param[in] rheology Immutable layer rheology configuration.
    !> @param[in] pore_pressure Immutable layer Darcy configuration.
    !> @param[in] pore_cache Derived Darcy pressure coefficients for the layer.
    !> @param[in] pore_enabled Whether Darcy or pore-pressure corrections are enabled.
    !> @param[in] stochastic_enabled Whether stochastic rheology coefficients are enabled.
    SUBROUTINE eval_source_analytic(group,q_before,context,interval,rate,status,physical_scratch,thermal,rheology, &
            pore_pressure,pore_cache,pore_enabled,stochastic_enabled)
        TYPE(source_group_type), INTENT(IN) :: group
        REAL(wp), INTENT(IN) :: q_before(n_vars),interval
        TYPE(source_cell_context_type), INTENT(IN) :: context
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        INTEGER, INTENT(OUT) :: status
        TYPE(physical_state_real), OPTIONAL, TARGET, INTENT(INOUT) :: physical_scratch
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        TYPE(pore_pressure_config_type), INTENT(IN) :: pore_pressure
        TYPE(pore_pressure_cache_type), INTENT(IN) :: pore_cache
        LOGICAL, INTENT(IN) :: pore_enabled,stochastic_enabled
        REAL(wp) :: q_after(n_vars),capacity,temperature,h
        INTEGER :: model_id
        LOGICAL :: thermal_ok
        rate=0.0_wp

        IF (interval<0.0_wp) THEN
        status=-8
        RETURN

        END IF

        IF (interval==0.0_wp) THEN
        status=0
        RETURN

        END IF

        ! Preserve the exact averaged basal rate instead of subtracting nearly equal energies.
        IF (group%thermal_active .AND. layer_profiles(group%scope)%analytic_lava) THEN
            status=-5
            IF (group%method/=SOURCE_METHOD_ANALYTIC) RETURN
            IF (.NOT.ALLOCATED(group%source_names)) RETURN
            IF (SIZE(group%source_names)/=1) RETURN
            IF (group%source_names(1)=='thermal_basal_conduction') THEN
                model_id=SOURCE_ID_THERMAL_BASAL_CONDUCTION
                IF (.NOT.context%terrain_exposed) THEN
                    status=0
                    RETURN
                END IF
            ELSE IF (group%source_names(1)=='thermal_cooling') THEN
                model_id=SOURCE_ID_THERMAL_COOLING
                IF (.NOT.context%atmosphere_exposed) THEN
                    status=0
                    RETURN
                END IF
            ELSE
                RETURN
            END IF

            IF (q_before(idx_totMassEqn)<=0.0_wp) THEN
                status=0
                RETURN
            END IF

            capacity=q_before(idx_totMassEqn)*sp_heat_l
            temperature=q_before(idx_engyEqn)/capacity
            h=q_before(idx_totMassEqn)/rho_l
            ASSOCIATE (profile=>layer_profiles(group%scope))
                CALL eval_lava_thermal_analytic_rate(model_id,h,temperature,context%deposit_depth,                     &
                    context%deposit_temperature,thermal,substrate,profile%h_min,profile%h_max,                         &
                    profile%transition_ratio,T_ambient,capacity,interval,rate(idx_engyEqn),thermal_ok,                 &
                    context%injection_fraction)
            END ASSOCIATE
            status=MERGE(0,-3,thermal_ok)
            RETURN
        END IF

        CALL eval_source_analytic_state(group,q_before,context,interval,q_after,status,physical_scratch, &
            thermal,rheology,pore_pressure,pore_cache,pore_enabled,stochastic_enabled)
        IF (status/=0) RETURN
        rate(1:n_vars)=(q_after-q_before)/interval
    END SUBROUTINE eval_source_analytic

    !> @brief Integrate an analytic source group and return its conservative final state.
    !> @param[in] group Resolved analytic Lie group to integrate.
    !> @param[in] q_before Conservative state at the start of the source substep.
    !> @param[in] context Local topographic and gravitational coefficients.
    !> @param[in] interval Analytic Lie substep duration [s].
    !> @param[out] q_after Conservative candidate resulting from the analytic substep.
    !> @param[out] status Zero when the candidate state is accepted.
    !> @param[in,out] physical_scratch Optional caller-owned physical-state workspace.
    !> @param[in] thermal Canonical thermal source configuration.
    !> @param[in] rheology Canonical layer rheology configuration.
    !> @param[in] pore_pressure Canonical layer pore-pressure configuration.
    !> @param[in] pore_cache Derived immutable Darcy coefficients.
    !> @param[in] pore_enabled Whether Darcy stress correction is active.
    !> @param[in] stochastic_enabled Whether stochastic rheology coefficients are active.
    SUBROUTINE eval_source_analytic_state(group,q_before,context,interval,q_after,status,physical_scratch, &
            thermal,rheology,pore_pressure,pore_cache,pore_enabled,stochastic_enabled)
        TYPE(source_group_type), INTENT(IN) :: group
        REAL(wp), INTENT(IN) :: q_before(n_vars),interval
        TYPE(source_cell_context_type), INTENT(IN) :: context
        REAL(wp), INTENT(OUT) :: q_after(n_vars)
        INTEGER, INTENT(OUT) :: status
        TYPE(physical_state_real), OPTIONAL, TARGET, INTENT(INOUT) :: physical_scratch
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        TYPE(pore_pressure_config_type), INTENT(IN) :: pore_pressure
        TYPE(pore_pressure_cache_type), INTENT(IN) :: pore_cache
        LOGICAL, INTENT(IN) :: pore_enabled,stochastic_enabled
        TYPE(physical_state_real), TARGET :: local_state
        TYPE(physical_state_real), POINTER :: physical_state
        REAL(wp) :: horizontal_speed,speed_ratio,curvature_accel,velocity_after(2)
        REAL(wp) :: heat_capacity,temperature_after,temperature_before,cp_m,cp_c
        REAL(wp) :: xs(n_solid),xg(n_add_gas)
        LOGICAL :: needs_physical_state
        REAL(wp) :: pore_rate(n_eqns)
        LOGICAL :: pore_ok
        LOGICAL :: supported
        CHARACTER(LEN=64) :: selected_model_name
        q_after=q_before
        status=-5
        IF (group%method/=SOURCE_METHOD_ANALYTIC) RETURN
        IF (.NOT.ALLOCATED(group%source_names)) RETURN
        IF (SIZE(group%source_names)/=1) RETURN
        selected_model_name=TRIM(group%source_names(1))

        ! The uniform exact velocity integrators assume P=M*U. A selected
        ! nonuniform closure needs its own conservative analytic flow map.
        IF (INDEX(selected_model_name,'rheology_')==1) THEN
            IF (has_nonuniform_profiles(group%scope) .AND. .NOT.layer_profiles(group%scope)%analytic_lava) THEN
                status=-7
                RETURN
            END IF
        END IF

        ! Only rheology and positive-mass Darcy require the complete physical
        ! state. For wet analytic cooling the sole thermodynamic dependency is
        ! cp_m, which determines T from conservative energy. Keep the old dry
        ! branch to preserve its ambient-temperature and rejection semantics.
        needs_physical_state=INDEX(selected_model_name,'rheology_')==1 .OR.                                            &
            (selected_model_name=='pore_pressure_dissipation' .AND. q_before(1)>0.0_wp) .OR. &
            (selected_model_name=='thermal_cooling' .AND. q_before(1)<=0.0_wp)
        IF (needs_physical_state) THEN
            physical_state=>local_state
            IF (PRESENT(physical_scratch)) THEN
                physical_state=>physical_scratch
            ELSE
                CALL initialize_physical_state_real(local_state)
            END IF
            CALL build_physical_state_from_q(q_before,physical_state,                                                  &
                context%Bprime_x,context%Bprime_y,context%Bsecond_xx,                                                  &
                context%Bsecond_xy,context%Bsecond_yy,profile=layer_profiles(group%scope)%table)
        END IF

        IF (INDEX(selected_model_name,'rheology_')==1) THEN
            horizontal_speed=physical_state%mod_vel_hor
            speed_ratio=1.0_wp
            IF (horizontal_speed>0.0_wp)                                                                               &
                    speed_ratio=physical_state%mod_vel/horizontal_speed
            curvature_accel=physical_state%curvature_acceleration
            velocity_after=[physical_state%u,physical_state%v]

            IF (LEN_TRIM(selected_model_name)==0) THEN
                status=-7
                RETURN

            END IF

            CALL eval_rheology_analytic(rheology,[selected_model_name], interval, physical_state, &
                    speed_ratio, context%grav_coeff, curvature_accel, pore_enabled,                              &
                    stochastic_enabled, context%Zij, velocity_after, supported, &
                    context%Bprime_x, context%Bprime_y, context%Bsecond_xx,                                            &
                    context%Bsecond_xy, context%Bsecond_yy)

            IF (.NOT.supported) THEN
                status=-7
                RETURN

            END IF

            q_after(2:3)=q_before(1)*velocity_after
            status=0

        ELSE IF (selected_model_name=='thermal_cooling') THEN
            IF (q_before(1)>0.0_wp) THEN
                xs=q_before(idx_solid_first:idx_solid_last)/q_before(1)
                xg=q_before(idx_add_gas_first:idx_add_gas_last)/q_before(1)
                CALL evaluate_mixture_heat_capacity(xs,xg,cp_m,cp_c)
                temperature_before=q_before(4)/(q_before(1)*cp_m)
            ELSE
                temperature_before=physical_state%T
            END IF
            IF (temperature_before<=0.0_wp) THEN
                status=-3
                RETURN

            END IF

            ! Preserve the original conservative-energy division and the
            ! frozen heat capacity used by the exact cooling integrator.
            heat_capacity=q_before(4)/temperature_before
            CALL eval_thermal_analytic(['thermal_cooling'],temperature_before,interval,                               &
                    heat_capacity,thermal,T_ambient,temperature_after)
            q_after(4)=heat_capacity*temperature_after
            status=0

        ELSE IF (selected_model_name=='pore_pressure_dissipation') THEN
            IF (q_before(1)>0.0_wp) THEN
                CALL eval_pore_pressure_analytic(pore_pressure,pore_cache,['pore_pressure_darcy'], &
                        physical_state,q_before(1:n_eqns),interval,pore_rate,pore_ok)

                IF (.NOT.pore_ok) THEN
                    status=-9
                    RETURN

                END IF

                q_after(1:n_eqns)=q_before(1:n_eqns)+interval*pore_rate

            END IF

            status=0
        ELSE
            RETURN

        END IF
    END SUBROUTINE eval_source_analytic_state

    !> @brief Evaluate frozen real-valued rheology rates for a Newton Lie group.
    !> @details Evaluate the frozen semi-implicit contribution of one Newton Lie group.
    !> @details All inputs refer to one cell; no domain indices or shared-state writes.
    !> @param[in] group Configured Newton source group and resolved rheology identifier.
    !> @param[in] q_cell Conservative cell state at the current Newton iteration.
    !> @param[in] Bprime_x Terrain x-slope used to construct the physical state.
    !> @param[in] Bprime_y Terrain y-slope used to construct the physical state.
    !> @param[in] grav_correction Topographic gravity correction for rheology.
    !> @param[in] stochastic_value Frozen stochastic rheology coefficient.
    !> @param[out] rate Real-valued conservative source-rate vector.
    !> @param[in,out] physical_scratch Optional caller-owned real physical workspace.
    !> @param[in] rheology Layer-specific rheology closure.
    !> @param[in] pore_enabled Enable effective-stress pore correction.
    !> @param[in] stochastic_enabled Enable stochastic rheology coefficients.
    SUBROUTINE eval_source_semi_implicit(group,q_cell,Bprime_x,Bprime_y,                                               &
            grav_correction,stochastic_value,rate,physical_scratch,rheology,pore_enabled,stochastic_enabled)
        TYPE(source_group_type), INTENT(IN) :: group
        REAL(wp), INTENT(IN) :: q_cell(n_vars)
        REAL(wp), INTENT(IN) :: Bprime_x,Bprime_y,grav_correction,stochastic_value
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        TYPE(physical_state_real), TARGET, OPTIONAL, INTENT(INOUT) :: physical_scratch
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        LOGICAL, INTENT(IN) :: pore_enabled,stochastic_enabled
        TYPE(physical_state_real), TARGET :: local_state
        TYPE(physical_state_real), POINTER :: physical_state

        rate=0.0_wp
        IF (group%method/=SOURCE_METHOD_NEWTON)                                                                        &
            CALL fatal_error('eval_source_semi_implicit requires a Newton Lie group')
        IF (.NOT.group%rheology_implicit) RETURN
        IF (q_cell(idx_totMassEqn)<=0.0_wp) RETURN

        IF (group%rheology_id==0) RETURN
        physical_state=>local_state
        IF (PRESENT(physical_scratch)) THEN
            physical_state=>physical_scratch
        ELSE
            CALL initialize_physical_state_real(local_state)
        END IF
        CALL build_physical_state_from_q(q_cell,physical_state,Bprime_x,Bprime_y,                                      &
            0.0_wp,0.0_wp,0.0_wp,profile=layer_profiles(group%scope)%table)
        CALL eval_rheology_semi_implicit_id(rheology,group%rheology_id,physical_state, &
            grav_correction,pore_enabled,stochastic_enabled,stochastic_value,rate(2:3))
    END SUBROUTINE eval_source_semi_implicit

    !> @brief Evaluate the real residual-rate counterpart of a Newton source group.
    !> @details Evaluate the REAL implicit source directly for Newton residuals.
    !> @details The source formulas are identical to those used by COMPLEX Jacobians.
    !> @param[in] Bprime_x Terrain x-slope at this cell.
    !> @param[in] Bprime_y Terrain y-slope at this cell.
    !> @param[in] Zij Frozen cell stochastic coefficient.
    !> @param[in] q_cell Real conservative state at the Newton evaluation point.
    !> @param[out] rate Real source-rate vector for rheology and thermal processes.
    !> @param[in] group Resolved implicit Lie source group.
    !> @param[in,out] physical_scratch Optional caller-owned real physical workspace.
    !> @param[out] accepted Optional flag indicating physical-state conversion succeeded.
    !> @param[in] thermal Layer thermal source configuration.
    !> @param[in] rheology Layer rheology source configuration.
    !> @param[in] stochastic_enabled Whether the stochastic rheology term is active.
    !> @param[in] context Frozen cell-local thermal contact for analytic lava.
    SUBROUTINE eval_source_implicit_real(Bprime_x,Bprime_y,Zij,q_cell,rate,group,physical_scratch,accepted, &
            thermal,rheology,stochastic_enabled,context)
        REAL(wp), INTENT(IN) :: Bprime_x,Bprime_y,Zij,q_cell(n_vars)
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        TYPE(source_group_type), INTENT(IN) :: group
        TYPE(physical_state_real), OPTIONAL, TARGET, INTENT(INOUT) :: physical_scratch
        TYPE(physical_state_real), TARGET :: local_state
        TYPE(physical_state_real), POINTER :: physical_state
        REAL(wp) :: temperature
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        LOGICAL, INTENT(IN) :: stochastic_enabled
        LOGICAL :: state_ok
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        IF (group%method/=SOURCE_METHOD_NEWTON) &
            CALL fatal_error('eval_source_implicit_real requires a Newton Lie group')
        rate=0.0_wp
        IF (PRESENT(accepted)) accepted=.TRUE.
        IF (.NOT.group%rheology_implicit .AND. .NOT.group%thermal_active) RETURN
        IF (BTEST(group%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1) .AND.                                        &
            .NOT.layer_profiles(group%scope)%analytic_lava) THEN
            IF (PRESENT(accepted)) accepted=.FALSE.
            RETURN
        END IF
        IF (group%thermal_active .AND. .NOT.group%rheology_implicit) THEN
            CALL evaluate_temperature_from_q(q_cell,temperature,state_ok,profile=layer_profiles(group%scope)%table)
            IF (.NOT.state_ok) THEN
                IF (PRESENT(accepted)) accepted=.FALSE.
                RETURN
            END IF
            IF (layer_profiles(group%scope)%analytic_lava) THEN
                CALL eval_lava_group_rate(group,q_cell(idx_totMassEqn)/rho_l,temperature,thermal,context,              &
                    rate(idx_engyEqn),state_ok)
                IF (PRESENT(accepted)) accepted=state_ok
            ELSE
                CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,temperature,                          &
                    thermal, &
                    T_ambient,rate(4))
            END IF
            RETURN
        END IF
        physical_state=>local_state
        IF (PRESENT(physical_scratch)) THEN
            physical_state=>physical_scratch
        ELSE
            CALL initialize_physical_state_real(local_state)
        END IF
        CALL build_physical_state_from_q(q_cell,physical_state,Bprime_x,Bprime_y,0.0_wp,0.0_wp,0.0_wp, &
            accepted=state_ok,profile=layer_profiles(group%scope)%table)
        IF (.NOT.state_ok) THEN
            IF (PRESENT(accepted)) accepted=.FALSE.
            RETURN
        END IF
        IF (group%rheology_implicit) THEN
            CALL eval_rheology_implicit_real_id(rheology,group%rheology_id,physical_state, &
                stochastic_enabled,Zij,rate(2:3))
        END IF
        IF (group%thermal_active) THEN
            IF (layer_profiles(group%scope)%analytic_lava) THEN
                CALL eval_lava_group_rate(group,q_cell(idx_totMassEqn)/rho_l,physical_state%T,                         &
                    thermal,context,rate(idx_engyEqn),state_ok)
                IF (PRESENT(accepted)) accepted=state_ok
            ELSE
                CALL eval_thermal_implicit_real(SOURCE_ID_THERMAL_COOLING,physical_state,                              &
                    thermal, &
                    T_ambient,rate(4))
            END IF
        END IF
    END SUBROUTINE eval_source_implicit_real

    !> @brief Evaluate complex implicit rates for Newton complex-step differentiation.
    !> @details Evaluate the COMPLEX implicit rate for Newton complex-step Jacobians.
    !> @details The real residual uses the distinct eval_source_implicit_real contract.
    !> @param[in] Bprimej_x Terrain x-slope at the complex evaluation cell.
    !> @param[in] Bprimej_y Terrain y-slope at the complex evaluation cell.
    !> @param[in] Zij Frozen stochastic coefficient for this cell.
    !> @param[in] c_qj Complex conservative state for Jacobian differentiation.
    !> @param[out] c_nh_term_impl Complex conservative source-rate vector.
    !> @param[in] group Implicit Lie source group to evaluate.
    !> @param[in,out] physical_scratch Optional caller-owned complex physical workspace.
    !> @param[out] accepted Optional flag for complex state admissibility.
    !> @param[in] thermal Immutable thermal source configuration.
    !> @param[in] rheology Immutable layer rheology configuration.
    !> @param[in] stochastic_enabled Whether stochastic rheology is enabled.
    !> @param[in] context Frozen cell-local thermal contact for analytic lava.
    SUBROUTINE eval_source_implicit(Bprimej_x,Bprimej_y,Zij,c_qj,c_nh_term_impl,group,physical_scratch,accepted, &
            thermal,rheology,stochastic_enabled,context)
        REAL(wp), INTENT(IN) :: Bprimej_x,Bprimej_y,Zij
        COMPLEX(wp), INTENT(IN) :: c_qj(n_vars)
        COMPLEX(wp), INTENT(OUT) :: c_nh_term_impl(n_eqns)
        TYPE(source_group_type), INTENT(IN) :: group
        TYPE(physical_state_complex), OPTIONAL, TARGET, INTENT(INOUT) :: physical_scratch
        TYPE(physical_state_complex), TARGET :: local_state
        TYPE(physical_state_complex), POINTER :: physical_state
        COMPLEX(wp) :: temperature
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        LOGICAL, INTENT(IN) :: stochastic_enabled
        LOGICAL :: state_ok
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        IF (group%method/=SOURCE_METHOD_NEWTON) &
            CALL fatal_error('eval_source_implicit requires a Newton Lie group')
        c_nh_term_impl=CMPLX(0.0_wp,0.0_wp,wp)
        IF (PRESENT(accepted)) accepted=.TRUE.
        IF (.NOT.group%rheology_implicit .AND. .NOT.group%thermal_active) RETURN
        IF (BTEST(group%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1) .AND.                                        &
            .NOT.layer_profiles(group%scope)%analytic_lava) THEN
            IF (PRESENT(accepted)) accepted=.FALSE.
            RETURN
        END IF
        IF (group%thermal_active .AND. .NOT.group%rheology_implicit) THEN
            CALL evaluate_temperature_from_q(c_qj,temperature,state_ok,profile=layer_profiles(group%scope)%table)
            IF (.NOT.state_ok) THEN
                IF (PRESENT(accepted)) accepted=.FALSE.
                RETURN
            END IF
            IF (layer_profiles(group%scope)%analytic_lava) THEN
                CALL eval_lava_group_rate(group,c_qj(idx_totMassEqn)/rho_l,temperature,thermal,context,                &
                    c_nh_term_impl(idx_engyEqn),state_ok)
                IF (PRESENT(accepted)) accepted=state_ok
            ELSE
                CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,temperature,                          &
                    thermal, &
                    T_ambient,c_nh_term_impl(4))
            END IF
            RETURN
        END IF

        physical_state=>local_state
        IF (PRESENT(physical_scratch)) THEN
            physical_state=>physical_scratch
        ELSE
            CALL initialize_physical_state_complex(local_state)
        END IF
        CALL build_physical_state_from_q(c_qj,physical_state,Bprimej_x,Bprimej_y,0.0_wp,0.0_wp,0.0_wp, &
            accepted=state_ok,profile=layer_profiles(group%scope)%table)
        IF (.NOT.state_ok) THEN
            IF (PRESENT(accepted)) accepted=.FALSE.
            RETURN
        END IF
        IF (group%rheology_implicit) THEN
            CALL eval_rheology_implicit_id(rheology,group%rheology_id,physical_state, &
                stochastic_enabled,Zij,c_nh_term_impl(2:3))
        END IF
        IF (group%thermal_active) THEN
            IF (layer_profiles(group%scope)%analytic_lava) THEN
                CALL eval_lava_group_rate(group,c_qj(idx_totMassEqn)/rho_l,physical_state%T,                           &
                    thermal,context,c_nh_term_impl(idx_engyEqn),state_ok)
                IF (PRESENT(accepted)) accepted=state_ok
            ELSE
                CALL eval_thermal_implicit(SOURCE_ID_THERMAL_COOLING,physical_state,                                   &
                    thermal,                                                                                           &
                    T_ambient,c_nh_term_impl(4))
            END IF
        END IF
    END SUBROUTINE eval_source_implicit

    !> @brief Assemble explicit geometry and prescribed-injection source rates at one cell.
    !> @param[in] Bprimej_x Terrain x-slope used by geometric source terms.
    !> @param[in] Bprimej_y Terrain y-slope used by geometric source terms.
    !> @param[in] Bsecondj_xx Terrain second x derivative.
    !> @param[in] Bsecondj_xy Terrain mixed second derivative.
    !> @param[in] Bsecondj_yy Terrain second y derivative.
    !> @param[in] grav_coeff Gravity correction evaluated at this cell.
    !> @param[in] qpj Current cell primitive state.
    !> @param[out] expl_term Conservative explicit source-rate contribution.
    !> @param[in] time Simulation time for prescribed injections [s].
    !> @param[in] cell_fract_jk Fraction of cell covered by lateral injection.
    !> @param[in] cell_fissure_fract Per-fissure cell overlap factors.
    !> @param[in] lat_arc_perim_jk Arc length of lateral injection boundary.
    !> @param[in] lat_n_x_jk X component of lateral injection normal.
    !> @param[in] lat_n_y_jk Y component of lateral injection normal.
    !> @param[in] cell_area_jk Cell horizontal area [m2].
    !> @param[in] group Registered Lie group with canonical identity and dispatch metadata.
    !> @param[in] stochastic_value Local stochastic rheology coefficient.
    !> @param[in,out] physical_scratch Optional caller-owned physical-state workspace.
    !> @param[out] physical_ready Optional flag for reusable local physical-state conversion.
    !> @param[in] materials Prepared injected-material properties for active sources.
    !> @param[in] thermal Immutable layer thermal source configuration.
    !> @param[in] rheology Immutable layer rheology source configuration.
    !> @param[in] pore_enabled Whether pore-pressure effective stress is enabled.
    !> @param[in] stochastic_enabled Whether stochastic rheology is enabled.
    !> @param[in] non_exchange_mask Optional filtered mask for non-exchange source evaluation.
    !> @param[in] context Frozen local thermal contact for analytic lava.
    !> @param[out] source_accepted Optional status for the local thermal closure.
    !> @param[out] basal_rate Optional separate signed mobile basal energy rate [W/m2].
    SUBROUTINE eval_geometry_cell_source_explicit( Bprimej_x, Bprimej_y, Bsecondj_xx , Bsecondj_xy ,                   &
            Bsecondj_yy, grav_coeff, qpj, expl_term, time, cell_fract_jk,                                              &
            cell_fissure_fract,                                                                                        &
            lat_arc_perim_jk, lat_n_x_jk, lat_n_y_jk, cell_area_jk, group, stochastic_value,physical_scratch,          &
            physical_ready,materials,thermal,rheology,pore_enabled,stochastic_enabled,non_exchange_mask,               &
            context,source_accepted,basal_rate )

    IMPLICIT NONE

        REAL(wp), INTENT(IN) :: Bprimej_x
        REAL(wp), INTENT(IN) :: Bprimej_y
        REAL(wp), INTENT(IN) :: Bsecondj_xx
        REAL(wp), INTENT(IN) :: Bsecondj_xy
        REAL(wp), INTENT(IN) :: Bsecondj_yy
        REAL(wp), INTENT(IN) :: grav_coeff

        REAL(wp), INTENT(IN) :: qpj(n_vars)
        REAL(wp), INTENT(OUT) :: expl_term(n_eqns)

        REAL(wp), INTENT(IN) :: time
        REAL(wp), INTENT(IN) :: cell_fract_jk
        REAL(wp), INTENT(IN) :: cell_fissure_fract(:)

        ! Lateral radial-source per-cell geometry. Pass 0 to disable the lateral
        ! injection.
        REAL(wp), INTENT(IN) :: lat_arc_perim_jk
        REAL(wp), INTENT(IN) :: lat_n_x_jk
        REAL(wp), INTENT(IN) :: lat_n_y_jk
        REAL(wp), INTENT(IN) :: cell_area_jk
        TYPE(source_group_type), INTENT(IN) :: group
        REAL(wp), INTENT(IN) :: stochastic_value
        TYPE(physical_state_real), TARGET, INTENT(INOUT), OPTIONAL :: physical_scratch
        LOGICAL, INTENT(OUT), OPTIONAL :: physical_ready
        TYPE(injection_material_set_type), INTENT(IN) :: materials
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        LOGICAL, INTENT(IN) :: pore_enabled,stochastic_enabled
        ! Optional exchange-free mask; standalone callers use the group's full mask.
        INTEGER, INTENT(IN), OPTIONAL :: non_exchange_mask
        INTEGER :: active_mask
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context
        LOGICAL, INTENT(OUT), OPTIONAL :: source_accepted
        REAL(wp), INTENT(OUT), OPTIONAL :: basal_rate
        LOGICAL :: thermal_ok

        REAL(wp) :: r_h          !< real-value flow thickness
        REAL(wp) :: r_u          !< real-value x-velocity
        REAL(wp) :: r_v          !< real-value y-velocity
        REAL(wp) :: r_rho_m      !< real-value mixture density [kg/m3]



        TYPE(physical_state_real), TARGET :: local_state
        TYPE(physical_state_real), POINTER :: physical_state


        REAL(wp) :: q1

        REAL(wp) :: rheology_rate(2), thermal_rate
        REAL(wp) :: injection_rate(n_eqns)


        active_mask=group%source_mask
        IF (PRESENT(non_exchange_mask)) active_mask=non_exchange_mask
        expl_term(1:n_eqns) = 0.0_wp
        IF (PRESENT(physical_ready)) physical_ready=.FALSE.
        IF (PRESENT(source_accepted)) source_accepted=.TRUE.
        IF (PRESENT(basal_rate)) basal_rate=0.0_wp

        q1 = 0.0_wp


        IF ( ( qpj(idx_h) .LE. EPSILON(1.0_wp) ) .AND. ( cell_fract_jk .EQ. 0.0_wp )                                   &
                    .AND. ( lat_arc_perim_jk .EQ. 0.0_wp ) .AND.                                                       &
                    ALL(cell_fissure_fract .EQ. 0.0_wp) ) RETURN

        ! Injection into a dry cell still needs density and pore-pressure state.
        physical_state=>local_state
        IF (PRESENT(physical_scratch)) THEN
            physical_state=>physical_scratch
        ELSE
            CALL initialize_physical_state_real(local_state)
        END IF
        CALL build_physical_state_from_qp(qpj, physical_state, Bprimej_x, Bprimej_y,                                   &
            Bsecondj_xx, Bsecondj_xy, Bsecondj_yy)
        IF (PRESENT(physical_ready)) physical_ready=PRESENT(physical_scratch)

        ! Gravity terms - only meaningful when the cell has mass.
        IF ( qpj(idx_h) .GT. EPSILON(1.0_wp) ) THEN

            r_h = qpj(idx_h)
            r_u = qpj(idx_u)
            r_v = qpj(idx_v)

            r_rho_m = physical_state%rho_m

            q1 = r_h * r_rho_m

            IF ( BTEST(active_mask,SOURCE_ID_GEOMETRY_CURVATURE-1) .AND.                                         &
                r_h .GT. dry_thickness_tolerance ) THEN

                ! Hydrostatic pressure and the ordinary bed-slope source are already
                ! represented by the HP path. Curvature remains a separate,
                ! velocity-dependent cell source using the fitted Hessian and G_c.
                ! Below the shared dry threshold the auxiliary velocity is not a
                ! resolved physical velocity: do not square it in this source.
                ! This guard neither discards mass nor disables external injection.
                CALL eval_geometry_curvature_explicit( Bprimej_x, Bprimej_y,                                           &
                    Bsecondj_xx, Bsecondj_xy, Bsecondj_yy, grav_coeff, q1,                                             &
                    r_u, r_v, expl_term(2), expl_term(3) )

            END IF

            ! The hydrostatic path/source has no thermal-energy component.
            expl_term(4) = 0.0_wp

            ! Source rates are evaluated at the same unmodified stage state.
            ! The construction of EXPLICIT stays inside each physical module.
            IF (group%rheology_id>0 .AND. r_h>dry_thickness_tolerance) THEN
                CALL eval_rheology_explicit(rheology,group%rheology_id,physical_state, &
                    grav_coeff, pore_enabled,                                                                    &
                    stochastic_enabled, stochastic_value, rheology_rate)
                expl_term(2:3)=expl_term(2:3)+rheology_rate

            END IF

            IF (group%thermal_active) THEN
                IF (layer_profiles(group%scope)%analytic_lava) THEN
                    CALL eval_lava_group_rate(group,r_h,physical_state%T,thermal,context,thermal_rate,thermal_ok,      &
                        basal_rate)

                    IF (.NOT.thermal_ok) THEN
                        IF (.NOT.PRESENT(source_accepted)) CALL fatal_error('Invalid explicit lava thermal contact')
                        IF (PRESENT(source_accepted)) source_accepted=.FALSE.
                        RETURN
                    END IF
                ELSE
                    IF (BTEST(group%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1))                                 &
                        CALL fatal_error('Basal conduction requires analytic lava')
                    CALL eval_thermal_explicit(SOURCE_ID_THERMAL_COOLING,physical_state,thermal,T_ambient,thermal_rate)
                END IF

                expl_term(4)=expl_term(4)+thermal_rate

            END IF

        END IF

        CALL eval_mass_injection_explicit(physical_state,time,cell_fract_jk,                                           &
            cell_fissure_fract,lat_arc_perim_jk,lat_n_x_jk,lat_n_y_jk,cell_area_jk,                                    &
            BTEST(active_mask,SOURCE_ID_BOTTOM_CIRCULAR_INJECTION-1),                                            &
            BTEST(active_mask,SOURCE_ID_BOTTOM_FISSURAL_INJECTION-1),                                            &
            BTEST(active_mask,SOURCE_ID_RADIAL_INJECTION-1),injection_rate,materials,pore_enabled)
        expl_term=expl_term+injection_rate

        RETURN

    END SUBROUTINE eval_geometry_cell_source_explicit

    !> @brief Evaluate geometric momentum sources from terrain curvature.
    !> @param[in] Bprime_x Terrain x-slope multiplying curvature acceleration.
    !> @param[in] Bprime_y Terrain y-slope multiplying curvature acceleration.
    !> @param[in] Bsecond_xx Terrain second x derivative.
    !> @param[in] Bsecond_xy Terrain mixed second derivative.
    !> @param[in] Bsecond_yy Terrain second y derivative.
    !> @param[in] grav_coefficient Topographic gravity coefficient.
    !> @param[in] mixture_mass Current flow mass per horizontal area.
    !> @param[in] velocity_x Horizontal x velocity [m/s].
    !> @param[in] velocity_y Horizontal y velocity [m/s].
    !> @param[out] source_x Curvature-driven x momentum rate.
    !> @param[out] source_y Curvature-driven y momentum rate.
    PURE SUBROUTINE eval_geometry_curvature_explicit( Bprime_x, Bprime_y,                                              &
            Bsecond_xx, Bsecond_xy, Bsecond_yy, grav_coefficient,                                                      &
            mixture_mass, velocity_x, velocity_y, source_x, source_y )

        REAL(wp), INTENT(IN) :: Bprime_x, Bprime_y
        REAL(wp), INTENT(IN) :: Bsecond_xx, Bsecond_xy, Bsecond_yy
        REAL(wp), INTENT(IN) :: grav_coefficient
        REAL(wp), INTENT(IN) :: mixture_mass, velocity_x, velocity_y
        REAL(wp), INTENT(OUT) :: source_x, source_y
        REAL(wp) :: acceleration

        acceleration = curvature_acceleration( Bsecond_xx, Bsecond_xy,                                                 &
            Bsecond_yy, velocity_x, velocity_y )
        source_x = -grav_coefficient * mixture_mass * acceleration * Bprime_x
        source_y = -grav_coefficient * mixture_mass * acceleration * Bprime_y

    END SUBROUTINE eval_geometry_curvature_explicit

    !> @brief Evaluate terrain/atmosphere exchange without modifying the conservative state.
    !> @details \details Returns rates only; it never mutates conservative state, bed or inventory.
    !> @param[in] qpj Primitive cell state used for mass-transfer physics.
    !> @param[in] B_zone Substrate material-zone identifier.
    !> @param[in] B_prime_x Terrain x-slope.
    !> @param[in] B_prime_y Terrain y-slope.
    !> @param[in] erodible Available substrate inventory for each solid class.
    !> @param[in] dt Explicit source integration duration [s].
    !> @param[in] source_mask Registry mask of enabled physical exchange families.
    !> @param[in,out] rates Paired mass/energy/bed-rate workspace filled by exchange physics.
    !> @param[out] eqns_term Conservative source vector assembled for this cell.
    !> @param[in,out] physical_scratch Optional cached physical state for this cell.
    !> @param[in,out] exchange_scratch Optional caller-owned exchange kernel scratch.
    !> @param[in] physical_ready Optional flag indicating cached physical state is valid.
    !> @param[in] rheology Layer rheology controlling settling and erosion law.
    !> @param[in] mass_config Layer-specific mass-exchange configuration.
    !> @param[in] transport_stochastic Whether stochastic scalar follows mass exchange.
    !> @param[in] pore_enabled Whether pore pressure scalar follows mass exchange.
    !> @param[in] terrain_exposed True for a layer touching the substrate.
    !> @param[in] atmosphere_exposed True for a layer exposed to ambient air.
    !> @param[in] static_deposition_allowed True only for L1 substrate deposition.
    SUBROUTINE eval_mass_exchange_source_explicit(qpj,B_zone,B_prime_x,B_prime_y,                                      &
            erodible,dt,source_mask,rates,eqns_term,physical_scratch,exchange_scratch,physical_ready,rheology, &
            mass_config,transport_stochastic,pore_enabled,terrain_exposed,atmosphere_exposed, &
            static_deposition_allowed)
        REAL(wp), INTENT(IN) :: qpj(n_vars),B_prime_x,B_prime_y
        REAL(wp), INTENT(IN) :: erodible(n_solid),dt
        INTEGER, INTENT(IN) :: B_zone
        INTEGER, INTENT(IN) :: source_mask
        TYPE(mass_exchange_rates_type), INTENT(INOUT) :: rates
        REAL(wp), INTENT(OUT) :: eqns_term(n_eqns)
        TYPE(physical_state_real), TARGET, INTENT(INOUT), OPTIONAL :: physical_scratch
        TYPE(mass_exchange_scratch_type), INTENT(INOUT), OPTIONAL :: exchange_scratch
        LOGICAL, INTENT(IN), OPTIONAL :: physical_ready
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config
        LOGICAL, INTENT(IN) :: transport_stochastic,pore_enabled,terrain_exposed,atmosphere_exposed
        LOGICAL, INTENT(IN) :: static_deposition_allowed
        TYPE(physical_state_real), TARGET :: local_state
        TYPE(physical_state_real), POINTER :: exchange_state
        LOGICAL :: reuse_prepared_state

        reuse_prepared_state=.FALSE.
        IF (PRESENT(physical_ready)) THEN
            IF (PRESENT(physical_scratch)) reuse_prepared_state=physical_ready
        END IF
        exchange_state=>local_state
        IF (PRESENT(physical_scratch)) THEN
            exchange_state=>physical_scratch
        ELSE
            CALL initialize_physical_state_real(local_state)
        END IF
        ! The combined explicit group already prepared this same qp in its
        ! worker-local scratch. Standalone exchange calls still build normally.
        IF (.NOT.reuse_prepared_state) &
            CALL build_physical_state_from_qp(qpj,exchange_state,B_prime_x,B_prime_y)
        CALL eval_mass_exchange_explicit(rheology,mass_config,exchange_state,B_zone, &
            erodible,dt,source_mask,rates,eqns_term,exchange_scratch,transport_stochastic,pore_enabled, &
            terrain_exposed,atmosphere_exposed,static_deposition_allowed)
    END SUBROUTINE eval_mass_exchange_source_explicit
END MODULE source_terms_2d
