!> @file assemble_lie_explicit.inc
!> @brief Shared explicit transaction and limiter for production and diagnostic specialization.
!> @details Explicit sources change the conservative mobile inventory over the
!> Lie interval. A common admissibility factor constrains withdrawal to available
!> mobile and bed inventories and preserves the paired transfer to the substrate.
!> For analytic lava, immobilization removes sensible energy from the lower
!> portion of the temperature profile, not from a uniform mean temperature.
!> Complete exhaustion transfers the whole available inventory; a small positive
!> remainder retains the energy of the upper profile. Both specializations
!> construct candidate inventories without publishing changes to the grid.

        !> Substrate zone identifier at this cell.
        INTEGER, INTENT(IN) :: B_zone_cell

        !> Immutable geometric and gravity data for source evaluation.
        TYPE(source_cell_context_type), INTENT(IN) :: context

        !> Fraction of the cell covered by bottom circular injection [-].
        REAL(wp), INTENT(IN) :: cell_fract

        !> Per-fissure cell coverage fractions.
        REAL(wp), INTENT(IN) :: cell_fissure_fract(:)

        !> Exposed lateral arc perimeter for boundary injection.
        REAL(wp), INTENT(IN) :: arc_perim

        !> Horizontal x component of exposed lateral normal.
        REAL(wp), INTENT(IN) :: arc_n_x

        !> Horizontal y component of exposed lateral normal.
        REAL(wp), INTENT(IN) :: arc_n_y

        !> Horizontal cell area [m2].
        REAL(wp), INTENT(IN) :: cell_area

        !> Primitive source-evaluation snapshot for this cell.
        REAL(wp), INTENT(IN) :: qp_eval(n_vars)

        !> Current conservative state providing admissibility bounds.
        REAL(wp), INTENT(IN) :: q_recipient(n_eqns)

        !> Positive Lie substep duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Simulation time used by time-dependent injection laws [s].
        REAL(wp), INTENT(IN) :: t

        !> Registered Lie source group being evaluated.
        TYPE(source_group_type), INTENT(IN) :: group

        ! The Lie executor precomputes the exchange-free mask during initialization.
        !> Mask of sources that do not exchange with terrain or air.
        INTEGER, INTENT(IN) :: non_exchange_mask

        !> Whether group metadata activates mass exchange.
        LOGICAL, INTENT(IN) :: exchange_selected

        !> Optional caller-owned physical state workspace.
        TYPE(physical_state_real), INTENT(INOUT), OPTIONAL :: physical_scratch

        !> Optional caller-owned mass-exchange workspace.
        TYPE(mass_exchange_scratch_type), INTENT(INOUT), OPTIONAL :: exchange_scratch

        !> Prepared material data for prescribed injection sources.
        TYPE(injection_material_set_type), INTENT(IN) :: materials

        !> Immutable thermal source configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Immutable rheology source configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Immutable terrain/atmosphere exchange configuration.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

        !> Whether the stochastic scalar follows mass transfer.
        LOGICAL, INTENT(IN) :: transport_stochastic

        !> Whether pore-pressure scalar transport is active.
        LOGICAL, INTENT(IN) :: pore_enabled

        !> Whether stochastic rheology is active.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> True if this layer can exchange with the ground.
        LOGICAL, INTENT(IN) :: terrain_exposed

        !> True if this layer contacts ambient air.
        LOGICAL, INTENT(IN) :: atmosphere_exposed

        ! Inventory at the beginning of the timestep: exchange cannot consume
        ! source mass introduced by preceding groups during this same step.
        !> Optional pre-source conservative state for donor limits.
        REAL(wp), INTENT(IN), OPTIONAL :: q_preexisting(n_eqns)

        !> Erodible substrate solid mass/volume inventory by class.
        REAL(wp), INTENT(IN) :: inventory(n_solid)

        !> Cell-local stochastic rheology coefficient.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Accepted conservative rate for the complete group.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        ! Retain allocations in the thread-owned transfer record across cells.
        !> Coupled substrate exchange rates associated with this candidate.
        TYPE(mass_exchange_rates_type), INTENT(INOUT) :: transfer

        !> True if a physical terrain/atmosphere exchange was assembled.
        LOGICAL, INTENT(OUT) :: has_exchange

        !> False when a proposed source violates availability or admissibility.
        LOGICAL, INTENT(OUT) :: valid

        !> Optional integrated signed accepted mobile basal contribution [J/m2].
        REAL(wp), OPTIONAL, INTENT(OUT) :: basal_energy

        !> Accepted conservative candidate, including exact complete lava immobilization.
        REAL(wp), INTENT(OUT) :: q_after(n_eqns)

        !> Accepted integrated lava deposition thickness [m].
        REAL(wp), INTENT(OUT) :: lava_depth_increment

        !> Accepted integrated lava deposition energy [J/m2].
        REAL(wp), INTENT(OUT) :: lava_energy_increment

        !> Conservative non-exchange source rates at the evaluation state.
        REAL(wp) :: non_exchange_rate(n_eqns)

        !> Conservative mass-exchange source rates at the evaluation state.
        REAL(wp) :: exchange_rate(n_eqns)

        !> Fraction of cell area outside the bottom injection footprint [-].
        REAL(wp) :: uncovered_fraction

        !> Common admissible scaling of source rates and paired transfers [-].
        REAL(wp) :: rate_factor

        !> Signed mobile basal energy source [W/m2].
        REAL(wp) :: basal_rate
        !> Mobile donor thickness at the evaluation state [m].
        REAL(wp) :: h_donor

        !> Donor mean temperature at the evaluation state [K].
        REAL(wp) :: T_donor

        !> Accepted thickness removed from the lower lava profile [m].
        REAL(wp) :: h_removed

        !> Thin-layer activation weight of the nonuniform profile [-].
        REAL(wp) :: profile_weight

        !> Bulk moment factors returned by the Biagioli closure [-].
        REAL(wp) :: bulk_moments(4)

        !> Boundary velocity and temperature factors returned by the profile [-].
        REAL(wp) :: boundary_factors(4)

        !> Basal heat flux returned by the Biagioli closure [W/m2].
        REAL(wp) :: flux_basal

        !> Integral of temperature over the removed lower thickness [K m].
        REAL(wp) :: T_integral

        !> Recipient sensible energy including the accepted non-exchange update [J/m2].
        REAL(wp) :: energy_before_removal
        !> Fraction of recipient mass remaining mobile after deposition [-].
        REAL(wp) :: remaining_fraction

        !> Remaining fraction intersecting the linear basal thermal region [-].
        REAL(wp) :: ramp_fraction
        !> True if worker scratch contains the decoded evaluation state.
        LOGICAL :: physical_ready

        !> Admissibility flag returned by the source or profile evaluator.
        LOGICAL :: source_ok

        !> True for deposition-only positive Lie groups evaluated at the current recipient.
        LOGICAL :: synchronized_deposition

        !> True if the requested withdrawal exhausts the recipient within the pre-step cap.
        LOGICAL :: complete_deposition

        !> Enable the uniform gas/liquid packing constraint during limiting.
        LOGICAL :: check_packing

        ! Initialize candidate outputs without committing any change to the grid.
        IF (record_inventory) source_parts=0.0_wp
        has_exchange=exchange_selected
        valid=.FALSE.
        non_exchange_rate=0.0_wp
        exchange_rate=0.0_wp
        rate=0.0_wp
        physical_ready=.FALSE.
        synchronized_deposition=.FALSE.
        complete_deposition=.FALSE.
        basal_rate=0.0_wp
        q_after=q_recipient
        lava_depth_increment=0.0_wp
        lava_energy_increment=0.0_wp
        IF (PRESENT(basal_energy)) basal_energy=0.0_wp

        ! Reject invalid primitive inputs before an optimized exchange law can mask a NaN.
        IF (has_exchange .AND. .NOT.physical_cell_state_finite(qp_eval)) RETURN

        ! Only a standalone post-transport group may limit its entire impulse.
        IF (group%id>0 .AND. constant_drag(group%rheology_id)) THEN
            IF (SIZE(group%source_names)==1) THEN
                CALL advance_frozen_drag(group,rheology,q_recipient,dt,context%Bprime_x,context%Bprime_y, &
                    q_after(2:3),valid,physical_scratch)
                IF (valid .AND. dt>0.0_wp) rate(2:3)=(q_after(2:3)-q_recipient(2:3))/dt
                RETURN
            END IF
        END IF
        ! Partitioned immutable metadata comes from the Lie registry/executor.
        ! Never copy allocatable group members or PACK source names inside cells.
        IF (non_exchange_mask/=0) THEN
            IF (record_inventory) THEN
                CALL eval_geometry_cell_source_explicit_budget(context%Bprime_x,context%Bprime_y,                      &
                    context%Bsecond_xx,context%Bsecond_xy,context%Bsecond_yy,                                          &
                    context%grav_coeff,qp_eval,non_exchange_rate,t,cell_fract,cell_fissure_fract,                      &
                    arc_perim,arc_n_x,arc_n_y,cell_area,group,stochastic_value,physical_scratch,                       &
                    physical_ready,materials,thermal,rheology,pore_enabled,stochastic_enabled,                         &
                    non_exchange_mask=non_exchange_mask,context=context,source_accepted=source_ok,                     &
                    basal_rate=basal_rate,source_parts=source_parts)
            ELSE
                CALL eval_source_explicit(context%Bprime_x,context%Bprime_y,                                           &
                    context%Bsecond_xx,context%Bsecond_xy,context%Bsecond_yy,                                          &
                    context%grav_coeff,qp_eval,non_exchange_rate,t,cell_fract,cell_fissure_fract,                      &
                    arc_perim,arc_n_x,arc_n_y,cell_area,group,stochastic_value,physical_scratch,                       &
                    physical_ready,materials,thermal,rheology,pore_enabled,stochastic_enabled,                         &
                    non_exchange_mask=non_exchange_mask,context=context,source_accepted=source_ok,basal_rate=basal_rate)
            END IF
            ! Reject an inadmissible non-exchange source before evaluating the exchange.
            IF (.NOT.source_ok) RETURN
        END IF

        IF (has_exchange) THEN
            ! The registry already identifies L1; no second contact representation
            ! is needed to restrict static substrate deposition to that layer.
            CALL eval_source_explicit(qp_eval,B_zone_cell,                                                             &
                context%Bprime_x,context%Bprime_y,inventory,dt,                                                        &
                group%source_mask,transfer,exchange_rate,physical_scratch,exchange_scratch,physical_ready,rheology, &
                mass_config,transport_stochastic,pore_enabled,                                                         &
                terrain_exposed .AND. .NOT.(layer_profiles(group%scope)%analytic_lava .AND. context%source_cell),      &
                atmosphere_exposed,group%scope==SOURCE_SCOPE_L1)

            ! Apply the established non-analytic injection policy: exchange acts on uncovered area.
            IF (.NOT.layer_profiles(group%scope)%analytic_lava .AND.                                                   &
                (bottom_radial_source_flag .OR. bottom_fissural_source_flag)) THEN
                uncovered_fraction=1.0_wp-cell_fract
                ! Reject inconsistent geometry rather than applying a negative or excessive area fraction.
                IF (uncovered_fraction<0.0_wp .OR. uncovered_fraction>1.0_wp) RETURN
                exchange_rate=uncovered_fraction*exchange_rate
                CALL scale_mass_exchange_transfer(transfer,uncovered_fraction)

            END IF

        END IF

        ! Evaluate both contributions on the same snapshot; limit the sum against the recipient.
        rate=non_exchange_rate+exchange_rate

        ! In a deposition-only positive Lie group, the evaluation state is
        ! the current recipient. Identify physical saturation before the
        ! common rate limiter can reserve a fictitious roundoff remainder.
        ! No mass introduced by transport may evade the pre-existing cap.
        IF (has_exchange) THEN
            synchronized_deposition=layer_profiles(group%scope)%analytic_lava .AND.                                    &
                group%id>0 .AND. non_exchange_mask==0 .AND. transfer%lava_deposit_rate>0.0_wp
            IF (synchronized_deposition) THEN
                ! A positive withdrawal requires positive duration and recipient mass.
                IF (dt<=0.0_wp .OR. q_recipient(idx_totMassEqn)<=0.0_wp) RETURN
                complete_deposition=transfer%lava_deposit_rate>=qp_eval(idx_h)/dt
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
            rate_factor=1.0_wp
            q_after=q_recipient+dt*rate
            valid=.TRUE.
        ELSE IF (has_exchange) THEN
            ! Apply the uniform packing constraint only to applicable nonzero gas/liquid exchange.
            check_packing=.FALSE.
            IF (n_solid>0 .AND. (gas_flag .OR. liquid_flag) .AND. ANY(exchange_rate/=0.0_wp))                          &
                check_packing=.NOT.has_nonuniform_profiles(group%scope)
            CALL limit_explicit_source_rates(q_recipient,inventory,dt,rate,                                            &
                transfer%solid_erosion_rate,rate_factor,valid,q_after,q_preexisting,enforce_packing=check_packing)
        ELSE
            CALL limit_explicit_source_rates(q_recipient,[REAL(wp)::],dt,rate,                                         &
                [REAL(wp)::],rate_factor,valid,q_after)

        END IF

        ! The limiter could not produce an admissible update.
        IF (.NOT.valid) RETURN
        ! q_after already holds the checked mobile state. Scale the rate
        ! only for the paired transfers, rate output and diagnostics.
        rate=rate_factor*rate
        IF (PRESENT(basal_energy)) basal_energy=dt*(rate_factor*basal_rate)
        IF (record_inventory) source_parts=dt*(rate_factor*source_parts)
        IF (has_exchange) THEN
            CALL scale_mass_exchange_transfer(transfer,rate_factor)
            lava_depth_increment=dt*transfer%lava_deposit_rate
            lava_energy_increment=dt*transfer%lava_deposit_energy_rate

            ! The common limiter has fixed the actual removed depth. For pure
            ! analytic lava, replace the provisional uniform energy sink with
            ! the integral over that lower portion, never a scaled integral
            ! of the originally requested depth. The paired gain travels in
            ! the same accepted exchange record.
            IF (layer_profiles(group%scope)%analytic_lava .AND. transfer%lava_deposit_rate>0.0_wp) THEN
                valid=.FALSE.
                h_donor=qp_eval(idx_h)
                T_donor=qp_eval(idx_T)
                h_removed=lava_depth_increment
                IF (complete_deposition) h_removed=h_donor
                ! Roundoff at complete removal must not create a depth outside the donor.
                IF (h_removed>h_donor) THEN
                    ! Reject donor overdraw beyond the roundoff allowance.
                    IF (h_removed-h_donor>8.0_wp*EPSILON(1.0_wp)*h_donor) RETURN
                    h_removed=h_donor
                END IF
                ASSOCIATE (profile=>layer_profiles(group%scope))
                    ! Do not extrapolate the profile beyond its supported thickness.
                    IF (h_donor>profile%h_max) RETURN
                    profile_weight=thin_layer_weight(h_donor,profile%h_min,profile%transition_ratio)
                    CALL biagioli_moments(h_donor,T_donor,context%deposit_depth, &
                        context%deposit_temperature,             &
                        substrate%T_ground,thermal%enne,thermal%emme,thermal%thermal_conductivity,                     &
                        substrate%thermal_conductivity,profile_weight,bulk_moments,boundary_factors, &
                            flux_basal,source_ok)
                END ASSOCIATE
                ! An inadmissible donor profile cannot supply an integrated deposit energy.
                IF (.NOT.source_ok) RETURN
                ! Integrate the accepted lower thickness using the blended donor profile.
                CALL biagioli_temperature_integral(h_donor,h_removed,T_donor,thermal%enne, &
                    boundary_factors,T_integral,source_ok)
                ! Reject an inadmissible integral before assigning the paired energy.
                IF (.NOT.source_ok) RETURN
                transfer%lava_deposit_energy_rate=rho_l*sp_heat_l*T_integral/dt
                ! The paired sensible-energy rate must be representable.
                IF (.NOT.profile_is_finite(transfer%lava_deposit_energy_rate)) RETURN
                ! No other mass-exchange family is supported for analytic pure lava.
                transfer%energy_rate=-transfer%lava_deposit_energy_rate
                rate(idx_engyEqn)=rate_factor*non_exchange_rate(idx_engyEqn)+transfer%energy_rate
                lava_energy_increment=dt*transfer%lava_deposit_energy_rate
                ! Only energy changes under the integrated thermal closure.
                q_after(idx_engyEqn)=q_recipient(idx_engyEqn)+dt*rate(idx_engyEqn)
                ! Recheck the candidate after replacing the provisional energy rate.
                IF (.NOT.ALL(profile_is_finite(q_after))) RETURN
                IF (.NOT.complete_deposition) THEN
                    ! Partial withdrawal must preserve conservative mass admissibility.
                    IF (.NOT.conservative_mass_admissible(q_after)) RETURN
                END IF

                IF (complete_deposition .OR. q_after(idx_totMassEqn)==0.0_wp) THEN
                    ! The accepted mass transfer exhausts the recipient. Use its
                    ! conservative energy directly, including any independently
                    ! accepted physical source contribution in this group.
                    ! Do not reconstruct a full integral from rounded primitives
                    ! or subtract a divide/multiply round trip to obtain zero.
                    energy_before_removal=q_recipient(idx_engyEqn)+dt*(rate_factor*non_exchange_rate(idx_engyEqn))
                    ! Full exhaustion requires finite recipient energy.
                    IF (.NOT.profile_is_finite(energy_before_removal)) RETURN
                    ! The exhausted positive mass must carry positive sensible energy.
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
                            ramp_fraction=MAX(0.0_wp,remaining_fraction-(1.0_wp-1.0_wp/thermal%enne))
                            q_after(idx_engyEqn)=q_recipient(idx_engyEqn)*(boundary_factors(4)*remaining_fraction-     &
                                0.5_wp*thermal%enne*(boundary_factors(4)-boundary_factors(3))*ramp_fraction**2)
                            lava_energy_increment=q_recipient(idx_engyEqn)-q_after(idx_engyEqn)
                            transfer%lava_deposit_energy_rate=lava_energy_increment/dt
                            transfer%energy_rate=-transfer%lava_deposit_energy_rate
                            rate(idx_engyEqn)=transfer%energy_rate
                        END IF

                        ! The state converter's dry primitive threshold is
                        ! not a license to discard a positive inventory.
                        ! The positive residual inventory must be finite.
                        IF (.NOT.profile_is_finite(q_after(idx_engyEqn))) RETURN
                        ! Positive remaining mass requires positive sensible energy.
                        IF (q_after(idx_engyEqn)<=0.0_wp) RETURN
                    ELSE IF (q_after(idx_totMassEqn)>EPSILON(1.0_wp)) THEN
                        ! Wet residual mass requires positive sensible energy.
                        IF (q_after(idx_engyEqn)<=0.0_wp) RETURN
                    ELSE
                        ! An effectively zero remaining mass cannot retain a material energy imbalance.
                        IF (ABS(q_after(idx_engyEqn))>64.0_wp*EPSILON(1.0_wp)*                                         &
                            MAX(1.0_wp,ABS(q_recipient(idx_engyEqn)))) RETURN
                    END IF
                END IF

                valid=.TRUE.
            END IF
        END IF
