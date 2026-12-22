!> @file source_terms_2d.f90
!> @brief Cell-local assembly and limiting of physical source transactions.
!> @details Connects the validated Lie registry to the physical laws and conservative
!> state decoders. Separates rate evaluation from recipient inventories,
!> uses shared limiting of coupled transfers, and provides REAL residual
!> and COMPLEX Jacobian rates for Newton. State publication belongs to the
!> Lie executor.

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
    USE state_mixture, ONLY : evaluate_mixture_heat_capacity,conservative_packing_bound
    USE solid_transport_parameters_2d, ONLY : maximum_solid_packing
    USE thermal_laws_2d, ONLY : eval_thermal_explicit, eval_thermal_implicit,                                          &
            eval_thermal_implicit_real, eval_thermal_analytic, eval_thermal_implicit_temperature
    USE thermal_laws_2d, ONLY : eval_lava_thermal_rate,eval_lava_thermal_analytic_rate
    USE pore_pressure_2d, ONLY : eval_pore_pressure_analytic
    USE mass_exchange_2d, ONLY : eval_mass_exchange_explicit,mass_exchange_scratch_type
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE rheology_2d, ONLY : constant_drag, frozen_strength
    USE rheology_2d, ONLY : curvature_acceleration, eval_rheology_analytic,                                            &
            eval_rheology_implicit_id, eval_rheology_semi_implicit_id,                                                 &
            eval_rheology_implicit_real_id, eval_rheology_explicit
    USE diagnostics_2d, ONLY : fatal_error
    USE state_fields, ONLY : finite_real_value, physical_cell_state_finite
    USE state_composition, ONLY : conservative_mass_admissible
    USE source_catalog_2d, ONLY : SOURCE_METHOD_NEWTON
    USE source_catalog_2d, ONLY : SOURCE_METHOD_EXPLICIT, SOURCE_METHOD_ANALYTIC
    USE source_registry_2d, ONLY : source_group_type, SOURCE_SCOPE_L1
    USE source_catalog_2d, ONLY : SOURCE_ID_GEOMETRY_CURVATURE, SOURCE_ID_BOTTOM_CIRCULAR_INJECTION,                   &
        SOURCE_ID_BOTTOM_FISSURAL_INJECTION, SOURCE_ID_RADIAL_INJECTION, SOURCE_ID_THERMAL_COOLING,                    &
        SOURCE_ID_THERMAL_BASAL_CONDUCTION
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_source_explicit, advance_frozen_drag
    PUBLIC :: limit_explicit_source_rates,assemble_lie_explicit_transaction
    PUBLIC :: assemble_lie_explicit_transaction_budget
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
    !> @brief Frozen cell-local geometry, contact and stochastic inputs for source evaluation.
    !> @details All source laws in a group use the same local bed geometry and
    !> boundary exposure. Deposit thickness and temperature are held fixed while
    !> evaluating the mobile-layer source or its Newton derivative.
    TYPE :: source_cell_context_type

        !> Bed slope in the Cartesian x direction [-].
        REAL(wp) :: Bprime_x=0.0_wp

        !> Bed slope in the Cartesian y direction [-].
        REAL(wp) :: Bprime_y=0.0_wp

        !> Second bed elevation derivative in x [1/m].
        REAL(wp) :: Bsecond_xx=0.0_wp

        !> Mixed second derivative of bed elevation [1/m].
        REAL(wp) :: Bsecond_xy=0.0_wp

        !> Second bed elevation derivative in y [1/m].
        REAL(wp) :: Bsecond_yy=0.0_wp

        !> Local geometric gravity correction [-].
        REAL(wp) :: grav_coeff=0.0_wp

        !> Frozen cell stochastic rheology perturbation.
        REAL(wp) :: Zij=0.0_wp

        !> Deposit thickness at entry to the source group [m].
        REAL(wp) :: deposit_depth=0.0_wp

        !> Deposit mean temperature at entry to the source group [K].
        REAL(wp) :: deposit_temperature=0.0_wp

        !> Permanent geometric bottom-source classification for analytic lava.
        LOGICAL :: source_cell=.FALSE.

        !> True when the mobile layer is in contact with the substrate.
        LOGICAL :: terrain_exposed=.TRUE.

        !> True when the mobile layer is exposed to ambient air.
        LOGICAL :: atmosphere_exposed=.TRUE.
    END TYPE source_cell_context_type

    !> @brief Choose the REAL or COMPLEX thermal group evaluator.
    INTERFACE eval_lava_group_rate
        MODULE PROCEDURE eval_lava_group_rate_real,eval_lava_group_rate_complex
    END INTERFACE eval_lava_group_rate
CONTAINS

    !> Exact finite impulse for an isolated constant-strength resistance.
    !> Use conserved momentum, even when velocity decoding is regularized.
    !> This is both the limited forward step and the frozen backward step.
    !> @brief Advance momentum under constant drag.
    !> @details Compare the projected impulse with the magnitude of the incoming horizontal
    !> momentum.
    !> @param[in] group Source group selecting the resistance law.
    !> @param[in] config Layer rheology coefficients.
    !> @param[in] q Incoming conserved variables.
    !> @param[in] dt Duration of the source step [s].
    !> @param[in] bx Bed derivative along x.
    !> @param[in] by Bed derivative along y.
    !> @param[out] momentum Updated horizontal momentum components.
    !> @param[out] ok True for an admissible update.
    !> @param[in,out] scratch Optional workspace for the physical state.
    SUBROUTINE advance_frozen_drag(group,config,q,dt,bx,by,momentum,ok,scratch)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> Source group selecting the resistance law.
        TYPE(source_group_type), INTENT(IN) :: group

        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Incoming conserved variables.
        REAL(wp), INTENT(IN) :: q(:)

        !> Duration of the source step [s].
        REAL(wp), INTENT(IN) :: dt

        !> Bed derivative along x.
        REAL(wp), INTENT(IN) :: bx

        !> Bed derivative along y.
        REAL(wp), INTENT(IN) :: by

        !> Updated horizontal momentum components.
        REAL(wp), INTENT(OUT) :: momentum(2)

        !> True for an admissible update.
        LOGICAL, INTENT(OUT) :: ok

        !> Optional workspace for the physical state.
        TYPE(physical_state_real), OPTIONAL, TARGET, INTENT(INOUT) :: scratch

        !> Local physical state when the caller provides no workspace.
        TYPE(physical_state_real), TARGET :: local

        !> Physical state reconstructed from the incoming conserved variables.
        TYPE(physical_state_real), POINTER :: state

        !> Incoming horizontal momentum magnitude per area [kg/(m s)].
        REAL(wp) :: p

        !> Unit vector along the incoming horizontal momentum [-].
        REAL(wp) :: e(2)

        !> Ratio of total to horizontal speed [-].
        REAL(wp) :: ratio

        !> Frozen yield stress [Pa].
        REAL(wp) :: strength

        !> Projected resisting impulse per area [kg/(m s)].
        REAL(wp), VOLATILE :: impulse

        momentum=q(idx_uEqn:idx_vEqn)
        ok=.FALSE.

        ! Reject negative time and profiles outside the frozen uniform closure.
        IF (dt<0.0_wp .OR. has_nonuniform_profiles(group%scope)) RETURN
        IF (PRESENT(scratch)) THEN
            state=>scratch
        ELSE
            CALL initialize_physical_state_real(local)
            state=>local
        END IF
        CALL build_physical_state_from_q(q,state,bx,by,0.0_wp,0.0_wp,0.0_wp,accepted=ok)

        ! Leave invalid, dry or zero-duration states unchanged.
        IF (.NOT.ok .OR. dt==0.0_wp .OR. q(idx_totMassEqn)<=EPSILON(1.0_wp)) RETURN
        strength=frozen_strength(group%rheology_id,config,state)
        ok=ieee_is_finite(strength) .AND. strength>=0.0_wp

        ! Reject invalid strength. Zero strength gives no impulse.
        IF (.NOT.ok .OR. strength==0.0_wp) RETURN
        p=HYPOT(momentum(1),momentum(2))

        ! At rest there is no direction to project and momentum remains zero.
        IF (p==0.0_wp) RETURN
        e=momentum/MAX(MAXVAL(ABS(momentum)),TINY(1.0_wp))
        e=e/HYPOT(e(1),e(2))
        ratio=1.0_wp
        IF (slope_correction_flag) ratio=HYPOT(1.0_wp,bx*e(1)+by*e(2))
        impulse=dt*strength/ratio
        IF (p<=impulse) THEN
            momentum=0.0_wp
        ELSE IF (p-impulse<p) THEN
            momentum=(p-impulse)*e
        END IF
    END SUBROUTINE advance_frozen_drag

    !> @brief Evaluate a registered analytic-lava thermal group using its frozen contact.
    !> @details Require the frozen contact context and an analytic lava profile for the
    !> selected layer. Evaluate only registered thermal sources whose physical
    !> contacts are exposed; return a separate basal rate when requested.
    !> @param[in] group Validated Lie source descriptor.
    !> @param[in] h Current mobile thickness [m].
    !> @param[in] T Depth-mean mobile temperature [K].
    !> @param[in] thermal Canonical layer thermal settings.
    !> @param[in] context Frozen cell-local contact and exposure; required for analytic lava.
    !> @param[out] rate Total selected thermal energy source [W/m2].
    !> @param[out] accepted Whether the local closure is admissible.
    !> @param[out] basal_rate Optional separate signed mobile basal energy rate [W/m2].
    SUBROUTINE eval_lava_group_rate_real(group,h,T,thermal,context,rate,accepted,basal_rate)

        !> Validated Lie source descriptor.
        TYPE(source_group_type), INTENT(IN) :: group

        !> Current mobile thickness [m].
        REAL(wp), INTENT(IN) :: h

        !> Depth-mean mobile temperature [K].
        REAL(wp), INTENT(IN) :: T

        !> Canonical layer thermal settings.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Frozen cell-local contact and exposure; required for analytic lava.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        !> Total selected thermal energy source [W/m2].
        REAL(wp), INTENT(OUT) :: rate

        !> Whether the local closure is admissible.
        LOGICAL, INTENT(OUT) :: accepted

        !> Optional separate signed mobile basal energy rate [W/m2].
        REAL(wp), OPTIONAL, INTENT(OUT) :: basal_rate

        INCLUDE 'inc/lava_group_rate.inc'

    END SUBROUTINE eval_lava_group_rate_real

    !> @brief Evaluate a registered analytic-lava thermal group using its frozen contact.
    !> @details Use the same frozen-contact dispatch as REAL with complex depth and
    !> mean temperature. Preserve the profile response in Newton derivatives.
    !> @param[in] group Validated Lie source descriptor.
    !> @param[in] h Current mobile thickness [m].
    !> @param[in] T Depth-mean mobile temperature [K].
    !> @param[in] thermal Canonical layer thermal settings.
    !> @param[in] context Frozen cell-local contact and exposure; required for analytic lava.
    !> @param[out] rate Total selected thermal energy source [W/m2].
    !> @param[out] accepted Whether the local closure is admissible.
    !> @param[out] basal_rate Optional separate signed mobile basal energy rate [W/m2].
    SUBROUTINE eval_lava_group_rate_complex(group,h,T,thermal,context,rate,accepted,basal_rate)

        !> Validated Lie source descriptor.
        TYPE(source_group_type), INTENT(IN) :: group

        !> Current mobile thickness [m].
        COMPLEX(wp), INTENT(IN) :: h

        !> Depth-mean mobile temperature [K].
        COMPLEX(wp), INTENT(IN) :: T

        !> Canonical layer thermal settings.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Frozen cell-local contact and exposure; required for analytic lava.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        !> Total selected thermal energy source [W/m2].
        COMPLEX(wp), INTENT(OUT) :: rate

        !> Whether the local closure is admissible.
        LOGICAL, INTENT(OUT) :: accepted

        !> Optional separate signed mobile basal energy rate [W/m2].
        COMPLEX(wp), OPTIONAL, INTENT(OUT) :: basal_rate

        INCLUDE 'inc/lava_group_rate.inc'

    END SUBROUTINE eval_lava_group_rate_complex

    !> @brief Scale every coupled substrate/mass-exchange rate by the same accepted factor.
    !> @details Apply a uniform physical factor to all coupled exchange rates.
    !> @param[in,out] transfer Collected mass, carrier, solid, thermal and bed-rate workspace.
    !> @param[in] scale Common multiplicative factor applied to every physical component.
    SUBROUTINE scale_mass_exchange_transfer(transfer,scale)

        !> Collected mass, carrier, solid, thermal and bed-rate workspace.
        TYPE(mass_exchange_rates_type), INTENT(INOUT) :: transfer

        !> Common multiplicative factor applied to every physical component.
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
    !> @details Evaluate the registered non-exchange and exchange rates on qp_eval,
    !> then use the current recipient and optional pre-step inventory limits.
    !> Return the conservative candidate and coupled substrate/deposit increments;
    !> the caller performs publication. Inventory diagnostics are disabled.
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
    !> @param[in] cell_fract Fraction of the cell covered by bottom circular injection [-].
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

        !> Compile-time selection of separate source inventory accounting.
        LOGICAL, PARAMETER :: record_inventory=.FALSE.

        !> Unused diagnostic workspace for the specialization without budget accounting.
        REAL(wp) :: source_parts(4)
        INCLUDE 'inc/assemble_lie_explicit.inc'
    END SUBROUTINE assemble_lie_explicit_transaction

    !> @brief Assemble and limit one explicit Lie source group without committing state.
    !> @details Use the same explicit transaction and limiting kernel as the
    !> production path, additionally recording the accepted category increments.
    !> The diagnostic specialization does not change the conservative candidate.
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
    !> @param[in] cell_fract Fraction of the cell covered by bottom circular injection [-].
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
    !> @param[out] source_parts Integrated injection mass/heat and atmospheric/basal heat per area.
    SUBROUTINE assemble_lie_explicit_transaction_budget(qp_eval,q_recipient,dt,t,group,                                &
            inventory,rate,transfer,has_exchange,valid,stochastic_value,                                               &
            B_zone_cell,context,cell_fract,cell_fissure_fract,arc_perim,arc_n_x,arc_n_y,cell_area,                     &
            non_exchange_mask,exchange_selected,physical_scratch,exchange_scratch,q_preexisting,materials, &
            thermal,rheology,mass_config,transport_stochastic,pore_enabled,stochastic_enabled, &
            terrain_exposed,atmosphere_exposed,basal_energy,q_after,lava_depth_increment,lava_energy_increment,        &
        source_parts)

        !> Compile-time selection of separate source inventory accounting.
        LOGICAL, PARAMETER :: record_inventory=.TRUE.

        !> Integrated injection mass/heat and atmospheric/basal heat per area.
        REAL(wp), INTENT(OUT) :: source_parts(4)

        INCLUDE 'inc/assemble_lie_explicit.inc'
    END SUBROUTINE assemble_lie_explicit_transaction_budget

    !> @brief Limit the complete explicit source using the current conservative inventories.
    !> @details Scale the complete physical source transaction against current
    !> total, solid, gas and substrate inventories and the residual carrier.
    !> Optional pre-step caps prevent consuming newly injected material.
    !> Reserve arithmetic headroom at exhaustion, including subnormal masses,
    !> and test the represented conservative candidate for mass admissibility
    !> and positive wet energy. Back off the common rate by representable steps;
    !> optionally enforce a non-worsening uniform packing bound. No clipping.
    !> @param[in] q_reference Conservative recipient state for nonnegativity bounds.
    !> @param[in] inventory Available erodible substrate inventory by solid class.
    !> @param[in] dt Lie substep duration [s].
    !> @param[in] rate Proposed conservative source-rate vector.
    !> @param[in] solid_erosion_rate Proposed substrate withdrawal per solid class.
    !> @param[out] limiter Admissible common source scaling factor in [0,1].
    !> @param[out] valid True only when the limited conservative candidate is admissible.
    !> @param[out] q_after Checked conservative state in equation order. Use only if valid.
    !> @param[in] q_preexisting Optional pre-source state used for paired withdrawal protection.
    !> @param[in] enforce_packing Optional non-worsening bound for uniform particulate exchange groups.
    SUBROUTINE limit_explicit_source_rates(q_reference,inventory,dt,rate,                                              &
            solid_erosion_rate,limiter,valid,q_after,q_preexisting,enforce_packing)

        !> Conservative recipient state for nonnegativity bounds.
        REAL(wp), INTENT(IN) :: q_reference(n_eqns)

        !> Available erodible substrate inventory by solid class.
        REAL(wp), INTENT(IN) :: inventory(:)

        !> Lie substep duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Proposed conservative source-rate vector.
        REAL(wp), INTENT(IN) :: rate(n_eqns)

        !> Proposed substrate withdrawal per solid class.
        REAL(wp), INTENT(IN) :: solid_erosion_rate(:)

        !> Optional pre-source state used for paired withdrawal protection.
        REAL(wp), INTENT(IN), OPTIONAL :: q_preexisting(n_eqns)

        !> Optional non-worsening bound for uniform particulate exchange groups.
        LOGICAL, INTENT(IN), OPTIONAL :: enforce_packing

        !> Admissible common source scaling factor in [0,1].
        REAL(wp), INTENT(OUT) :: limiter

        !> True only when the limited conservative candidate is admissible.
        LOGICAL, INTENT(OUT) :: valid

        !> Available carrier mass per horizontal area [kg/m2].
        REAL(wp) :: rho_h_c_available

        !> Net carrier mass withdrawal rate per horizontal area [kg/(m2 s)].
        REAL(wp) :: carrier_withdrawal_rate

        !> Representable positive mass reserve for subnormal species [kg/m2].
        REAL(wp) :: subnormal_reserve

        !> Proposed integrated withdrawal of a substrate or mobile constituent.
        REAL(wp) :: withdrawal

        !> Conservative state accepted with the returned limiter, in equation order.
        REAL(wp), INTENT(OUT) :: q_after(n_eqns)

        !> Conservative equation index of a solid class.
        INTEGER :: i_s_eqn

        !> Loop index for substrate classes, conservative equations or limiter backoff steps.
        INTEGER :: i

        !> Conservative equation index of an additional gas species.
        INTEGER :: i_g_eqn

        ! Start from the full proposed rate and reject invalid inputs before forming any bounds.
        q_after=q_reference
        limiter=1.0_wp
        valid=.FALSE.
        ! A positive interval is necessary to convert rates into finite withdrawals.
        IF (dt<=0.0_wp) RETURN
        ! Each requested solid withdrawal must have a matching substrate inventory.
        IF (SIZE(inventory)/=SIZE(solid_erosion_rate)) RETURN
        ! A zero packing factor must never hide an invalid source behind the unchanged recipient.
        IF (.NOT.ALL(finite_real_value(rate))) RETURN

        ! Constrain total mobile mass before checking the separate constituent budgets.
        IF (rate(idx_totMassEqn)<0.0_wp) limiter=MIN(limiter,                                                          &
            MAX(0.0_wp,q_reference(idx_totMassEqn)/(-dt*rate(idx_totMassEqn))))
        ! Additional gases belong to the gas carrier, whose withdrawal is
        ! limited as a whole. Their deposition rates follow gas composition.
        DO i_s_eqn=idx_solidEqn_first,idx_solidEqn_last
            IF (rate(i_s_eqn)<0.0_wp) limiter=MIN(limiter,                                                             &
                MAX(0.0_wp,q_reference(i_s_eqn)/(-dt*rate(i_s_eqn))))

        END DO

        ! Gas species also have separate nonnegative conservative budgets.
        DO i_g_eqn=idx_addGasEqn_first,idx_addGasEqn_last
            IF (rate(i_g_eqn)<0.0_wp) limiter=MIN(limiter,                                                             &
                MAX(0.0_wp,q_reference(i_g_eqn)/(-dt*rate(i_g_eqn))))
        END DO

        ! Also constrain erosion by the remaining class-wise substrate inventory.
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

        ! Recover the carrier mass as total mixture mass minus the stored solid masses.
        rho_h_c_available=q_reference(idx_totMassEqn)-                                                                 &
            SUM(q_reference(idx_solidEqn_first:idx_solidEqn_last))
        carrier_withdrawal_rate=SUM(rate(idx_solidEqn_first:idx_solidEqn_last))-rate(idx_totMassEqn)
        IF (carrier_withdrawal_rate>0.0_wp) limiter=MIN(limiter,                                                       &
            MAX(0.0_wp,rho_h_c_available/(dt*carrier_withdrawal_rate)))
        ! Preserve the historical source-splitting withdrawal inventory,
        ! but verify the resulting rate against the actual updated recipient.
        ! This prevents settling from consuming newly injected solids within
        ! the same step and avoids using a stale recipient inventory.
        IF (PRESENT(q_preexisting)) THEN
            IF (rate(idx_totMassEqn)<0.0_wp) limiter=MIN(limiter, &
                MAX(0.0_wp,q_preexisting(idx_totMassEqn)/(-dt*rate(idx_totMassEqn))))
            DO i_s_eqn=idx_solidEqn_first,idx_solidEqn_last
                IF (rate(i_s_eqn)<0.0_wp) limiter=MIN(limiter,                                                         &
                    MAX(0.0_wp,q_preexisting(i_s_eqn)/(-dt*rate(i_s_eqn))))
            END DO
            DO i_g_eqn=idx_addGasEqn_first,idx_addGasEqn_last
                IF (rate(i_g_eqn)<0.0_wp) limiter=MIN(limiter,                                                         &
                    MAX(0.0_wp,q_preexisting(i_g_eqn)/(-dt*rate(i_g_eqn))))
            END DO
            rho_h_c_available=q_preexisting(idx_totMassEqn)-                                                           &
                SUM(q_preexisting(idx_solidEqn_first:idx_solidEqn_last))
            IF (carrier_withdrawal_rate>0.0_wp) limiter=MIN(limiter,                                                   &
                MAX(0.0_wp,rho_h_c_available/(dt*carrier_withdrawal_rate)))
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
        ! Apply the subnormal reserve only to conservative mass equations.
        DO i=1,n_eqns
            ! Skip momentum, energy and auxiliary scalar equations: they are not species inventories.
            IF (i/=idx_totMassEqn .AND.                                                              &
                (i<idx_solidEqn_first .OR. i>idx_solidEqn_last) .AND.                                &
                (i<idx_addGasEqn_first .OR. i>idx_addGasEqn_last)) CYCLE
            ! Normal or nonpositive inventories do not require a subnormal reserve.
            IF (q_reference(i)<=0.0_wp .OR. q_reference(i)>=TINY(1.0_wp)) CYCLE
            ! A nonnegative source cannot exhaust this species.
            IF (rate(i)>=0.0_wp) CYCLE
            withdrawal=-dt*rate(i)
            ! A withdrawal rounded to zero needs no further reduction.
            IF (withdrawal<=0.0_wp) CYCLE
            subnormal_reserve=MIN(q_reference(i),32.0_wp*SPACING(q_reference(i)))
            limiter=MIN(limiter,MAX(0.0_wp,(q_reference(i)-subnormal_reserve)/withdrawal))
        END DO
        ! Keep each represented update together with its factor. Replaying a
        ! multiply-add in the caller can round differently at an active bound.
        valid=limiter>=0.0_wp .AND. limiter<=1.0_wp

        ! Invalid bounds do not define a trial update.
        IF (.NOT.valid) RETURN

        DO i=0,256
            q_after=q_reference+dt*(limiter*rate)
            valid=ALL(finite_real_value(q_after))
            IF (valid) valid=conservative_mass_admissible(q_after)

            ! A wet recipient losing energy must retain positive sensible energy.
            IF (valid .AND. q_reference(idx_engyEqn)>0.0_wp .AND. rate(idx_engyEqn)<0.0_wp) THEN
                IF (q_after(idx_totMassEqn)>EPSILON(1.0_wp)) valid=q_after(idx_engyEqn)>0.0_wp
            END IF

            ! Stop on success or reject the last trial after the existing backoff budget.
            IF (valid .OR. limiter<=0.0_wp .OR. i==256) EXIT
            limiter=NEAREST(limiter,-1.0_wp)
        END DO

        IF (valid .AND. PRESENT(enforce_packing)) THEN
            IF (enforce_packing) CALL limit_uniform_exchange_packing(q_reference,rate,dt,limiter,q_after,valid)
        END IF

    END SUBROUTINE limit_explicit_source_rates

    !> @brief Restrict the existing common explicit scale to a non-worsening packing candidate.
    !> @details The carrier-to-solid volume ratio must not fall below the smaller
    !> of its entry value and the physical packing limit. This permits pre-existing
    !> overpacked states without allowing a source to increase their concentration.
    !> The common rate factor preserves constituent inventories without clipping.
    !> @param[in] q Conservative recipient before the group.
    !> @param[in] rate Proposed complete group rate.
    !> @param[in] dt Source interval [s].
    !> @param[in,out] scale Common source scale, already limited by inventories.
    !> @param[in,out] q_after Conservative state paired with scale, updated on accepted trials.
    !> @param[out] valid Whether the entry and accepted candidate are defined.
    SUBROUTINE limit_uniform_exchange_packing(q,rate,dt,scale,q_after,valid)

        !> Conservative recipient before the group.
        REAL(wp), INTENT(IN) :: q(n_eqns)

        !> Proposed complete group rate.
        REAL(wp), INTENT(IN) :: rate(n_eqns)

        !> Source interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Common source scale, already limited by inventories.
        REAL(wp), INTENT(INOUT) :: scale

        !> Represented state at the largest accepted lower bound.
        REAL(wp), INTENT(INOUT) :: q_after(n_eqns)

        !> Whether the entry and accepted candidate are defined.
        LOGICAL, INTENT(OUT) :: valid

        !> Minimum admissible carrier-to-solid volume ratio at group entry [-].
        REAL(wp) :: entry_packing_ratio

        !> Non-worsening packing ratio of the candidate state [-].
        REAL(wp) :: candidate_packing_ratio

        !> Largest currently verified feasible rate factor [-].
        REAL(wp) :: lower_factor

        !> Upper endpoint of the rate-factor search [-].
        REAL(wp) :: upper_factor

        !> Trial midpoint of the rate-factor search [-].
        REAL(wp) :: midpoint_factor

        !> Trial conservative inventory after the scaled source update.
        REAL(wp) :: q_trial(n_eqns)

        !> True when the candidate state or packing ratio is defined.
        LOGICAL :: ok

        !> Iteration index for the bounded bisection search.
        INTEGER :: k

        ! The entry ratio is the reference that must not be worsened by this transfer.
        CALL conservative_packing_bound(q,maximum_solid_packing,entry_packing_ratio,valid)
        ! An undefined entry packing state cannot define a feasible search endpoint.
        IF (.NOT.valid) RETURN
        ! A zero source increment cannot worsen the entry packing state.
        IF (scale==0.0_wp .OR. ALL(rate==0.0_wp)) RETURN

        ! The inventory-limited state has already been rounded and checked.
        ! No represented change or no packing loss leaves that pair intact.
        IF (ALL(q_after==q)) RETURN
        CALL conservative_packing_bound(q_after,maximum_solid_packing,candidate_packing_ratio,ok)
        IF (ok .AND. candidate_packing_ratio>=entry_packing_ratio) RETURN

        ! At zero withdrawal the recipient itself is the feasible endpoint.
        lower_factor=0.0_wp
        q_after=q
        upper_factor=scale

        ! Retain the feasible lower endpoint while reducing the proposed scale.
        DO k=1,56
            midpoint_factor=0.5_wp*(lower_factor+upper_factor)
            ! No representable interior midpoint remains; retain the verified lower endpoint.
            IF (midpoint_factor==lower_factor .OR. midpoint_factor==upper_factor) EXIT
            q_trial=q+dt*(midpoint_factor*rate)
            ok=ALL(finite_real_value(q_trial))
            IF (ok) ok=conservative_mass_admissible(q_trial)

            ! Reducing the withdrawal can leave a wet cell at the dry transition.
            IF (ok .AND. q(idx_engyEqn)>0.0_wp .AND. rate(idx_engyEqn)<0.0_wp) THEN
                IF (q_trial(idx_totMassEqn)>EPSILON(1.0_wp)) ok=q_trial(idx_engyEqn)>0.0_wp
            END IF

            IF (ok) THEN
                CALL conservative_packing_bound(q_trial,maximum_solid_packing,candidate_packing_ratio,ok)
                IF (ok .AND. candidate_packing_ratio>=entry_packing_ratio) THEN
                    lower_factor=midpoint_factor
                    q_after=q_trial
                    ! The trial is feasible, so retain it and search for a larger factor.
                    CYCLE
                END IF
            END IF

            ! An inadmissible trial becomes the new upper endpoint.
            upper_factor=midpoint_factor
        END DO

        ! Return the largest verified lower endpoint of the bounded search.
        scale=lower_factor
    END SUBROUTINE limit_uniform_exchange_packing

    !> @brief Return a conservative mean rate from an exact analytic Lie substep.
    !> @details Return zero for a zero interval and reject negative intervals.
    !> Profiled lava thermal groups return their directly integrated mean rate,
    !> avoiding subtraction of nearly equal energies for basal exchange.
    !> Other groups use the conservative final-state map and return its
    !> difference from the entry state divided by the physical interval.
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
    !> @param[out] momentum_after Integrated momentum before conversion to an average rate.
    SUBROUTINE eval_source_analytic(group,q_before,context,interval,rate,status,physical_scratch,thermal,rheology, &
            pore_pressure,pore_cache,pore_enabled,stochastic_enabled,momentum_after)

        !> Integrated momentum before conversion to an average rate.
        REAL(wp), OPTIONAL, INTENT(OUT) :: momentum_after(2)

        !> Resolved Lie group describing the active analytic sources.
        TYPE(source_group_type), INTENT(IN) :: group

        !> Conservative state before the analytic substep.
        REAL(wp), INTENT(IN) :: q_before(n_vars)

        !> Duration over which the exact state change is divided [s].
        REAL(wp), INTENT(IN) :: interval

        !> Local geometry and gravity coefficients.
        TYPE(source_cell_context_type), INTENT(IN) :: context

        !> Mean conservative rate from the exact state increment.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Zero on success; nonzero for rejected or unsupported states.
        INTEGER, INTENT(OUT) :: status

        !> Optional physical-state workspace owned by the caller.
        TYPE(physical_state_real), OPTIONAL, TARGET, INTENT(INOUT) :: physical_scratch

        !> Immutable thermal source configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Immutable layer rheology configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Immutable layer Darcy configuration.
        TYPE(pore_pressure_config_type), INTENT(IN) :: pore_pressure

        !> Derived Darcy pressure coefficients for the layer.
        TYPE(pore_pressure_cache_type), INTENT(IN) :: pore_cache

        !> Whether Darcy or pore-pressure corrections are enabled.
        LOGICAL, INTENT(IN) :: pore_enabled

        !> Whether stochastic rheology coefficients are enabled.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> Conservative final state returned by the analytic map.
        REAL(wp) :: q_after(n_vars)

        !> Areal sensible-heat capacity of the pure lava layer [J/(m2 K)].
        REAL(wp) :: C_thermal

        !> Mean mobile temperature decoded from the conservative energy [K].
        REAL(wp) :: T

        !> Pure lava thickness derived from conservative mass [m].
        REAL(wp) :: h

        !> Catalog identifier of the selected analytic thermal law.
        INTEGER :: model_id

        !> True when the analytic thermal integration is admissible.
        LOGICAL :: thermal_ok
        IF (PRESENT(momentum_after)) momentum_after=q_before(2:3)
        rate=0.0_wp

        ! Negative time is not a supported forward analytic source map.
        IF (interval<0.0_wp) THEN
            status=-8
            RETURN

        END IF

        ! A zero interval changes no inventory; return success with zero mean rate.
        IF (interval==0.0_wp) THEN
            status=0
            RETURN

        END IF

        ! Preserve the exact averaged basal rate instead of subtracting nearly equal energies.
        IF (group%thermal_active .AND. layer_profiles(group%scope)%analytic_lava) THEN
            status=-5
            ! Only one registered analytic thermal source can use this exact mean-rate path.
            IF (group%method/=SOURCE_METHOD_ANALYTIC) RETURN
            IF (.NOT.ALLOCATED(group%source_names)) RETURN
            IF (SIZE(group%source_names)/=1) RETURN
            IF (group%source_names(1)=='thermal_basal_conduction') THEN
                model_id=SOURCE_ID_THERMAL_BASAL_CONDUCTION
                ! An unexposed basal boundary exchanges no heat with the substrate.
                IF (.NOT.context%terrain_exposed) THEN
                    status=0
                    RETURN
                END IF
            ELSE IF (group%source_names(1)=='thermal_cooling') THEN
                model_id=SOURCE_ID_THERMAL_COOLING
                ! An unexposed upper boundary exchanges no heat with the atmosphere.
                IF (.NOT.context%atmosphere_exposed) THEN
                    status=0
                    RETURN
                END IF
            ELSE
                ! An unsupported thermal identity retains the rejected dispatch status.
                RETURN
            END IF

            ! An empty mobile inventory has no sensible-energy transfer in this closure.
            IF (q_before(idx_totMassEqn)<=0.0_wp) THEN
                status=0
                RETURN
            END IF

            ! For pure lava, mass fixes both areal thermal capacity and geometric thickness.
            C_thermal=q_before(idx_totMassEqn)*sp_heat_l
            T=q_before(idx_engyEqn)/C_thermal
            h=q_before(idx_totMassEqn)/rho_l
            ASSOCIATE (profile=>layer_profiles(group%scope))
                CALL eval_lava_thermal_analytic_rate(model_id,h,T,context%deposit_depth,                     &
                    context%deposit_temperature,thermal,substrate,profile%h_min,profile%h_max,                         &
                    profile%transition_ratio,T_ambient,C_thermal,interval,rate(idx_engyEqn),thermal_ok,                &
                    source_cell=context%source_cell)
            END ASSOCIATE
            status=MERGE(0,-3,thermal_ok)
            ! The exact mean rate avoids cancellation in a difference of nearly equal energies.
            RETURN
        END IF

        CALL eval_source_analytic_state(group,q_before,context,interval,q_after,status,physical_scratch, &
            thermal,rheology,pore_pressure,pore_cache,pore_enabled,stochastic_enabled)
        ! Do not form a mean rate from a rejected analytic candidate.
        IF (status/=0) RETURN
        IF (PRESENT(momentum_after)) momentum_after=q_after(2:3)
        rate(1:n_vars)=(q_after-q_before)/interval
    END SUBROUTINE eval_source_analytic

    !> @brief Integrate an analytic source group and return its conservative final state.
    !> @details Require a single analytic source identity. Decode full physical state
    !> only when required by rheology, wet Darcy or the dry thermal branch.
    !> Rheology advances horizontal velocity with frozen material properties
    !> and writes momentum as M*U; reject incompatible nonuniform table maps.
    !> Uniform atmospheric cooling advances sensible energy at frozen capacity.
    !> Darcy returns the full conservative pressure and gas-loss increment.
    !> Initialize the output with the entry state and report dispatch failures.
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

        !> Resolved analytic Lie group to integrate.
        TYPE(source_group_type), INTENT(IN) :: group

        !> Conservative state at the start of the source substep.
        REAL(wp), INTENT(IN) :: q_before(n_vars)

        !> Analytic Lie substep duration [s].
        REAL(wp), INTENT(IN) :: interval

        !> Local topographic and gravitational coefficients.
        TYPE(source_cell_context_type), INTENT(IN) :: context

        !> Conservative candidate resulting from the analytic substep.
        REAL(wp), INTENT(OUT) :: q_after(n_vars)

        !> Zero when the candidate state is accepted.
        INTEGER, INTENT(OUT) :: status

        !> Optional caller-owned physical-state workspace.
        TYPE(physical_state_real), OPTIONAL, TARGET, INTENT(INOUT) :: physical_scratch

        !> Canonical thermal source configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Canonical layer rheology configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Canonical layer pore-pressure configuration.
        TYPE(pore_pressure_config_type), INTENT(IN) :: pore_pressure

        !> Derived immutable Darcy coefficients.
        TYPE(pore_pressure_cache_type), INTENT(IN) :: pore_cache

        !> Whether Darcy stress correction is active.
        LOGICAL, INTENT(IN) :: pore_enabled

        !> Whether stochastic rheology coefficients are active.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> Cell-local fallback physical-state workspace.
        TYPE(physical_state_real), TARGET :: local_state

        !> Pointer to the caller workspace or the local fallback.
        TYPE(physical_state_real), POINTER :: physical_state

        !> Magnitude of the horizontal velocity at group entry [m/s].
        REAL(wp) :: mod_vel_hor

        !> Ratio of terrain-following to horizontal speed [-].
        REAL(wp) :: vel_ratio

        !> Velocity-dependent terrain curvature acceleration [m/s2].
        REAL(wp) :: a_curv

        !> Horizontal velocity returned by the analytic rheology map [m/s].
        REAL(wp) :: speed_after

        !> Frozen areal heat capacity for analytic cooling [J/(m2 K)].
        REAL(wp) :: C_thermal

        !> Mean temperature after the analytic cooling interval [K].
        REAL(wp) :: T_after

        !> Mean temperature at the beginning of the interval [K].
        REAL(wp) :: T_before

        !> Mass-specific mixture heat capacity [J/(kg K)].
        REAL(wp) :: cp_m

        !> Mass-specific carrier heat capacity returned by the mixture closure [J/(kg K)].
        REAL(wp) :: cp_c

        !> Solid mass fractions relative to total mixture mass [-].
        REAL(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to total mixture mass [-].
        REAL(wp) :: x_g(n_add_gas)

        !> True when the selected process requires the full physical-state decoder.
        LOGICAL :: needs_physical_state

        !> Conservative Darcy relaxation and associated gas-loss rates.
        REAL(wp) :: pore_rate(n_eqns)

        !> True when the Darcy analytic candidate is admissible.
        LOGICAL :: pore_ok

        !> True when the chosen rheology supplies a compatible analytic map.
        LOGICAL :: supported

        !> Registry name of the single selected analytic source.
        CHARACTER(LEN=64) :: selected_model_name

        ! Initialize an unchanged candidate; unsupported dispatch retains the failure status.
        q_after=q_before
        status=-5
        ! A single registered analytic source is required by this exact state map.
        IF (group%method/=SOURCE_METHOD_ANALYTIC) RETURN
        IF (.NOT.ALLOCATED(group%source_names)) RETURN
        IF (SIZE(group%source_names)/=1) RETURN
        selected_model_name=TRIM(group%source_names(1))

        ! The uniform exact velocity integrators assume P=M*U. A selected
        ! nonuniform closure needs its own conservative analytic flow map.
        IF (INDEX(selected_model_name,'rheology_')==1) THEN
            IF (has_nonuniform_profiles(group%scope) .AND. .NOT.layer_profiles(group%scope)%analytic_lava) THEN
                status=-7
                ! The frozen velocity map is not valid for this nonuniform momentum closure.
                RETURN
            END IF
        END IF

        ! Constant deceleration has an exact map directly in conservative units.
        IF (constant_drag(group%rheology_id)) THEN
            CALL advance_frozen_drag(group,rheology,q_before,interval,context%Bprime_x,context%Bprime_y, &
                q_after(2:3),supported,physical_scratch)
            status=MERGE(0,-7,supported)
            RETURN
        END IF

        ! Only rheology and positive-mass Darcy require the complete physical
        ! state. For wet analytic cooling the sole thermodynamic dependency is
        ! mixture specific heat, which determines T from conservative energy. Keep the old dry
        ! branch to preserve its ambient-temperature and rejection semantics.
        needs_physical_state=INDEX(selected_model_name,'rheology_')==1 .OR.                                            &
            (selected_model_name=='pore_pressure_dissipation' .AND. q_before(1)>0.0_wp) .OR. &
            (selected_model_name=='thermal_cooling' .AND. q_before(1)<=0.0_wp)
        ! Reuse the caller-owned scratch when possible and decode the group-entry snapshot once.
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
            ! Freeze the speed ratio and curvature at entry to the analytic resistance map.
            mod_vel_hor=physical_state%mod_vel_hor
            vel_ratio=1.0_wp
            IF (mod_vel_hor>0.0_wp)                                                                               &
                    vel_ratio=physical_state%mod_vel_tot/mod_vel_hor
            a_curv=physical_state%a_curv

            IF (LEN_TRIM(selected_model_name)==0) THEN
                status=-7
                ! An empty rheology identity cannot select a constitutive map.
                RETURN

            END IF

            CALL eval_rheology_analytic(rheology,[selected_model_name], interval, physical_state, &
                    vel_ratio, context%grav_coeff, a_curv, pore_enabled,                              &
                    stochastic_enabled, context%Zij, speed_after, supported)

            IF (.NOT.supported) THEN
                status=-7
                ! The selected constitutive law has no supported analytic update for this state.
                RETURN

            END IF

            ! Recover conservative momentum from the integrated horizontal velocity at fixed mass.
            q_after(2:3)=[physical_state%u,physical_state%v]
            IF (mod_vel_hor>0.0_wp .AND. speed_after/=mod_vel_hor) &
                q_after(2:3)=(speed_after/mod_vel_hor)*q_after(2:3)
            q_after(2:3)=q_before(1)*q_after(2:3)
            status=0

        ELSE IF (selected_model_name=='thermal_cooling') THEN
            ! For a positive mass, decode only composition and temperature needed by uniform cooling.
            IF (q_before(1)>0.0_wp) THEN
                x_s=q_before(idx_solid_first:idx_solid_last)/q_before(1)
                x_g=q_before(idx_add_gas_first:idx_add_gas_last)/q_before(1)
                CALL evaluate_mixture_heat_capacity(x_s,x_g, &
                    cp_m,cp_c)
                T_before=q_before(4)/(q_before(1)*cp_m)
            ELSE
                T_before=physical_state%T
            END IF
            ! A nonpositive entry temperature cannot define this sensible-energy cooling map.
            IF (T_before<=0.0_wp) THEN
                status=-3
                RETURN

            END IF

            ! Preserve the original conservative-energy division and the
            ! frozen heat capacity used by the exact cooling integrator.
            C_thermal=q_before(4)/T_before
            CALL eval_thermal_analytic(['thermal_cooling'],T_before,interval,                               &
                    C_thermal,thermal,T_ambient,T_after)
            q_after(4)=C_thermal*T_after
            status=0

        ! Darcy relaxation supplies coupled conservative increments, including gas withdrawal.
        ELSE IF (selected_model_name=='pore_pressure_dissipation') THEN
            IF (q_before(1)>0.0_wp) THEN
                CALL eval_pore_pressure_analytic(pore_pressure,pore_cache,['pore_pressure_darcy'], &
                        physical_state,q_before(1:n_eqns),interval,pore_rate,pore_ok)

                IF (.NOT.pore_ok) THEN
                    status=-9
                    ! An inadmissible Darcy result must not alter the candidate inventory.
                    RETURN

                END IF

                ! Apply all paired Darcy increments over the same physical interval.
                q_after(1:n_eqns)=q_before(1:n_eqns)+interval*pore_rate

            END IF

            status=0
        ELSE
            ! An unsupported source identity leaves the original state and failure status intact.
            RETURN

        END IF
    END SUBROUTINE eval_source_analytic_state

    !> @brief Evaluate frozen real-valued rheology rates for a Newton Lie group.
    !> @details Decode the group-entry conservative state with its profile map.
    !> Return only the frozen REAL rheology rate on horizontal momentum.
    !> Non-Newton groups are rejected; empty rheology or zero mass gives zero.
    !> @param[in] group Configured Newton source group and resolved rheology identifier.
    !> @param[in] q_cell Conservative cell state at the current Newton iteration.
    !> @param[in] Bprime_x Terrain x-slope used to construct the physical state.
    !> @param[in] Bprime_y Terrain y-slope used to construct the physical state.
    !> @param[in] grav_correction Topographic gravity correction for rheology.
    !> @param[in] stochastic_value Frozen stochastic rheology coefficient.
    !> @param[out] rate Frozen scalar resistance per unit horizontal velocity [Pa s/m].
    !> @param[in,out] physical_scratch Optional caller-owned real physical workspace.
    !> @param[in] rheology Layer-specific rheology closure.
    !> @param[in] pore_enabled Enable effective-stress pore correction.
    !> @param[in] stochastic_enabled Enable stochastic rheology coefficients.
    SUBROUTINE eval_source_semi_implicit(group,q_cell,Bprime_x,Bprime_y,                                               &
            grav_correction,stochastic_value,rate,physical_scratch,rheology,pore_enabled,stochastic_enabled)

        !> Configured Newton source group and resolved rheology identifier.
        TYPE(source_group_type), INTENT(IN) :: group

        !> Conservative cell state at the current Newton iteration.
        REAL(wp), INTENT(IN) :: q_cell(n_vars)

        !> Terrain x-slope used to construct the physical state.
        REAL(wp), INTENT(IN) :: Bprime_x

        !> Terrain y-slope used to construct the physical state.
        REAL(wp), INTENT(IN) :: Bprime_y

        !> Topographic gravity correction for rheology.
        REAL(wp), INTENT(IN) :: grav_correction

        !> Frozen stochastic rheology coefficient.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Frozen scalar resistance per unit horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: rate

        !> Optional caller-owned real physical workspace.
        TYPE(physical_state_real), TARGET, OPTIONAL, INTENT(INOUT) :: physical_scratch

        !> Layer-specific rheology closure.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Enable effective-stress pore correction.
        LOGICAL, INTENT(IN) :: pore_enabled

        !> Enable stochastic rheology coefficients.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> Cell-local fallback physical-state workspace.
        TYPE(physical_state_real), TARGET :: local_state

        !> Pointer to the caller workspace or the local fallback.
        TYPE(physical_state_real), POINTER :: physical_state

        rate=0.0_wp
        IF (group%method/=SOURCE_METHOD_NEWTON)                                                                        &
            CALL fatal_error('eval_source_semi_implicit requires a Newton Lie group')
        ! No implicit rheology contribution is selected; the frozen rate is zero.
        IF (.NOT.group%rheology_implicit .AND. .NOT.constant_drag(group%rheology_id)) RETURN
        ! An empty mobile mass has no basal momentum resistance.
        IF (q_cell(idx_totMassEqn)<=0.0_wp) RETURN

        ! The zero catalog identifier denotes no rheology law.
        IF (group%rheology_id==0) RETURN
        ! Decode the group-entry state into reusable worker scratch or a local fallback.
        physical_state=>local_state
        IF (PRESENT(physical_scratch)) THEN
            physical_state=>physical_scratch
        ELSE
            CALL initialize_physical_state_real(local_state)
        END IF
        CALL build_physical_state_from_q(q_cell,physical_state,Bprime_x,Bprime_y,                                      &
            0.0_wp,0.0_wp,0.0_wp,profile=layer_profiles(group%scope)%table)
        ! Evaluate only the frozen real momentum contribution used by the Newton split.
        CALL eval_rheology_semi_implicit_id(rheology,group%rheology_id,physical_state, &
            grav_correction,pore_enabled,stochastic_enabled,stochastic_value,rate)
    END SUBROUTINE eval_source_semi_implicit

    !> @brief Evaluate the real residual-rate counterpart of a Newton source group.
    !> @details The Newton residual uses the selected basal resistance and thermal
    !> exchange laws at the current conservative trial state. The geometry,
    !> stochastic perturbation and thermal contact are frozen over the source
    !> interval. Inadmissible trial states or thermal contacts invalidate the rate.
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

        !> Terrain x-slope at this cell.
        REAL(wp), INTENT(IN) :: Bprime_x

        !> Terrain y-slope at this cell.
        REAL(wp), INTENT(IN) :: Bprime_y

        !> Frozen cell stochastic coefficient.
        REAL(wp), INTENT(IN) :: Zij

        !> Real conservative state at the Newton evaluation point.
        REAL(wp), INTENT(IN) :: q_cell(n_vars)

        !> Real source-rate vector for rheology and thermal processes.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Resolved implicit Lie source group.
        TYPE(source_group_type), INTENT(IN) :: group

        !> Optional caller-owned real physical workspace.
        TYPE(physical_state_real), OPTIONAL, TARGET, INTENT(INOUT) :: physical_scratch

        !> Cell-local fallback physical-state workspace.
        TYPE(physical_state_real), TARGET :: local_state

        !> Pointer to the caller workspace or the local fallback.
        TYPE(physical_state_real), POINTER :: physical_state
        REAL(wp) :: drag

        !> Mean mobile temperature decoded from the conservative energy [K].
        REAL(wp) :: T

        !> Optional flag indicating physical-state conversion succeeded.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Layer thermal source configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Layer rheology source configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Whether the stochastic rheology term is active.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> True when the state decoder or thermal closure accepts the trial state.
        LOGICAL :: state_ok

        !> Frozen cell-local thermal contact for analytic lava.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        IF (group%method/=SOURCE_METHOD_NEWTON) &
            CALL fatal_error('eval_source_implicit_real requires a Newton Lie group')
        rate=0.0_wp
        IF (PRESENT(accepted)) accepted=.TRUE.
        ! An empty implicit group contributes zero residual rate.
        IF (.NOT.group%rheology_implicit .AND. .NOT.group%thermal_active) RETURN
        ! Basal conduction is implemented only for the analytic lava closure.
        IF (BTEST(group%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1) .AND.                                        &
            .NOT.layer_profiles(group%scope)%analytic_lava) THEN
            IF (PRESENT(accepted)) accepted=.FALSE.
            RETURN
        END IF
        ! Thermal-only residuals require temperature, not a full velocity and mixture reconstruction.
        IF (group%thermal_active .AND. .NOT.group%rheology_implicit) THEN
            CALL evaluate_temperature_from_q(q_cell,T,state_ok,profile=layer_profiles(group%scope)%table)
            IF (.NOT.state_ok) THEN
                IF (PRESENT(accepted)) accepted=.FALSE.
                ! Reject an inadmissible temperature decoder result.
                RETURN
            END IF
            IF (layer_profiles(group%scope)%analytic_lava) THEN
                CALL eval_lava_group_rate(group,q_cell(idx_totMassEqn)/rho_l,T,thermal,context,              &
                    rate(idx_engyEqn),state_ok)
                IF (PRESENT(accepted)) accepted=state_ok
            ELSE
                CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,T,                          &
                    thermal, &
                    T_ambient,rate(4))
            END IF
            ! The thermal-only rate is complete; no rheological decoding is required.
            RETURN
        END IF
        ! Combined groups need a profile-aware physical trial state.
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
            ! A rejected conservative trial state cannot be used for the constitutive rates.
            RETURN
        END IF
        ! Evaluate the selected implicit momentum and energy contributions at the same trial state.
        IF (group%rheology_implicit) THEN
            CALL eval_rheology_implicit_real_id(rheology,group%rheology_id,physical_state, &
                stochastic_enabled,Zij,drag)
            ! In the reduced frame u is signed speed. Only Cartesian callers
            ! (including transverse complex probes) need the second component.
            rate(2)=drag*physical_state%u
            IF (physical_state%v/=0.0_wp) rate(3)=drag*physical_state%v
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
    !> @details Complex perturbations of the conservative state supply derivatives
    !> of the same momentum and energy source laws as the real residual.
    !> Geometry, stochastic forcing and deposit contact remain fixed; their
    !> derivatives are excluded from the local Newton Jacobian.
    !> @param[in] Bprime_x Terrain x-slope at the complex evaluation cell.
    !> @param[in] Bprime_y Terrain y-slope at the complex evaluation cell.
    !> @param[in] Zij Frozen stochastic coefficient for this cell.
    !> @param[in] q_cell Complex conservative state for Jacobian differentiation.
    !> @param[out] rate Complex conservative source-rate vector.
    !> @param[in] group Implicit Lie source group to evaluate.
    !> @param[in,out] physical_scratch Optional caller-owned complex physical workspace.
    !> @param[out] accepted Optional flag for complex state admissibility.
    !> @param[in] thermal Immutable thermal source configuration.
    !> @param[in] rheology Immutable layer rheology configuration.
    !> @param[in] stochastic_enabled Whether stochastic rheology is enabled.
    !> @param[in] context Frozen cell-local thermal contact for analytic lava.
    SUBROUTINE eval_source_implicit(Bprime_x,Bprime_y,Zij,q_cell,rate,group,physical_scratch,accepted,                 &
            thermal,rheology,stochastic_enabled,context)

        !> Terrain x-slope at the complex evaluation cell.
        REAL(wp), INTENT(IN) :: Bprime_x

        !> Terrain y-slope at the complex evaluation cell.
        REAL(wp), INTENT(IN) :: Bprime_y

        !> Frozen stochastic coefficient for this cell.
        REAL(wp), INTENT(IN) :: Zij

        !> Complex conservative state for Jacobian differentiation.
        COMPLEX(wp), INTENT(IN) :: q_cell(n_vars)

        !> Complex conservative source-rate vector.
        COMPLEX(wp), INTENT(OUT) :: rate(n_eqns)

        !> Implicit Lie source group to evaluate.
        TYPE(source_group_type), INTENT(IN) :: group

        !> Optional caller-owned complex physical workspace.
        TYPE(physical_state_complex), OPTIONAL, TARGET, INTENT(INOUT) :: physical_scratch

        !> Cell-local fallback physical-state workspace.
        TYPE(physical_state_complex), TARGET :: local_state

        !> Pointer to the caller workspace or the local fallback.
        TYPE(physical_state_complex), POINTER :: physical_state
        COMPLEX(wp) :: drag

        !> Mean mobile temperature decoded from the conservative energy [K].
        COMPLEX(wp) :: T

        !> Optional flag for complex state admissibility.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Immutable thermal source configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Immutable layer rheology configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Whether stochastic rheology is enabled.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> True when the state decoder or thermal closure accepts the trial state.
        LOGICAL :: state_ok

        !> Frozen cell-local thermal contact for analytic lava.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        IF (group%method/=SOURCE_METHOD_NEWTON) &
            CALL fatal_error('eval_source_implicit requires a Newton Lie group')
        rate=CMPLX(0.0_wp,0.0_wp,wp)
        IF (PRESENT(accepted)) accepted=.TRUE.
        ! An empty implicit group contributes zero complex rate and hence no derivative.
        IF (.NOT.group%rheology_implicit .AND. .NOT.group%thermal_active) RETURN
        ! Match the real residual branch: basal conduction requires analytic lava.
        IF (BTEST(group%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1) .AND.                                        &
            .NOT.layer_profiles(group%scope)%analytic_lava) THEN
            IF (PRESENT(accepted)) accepted=.FALSE.
            RETURN
        END IF
        ! Decode complex temperature directly for thermal-only groups, retaining the perturbation.
        IF (group%thermal_active .AND. .NOT.group%rheology_implicit) THEN
            CALL evaluate_temperature_from_q(q_cell,T,state_ok,profile=layer_profiles(group%scope)%table)
            IF (.NOT.state_ok) THEN
                IF (PRESENT(accepted)) accepted=.FALSE.
                ! Reject an inadmissible complex temperature state.
                RETURN
            END IF
            IF (layer_profiles(group%scope)%analytic_lava) THEN
                CALL eval_lava_group_rate(group,q_cell(idx_totMassEqn)/rho_l,T,thermal,context,                        &
                    rate(idx_engyEqn),state_ok)
                IF (PRESENT(accepted)) accepted=state_ok
            ELSE
                CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,T,                          &
                    thermal, &
                    T_ambient,rate(4))
            END IF
            ! The thermal-only complex rate is complete without a full state decode.
            RETURN
        END IF

        ! Use the same profile-aware trial-state path as the real residual.
        physical_state=>local_state
        IF (PRESENT(physical_scratch)) THEN
            physical_state=>physical_scratch
        ELSE
            CALL initialize_physical_state_complex(local_state)
        END IF
        CALL build_physical_state_from_q(q_cell,physical_state,Bprime_x,Bprime_y,0.0_wp,0.0_wp,0.0_wp,                 &
            accepted=state_ok,profile=layer_profiles(group%scope)%table)
        IF (.NOT.state_ok) THEN
            IF (PRESENT(accepted)) accepted=.FALSE.
            ! Reject an inadmissible complex trial state before evaluating constitutive laws.
            RETURN
        END IF
        ! Differentiate the same selected physical contributions as in the real residual.
        IF (group%rheology_implicit) THEN
            CALL eval_rheology_implicit_id(rheology,group%rheology_id,physical_state, &
                stochastic_enabled,Zij,drag)
            ! In the reduced frame u is signed speed. Only Cartesian callers
            ! (including transverse complex probes) need the second component.
            rate(2)=drag*physical_state%u
            IF (physical_state%v/=0.0_wp) rate(3)=drag*physical_state%v
        END IF
        IF (group%thermal_active) THEN
            IF (layer_profiles(group%scope)%analytic_lava) THEN
                CALL eval_lava_group_rate(group,q_cell(idx_totMassEqn)/rho_l,physical_state%T,                         &
                    thermal,context,rate(idx_engyEqn),state_ok)
                IF (PRESENT(accepted)) accepted=state_ok
            ELSE
                CALL eval_thermal_implicit(SOURCE_ID_THERMAL_COOLING,physical_state,                                   &
                    thermal,                                                                                           &
                    T_ambient,rate(4))
            END IF
        END IF
    END SUBROUTINE eval_source_implicit

    !> @brief Assemble explicit geometry and prescribed-injection source rates at one cell.
    !> @details Use the common explicit kernel with inventory diagnostics disabled.
    !> Evaluate curvature and selected rheology/thermal rates at the same
    !> physical state, then add prescribed injection even in dry source cells.
    !> @param[in] Bprime_x Terrain x-slope used by geometric source terms.
    !> @param[in] Bprime_y Terrain y-slope used by geometric source terms.
    !> @param[in] Bsecond_xx Terrain second x derivative.
    !> @param[in] Bsecond_xy Terrain mixed second derivative.
    !> @param[in] Bsecond_yy Terrain second y derivative.
    !> @param[in] grav_coeff Gravity correction evaluated at this cell.
    !> @param[in] qp Current cell primitive state.
    !> @param[out] rate Conservative explicit source-rate contribution.
    !> @param[in] t Simulation time for prescribed injections [s].
    !> @param[in] cell_fract Fraction of the cell covered by bottom circular injection [-].
    !> @param[in] cell_fissure_fract Per-fissure cell overlap factors.
    !> @param[in] arc_perim Normalized lateral source arc length [m].
    !> @param[in] arc_n_x X component of lateral injection normal.
    !> @param[in] arc_n_y Y component of lateral injection normal.
    !> @param[in] cell_area Cell horizontal area [m2].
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
    SUBROUTINE eval_geometry_cell_source_explicit( Bprime_x, Bprime_y, Bsecond_xx , Bsecond_xy ,                       &
            Bsecond_yy, grav_coeff, qp, rate, t, cell_fract,                                                           &
            cell_fissure_fract,                                                                                        &
            arc_perim, arc_n_x, arc_n_y, cell_area, group, stochastic_value,physical_scratch,                          &
            physical_ready,materials,thermal,rheology,pore_enabled,stochastic_enabled,non_exchange_mask,               &
            context,source_accepted,basal_rate )

        IMPLICIT NONE

        !> Compile-time selection of separate source inventory accounting.
        LOGICAL, PARAMETER :: record_inventory=.FALSE.

        !> Unused diagnostic workspace for the specialization without budget accounting.
        REAL(wp) :: source_parts(4)
        INCLUDE 'inc/geometry_source_explicit.inc'
    END SUBROUTINE eval_geometry_cell_source_explicit

    !> @brief Assemble explicit geometry and prescribed-injection source rates at one cell.
    !> @details Use the identical common explicit kernel with inventory diagnostics
    !> enabled. Record injection mass and heat, atmospheric heat and basal
    !> exchange separately; the conservative rate is unchanged.
    !> @param[in] Bprime_x Terrain x-slope used by geometric source terms.
    !> @param[in] Bprime_y Terrain y-slope used by geometric source terms.
    !> @param[in] Bsecond_xx Terrain second x derivative.
    !> @param[in] Bsecond_xy Terrain mixed second derivative.
    !> @param[in] Bsecond_yy Terrain second y derivative.
    !> @param[in] grav_coeff Gravity correction evaluated at this cell.
    !> @param[in] qp Current cell primitive state.
    !> @param[out] rate Conservative explicit source-rate contribution.
    !> @param[in] t Simulation time for prescribed injections [s].
    !> @param[in] cell_fract Fraction of the cell covered by bottom circular injection [-].
    !> @param[in] cell_fissure_fract Per-fissure cell overlap factors.
    !> @param[in] arc_perim Normalized lateral source arc length [m].
    !> @param[in] arc_n_x X component of lateral injection normal.
    !> @param[in] arc_n_y Y component of lateral injection normal.
    !> @param[in] cell_area Cell horizontal area [m2].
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
    !> @param[out] source_parts Signed injection mass/heat and atmospheric/basal heat rates.
    SUBROUTINE eval_geometry_cell_source_explicit_budget( Bprime_x, Bprime_y, Bsecond_xx , Bsecond_xy ,                &
            Bsecond_yy, grav_coeff, qp, rate, t, cell_fract,                                                           &
            cell_fissure_fract,                                                                                        &
            arc_perim, arc_n_x, arc_n_y, cell_area, group, stochastic_value,physical_scratch,                          &
            physical_ready,materials,thermal,rheology,pore_enabled,stochastic_enabled,non_exchange_mask,               &
            context,source_accepted,basal_rate,                                                                        &
        source_parts)
        IMPLICIT NONE

        !> Compile-time selection of separate source inventory accounting.
        LOGICAL, PARAMETER :: record_inventory=.TRUE.

        !> Signed injection mass/heat and atmospheric/basal heat rates.
        REAL(wp), INTENT(OUT) :: source_parts(4)

        INCLUDE 'inc/geometry_source_explicit.inc'
    END SUBROUTINE eval_geometry_cell_source_explicit_budget

    !> @brief Evaluate geometric momentum sources from terrain curvature.
    !> @details Contract the bed Hessian with the horizontal velocity twice to obtain
    !> curvature acceleration. Multiply by -G*M and each bed gradient to form
    !> the two momentum sources. Ordinary hydrostatic pressure and bed slope
    !> are already represented by the spatial path terms.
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

        !> Terrain x-slope multiplying curvature acceleration.
        REAL(wp), INTENT(IN) :: Bprime_x

        !> Terrain y-slope multiplying curvature acceleration.
        REAL(wp), INTENT(IN) :: Bprime_y

        !> Terrain second x derivative.
        REAL(wp), INTENT(IN) :: Bsecond_xx

        !> Terrain mixed second derivative.
        REAL(wp), INTENT(IN) :: Bsecond_xy

        !> Terrain second y derivative.
        REAL(wp), INTENT(IN) :: Bsecond_yy

        !> Topographic gravity coefficient.
        REAL(wp), INTENT(IN) :: grav_coefficient

        !> Current flow mass per horizontal area.
        REAL(wp), INTENT(IN) :: mixture_mass

        !> Horizontal x velocity [m/s].
        REAL(wp), INTENT(IN) :: velocity_x

        !> Horizontal y velocity [m/s].
        REAL(wp), INTENT(IN) :: velocity_y

        !> Curvature-driven x momentum rate.
        REAL(wp), INTENT(OUT) :: source_x

        !> Curvature-driven y momentum rate.
        REAL(wp), INTENT(OUT) :: source_y

        !> Terrain curvature acceleration induced by horizontal motion [m/s2].
        REAL(wp) :: a_curv

        ! Project the velocity-dependent curvature acceleration onto the horizontal bed gradients.
        a_curv = curvature_acceleration( Bsecond_xx, Bsecond_xy,                                                 &
            Bsecond_yy, velocity_x, velocity_y )
        source_x = -grav_coefficient * mixture_mass * a_curv * Bprime_x
        source_y = -grav_coefficient * mixture_mass * a_curv * Bprime_y

    END SUBROUTINE eval_geometry_curvature_explicit

    !> @brief Evaluate terrain/atmosphere exchange without modifying the conservative state.
    !> @details Reuse a prepared physical state only if supplied and marked valid;
    !> otherwise decode the primitive evaluation state. Delegate to the common
    !> exchange coordinator. Return rates without mutating grid inventories.
    !> @param[in] qp Primitive cell state used for mass-transfer physics.
    !> @param[in] B_zone Substrate material-zone identifier.
    !> @param[in] Bprime_x Terrain x-slope.
    !> @param[in] Bprime_y Terrain y-slope.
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
    SUBROUTINE eval_mass_exchange_source_explicit(qp,B_zone,Bprime_x,Bprime_y,                                         &
            erodible,dt,source_mask,rates,eqns_term,physical_scratch,exchange_scratch,physical_ready,rheology, &
            mass_config,transport_stochastic,pore_enabled,terrain_exposed,atmosphere_exposed, &
            static_deposition_allowed)

        !> Primitive cell state used for mass-transfer physics.
        REAL(wp), INTENT(IN) :: qp(n_vars)

        !> Terrain x-slope.
        REAL(wp), INTENT(IN) :: Bprime_x

        !> Terrain y-slope.
        REAL(wp), INTENT(IN) :: Bprime_y

        !> Available substrate inventory for each solid class.
        REAL(wp), INTENT(IN) :: erodible(n_solid)

        !> Explicit source integration duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Substrate material-zone identifier.
        INTEGER, INTENT(IN) :: B_zone

        !> Registry mask of enabled physical exchange families.
        INTEGER, INTENT(IN) :: source_mask

        !> Paired mass/energy/bed-rate workspace filled by exchange physics.
        TYPE(mass_exchange_rates_type), INTENT(INOUT) :: rates

        !> Conservative source vector assembled for this cell.
        REAL(wp), INTENT(OUT) :: eqns_term(n_eqns)

        !> Optional cached physical state for this cell.
        TYPE(physical_state_real), TARGET, INTENT(INOUT), OPTIONAL :: physical_scratch

        !> Optional caller-owned exchange kernel scratch.
        TYPE(mass_exchange_scratch_type), INTENT(INOUT), OPTIONAL :: exchange_scratch

        !> Optional flag indicating cached physical state is valid.
        LOGICAL, INTENT(IN), OPTIONAL :: physical_ready

        !> Layer rheology controlling settling and erosion law.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Layer-specific mass-exchange configuration.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

        !> Whether stochastic scalar follows mass exchange.
        LOGICAL, INTENT(IN) :: transport_stochastic

        !> Whether pore pressure scalar follows mass exchange.
        LOGICAL, INTENT(IN) :: pore_enabled

        !> True for a layer touching the substrate.
        LOGICAL, INTENT(IN) :: terrain_exposed

        !> True for a layer exposed to ambient air.
        LOGICAL, INTENT(IN) :: atmosphere_exposed

        !> True only for L1 substrate deposition.
        LOGICAL, INTENT(IN) :: static_deposition_allowed

        !> Cell-local fallback physical-state workspace.
        TYPE(physical_state_real), TARGET :: local_state

        !> Pointer to the physical evaluation state used by exchange closures.
        TYPE(physical_state_real), POINTER :: exchange_state

        !> True when the supplied workspace already describes the same evaluation state.
        LOGICAL :: reuse_prepared_state

        ! Reuse a prepared physical state only if both its validity flag and workspace are supplied.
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
            CALL build_physical_state_from_qp(qp,exchange_state,Bprime_x,Bprime_y)
        ! Return paired mobile and substrate rates without publishing either inventory.
        CALL eval_mass_exchange_explicit(rheology,mass_config,exchange_state,B_zone, &
            erodible,dt,source_mask,rates,eqns_term,exchange_scratch,transport_stochastic,pore_enabled, &
            terrain_exposed,atmosphere_exposed,static_deposition_allowed)
    END SUBROUTINE eval_mass_exchange_source_explicit
END MODULE source_terms_2d
