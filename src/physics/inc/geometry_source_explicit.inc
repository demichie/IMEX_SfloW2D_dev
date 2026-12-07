!> @file geometry_source_explicit.inc
!> @brief Shared explicit physical-source kernel with compile-time inventory specialization.
!> @details Assemble curvature, basal resistance, sensible-energy exchange
!> and external injection at a common evaluation state. Hydrostatic pressure
!> and ordinary bed slope belong to the nonconservative spatial path, not
!> this kernel. External injection can add mass and energy to dry cells.
!> The production and budget specializations share the same physical rates.

        !> Terrain x-slope used by geometric source terms.
        REAL(wp), INTENT(IN) :: Bprimej_x

        !> Terrain y-slope used by geometric source terms.
        REAL(wp), INTENT(IN) :: Bprimej_y

        !> Terrain second x derivative.
        REAL(wp), INTENT(IN) :: Bsecondj_xx

        !> Terrain mixed second derivative.
        REAL(wp), INTENT(IN) :: Bsecondj_xy

        !> Terrain second y derivative.
        REAL(wp), INTENT(IN) :: Bsecondj_yy

        !> Gravity correction evaluated at this cell.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Current cell primitive state.
        REAL(wp), INTENT(IN) :: qpj(n_vars)

        !> Conservative explicit source-rate contribution.
        REAL(wp), INTENT(OUT) :: expl_term(n_eqns)

        !> Simulation time for prescribed injections [s].
        REAL(wp), INTENT(IN) :: time

        !> Fraction of cell covered by lateral injection.
        REAL(wp), INTENT(IN) :: cell_fract_jk

        !> Per-fissure cell overlap factors.
        REAL(wp), INTENT(IN) :: cell_fissure_fract(:)

        ! Lateral radial-source per-cell geometry. Pass 0 to disable the lateral
        ! injection.
        !> Arc length of lateral injection boundary.
        REAL(wp), INTENT(IN) :: lat_arc_perim_jk

        !> X component of lateral injection normal.
        REAL(wp), INTENT(IN) :: lat_n_x_jk

        !> Y component of lateral injection normal.
        REAL(wp), INTENT(IN) :: lat_n_y_jk

        !> Cell horizontal area [m2].
        REAL(wp), INTENT(IN) :: cell_area_jk

        !> Registered Lie group with canonical identity and dispatch metadata.
        TYPE(source_group_type), INTENT(IN) :: group

        !> Local stochastic rheology coefficient.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Optional caller-owned physical-state workspace.
        TYPE(physical_state_real), TARGET, INTENT(INOUT), OPTIONAL :: physical_scratch

        !> Optional flag for reusable local physical-state conversion.
        LOGICAL, INTENT(OUT), OPTIONAL :: physical_ready

        !> Prepared injected-material properties for active sources.
        TYPE(injection_material_set_type), INTENT(IN) :: materials

        !> Immutable layer thermal source configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Immutable layer rheology source configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Whether pore-pressure effective stress is enabled.
        LOGICAL, INTENT(IN) :: pore_enabled

        !> Whether stochastic rheology is enabled.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        ! Optional exchange-free mask; standalone callers use the group's full mask.
        !> Optional filtered mask for non-exchange source evaluation.
        INTEGER, INTENT(IN), OPTIONAL :: non_exchange_mask

        !> Bit mask of sources selected for this non-exchange evaluation.
        INTEGER :: active_mask

        !> Frozen local thermal contact for analytic lava.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        !> Optional status for the local thermal closure.
        LOGICAL, INTENT(OUT), OPTIONAL :: source_accepted

        !> Optional separate signed mobile basal energy rate [W/m2].
        REAL(wp), INTENT(OUT), OPTIONAL :: basal_rate

        !> True if the selected local thermal closure is admissible.
        LOGICAL :: thermal_ok

        !> Mobile thickness at the evaluation state [m].
        REAL(wp) :: h

        !> Cartesian x velocity at the evaluation state [m/s].
        REAL(wp) :: u

        !> Cartesian y velocity at the evaluation state [m/s].
        REAL(wp) :: v

        !> Mixture density at the evaluation state [kg/m3].
        REAL(wp) :: rho_m

        !> Cell-local fallback physical state when worker scratch is absent.
        TYPE(physical_state_real), TARGET :: local_state

        !> Pointer to the worker scratch state or the local fallback.
        TYPE(physical_state_real), POINTER :: physical_state

        !> Mixture mass per horizontal area entering the curvature source [kg/m2].
        REAL(wp) :: rho_h

        !> Horizontal momentum source from the selected basal resistance law [Pa].
        REAL(wp) :: rheology_rate(2)

        !> Signed mobile sensible-energy source per horizontal area [W/m2].
        REAL(wp) :: thermal_rate

        !> Conservative source vector from the selected injection geometries.
        REAL(wp) :: injection_rate(n_eqns)

        ! Use the exchange-free selection if supplied; otherwise use the complete group mask.
        active_mask=group%source_mask
        IF (PRESENT(non_exchange_mask)) active_mask=non_exchange_mask
        expl_term(1:n_eqns) = 0.0_wp
        IF (PRESENT(physical_ready)) physical_ready=.FALSE.
        IF (PRESENT(source_accepted)) source_accepted=.TRUE.
        IF (PRESENT(basal_rate)) basal_rate=0.0_wp

        IF (record_inventory) source_parts=0.0_wp
        rho_h = 0.0_wp

        ! A numerically dry cell with no injection footprint has no source to evaluate.
        IF ( ( qpj(idx_h) .LE. EPSILON(1.0_wp) ) .AND. ( cell_fract_jk .EQ. 0.0_wp )                                   &
                    .AND. ( lat_arc_perim_jk .EQ. 0.0_wp ) .AND.                                                       &
                    ALL(cell_fissure_fract .EQ. 0.0_wp) ) RETURN

        ! Injection into a dry cell still needs density and pore-pressure state.
        physical_state=>local_state
        ! Reuse the worker-owned allocation when available; the fallback remains cell-local.
        IF (PRESENT(physical_scratch)) THEN
            physical_state=>physical_scratch
        ELSE
            CALL initialize_physical_state_real(local_state)
        END IF
        ! Decode the evaluation snapshot once for all selected physical processes.
        CALL build_physical_state_from_qp(qpj, physical_state, Bprimej_x, Bprimej_y,                                   &
            Bsecondj_xx, Bsecondj_xy, Bsecondj_yy)
        IF (PRESENT(physical_ready)) physical_ready=PRESENT(physical_scratch)

        ! Curvature, basal resistance and thermal exchange require a wet evaluation state.
        IF ( qpj(idx_h) .GT. EPSILON(1.0_wp) ) THEN

            h = qpj(idx_h)
            u = qpj(idx_u)
            v = qpj(idx_v)

            rho_m = physical_state%rho_m

            ! Convert depth to areal mixture mass for the conservative curvature contribution.
            rho_h = h * rho_m

            IF ( BTEST(active_mask,SOURCE_ID_GEOMETRY_CURVATURE-1) .AND.                                         &
                h .GT. dry_thickness_tolerance ) THEN

                ! Hydrostatic pressure and the ordinary bed-slope source are already
                ! represented by the HP path. Curvature remains a separate,
                ! velocity-dependent cell source using the fitted Hessian and G_c.
                ! Below the shared dry threshold the auxiliary velocity is not a
                ! resolved physical velocity: do not square it in this source.
                ! This guard neither discards mass nor disables external injection.
                CALL eval_geometry_curvature_explicit( Bprimej_x, Bprimej_y,                                           &
                    Bsecondj_xx, Bsecondj_xy, Bsecondj_yy, grav_coeff, rho_h,                             &
                    u, v, expl_term(2), expl_term(3) )

            END IF

            ! The hydrostatic path/source has no thermal-energy component.
            expl_term(4) = 0.0_wp

            ! Evaluate the complete basal resistance at the same unmodified stage state.
            ! The shared dry threshold excludes unresolved auxiliary velocities.
            IF (group%rheology_id>0 .AND. h>dry_thickness_tolerance) THEN
                CALL eval_rheology_explicit(rheology,group%rheology_id,physical_state, &
                    grav_coeff, pore_enabled,                                                                    &
                    stochastic_enabled, stochastic_value, rheology_rate)
                expl_term(2:3)=expl_term(2:3)+rheology_rate

            END IF

            ! Thermal exchange is evaluated only in groups containing the selected thermal source.
            IF (group%thermal_active) THEN
                IF (layer_profiles(group%scope)%analytic_lava) THEN
                    CALL eval_lava_group_rate(group,h,physical_state%T,thermal,context,thermal_rate, &
                        thermal_ok,      &
                        basal_rate)

                    ! Reject invalid profiled contact rather than accepting a partially assembled source.
                    IF (.NOT.thermal_ok) THEN
                        IF (.NOT.PRESENT(source_accepted)) CALL fatal_error('Invalid explicit lava thermal contact')
                        IF (PRESENT(source_accepted)) source_accepted=.FALSE.
                        ! All selected non-exchange contributions are assembled; no grid inventory is changed.
                        RETURN
                    END IF
                ELSE
                    IF (BTEST(group%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1))                                 &
                        CALL fatal_error('Basal conduction requires analytic lava')
                    CALL eval_thermal_explicit(SOURCE_ID_THERMAL_COOLING,physical_state,thermal,T_ambient,thermal_rate)
                END IF

                expl_term(4)=expl_term(4)+thermal_rate

                ! Separate the signed atmospheric and basal energy rates for the inventory budget.
                IF (record_inventory) THEN
                    source_parts(3)=thermal_rate
                    IF (PRESENT(basal_rate)) THEN
                        source_parts(4)=basal_rate
                        source_parts(3)=thermal_rate-basal_rate
                    END IF
                    ! Resolve a mixed thermal group without cancellation of the atmospheric rate.
                    IF (layer_profiles(group%scope)%analytic_lava .AND.                                                &
                        BTEST(group%source_mask,SOURCE_ID_THERMAL_COOLING-1) .AND.                                     &
                        BTEST(group%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1)) THEN
                        ASSOCIATE (profile=>layer_profiles(group%scope))
                            CALL eval_lava_thermal_rate(h,physical_state%T,context%deposit_depth,             &
                                context%deposit_temperature,thermal,substrate,profile%h_min,                           &
                                profile%h_max,profile%transition_ratio,T_ambient,                                      &
                                context%atmosphere_exposed,.FALSE.,source_parts(3),thermal_ok,                         &
                                source_cell=context%source_cell)
                        END ASSOCIATE
                        IF (.NOT.thermal_ok) CALL fatal_error('Invalid diagnostic atmospheric rate')
                    END IF
                END IF

            END IF

        END IF

        ! Injection remains possible even for a dry recipient; its geometry and time forcing are independent.
        CALL eval_mass_injection_explicit(physical_state,time,cell_fract_jk,                                           &
            cell_fissure_fract,lat_arc_perim_jk,lat_n_x_jk,lat_n_y_jk,cell_area_jk,                                    &
            BTEST(active_mask,SOURCE_ID_BOTTOM_CIRCULAR_INJECTION-1),                                            &
            BTEST(active_mask,SOURCE_ID_BOTTOM_FISSURAL_INJECTION-1),                                            &
            BTEST(active_mask,SOURCE_ID_RADIAL_INJECTION-1),injection_rate,materials,pore_enabled)
        expl_term=expl_term+injection_rate
        IF (record_inventory) source_parts(1:2)=injection_rate([idx_totMassEqn,idx_engyEqn])

        RETURN

