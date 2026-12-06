!> @file geometry_source_explicit.inc
!> @brief Shared explicit physical-source kernel with compile-time inventory specialization.
!> @details Included by explicit geometry/source routines with compile-time inventory
!> bookkeeping enabled or disabled. Decode one local physical state and
!> reuse supplied worker scratch. Skip dry cells only when no injection
!> footprint is present. Add curvature, rheology and thermal terms for
!> wet states, then add volumetric injection. Optional diagnostic outputs
!> separate atmospheric and basal exchange without changing the rate.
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

        IF (record_inventory) source_parts=0.0_wp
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
                            CALL eval_lava_thermal_rate(r_h,physical_state%T,context%deposit_depth,                    &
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

        CALL eval_mass_injection_explicit(physical_state,time,cell_fract_jk,                                           &
            cell_fissure_fract,lat_arc_perim_jk,lat_n_x_jk,lat_n_y_jk,cell_area_jk,                                    &
            BTEST(active_mask,SOURCE_ID_BOTTOM_CIRCULAR_INJECTION-1),                                            &
            BTEST(active_mask,SOURCE_ID_BOTTOM_FISSURAL_INJECTION-1),                                            &
            BTEST(active_mask,SOURCE_ID_RADIAL_INJECTION-1),injection_rate,materials,pore_enabled)
        expl_term=expl_term+injection_rate
        IF (record_inventory) source_parts(1:2)=injection_rate([idx_totMassEqn,idx_engyEqn])

        RETURN

