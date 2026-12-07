!> @file mass_radial_injection_2d.f90
!> @brief Volumetric injection through a radial source perimeter.
!> @details Converts radial perimeter flux into a cell-area-normalized conservative
!> source, including both horizontal momentum components.

!> @brief Implement the four radial lateral injection treatment interfaces.
!> @details Injection physics uses local state and geometric values; unsupported
!>          numerical treatments terminate with a diagnostic rather than silent rates.
MODULE mass_radial_injection_2d
    USE parameters_2d
    USE constitutive_parameters_2d
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE mass_injection_coefficients_2d, ONLY : injection_material_type

    USE geometry_2d, ONLY : pi_g, bottom_source_area_ratio
    USE mass_injection_coefficients_2d
    USE diagnostics_2d, ONLY : fatal_error
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_radial_injection_explicit
    PUBLIC :: eval_radial_injection_semi_implicit
    PUBLIC :: eval_radial_injection_implicit
    PUBLIC :: eval_radial_injection_analytic
CONTAINS
    !> @brief Evaluate explicit radial lateral injection source.
    !> @details Radial lateral injection represents flow across a source perimeter of prescribed depth and
    !> radial velocity. Normalized arc lengths distribute the discharge over the horizontal cells.
    !> Unlike vertical injection, this source carries horizontal momentum in the specified radial
    !> direction. The periodic cosine window has an absolute cutoff. Optional pore-pressure loading and
    !> transport follow injected mass.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] lat_arc_perim_jk Local source arc perimeter [m].
    !> @param[in] lat_n_x_jk Local boundary normal x component.
    !> @param[in] lat_n_y_jk Local boundary normal y component.
    !> @param[in] cell_area_jk Local horizontal cell area [m2].
    !> @param[out] rate Conservative injection rate vector.
    !> @param[in] pore_pressure_flag Selected layer activation of pore-pressure injection.
    !> @param[in] material Material properties of injected fluid.
    SUBROUTINE eval_radial_injection_explicit(state, time, lat_arc_perim_jk, lat_n_x_jk,                               &
        lat_n_y_jk, cell_area_jk, rate,material,pore_pressure_flag)

        !> Local physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Current source evaluation time [s].
        REAL(wp), INTENT(IN) :: time

        !> Local source arc perimeter [m].
        REAL(wp), INTENT(IN) :: lat_arc_perim_jk

        !> Local boundary normal x component.
        REAL(wp), INTENT(IN) :: lat_n_x_jk

        !> Local boundary normal y component.
        REAL(wp), INTENT(IN) :: lat_n_y_jk

        !> Local horizontal cell area [m2].
        REAL(wp), INTENT(IN) :: cell_area_jk

        !> Conservative injection rate vector.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Material properties of injected fluid.
        TYPE(injection_material_type), INTENT(IN) :: material

        !> Selected layer activation of pore-pressure injection.
        LOGICAL, INTENT(IN) :: pore_pressure_flag

        !> Time elapsed within the current forcing period [s].
        REAL(wp) :: pulse_time

        !> Dimensionless instantaneous or step-mean source activation [-].
        REAL(wp) :: time_weight

        !> Cell-area-normalized volume injection rate before temporal weighting [m/s].
        REAL(wp) :: injection_depth_rate

        !> Injected mixture density [kg/m3].
        REAL(wp) :: rho_m_src

        !> Signed reduced gravity of injected material relative to ambient air [m/s2].
        REAL(wp) :: g_prime_src

        !> Injected solid mass fractions by class [-].
        REAL(wp) :: x_s_src(n_solid)

        !> Injected additional-gas mass fractions by species [-].
        REAL(wp) :: x_g_src(n_add_gas)

        !> Injected mixture specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_m_src

        !> Excess pore pressure in the receiving mobile cell [Pa].
        REAL(wp) :: p_excess

        ! Initialize a zero source for cells outside the active radial footprint.
        rate=0.0_wp

        ! The geometry preparation rescales source arc lengths so the spatial
        ! integral of the fully active mass source equals the prescribed discharge.

        ! Require enabled radial forcing, positive local source arc and positive inlet depth.
        IF ( radial_source_flag .AND. ( lat_arc_perim_jk .GT. 0.0_wp ) .AND.                                           &
            ( h_source .GT. 0.0_wp ) ) THEN

            ! Evaluate the same instantaneous pulse shape as the boundary trace.
            ! TIME_PARAM(4) is an absolute cut-off for the lateral radial source.
            ! After the absolute cutoff the instantaneous source coefficient is zero.
            IF ( time .GE. time_param(4) ) THEN

                time_weight = 0.0_wp

            ELSE

                pulse_time = MOD( time , time_param(1) )
                time_weight = 0.0_wp

                ! A rectangular pulse has no ramps; otherwise the rise and fall use half-cosines.
                IF ( time_param(3) .EQ. 0.0_wp ) THEN
                    IF ( pulse_time .LE. time_param(2) ) time_weight = 1.0_wp
                ELSE
                    IF ( pulse_time .LT. time_param(3) ) THEN
                        time_weight = 0.5_wp * ( 1.0_wp - COS( pi_g * pulse_time /                                     &
                            time_param(3) ) )
                    ELSEIF ( pulse_time .LE. ( time_param(2) - time_param(3) ) ) THEN
                        time_weight = 1.0_wp
                    ELSEIF ( pulse_time .LE. time_param(2) ) THEN
                        time_weight = 0.5_wp * ( 1.0_wp + COS( pi_g * ( ( pulse_time -                                 &
                            time_param(2) ) / time_param(3) + 1.0_wp ) ) )

                    END IF

                END IF

            END IF

            ! Use the prepared interval mean, which accounts for any cutoff crossed within the step.
            IF ( lateral_coeff_step .GE. 0.0_wp ) time_weight = lateral_coeff_step

            ! Only a positive activation supplies material to the receiving cell.
            IF ( time_weight .GT. 0.0_wp ) THEN

                ! Material properties were evaluated once before the cell sweep.
                x_s_src=material%xs
                x_g_src=material%xg
                rho_m_src=material%rho_m
                cp_m_src=material%cp_m
                g_prime_src=material%red_grav

                ! Per-cell injection rate (m/s) - integrates to MFR over all cells.
                ! Convert the prescribed perimeter discharge to a cell-area source.
                injection_depth_rate = h_source * vel_source * lat_arc_perim_jk / cell_area_jk

                ! Mass equation.
                rate(1) = rate(1) + time_weight * injection_depth_rate * rho_m_src

                ! Momentum equations - emit along the cell's outward unit normal.
                rate(2) = rate(2) + time_weight * injection_depth_rate * rho_m_src * vel_source                   &
                    * lat_n_x_jk
                rate(3) = rate(3) + time_weight * injection_depth_rate * rho_m_src * vel_source                   &
                    * lat_n_y_jk

                ! Sensible heat carried by the injected mixture.
                rate(4) = rate(4) + (time_weight *                                                                     &
                    injection_depth_rate * rho_m_src * cp_m_src * T_source)

                ! Solid transport.
                rate(idx_solidEqn_first:idx_solidEqn_last) =                                                           &
                    rate(idx_solidEqn_first:idx_solidEqn_last) +                                                       &
                    time_weight * injection_depth_rate * rho_m_src * x_s_src

                ! Additional gases.

                rate(idx_addGasEqn_first:idx_addGasEqn_last) =                                                         &
                    rate(idx_addGasEqn_first:idx_addGasEqn_last) +                                                     &
                    time_weight * injection_depth_rate * rho_m_src * x_g_src

                ! Add loading and transport of the existing excess pore-pressure inventory.
                IF ( pore_pressure_flag ) THEN
                    p_excess = state%exc_pore_pres
                    rate(idx_poreEqn) = rate(idx_poreEqn) +                                                            &
                        time_weight * ((state%h*state%rho_m) * pore_pres_fract * injection_depth_rate *                &
                        rho_m_src * g_prime_src + p_excess *                         &
                            injection_depth_rate * rho_m_src)

                END IF

            END IF

        END IF
    END SUBROUTINE eval_radial_injection_explicit

    !> @brief Reject unsupported semi-implicit radial lateral injection source.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] lat_arc_perim_jk Local source arc perimeter [m].
    !> @param[in] lat_n_x_jk Local boundary normal x component.
    !> @param[in] lat_n_y_jk Local boundary normal y component.
    !> @param[in] cell_area_jk Local horizontal cell area [m2].
    !> @param[out] rate Conservative injection rate vector.
    SUBROUTINE eval_radial_injection_semi_implicit(state, time, lat_arc_perim_jk, lat_n_x_jk, lat_n_y_jk, cell_area_jk,&
        rate)

        !> Local physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Current source evaluation time [s].
        REAL(wp), INTENT(IN) :: time

        !> Local source arc perimeter [m].
        REAL(wp), INTENT(IN) :: lat_arc_perim_jk

        !> Local boundary normal x component.
        REAL(wp), INTENT(IN) :: lat_n_x_jk

        !> Local boundary normal y component.
        REAL(wp), INTENT(IN) :: lat_n_y_jk

        !> Local horizontal cell area [m2].
        REAL(wp), INTENT(IN) :: cell_area_jk

        !> Conservative injection rate vector.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('radial_injection: semi_implicit treatment is unsupported')
    END SUBROUTINE eval_radial_injection_semi_implicit

    !> @brief Reject unsupported implicit radial lateral injection source.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] lat_arc_perim_jk Local source arc perimeter [m].
    !> @param[in] lat_n_x_jk Local boundary normal x component.
    !> @param[in] lat_n_y_jk Local boundary normal y component.
    !> @param[in] cell_area_jk Local horizontal cell area [m2].
    !> @param[out] rate Conservative injection rate vector.
    SUBROUTINE eval_radial_injection_implicit(state, time, lat_arc_perim_jk, lat_n_x_jk, lat_n_y_jk, cell_area_jk, rate)

        !> Local physical cell state.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Current source evaluation time [s].
        REAL(wp), INTENT(IN) :: time

        !> Local source arc perimeter [m].
        REAL(wp), INTENT(IN) :: lat_arc_perim_jk

        !> Local boundary normal x component.
        REAL(wp), INTENT(IN) :: lat_n_x_jk

        !> Local boundary normal y component.
        REAL(wp), INTENT(IN) :: lat_n_y_jk

        !> Local horizontal cell area [m2].
        REAL(wp), INTENT(IN) :: cell_area_jk

        !> Conservative injection rate vector.
        COMPLEX(wp), INTENT(OUT) :: rate(n_eqns)

        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('radial_injection: implicit treatment is unsupported')
    END SUBROUTINE eval_radial_injection_implicit

    !> @brief Reject unsupported analytic radial lateral injection source.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] lat_arc_perim_jk Local source arc perimeter [m].
    !> @param[in] lat_n_x_jk Local boundary normal x component.
    !> @param[in] lat_n_y_jk Local boundary normal y component.
    !> @param[in] cell_area_jk Local horizontal cell area [m2].
    !> @param[out] rate Conservative injection rate vector.
    SUBROUTINE eval_radial_injection_analytic(state, time, lat_arc_perim_jk, lat_n_x_jk, lat_n_y_jk, cell_area_jk, rate)

        !> Local physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Current source evaluation time [s].
        REAL(wp), INTENT(IN) :: time

        !> Local source arc perimeter [m].
        REAL(wp), INTENT(IN) :: lat_arc_perim_jk

        !> Local boundary normal x component.
        REAL(wp), INTENT(IN) :: lat_n_x_jk

        !> Local boundary normal y component.
        REAL(wp), INTENT(IN) :: lat_n_y_jk

        !> Local horizontal cell area [m2].
        REAL(wp), INTENT(IN) :: cell_area_jk

        !> Conservative injection rate vector.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('radial_injection: analytic treatment is unsupported')
    END SUBROUTINE eval_radial_injection_analytic
END MODULE mass_radial_injection_2d
