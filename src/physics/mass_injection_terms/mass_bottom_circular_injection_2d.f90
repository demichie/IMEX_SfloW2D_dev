!> @file mass_bottom_circular_injection_2d.f90
!> @brief Volumetric bottom injection over a circular or elliptical footprint.
!> @details Converts the area-weighted vertical injection velocity and prepared source
!> material into conservative mass, sensible heat and constituent sources.
!> Uses the prepared step-mean temporal forcing when available.

!> @brief Implement the four bottom circular injection treatment interfaces.
!> @details Injection physics uses local state and geometric values; unsupported
!>          numerical treatments terminate with a diagnostic rather than silent rates.
MODULE mass_bottom_circular_injection_2d
    USE parameters_2d, ONLY : idx_h, idx_T
    USE parameters_2d
    USE constitutive_parameters_2d
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE mass_injection_coefficients_2d, ONLY : injection_material_type

    USE geometry_2d, ONLY : bottom_source_area_ratio
    USE mass_injection_coefficients_2d
    USE diagnostics_2d, ONLY : fatal_error
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_bottom_circular_injection_explicit
    PUBLIC :: eval_bottom_circular_injection_semi_implicit
    PUBLIC :: eval_bottom_circular_injection_implicit
    PUBLIC :: eval_bottom_circular_injection_analytic
CONTAINS
    !> @brief Evaluate explicit bottom circular injection source.
    !> @details Vertical injection adds mixture mass, sensible heat and constituent mass over a circular or
    !> elliptical footprint, without horizontal momentum. The prescribed velocity acts on the exact
    !> source area through the area-normalized cell coverage. Bottom forcing uses tabulated velocities
    !> or periodic linear ramps; the fourth time parameter is a phase shift. Optional pore pressure
    !> includes loading by submerged weight and transport of the existing pressure inventory.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] cell_fract_jk Fraction of the cell covered by bottom circular injection.
    !> @param[out] rate Conservative injection rate vector.
    !> @param[in] pore_pressure_flag Selected layer activation of pore-pressure injection.
    !> @param[in] material Material properties of injected fluid.
    SUBROUTINE eval_bottom_circular_injection_explicit(state, time, cell_fract_jk, rate,material,pore_pressure_flag)
    USE parameters_2d, ONLY : vel_source, T_source, time_param, bottom_radial_source_flag,                             &
        pore_pres_fract, n_intervals, t_intervals, vel_intervals
    USE geometry_2d, ONLY : bottom_source_area_ratio
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time, cell_fract_jk
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        TYPE(injection_material_type), INTENT(IN) :: material
        LOGICAL, INTENT(IN) :: pore_pressure_flag
        !> Time elapsed within the current forcing period [s].
        REAL(wp) :: pulse_time

        !> Dimensionless instantaneous or step-mean source activation [-].
        REAL(wp) :: time_weight

        !> Cell-area-normalized volume injection rate before temporal weighting [m/s].
        REAL(wp) :: injection_depth_rate

        !> Selected instantaneous or step-mean bottom injection velocity [m/s].
        REAL(wp) :: injection_velocity

        !> Injected mixture density [kg/m3].
        REAL(wp) :: source_density

        !> Signed reduced gravity of injected material relative to ambient air [m/s2].
        REAL(wp) :: source_reduced_gravity

        !> Injected solid mass fractions by class [-].
        REAL(wp) :: source_xs(n_solid)

        !> Injected additional-gas mass fractions by species [-].
        REAL(wp) :: source_xg(n_add_gas)

        !> Injected mixture specific heat capacity [J/(kg K)].
        REAL(wp) :: source_heat_capacity

        !> Excess pore pressure in the receiving mobile cell [Pa].
        REAL(wp) :: local_excess_pore_pressure

        !> Index of a prescribed constant-velocity interval.
        INTEGER :: i_interval

        ! Initialize a zero source so disabled injection or zero overlap contributes nothing.
        rate=0.0_wp


        IF ( bottom_radial_source_flag .AND. ( cell_fract_jk .GT. 0.0_wp ) ) THEN

            ! Tabulated velocity forcing takes precedence over the periodic pulse.
            IF ( n_intervals .GT. 0 ) THEN

                ! Piecewise constant velocity forcing.
                ! Find which interval the current time falls in (reverse search)
                injection_velocity = 0.0_wp

                ! Locate the active tabulated velocity for point-time fallback.
                DO i_interval = n_intervals, 1, -1

                    IF ( time .GE. t_intervals(i_interval) ) THEN

                        ! The latest interval start not later than the evaluation time defines the
                        ! active velocity; stop the reverse search here.
                        injection_velocity = vel_intervals(i_interval)
                        EXIT

                    END IF

                END DO

                ! Use the prepared physical-step average when available instead of the point-time
                ! value.
                IF ( bottom_vel_step .GE. 0.0_wp ) injection_velocity = bottom_vel_step

                ! Zero velocity switches off the source.
                ! A nonpositive selected velocity does not inject material.
                IF ( injection_velocity .GT. 0.0_wp ) THEN

                    time_weight = 1.0_wp

                ELSE

                    time_weight = 0.0_wp

                END IF

                ! Normalize the covered area so the prescribed velocity acts on the exact source
                ! footprint.
                injection_depth_rate = cell_fract_jk * injection_velocity * bottom_source_area_ratio

            ELSE

                ! Periodic linear forcing mode.
                ! Apply the phase shift in TIME_PARAM(4) before reducing time to one period.
                pulse_time = MOD( time + time_param(4) , time_param(1) )

                ! Zero ramp duration selects a rectangular pulse; otherwise use linear rise, plateau
                ! and fall.
                IF ( time_param(3) .EQ. 0.0_wp ) THEN

                    IF ( pulse_time .LE. time_param(2) ) THEN

                        time_weight = 1.0_wp

                    ELSE

                        time_weight = 0.0_wp

                    END IF

                ELSE

                    IF ( pulse_time .LE. time_param(3) ) THEN

                        time_weight = ( pulse_time / time_param(3) )

                    ELSEIF ( pulse_time .LE. time_param(2) - time_param(3) ) THEN

                        time_weight = 1.0_wp

                    ELSEIF ( pulse_time .LE. time_param(2) ) THEN

                        time_weight = 1.0_wp - ( pulse_time - time_param(2) + time_param(3) ) /                        &
                            time_param(3)

                    ELSE

                        time_weight = 0.0_wp

                    END IF

                END IF

                ! Use the integrated pulse mean when prepared for the current physical step.
                IF ( bottom_coeff_step .GE. 0.0_wp ) time_weight = bottom_coeff_step

                injection_depth_rate = cell_fract_jk * vel_source * bottom_source_area_ratio

            END IF

            ! Material properties were evaluated once before the cell sweep.
            ! Apply the prepared material payload to the area-weighted volume rate.
            source_xs=material%xs
            source_xg=material%xg
            source_density=material%rho_m
            source_heat_capacity=material%cp_m
            source_reduced_gravity=material%red_grav

            ! Convert the weighted volume flux to mass. Vertical injection has zero horizontal
            ! momentum.
            rate(1) = rate(1) + time_weight * injection_depth_rate * source_density
            rate(2) = rate(2) + 0.0_wp
            rate(3) = rate(3) + 0.0_wp

            ! Inject sensible heat at the prescribed source temperature.
            rate(4) = rate(4) + (time_weight *                                                                         &
                injection_depth_rate * source_density * source_heat_capacity * t_source)

            ! source terms for the solid equations
            rate(idx_solidEqn_first:idx_solidEqn_last) =                                                               &
                rate(idx_solidEqn_first:idx_solidEqn_last) + time_weight                                               &
                * injection_depth_rate * source_density * source_xs

            ! source terms for the additional gas equations
            rate(idx_addGasEqn_first:idx_addGasEqn_last) =                                                             &
                rate(idx_addGasEqn_first:idx_addGasEqn_last) + time_weight                                             &
                * injection_depth_rate * source_density * source_xg


            ! Apply the selected layer's pore-pressure loading and mass-inventory contribution.
            IF ( pore_pressure_flag ) THEN

                local_excess_pore_pressure = state%exc_pore_pres

                ! Pore-pressure contribution uses the existing cell mixture mass.
                ! the units of this source term are: kg^2 m^-3 s^-3
                rate(idx_poreEqn) = rate(idx_poreEqn) +                                                                &
                    time_weight * ((state%h*state%rho_m) * pore_pres_fract * injection_depth_rate *                    &
                            source_density * source_reduced_gravity + local_excess_pore_pressure *                     &
                                injection_depth_rate * source_density)

            END IF

        END IF   ! bottom_radial_source_flag
    END SUBROUTINE eval_bottom_circular_injection_explicit


    !> @brief Reject unsupported semi-implicit bottom circular injection source.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] cell_fract_jk Fraction of the cell covered by bottom circular injection.
    !> @param[out] rate Conservative injection rate vector.
    SUBROUTINE eval_bottom_circular_injection_semi_implicit(state, time, cell_fract_jk, rate)
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time, cell_fract_jk
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('bottom_circular_injection: semi_implicit treatment is unsupported')
    END SUBROUTINE eval_bottom_circular_injection_semi_implicit


    !> @brief Reject unsupported implicit bottom circular injection source.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] cell_fract_jk Fraction of the cell covered by bottom circular injection.
    !> @param[out] rate Conservative injection rate vector.
    SUBROUTINE eval_bottom_circular_injection_implicit(state, time, cell_fract_jk, rate)
        TYPE(physical_state_complex), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time, cell_fract_jk
        COMPLEX(wp), INTENT(OUT) :: rate(n_eqns)
        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('bottom_circular_injection: implicit treatment is unsupported')
    END SUBROUTINE eval_bottom_circular_injection_implicit


    !> @brief Reject unsupported analytic bottom circular injection source.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] cell_fract_jk Fraction of the cell covered by bottom circular injection.
    !> @param[out] rate Conservative injection rate vector.
    SUBROUTINE eval_bottom_circular_injection_analytic(state, time, cell_fract_jk, rate)
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time, cell_fract_jk
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('bottom_circular_injection: analytic treatment is unsupported')
    END SUBROUTINE eval_bottom_circular_injection_analytic
END MODULE mass_bottom_circular_injection_2d
