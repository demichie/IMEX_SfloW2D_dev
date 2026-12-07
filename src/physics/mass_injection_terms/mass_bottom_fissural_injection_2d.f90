!> @file mass_bottom_fissural_injection_2d.f90
!> @brief Volumetric bottom injection from multiple fissures.
!> @details Sums the sources of intersecting fissures using their own cell coverage,
!> velocity, temporal window and material composition.

!> @brief Implement the four bottom fissural injection treatment interfaces.
!> @details Injection physics uses local state and geometric values; unsupported
!>          numerical treatments terminate with a diagnostic rather than silent rates.
MODULE mass_bottom_fissural_injection_2d
    USE parameters_2d, ONLY : idx_h, idx_T
    USE parameters_2d
    USE constitutive_parameters_2d
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE mass_injection_coefficients_2d, ONLY : injection_material_type

    USE mass_injection_coefficients_2d
    USE diagnostics_2d, ONLY : fatal_error
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_bottom_fissural_injection_explicit
    PUBLIC :: eval_bottom_fissural_injection_semi_implicit
    PUBLIC :: eval_bottom_fissural_injection_implicit
    PUBLIC :: eval_bottom_fissural_injection_analytic
CONTAINS
    !> @brief Evaluate explicit bottom fissural injection source.
    !> @details Each fissure supplies a vertical volume flux proportional to its cell coverage and prescribed
    !> velocity. Its material composition, temperature and phase-shifted linear pulse are independent
    !> of other fissures. The conservative contributions add without horizontal momentum. Optional
    !> pore-pressure loading and transport of the existing pressure inventory follow the same injected
    !> mass rate.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] cell_fissure_fract Local coverage fraction for each fissure.
    !> @param[out] rate Conservative injection rate vector.
    !> @param[in] pore_pressure_flag Selected layer activation of pore-pressure injection.
    !> @param[in] materials Injection material collection.
    SUBROUTINE eval_bottom_fissural_injection_explicit(state, time, cell_fissure_fract, rate,                          &
        materials,pore_pressure_flag)
    USE parameters_2d, ONLY : pore_pres_fract, bottom_fissural_source_flag, n_fissures,                                &
        linear_vel_fissures, T_fissures, time_param_fissures
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time, cell_fissure_fract(:)
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        TYPE(injection_material_type), INTENT(IN) :: materials(:)
        LOGICAL, INTENT(IN) :: pore_pressure_flag
        !> Time elapsed within the current forcing period [s].
        REAL(wp) :: pulse_time

        !> Dimensionless instantaneous or step-mean source activation [-].
        REAL(wp) :: time_weight

        !> Cell-area-normalized volume injection rate before temporal weighting [m/s].
        REAL(wp) :: injection_depth_rate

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

        !> Index of the current fissure.
        INTEGER :: i_fissure

        ! Initialize the cell source before adding contributions from individual fissures.
        rate=0.0_wp

        ! Each fissure uses its own clipped cell coverage, pulse and temperature,
        ! and the source composition converted at that temperature.
        IF ( bottom_fissural_source_flag ) THEN

            ! Add only fissures with nonzero cell coverage and active forcing.
            DO i_fissure = 1, n_fissures

                ! A fissure with no positive cell coverage cannot contribute to this cell.
                IF ( cell_fissure_fract(i_fissure) .LE. 0.0_wp ) CYCLE

                ! Reduce the independently phase-shifted forcing time to the current period.
                pulse_time = MOD(time + time_param_fissures(4,i_fissure),                                              &
                    time_param_fissures(1,i_fissure))

                ! A zero ramp selects a rectangular pulse; otherwise use linear ramps around the
                ! plateau.
                IF (time_param_fissures(3,i_fissure) .EQ. 0.0_wp) THEN

                    IF (pulse_time .LE. time_param_fissures(2,i_fissure)) THEN
                        time_weight = 1.0_wp
                    ELSE
                        time_weight = 0.0_wp

                    END IF
                ELSEIF (pulse_time .LT. time_param_fissures(3,i_fissure)) THEN
                    time_weight = pulse_time / time_param_fissures(3,i_fissure)
                ELSEIF (pulse_time .LE. time_param_fissures(2,i_fissure) -                                             &
                    time_param_fissures(3,i_fissure)) THEN
                    time_weight = 1.0_wp
                ELSEIF (pulse_time .LE. time_param_fissures(2,i_fissure)) THEN
                    time_weight = 1.0_wp - (pulse_time - time_param_fissures(2,i_fissure) +                            &
                        time_param_fissures(3,i_fissure)) /                                                            &
                        time_param_fissures(3,i_fissure)
                ELSE
                    time_weight = 0.0_wp

                END IF

                ! Prefer the prepared physical-interval mean to the instantaneous pulse value.
                IF ( ALLOCATED( fissure_coeff_step ) )                                                                 &
                    time_weight = fissure_coeff_step(i_fissure)

                ! An inactive fissure contributes no mass, momentum or heat; continue with the next
                ! one.
                IF (time_weight .LE. 0.0_wp) CYCLE

                ! Convert vertical velocity to a cell-average depth rate using the fissure coverage.
                injection_depth_rate = cell_fissure_fract(i_fissure) * linear_vel_fissures(i_fissure)
                ! Material properties were evaluated once before the cell sweep.
                source_xs=materials(i_fissure)%xs
                source_xg=materials(i_fissure)%xg
                source_density=materials(i_fissure)%rho_m
                source_heat_capacity=materials(i_fissure)%cp_m
                source_reduced_gravity=materials(i_fissure)%red_grav

                ! Add the fissure mass and sensible heat at its own material density and temperature.
                rate(1) = rate(1) + time_weight * injection_depth_rate * source_density
                rate(4) = rate(4) + (time_weight *                                                                     &
                    injection_depth_rate * source_density * source_heat_capacity * T_fissures(i_fissure))
                ! Partition the injected mass among transported solid and additional gas species.
                rate(idx_solidEqn_first:idx_solidEqn_last) =                                                           &
                    rate(idx_solidEqn_first:idx_solidEqn_last) +                                                       &
                    time_weight * injection_depth_rate * source_density * source_xs
                rate(idx_addGasEqn_first:idx_addGasEqn_last) =                                                         &
                    rate(idx_addGasEqn_first:idx_addGasEqn_last) +                                                     &
                    time_weight * injection_depth_rate * source_density * source_xg


                ! Add loading by injected submerged weight and the existing pore-pressure inventory
                ! term.
                IF (pore_pressure_flag) THEN
                    local_excess_pore_pressure = state%exc_pore_pres
                    rate(idx_poreEqn) = rate(idx_poreEqn) +                                                            &
                        time_weight * ((state%h*state%rho_m) * pore_pres_fract * injection_depth_rate *                &
                        source_density * source_reduced_gravity + local_excess_pore_pressure *                         &
                            injection_depth_rate * source_density)

                END IF

            END DO

        END IF
    END SUBROUTINE eval_bottom_fissural_injection_explicit


    !> @brief Reject unsupported semi-implicit bottom fissural injection source.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] cell_fissure_fract Local coverage fraction for each fissure.
    !> @param[out] rate Conservative injection rate vector.
    SUBROUTINE eval_bottom_fissural_injection_semi_implicit(state, time, cell_fissure_fract, rate)
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time, cell_fissure_fract(:)
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('bottom_fissural_injection: semi_implicit treatment is unsupported')
    END SUBROUTINE eval_bottom_fissural_injection_semi_implicit


    !> @brief Reject unsupported implicit bottom fissural injection source.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] cell_fissure_fract Local coverage fraction for each fissure.
    !> @param[out] rate Conservative injection rate vector.
    SUBROUTINE eval_bottom_fissural_injection_implicit(state, time, cell_fissure_fract, rate)
        TYPE(physical_state_complex), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time, cell_fissure_fract(:)
        COMPLEX(wp), INTENT(OUT) :: rate(n_eqns)
        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('bottom_fissural_injection: implicit treatment is unsupported')
    END SUBROUTINE eval_bottom_fissural_injection_implicit


    !> @brief Reject unsupported analytic bottom fissural injection source.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] state Local physical cell state.
    !> @param[in] time Current source evaluation time [s].
    !> @param[in] cell_fissure_fract Local coverage fraction for each fissure.
    !> @param[out] rate Conservative injection rate vector.
    SUBROUTINE eval_bottom_fissural_injection_analytic(state, time, cell_fissure_fract, rate)
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time, cell_fissure_fract(:)
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('bottom_fissural_injection: analytic treatment is unsupported')
    END SUBROUTINE eval_bottom_fissural_injection_analytic
END MODULE mass_bottom_fissural_injection_2d
