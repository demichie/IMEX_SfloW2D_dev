!> @file mass_exchange_entrainment_2d.f90
!> @brief Atmospheric entrainment into the exposed mobile layer.
!> @details Evaluates Richardson-dependent ambient-air incorporation and its
!> sensible thermal contribution; the coordinator selects atmosphere exposure.

!> @brief Evaluate entrainment process contributions to mass, energy and bed evolution.
!> @details Explicit treatment is supported; other treatment interfaces reject
!> unsupported configurations. Shared resource budgets belong to the coordinator.
MODULE mass_exchange_entrainment_2d
    USE parameters_2d, ONLY : wp, mass_exchange_rates_type,                                                            &
            reset_mass_exchange_rates
    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE constitutive_parameters_2d, ONLY : rho_a_amb, T_ambient, sp_heat_a
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: eval_mass_exchange_entrainment_explicit
    PUBLIC :: eval_mass_exchange_entrainment_semi_implicit
    PUBLIC :: eval_mass_exchange_entrainment_implicit
    PUBLIC :: solve_mass_exchange_entrainment_analytic
    PUBLIC :: eval_air_entrainment_rate
        ! Four-entry physical treatment contract; only EXPLICIT is supported.

CONTAINS

        !> @brief Evaluate explicit ambient-air entrainment.
        !> @details Atmospheric entrainment incorporates ambient air into the exposed flow.
        !> The Richardson-dependent volume flux carries ambient sensible heat and
        !> no prescribed horizontal momentum. Exposure is selected by the coordinator.
        !> @param[in] state Local real physical state.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
        !> @param[in] mass_config Immutable layer entrainment configuration.
    SUBROUTINE eval_mass_exchange_entrainment_explicit(mass_config,state,r)

            !> Immutable layer entrainment configuration.
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            CALL reset_mass_exchange_rates(r)

            ! Convert entrained ambient-air volume to mixture mass at ambient density.
            r%mixture_mass_rate=rho_a_amb*eval_entrainment_volume_kernel(mass_config,state%h,state%Ri, &
                state%mod_vel_tot_sq)
            ! Add the sensible heat carried by atmospheric air at ambient temperature.
            r%energy_rate=T_ambient*sp_heat_a*r%mixture_mass_rate
    END SUBROUTINE eval_mass_exchange_entrainment_explicit

        !> @brief Reject unsupported semi-implicit treatment for entrainment.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_entrainment_semi_implicit(state,r)

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('entrainment: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_entrainment_semi_implicit

        !> @brief Reject unsupported implicit treatment for ambient-air entrainment.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_entrainment_implicit(state,r)

            !> Local real physical state.
            TYPE(physical_state_complex), INTENT(IN) :: state

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('entrainment: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_entrainment_implicit

        !> @brief Reject unsupported analytic treatment for ambient-air entrainment.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE solve_mass_exchange_entrainment_analytic(state,r)

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('entrainment: unsupported physical treatment')
    END SUBROUTINE solve_mass_exchange_entrainment_analytic

        !> @brief Switch air entrainment off in dry or non-buoyant conditions.
        !> @details The empirical atmospheric entrainment law applies to enabled wet flows
        !> with positive Richardson number. It is not extended to nonpositive Ri.
        !> @param[in] r_h Mobile flow thickness [m].
        !> @param[in] r_Ri Mixture Richardson number [dimensionless].
        !> @param[in] mod_vel_tot_sq Squared slope-corrected speed [m2/s2].
        !> @return Ambient-air volume flux per unit area [m/s].
        !> @param[in] mass_config Immutable layer entrainment configuration.
        REAL(wp) FUNCTION eval_entrainment_volume_kernel(mass_config,r_h, r_Ri, mod_vel_tot_sq)

            !> Immutable layer entrainment configuration.
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            !> Mobile flow thickness [m].
            REAL(wp), INTENT(IN) :: r_h

            !> Mixture Richardson number [dimensionless].
            REAL(wp), INTENT(IN) :: r_Ri

            !> Squared slope-corrected speed [m2/s2].
            REAL(wp), INTENT(IN) :: mod_vel_tot_sq

            ! Require an enabled closure, positive depth and positive Richardson number.
            IF ( mass_config%entrainment%flag .AND.  ( r_h .GT. 0.0_wp ) .AND. &
                        ( r_Ri .GT. 0.0_wp ) ) THEN

                    eval_entrainment_volume_kernel = eval_air_entrainment_rate(r_Ri, mod_vel_tot_sq)

            ELSE

                    ! Outside the closure's activation conditions, return no atmospheric source.
                    eval_entrainment_volume_kernel = 0.0_wp

            END IF

    END FUNCTION eval_entrainment_volume_kernel

        !> @brief Evaluate the Richardson-number-dependent ambient-air entrainment law.
        !> @details Evaluate E=0.075/sqrt(1+718*Ri**2.4) and multiply by the supplied
        !> total speed magnitude. Return entrained volume per area and time [m/s].
        !> The caller ensures a positive Richardson number and nonnegative speed squared.
        !> @param[in] richardson_number Richardson number controlling entrainment [dimensionless].
        !> @param[in] speed_squared Squared three-dimensional flow speed [m2/s2].
        !> @return Ambient-air volume flux per unit area [m/s].
    PURE FUNCTION eval_air_entrainment_rate(richardson_number, speed_squared)                                      &
                    RESULT(entrainment_rate)

            !> Richardson number controlling entrainment [dimensionless].
            REAL(wp), INTENT(IN) :: richardson_number

            !> Squared three-dimensional flow speed [m2/s2].
            REAL(wp), INTENT(IN) :: speed_squared

            !> Dimensionless Richardson-dependent entrainment coefficient [-].
            REAL(wp) :: entrainment_coefficient

            !> Ambient air volume flux per unit horizontal area [m/s].
            REAL(wp) :: entrainment_rate

            ! The empirical coefficient decreases as the Richardson number increases,
            ! representing suppression of entrainment by density stratification.
            entrainment_coefficient = 0.075_wp / SQRT(1.0_wp + 718.0_wp *                                              &
                        richardson_number**2.4_wp)
            ! Convert the dimensionless coefficient into a volume flux using flow speed.
            entrainment_rate = entrainment_coefficient * SQRT(speed_squared)

    END FUNCTION eval_air_entrainment_rate

END MODULE mass_exchange_entrainment_2d
