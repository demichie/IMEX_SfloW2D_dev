!> @file mass_exchange_lava_deposition_2d.f90
!> @brief Immobilization of mobile lava.
!> @details Converts a configured immobilization speed to conservative mobile sinks
!> and equal positive deposit mass-equivalent depth and sensible heat.
!> The thermal evolution of immobile material is a separate operation.

!> @brief Evaluate lava deposition process contributions to mass, energy and bed evolution.
!> @details Explicit treatment is supported; other treatment interfaces reject
!> unsupported configurations. Shared resource budgets belong to the coordinator.
MODULE mass_exchange_lava_deposition_2d
    USE parameters_2d, ONLY : wp, mass_exchange_rates_type, reset_mass_exchange_rates
    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_lava_2d, ONLY : lava_kinematic_viscosity
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE constitutive_parameters_2d, ONLY : rho_l, sp_heat_l
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type

    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_mass_exchange_lava_deposition_explicit
    PUBLIC :: eval_mass_exchange_lava_deposition_semi_implicit
    PUBLIC :: eval_mass_exchange_lava_deposition_implicit
    PUBLIC :: solve_mass_exchange_lava_deposition_analytic

CONTAINS

        !> @brief Evaluate explicit immobilization of mobile lava.
        !> @details Cap immobilization by mobile depth, remove mass at liquid density and
        !> sensible heat at the current temperature, and record the opposite heat
        !> and thickness increments in the lava deposit ledger. Bed growth equals
        !> the immobilized thickness rate.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
        !> @param[in] config Layer lava rheology configuration.
        !> @param[in] mass_config Layer mass-exchange configuration.
    !> @param[in] state Local physical state.
    SUBROUTINE eval_mass_exchange_lava_deposition_explicit(config,mass_config,state,dt,r)
            TYPE(rheology_config_type), INTENT(IN) :: config
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            TYPE(physical_state_real), INTENT(IN) :: state
            REAL(wp), INTENT(IN) :: dt
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            CALL reset_mass_exchange_rates(r)
            CALL eval_lava_deposition_volume_kernel(config,mass_config,state%h, state%T, dt, r%carrier_deposition_rate)
            r%mixture_mass_rate=-rho_l*r%carrier_deposition_rate
            r%energy_rate=sp_heat_l*state%T*r%mixture_mass_rate
            r%lava_deposit_energy_rate=-r%energy_rate
            r%lava_deposit_rate=r%carrier_deposition_rate
            r%dB_dt=r%carrier_deposition_rate
    END SUBROUTINE

        !> @brief Reject unsupported semi-implicit treatment for lava deposition.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    !> @param[in] state Local physical state.
    SUBROUTINE eval_mass_exchange_lava_deposition_semi_implicit(state,dt,r)

            TYPE(physical_state_real), INTENT(IN) :: state
            REAL(wp), INTENT(IN) :: dt
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('lava_deposition: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_lava_deposition_semi_implicit

        !> @brief Reject unsupported implicit treatment for immobilization of mobile lava.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    !> @param[in] state Local physical state.
    SUBROUTINE eval_mass_exchange_lava_deposition_implicit(state,dt,r)

            TYPE(physical_state_complex), INTENT(IN) :: state
            REAL(wp), INTENT(IN) :: dt
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('lava_deposition: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_lava_deposition_implicit

        !> @brief Reject unsupported analytic treatment for immobilization of mobile lava.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    !> @param[in] state Local physical state.
    SUBROUTINE solve_mass_exchange_lava_deposition_analytic(state,dt,r)

            TYPE(physical_state_real), INTENT(IN) :: state
            REAL(wp), INTENT(IN) :: dt
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('lava_deposition: unsupported physical treatment')
    END SUBROUTINE solve_mass_exchange_lava_deposition_analytic

        !> @brief Evaluate the configured temperature- or viscosity-dependent lava immobilization
        !> rate.
        !> @details Start with a nonnegative prescribed speed. For TEMPERATURE multiply by
        !> clamp((T_ref-T)/T_width,0,1); for VISCOSITY use min(1,(nu/nu_ref)**p)
        !> with nonnegative nu. CONSTANT retains the full rate. Model validation
        !> and positive scales are the input parser's responsibility.
        !> @param[in] temperature Material temperature [K].
        !> @param[in] mass_config Layer lava-deposition configuration.
        !> @param[in] viscosity Lava kinematic viscosity [m2/s].
        !> @return Physical rate from the indicated constitutive closure.
        PURE REAL(wp) FUNCTION eval_lava_deposition_rate(mass_config,temperature,viscosity) RESULT(rate)
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config
            REAL(wp), INTENT(IN) :: temperature,viscosity
            REAL(wp) :: factor

            factor=1.0_wp

            ! Temperature and viscosity choices modulate the prescribed immobilization flux.
            SELECT CASE(TRIM(mass_config%lava_deposition%model))

            CASE('TEMPERATURE')

                    factor=MIN(1.0_wp,MAX(0.0_wp,(mass_config%lava_deposition%temp_ref-temperature)/ &
                                mass_config%lava_deposition%temp_width))

            CASE('VISCOSITY')

                    factor=MIN(1.0_wp,(MAX(0.0_wp,viscosity)/mass_config%lava_deposition%visc_ref)** &
                                mass_config%lava_deposition%exponent)

            END SELECT

            rate=MAX(0.0_wp,mass_config%lava_deposition%rate)*factor
    END FUNCTION eval_lava_deposition_rate

        !> @brief Cap lava immobilization by the mobile layer depth available over the time step.
        !> @details Return zero for nonpositive depth and require positive dt otherwise.
        !> Evaluate the shared lava kinematic viscosity at the mobile temperature,
        !> then limit the selected immobilization speed by h/dt.
        !> @param[in] depth Mobile lava thickness [m].
        !> @param[in] temperature Material temperature [K].
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in] config Layer lava rheology configuration.
        !> @param[in] mass_config Layer mass-exchange configuration.
        !> @param[out] rate Requested immobilization thickness rate [m/s].
    SUBROUTINE eval_lava_deposition_volume_kernel(config,mass_config,depth,temperature,dt,rate)
            TYPE(rheology_config_type), INTENT(IN) :: config
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            REAL(wp), INTENT(IN) :: depth,temperature,dt
            REAL(wp), INTENT(OUT) :: rate

            rate=0.0_wp
            IF (depth<=0.0_wp) RETURN
            IF (dt<=0.0_wp) CALL fatal_error('lava deposition requires positive dt')
            rate=MIN(depth/dt,eval_lava_deposition_rate(mass_config,temperature, &
                        lava_kinematic_viscosity(config,temperature)))
    END SUBROUTINE eval_lava_deposition_volume_kernel

END MODULE mass_exchange_lava_deposition_2d
