!> @file mass_exchange_vaporization_2d.f90
!> @brief Steam production driven by accepted hot-solid deposition.
!> @details Evaluates the prescribed energy-limited steam source over water zones.
!> The coordinator supplies the already limited solid deposition rates.

!> @brief Evaluate vaporization process contributions to mass, energy and bed evolution.
!> @details Explicit treatment is supported; other treatment interfaces reject
!> unsupported configurations. Shared resource budgets belong to the coordinator.
MODULE mass_exchange_vaporization_2d
    USE parameters_2d, ONLY : wp, n_solid, n_add_gas, gas_flag,                              &
            mass_exchange_rates_type, reset_mass_exchange_rates
    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE constitutive_parameters_2d, ONLY : sp_heat_g
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE solid_transport_parameters_2d, ONLY : rho_s, sp_heat_s

    IMPLICIT NONE
    PRIVATE

    PUBLIC :: eval_vaporization_mass_rate, eval_vaporization_energy_rate
    !> Prescribed initial temperature of substrate water [K].
    REAL(wp), PARAMETER :: vaporization_liquid_temperature = 290.0_wp
    !> Prescribed water boiling temperature [K].
    REAL(wp), PARAMETER :: vaporization_boiling_temperature = 373.15_wp
    !> Latent heat required to vaporize water [J/kg].
    REAL(wp), PARAMETER :: vaporization_latent_heat = 2264705.0_wp
    !> Specific heat capacity of liquid water [J/(kg K)].
    REAL(wp), PARAMETER :: vaporization_liquid_heat_capacity = 4184.0_wp

    PUBLIC :: eval_mass_exchange_vaporization_explicit
    PUBLIC :: eval_mass_exchange_vaporization_semi_implicit
    PUBLIC :: eval_mass_exchange_vaporization_implicit
    PUBLIC :: solve_mass_exchange_vaporization_analytic
        ! Four-entry physical treatment contract; only EXPLICIT is supported.

CONTAINS

        !> @brief Evaluate explicit steam generation from deposited hot solids.
        !> @details Heat released by deposited hot solids can vaporize water in designated
        !> substrate zones. Produced steam enters the first additional-gas component
        !> at the prescribed boiling temperature. This source does not withdraw
        !> mobile liquid water; its energy budget uses the accepted deposition rates.
        !> @param[in] B_zone Substrate zone identifier controlling vaporization eligibility.
        !> @param[in] deposition Actual post-limiting solid deposition rates by species [m/s].
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
        !> @param[in] mass_config Immutable layer vaporization configuration.
        !> @param[in] state Local physical state.
    SUBROUTINE eval_mass_exchange_vaporization_explicit(mass_config,state,B_zone,deposition,r)

            !> Immutable layer vaporization configuration.
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            !> Local physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Substrate zone identifier controlling vaporization eligibility.
            INTEGER, INTENT(IN) :: B_zone

            !> Actual post-limiting solid deposition rates by species [m/s].
            REAL(wp), INTENT(IN) :: deposition(n_solid)

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            CALL reset_mass_exchange_rates(r)
            ! Steam is generated only for a gas carrier, an enabled closure and a water zone.
            IF (.NOT.(gas_flag .AND. mass_config%vaporization%liquid_vaporization_flag .AND. B_zone/=0)) RETURN
            ! The first additional gas equation must exist to receive the generated steam.
            IF (n_add_gas<1) CALL fatal_error('vaporization requires additional gas species')

            ! Use already-limited deposition: generated vapor must reflect deposited solids.
            r%mixture_mass_rate=eval_vaporization_mass_rate(state%T,rho_s,sp_heat_s,                                   &
                        deposition,mass_config%vaporization%gamma_steam)
            ! Assign all produced mass to the steam species and add its sensible heat.
            r%add_gas_mass_rate(1)=r%mixture_mass_rate
            r%energy_rate=eval_vaporization_energy_rate(r%mixture_mass_rate,sp_heat_g(1))
    END SUBROUTINE

        !> @brief Reject unsupported semi-implicit treatment for vaporization.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] B_zone Substrate zone identifier controlling vaporization eligibility.
        !> @param[in] deposition Actual post-limiting solid deposition rates by species [m/s].
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    !> @param[in] state Local physical state.
    SUBROUTINE eval_mass_exchange_vaporization_semi_implicit(state,B_zone,deposition,r)

            !> Local physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Substrate zone identifier controlling vaporization eligibility.
            INTEGER, INTENT(IN) :: B_zone

            !> Actual post-limiting solid deposition rates by species [m/s].
            REAL(wp), INTENT(IN) :: deposition(n_solid)

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('vaporization: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_vaporization_semi_implicit

        !> @brief Reject unsupported implicit treatment for steam generation from deposited hot
        !> solids.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] B_zone Substrate zone identifier controlling vaporization eligibility.
        !> @param[in] deposition Actual post-limiting solid deposition rates by species [m/s].
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    !> @param[in] state Local physical state.
    SUBROUTINE eval_mass_exchange_vaporization_implicit(state,B_zone,deposition,r)

            !> Local physical state.
            TYPE(physical_state_complex), INTENT(IN) :: state

            !> Substrate zone identifier controlling vaporization eligibility.
            INTEGER, INTENT(IN) :: B_zone

            !> Actual post-limiting solid deposition rates by species [m/s].
            REAL(wp), INTENT(IN) :: deposition(n_solid)

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('vaporization: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_vaporization_implicit

        !> @brief Reject unsupported analytic treatment for steam generation from deposited hot
        !> solids.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] B_zone Substrate zone identifier controlling vaporization eligibility.
        !> @param[in] deposition Actual post-limiting solid deposition rates by species [m/s].
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    !> @param[in] state Local physical state.
    SUBROUTINE solve_mass_exchange_vaporization_analytic(state,B_zone,deposition,r)

            !> Local physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Substrate zone identifier controlling vaporization eligibility.
            INTEGER, INTENT(IN) :: B_zone

            !> Actual post-limiting solid deposition rates by species [m/s].
            REAL(wp), INTENT(IN) :: deposition(n_solid)

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('vaporization: unsupported physical treatment')
    END SUBROUTINE solve_mass_exchange_vaporization_analytic

!> @brief Compute vapor mass production driven by hot deposited solids.
!> @details Use the fraction gamma_steam of the sensible heat released by deposited
!> solids above 373.15 K. Divide by the energy per kg required to heat water
!> from 290 K to boiling and vaporize it. Return mass per area and time;
!> no steam is produced below the boiling temperature.
!> @param[in] flow_temperature Temperature of flowing mixture [K].
!> @param[in] solid_density Solid density by class [kg/m3].
!> @param[in] solid_heat_capacity Specific heat capacity by solid class [J/(kg K)].
!> @param[in] deposition_rate Accepted solid deposition volume rate by class [m/s].
!> @param[in] steam_fraction Fraction of available deposited-solid heat used for steam production [-].
!> @return Vapor mass-production rate from the configured energy balance.
PURE FUNCTION eval_vaporization_mass_rate(flow_temperature, solid_density,                                             &
            solid_heat_capacity, deposition_rate, steam_fraction) RESULT(rate)

        !> Temperature of flowing mixture [K].
        REAL(wp), INTENT(IN) :: flow_temperature

        !> Solid density by class [kg/m3].
        REAL(wp), INTENT(IN) :: solid_density(:)

        !> Specific heat capacity by solid class [J/(kg K)].
        REAL(wp), INTENT(IN) :: solid_heat_capacity(:)

        !> Accepted solid deposition volume rate by class [m/s].
        REAL(wp), INTENT(IN) :: deposition_rate(:)

        !> Fraction of available deposited-solid heat used for steam production [-].
        REAL(wp), INTENT(IN) :: steam_fraction

        !> Steam production mass rate per unit area [kg/m2/s].
        REAL(wp) :: rate

        ! Only deposited-solid sensible heat above boiling is available.
        ! Divide its allocated fraction by the energy per unit mass needed to
        ! heat substrate water to boiling and vaporize it.
        rate = steam_fraction * MAX(0.0_wp, flow_temperature -                                                         &
            vaporization_boiling_temperature) *                                                                        &
            SUM(solid_density * solid_heat_capacity * deposition_rate) /                                               &
            (vaporization_liquid_heat_capacity *                                                                       &
            (vaporization_boiling_temperature -                                                                        &
            vaporization_liquid_temperature) + vaporization_latent_heat)

    END FUNCTION eval_vaporization_mass_rate

!> @brief Compute the sensible thermal contribution of produced vapor.
!> @details Multiply steam mass rate by the selected gas specific heat and the
!> fixed boiling temperature 373.15 K. Return sensible heat [W/m2],
!> not the latent heat used in the production budget.
!> @param[in] vapor_mass_rate Steam production mass rate per unit area [kg/m2/s].
!> @param[in] gas_heat_capacity Specific heat capacity of steam [J/(kg K)].
!> @return Sensible thermal source rate associated with vapor production.
PURE FUNCTION eval_vaporization_energy_rate(vapor_mass_rate,                                                           &
            gas_heat_capacity) RESULT(rate)

        !> Steam production mass rate per unit area [kg/m2/s].
        REAL(wp), INTENT(IN) :: vapor_mass_rate

        !> Specific heat capacity of steam [J/(kg K)].
        REAL(wp), INTENT(IN) :: gas_heat_capacity

        !> Sensible heat carried by produced steam per unit area [W/m2].
        REAL(wp) :: rate

        ! Add sensible heat of the generated steam, not the latent heat consumed
        ! in the production budget.
        rate = vapor_mass_rate * gas_heat_capacity *                                                                   &
            vaporization_boiling_temperature

    END FUNCTION eval_vaporization_energy_rate

END MODULE mass_exchange_vaporization_2d
