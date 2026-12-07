!> @file mass_exchange_erosion_2d.f90
!> @brief Empirical erosion of the shared granular substrate.
!> @details Converts capped class-wise erodible volumes and their pore carrier
!> into mobile mass and sensible heat sources, and a negative bed rate.

!> @brief Evaluate erosion process contributions to mass, energy and bed evolution.
!> @details Explicit treatment is supported; other treatment interfaces reject
!> unsupported configurations. Shared resource budgets belong to the coordinator.
MODULE mass_exchange_erosion_2d
    USE parameters_2d, ONLY : wp, n_solid, gas_flag,                                                          &
            mass_exchange_rates_type, reset_mass_exchange_rates
    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE constitutive_parameters_2d, ONLY : alphastot_min, rho_l, pres, sp_gas_const_a
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE solid_transport_parameters_2d, ONLY : rho_s, sp_heat_s
    USE substrate_parameters_2d, ONLY : substrate, erodible_fract
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: eval_mass_exchange_erosion_explicit
    PUBLIC :: eval_mass_exchange_erosion_semi_implicit
    PUBLIC :: eval_mass_exchange_erosion_implicit
    PUBLIC :: solve_mass_exchange_erosion_analytic
    PUBLIC :: eval_erosion_rates
        ! Four-entry physical treatment contract; only EXPLICIT is supported.

CONTAINS

        !> @brief Evaluate explicit erosion from erodible substrate.
        !> @details Erosion incorporates substrate solids and their pore carrier into the
        !> mobile layer. The transferred sensible heat uses substrate temperature,
        !> or mobile temperature for an erodible deposit. Bed lowering is derived
        !> from the removed solid volume and substrate porosity.
        !> @param[in] state Local real physical state.
        !> @param[in] erodible Available erodible solid inventory by species [m].
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
        !> @param[in] mass_config Immutable layer erosion parameters.
    SUBROUTINE eval_mass_exchange_erosion_explicit(mass_config,state,erodible,dt,r)

            !> Immutable layer erosion parameters.
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Available erodible solid inventory by species [m].
            REAL(wp), INTENT(IN) :: erodible(n_solid)

            !> Physical step duration [s]; must be positive where used as a divisor.
            REAL(wp), INTENT(IN) :: dt

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            !> Slope-corrected mobile flow speed used in the erosion closure [m/s].
            REAL(wp) :: mod_vel_tot

            !> Temperature assigned to eroded material [K].
            REAL(wp) :: T_bed

            !> Total mobile solid volume fraction [-].
            REAL(wp) :: alpha_s_tot

            !> Density of the substrate pore carrier [kg/m3].
            REAL(wp) :: rho_c_bed

            CALL reset_mass_exchange_rates(r)
            alpha_s_tot=SUM(state%alpha_s)
            ! The erosion closure is inactive below the minimum mobile solid fraction.
            IF (alpha_s_tot<=alphastot_min) RETURN
            ! Use the ambient-air EOS at ground temperature for substrate pore gas;
            ! for liquid carrier, use the prescribed constant liquid density.
            IF (gas_flag) THEN
                rho_c_bed=pres/(sp_gas_const_a*substrate%T_ground)
            ELSE
                rho_c_bed=rho_l
            END IF
            mod_vel_tot=state%mod_vel_tot

            ! Erodible inventory limits species withdrawal before constructing mass and bed terms.
            CALL eval_erosion_volume_kernel(mass_config,state%h,mod_vel_tot,alpha_s_tot,erodible,dt, &
                r%solid_erosion_rate, &
                r%carrier_erosion_rate)
            ! Convert accepted class-wise solid and companion carrier volumes to mass.
            r%solid_mass_rate=rho_s*r%solid_erosion_rate
            r%mixture_mass_rate=SUM(r%solid_mass_rate)+rho_c_bed*r%carrier_erosion_rate
            ! Assign the heat content of eroded material according to the substrate policy.
            T_bed=substrate%T_ground
            IF (substrate%erodible_deposit_flag) T_bed=state%T
            r%energy_rate=T_bed*(SUM(sp_heat_s*r%solid_mass_rate)+                                     &
                        rho_c_bed*state%cp_c*r%carrier_erosion_rate)
            ! Recover bulk bed lowering from accepted solid removal and substrate porosity.
            r%dB_dt=-SUM(r%solid_erosion_rate)/(1.0_wp-substrate%erodible_porosity)
    END SUBROUTINE eval_mass_exchange_erosion_explicit

        !> @brief Reject unsupported semi-implicit treatment for erosion.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in] erodible Available erodible solid inventory by species [m].
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_erosion_semi_implicit(state,erodible,dt,r)

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Available erodible solid inventory by species [m].
            REAL(wp), INTENT(IN) :: erodible(n_solid)

            !> Physical step duration [s]; must be positive where used as a divisor.
            REAL(wp), INTENT(IN) :: dt

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('erosion: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_erosion_semi_implicit

        !> @brief Reject unsupported implicit treatment for erosion from erodible substrate.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in] erodible Available erodible solid inventory by species [m].
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_erosion_implicit(state,erodible,dt,r)

            !> Local real physical state.
            TYPE(physical_state_complex), INTENT(IN) :: state

            !> Available erodible solid inventory by species [m].
            REAL(wp), INTENT(IN) :: erodible(n_solid)

            !> Physical step duration [s]; must be positive where used as a divisor.
            REAL(wp), INTENT(IN) :: dt

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('erosion: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_erosion_implicit

        !> @brief Reject unsupported analytic treatment for erosion from erodible substrate.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in] erodible Available erodible solid inventory by species [m].
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE solve_mass_exchange_erosion_analytic(state,erodible,dt,r)

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Available erodible solid inventory by species [m].
            REAL(wp), INTENT(IN) :: erodible(n_solid)

            !> Physical step duration [s]; must be positive where used as a divisor.
            REAL(wp), INTENT(IN) :: dt

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('erosion: unsupported physical treatment')
    END SUBROUTINE solve_mass_exchange_erosion_analytic

        !> @brief Compute erosion volumes under the finite erodible-bed inventory constraint.
        !> @details Use the configured positive erosion coefficient and canonical substrate
        !> porosity and class fractions. The pure kernel caps each class by the
        !> available solid-equivalent bed depth; a disabled coefficient gives zero.
        !> @param[in] h Mobile flow thickness [m].
        !> @param[in] mod_vel_tot Slope-corrected flow speed [m/s].
        !> @param[in] alpha_s_tot Total solid volume fraction.
        !> @param[in] inventory Available erodible solid inventory by species [m].
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[out] solid_erosion_rate Solid erosion volume fluxes by species [m/s].
        !> @param[out] carrier_erosion_rate Companion carrier erosion volume flux [m/s].
        !> @param[in] mass_config Immutable layer erosion parameters.
    SUBROUTINE eval_erosion_volume_kernel(mass_config,h,mod_vel_tot,alpha_s_tot,inventory,                             &
            dt,solid_erosion_rate,                                                                                     &
            carrier_erosion_rate)

            !> Immutable layer erosion parameters.
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            !> Mobile flow thickness [m].
            REAL(wp), INTENT(IN) :: h

            !> Slope-corrected flow speed [m/s].
            REAL(wp), INTENT(IN) :: mod_vel_tot

            !> Total solid volume fraction.
            REAL(wp), INTENT(IN) :: alpha_s_tot

            !> Available erodible solid inventory by species [m].
            REAL(wp), INTENT(IN) :: inventory(n_solid)

            !> Physical step duration [s]; must be positive where used as a divisor.
            REAL(wp), INTENT(IN) :: dt

            !> Solid erosion volume fluxes by species [m/s].
            REAL(wp), INTENT(OUT) :: solid_erosion_rate(n_solid)

            !> Companion carrier erosion volume flux [m/s].
            REAL(wp), INTENT(OUT) :: carrier_erosion_rate

            ! A positive coefficient activates the empirical erosion law.
            IF (mass_config%erosion%coefficient .GT. 0.0_wp) THEN
                    CALL eval_erosion_rates(h,mod_vel_tot,alpha_s_tot,mass_config%erosion%coefficient,                 &
                        substrate%erodible_porosity, &
                        erodible_fract(1:n_solid), inventory(1:n_solid), dt, solid_erosion_rate(1:n_solid),            &
                        carrier_erosion_rate)

            ELSE

                    solid_erosion_rate = 0.0_wp
                    carrier_erosion_rate = 0.0_wp

            END IF

    END SUBROUTINE eval_erosion_volume_kernel

        !> @brief Apply the empirical erosion flux and cap solid removal by available bed material.
        !> @details Compute bulk erosion speed k*U*h*(1-alpha), then split its solid
        !> part by the configured bed class fractions. Clamp each class to [0,
        !> class_inventory/dt]. Reconstruct the associated carrier volume from
        !> accepted solid volume and porosity. Requires dt>0 and porosity<1.
        !> @param[in] h Mobile flow thickness [m].
        !> @param[in] mod_vel_tot Flow speed used by the erosion closure [m/s].
        !> @param[in] alpha_s_tot Total solid volume fraction.
        !> @param[in] erosion_coefficient Empirical coefficient in the erosion closure.
        !> @param[in] erodible_porosity Porosity of the erodible substrate [dimensionless].
        !> @param[in] erodible_fraction Species composition of the erodible bed [dimensionless].
        !> @param[in] inventory Available substrate inventory by species [m].
        !> @param[in] dt Physical time-step duration [s].
        !> @param[out] solid_erosion_rate Capped solid erosion volume fluxes by species [m/s].
        !> @param[out] carrier_erosion_rate Companion carrier erosion volume flux [m/s].
    PURE SUBROUTINE eval_erosion_rates(h, mod_vel_tot, alpha_s_tot,                                                    &
                    erosion_coefficient, erodible_porosity, erodible_fraction,                                         &
                    inventory, dt, solid_erosion_rate,                                                                 &
                    carrier_erosion_rate)

            !> Mobile flow thickness [m].
            REAL(wp), INTENT(IN) :: h

            !> Flow speed used by the erosion closure [m/s].
            REAL(wp), INTENT(IN) :: mod_vel_tot

            !> Total solid volume fraction.
            REAL(wp), INTENT(IN) :: alpha_s_tot

            !> Empirical coefficient in the erosion closure.
            REAL(wp), INTENT(IN) :: erosion_coefficient

            !> Porosity of the erodible substrate [dimensionless].
            REAL(wp), INTENT(IN) :: erodible_porosity

            !> Species composition of the erodible bed [dimensionless].
            REAL(wp), INTENT(IN) :: erodible_fraction(:)

            !> Available substrate inventory by species [m].
            REAL(wp), INTENT(IN) :: inventory(:)

            !> Physical time-step duration [s].
            REAL(wp), INTENT(IN) :: dt

            !> Capped solid erosion volume fluxes by species [m/s].
            REAL(wp), INTENT(OUT) :: solid_erosion_rate(:)

            !> Companion carrier erosion volume flux [m/s].
            REAL(wp), INTENT(OUT) :: carrier_erosion_rate

            !> Bulk substrate erosion thickness rate including pore volume [m/s].
            REAL(wp) :: bulk_erosion_rate

            !> Solid-only substrate erosion thickness rate [m/s].
            REAL(wp) :: solid_erosion_rate_tot

            ! The empirical bulk erosion rate scales with flow depth, speed and carrier fraction.
            ! Partition the solid part according to the prescribed substrate composition.
            IF (erosion_coefficient .GT. 0.0_wp) THEN
                    bulk_erosion_rate = erosion_coefficient * mod_vel_tot * h *                                        &
                                (1.0_wp - alpha_s_tot)
                    solid_erosion_rate_tot = bulk_erosion_rate * (1.0_wp - erodible_porosity)
                    solid_erosion_rate = erodible_fraction * solid_erosion_rate_tot

            ELSE

                    solid_erosion_rate = 0.0_wp

            END IF

            ! Restrict each species independently to its remaining bed inventory.
            solid_erosion_rate = MAX(0.0_wp, MIN(solid_erosion_rate,                                                   &
                        inventory / dt))
            ! Recompute bulk and pore-carrier removal from the accepted solid fluxes,
            ! not the original uncapped erosion proposal.
            solid_erosion_rate_tot = SUM(solid_erosion_rate)
            bulk_erosion_rate = solid_erosion_rate_tot / (1.0_wp - erodible_porosity)
            carrier_erosion_rate = bulk_erosion_rate * erodible_porosity

    END SUBROUTINE eval_erosion_rates

END MODULE mass_exchange_erosion_2d
