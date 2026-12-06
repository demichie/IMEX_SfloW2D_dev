!> @file mass_exchange_deposition_2d.f90
!> @brief Particle terminal settling and mobile-to-substrate deposition.
!> @details Uses carrier transport properties, a converged drag balance and
!> class-wise volume limits. Associated pore-carrier withdrawal is handled
!> with the same accepted solid transfer by the mass-exchange coordinator.

!> @brief Evaluate deposition process contributions to mass, energy and bed evolution.
!> @details Explicit treatment is supported; other treatment interfaces reject
!> unsupported configurations. Shared resource budgets belong to the coordinator.
MODULE mass_exchange_deposition_2d
    USE parameters_2d, ONLY : wp, n_solid, n_add_gas, gas_flag, sutherland_flag,                                       &
            mass_exchange_rates_type, reset_mass_exchange_rates
    USE constitutive_parameters_2d, ONLY : alphastot_min, kin_visc_c, grav
    USE solid_transport_parameters_2d, ONLY : rho_s, sp_heat_s, diam_s
    USE substrate_parameters_2d, ONLY : coeff_porosity

    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE gas_transport_2d, ONLY : carrier_kinematic_viscosity
    USE rheology_lahar_2d, ONLY : eval_lahar_fluid_viscosity
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type

    IMPLICIT NONE
    PRIVATE

    PUBLIC :: eval_mass_exchange_deposition_explicit
    PUBLIC :: eval_mass_exchange_deposition_semi_implicit
    PUBLIC :: eval_mass_exchange_deposition_implicit
    PUBLIC :: solve_mass_exchange_deposition_analytic
    PUBLIC :: settling_velocity
    PUBLIC :: eval_settling_fluid_properties
    PUBLIC :: eval_deposition_volume_kernel
    PUBLIC :: eval_solid_deposition_rate
    PUBLIC :: eval_lahar_deposition_rate
    PUBLIC :: eval_hindered_settling_deposition_rate
        ! Four-entry physical treatment contract; only EXPLICIT is supported.

    !> @brief Terminal speed in REAL and first-order COMPLEX arithmetic.
    INTERFACE settling_velocity
        MODULE PROCEDURE settling_velocity_real,settling_velocity_complex
    END INTERFACE settling_velocity

CONTAINS

        !> @brief Evaluate explicit sediment settling and deposition.
        !> @details Skip negligible solids, recover the gas mass fraction if applicable,
        !> and evaluate each class deposition speed. Withdraw pore carrier using
        !> the substrate porosity ratio. Remove solid and carrier mass, sensible
        !> heat at mobile temperature, and gas species in carrier proportions.
        !> Return the total bulk bed growth rate; shared resource limiting follows.
        !> @param[in] config Layer rheology closure.
        !> @param[in] mass_config Layer mass-exchange closure.
        !> @param[in] state Local real physical state.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_deposition_explicit(config,mass_config,state,dt,r)
            TYPE(rheology_config_type), INTENT(IN) :: config
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            TYPE(physical_state_real), INTENT(IN) :: state
            REAL(wp), INTENT(IN) :: dt
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r
            REAL(wp) :: alpha
            REAL(wp) :: gas_phase_mass_fraction

            CALL reset_mass_exchange_rates(r)
            alpha=SUM(state%alphas)
            IF (alpha<=alphastot_min) RETURN
            gas_phase_mass_fraction=0.0_wp

            IF (gas_flag) THEN
                gas_phase_mass_fraction=1.0_wp-SUM(state%xs)
                gas_phase_mass_fraction=MAX(0.0_wp,gas_phase_mass_fraction)

            END IF

            ! Evaluate settling before producing the conservative species, energy and bed terms.
            CALL eval_deposition_volume_kernel(config,mass_config,state%h,state%T,state%alphas,alpha, &
                state%rho_m,state%rho_c,gas_phase_mass_fraction,state%xg,dt,r%solid_deposition_rate)
            r%carrier_deposition_rate=coeff_porosity*SUM(r%solid_deposition_rate)
            r%solid_mass_rate=-rho_s*r%solid_deposition_rate
            r%mixture_mass_rate=SUM(r%solid_mass_rate)-state%rho_c*r%carrier_deposition_rate
            r%energy_rate=state%T*(SUM(sp_heat_s*r%solid_mass_rate)-                                                   &
                        state%rho_c*state%cp_c*r%carrier_deposition_rate)
            IF (gas_flag .AND. n_add_gas>0 .AND. gas_phase_mass_fraction>0.0_wp)                                       &
                        r%add_gas_mass_rate= -state%rho_c*r%carrier_deposition_rate*                                   &
                        state%xg/gas_phase_mass_fraction
            r%dB_dt=SUM(r%solid_deposition_rate)+r%carrier_deposition_rate
    END SUBROUTINE eval_mass_exchange_deposition_explicit

        !> @brief Reject unsupported semi-implicit treatment for deposition.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_deposition_semi_implicit(state,dt,r)

            TYPE(physical_state_real), INTENT(IN) :: state
            REAL(wp), INTENT(IN) :: dt
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('deposition: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_deposition_semi_implicit

        !> @brief Reject unsupported implicit treatment for sediment settling and deposition.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_deposition_implicit(state,dt,r)

            TYPE(physical_state_complex), INTENT(IN) :: state
            REAL(wp), INTENT(IN) :: dt
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('deposition: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_deposition_implicit

        !> @brief Reject unsupported analytic treatment for sediment settling and deposition.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE solve_mass_exchange_deposition_analytic(state,dt,r)

            TYPE(physical_state_real), INTENT(IN) :: state
            REAL(wp), INTENT(IN) :: dt
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('deposition: unsupported physical treatment')
    END SUBROUTINE solve_mass_exchange_deposition_analytic

        !> @brief Compute per-species settling and choose carrier-fluid properties.
        !> @details Select the configured settling flag or the caller's explicit override.
        !> Evaluate variable gas viscosity if requested, then choose the effective
        !> settling fluid properties. Compute terminal velocity for every present
        !> solid class and apply lahar or hindered-settling deposition. The current
        !> hindrance parameters are alpha_max=0.6 and exponent=4.65. Reject negative
        !> volume rates; no bed update occurs here.
        !> @param[in] config Layer rheology closure.
        !> @param[in] mass_config Layer mass-exchange closure.
        !> @param[in] flow_depth Mobile flow thickness [m].
        !> @param[in] temperature Local flow temperature [K].
        !> @param[in] solid_fractions Solid volume fractions by species.
        !> @param[in] total_solid_fraction Total solid volume fraction.
        !> @param[in] mixture_density Mixture density [kg/m3].
        !> @param[in] carrier_density Carrier density [kg/m3].
        !> @param[in] gas_mass_fraction Total gas mass fraction of the bulk mixture.
        !> @param[in] additional_mass_fraction Additional-gas mass fractions of the bulk mixture.
        !> @param[in] time_step Physical step duration [s]; must be positive where used as a divisor.
        !> @param[out] deposition_rate Solid deposition thickness flux for each species [m/s].
        !> @param[in] enable_settling Optional interlayer override: the same physical law
        !>          is evaluated without enabling external deposition in the donor layer.
    SUBROUTINE eval_deposition_volume_kernel(config,mass_config,flow_depth,temperature,solid_fractions,                &
            total_solid_fraction,mixture_density,carrier_density,gas_mass_fraction,additional_mass_fraction,           &
            time_step,deposition_rate,enable_settling)
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config
        REAL(wp), INTENT(IN) :: flow_depth,temperature,solid_fractions(n_solid),total_solid_fraction
        REAL(wp), INTENT(IN) :: mixture_density,carrier_density,time_step
        REAL(wp), INTENT(IN) :: gas_mass_fraction,additional_mass_fraction(:)
        REAL(wp), INTENT(OUT) :: deposition_rate(n_solid)
        LOGICAL, INTENT(IN), OPTIONAL :: enable_settling
        LOGICAL :: enabled
        REAL(wp) :: alpha_max,hind_exp,kin_visc_c_local
        REAL(wp) :: rhoc,inv_kin_visc,settling_vel
        INTEGER :: i_solid

        alpha_max = 0.6_wp
        hind_exp = 4.65_wp
        kin_visc_c_local = kin_visc_c
        deposition_rate = 0.0_wp
        enabled=mass_config%deposition%settling_flag
        IF (PRESENT(enable_settling)) enabled=enable_settling
        IF (.NOT.enabled) RETURN

        ! Use the same gas composition and density as the local physical state.
        IF (gas_flag .AND. sutherland_flag) THEN
            kin_visc_c_local=carrier_kinematic_viscosity(temperature,carrier_density,                                  &
                gas_mass_fraction,additional_mass_fraction)
        END IF

        CALL eval_settling_fluid_properties(config,temperature,total_solid_fraction,mixture_density,                   &
            carrier_density,kin_visc_c_local,rhoc,inv_kin_visc)

        ! Each present species has its own terminal speed and donor inventory cap.
        DO i_solid=1,n_solid
            IF (solid_fractions(i_solid)>0.0_wp .AND. enabled) THEN
                settling_vel=settling_velocity(mass_config,diam_s(i_solid),rho_s(i_solid),rhoc,inv_kin_visc)
                deposition_rate(i_solid)=eval_solid_deposition_rate(config%rheology_model,                             &
                    solid_fractions(i_solid),settling_vel,flow_depth,time_step,total_solid_fraction,alpha_max,hind_exp)

                IF (deposition_rate(i_solid)<0.0_wp) THEN
                    CALL fatal_error('negative solid deposition rate')
                END IF
            END IF
        END DO

    END SUBROUTINE eval_deposition_volume_kernel

    !> @brief Evaluate the terminal settling speed with continuous high-Re drag.
    !> @details Schiller-Naumann (with the optional collective correction)
    !>          is retained up to the physical particle Reynolds number 1000.
    !>          Beyond that point C_D is held at C_D(1000), continuously.
    !>          This is a constitutive choice; it replaces the former
    !>          discontinuous shortcut C_D=1 at the *initial* Reynolds.
    !> Solve Re**2*C_D(Re)=Re_initial**2 with bracketed Newton on [0,1000].
    !> Seed with the Stokes/inertial asymptotes and use bisection if a Newton
    !> proposal leaves the bracket. The relative balance tolerance is 1e-11;
    !> failure after 64 iterations is fatal. The optional logarithmic response
    !> is derived from the converged drag slope for the COMPLEX continuation.
    !> @param[in] mass_config Layer deposition drag closure.
    !> @param[in] particle_diameter Solid particle diameter [m].
    !> @param[in] solid_density Solid particle density [kg/m3].
    !> @param[in] carrier_density Carrier density [kg/m3].
    !> @param[in] inverse_kinematic_viscosity Inverse carrier kinematic viscosity [s/m2].
    !> @param[out] reynolds_response Optional logarithmic response d ln(Re)/d ln(Re0**2).
    !> @return Nonnegative solid settling velocity [m/s].
    REAL(wp) FUNCTION settling_velocity_real(mass_config,particle_diameter, solid_density, carrier_density,            &
        inverse_kinematic_viscosity,reynolds_response) RESULT(velocity)

        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config
        REAL(wp), INTENT(IN) :: particle_diameter, solid_density, carrier_density, inverse_kinematic_viscosity
        REAL(wp), INTENT(OUT), OPTIONAL :: reynolds_response
        REAL(wp), PARAMETER :: transition_re=1000.0_wp
        REAL(wp), PARAMETER :: solver_tolerance=1.0E-11_wp
        REAL(wp), PARAMETER :: stokes_inertial_crossover=(24.0_wp/3.6_wp)**(1.0_wp/0.687_wp)
        REAL(wp) :: drag_transition, initial_re, initial_re_squared
        REAL(wp) :: const_part, reynolds, lower_re, upper_re
        REAL(wp) :: residual, derivative, candidate, reynolds_squared
        INTEGER :: iteration

        IF (PRESENT(reynolds_response)) reynolds_response=0.0_wp

        IF (solid_density <= carrier_density) THEN
            velocity=0.0_wp
            RETURN
        END IF

        const_part=SQRT((4.0_wp/3.0_wp)*(solid_density/carrier_density-1.0_wp)*particle_diameter*grav)
        initial_re=particle_diameter*const_part*inverse_kinematic_viscosity
        IF (initial_re<=0.0_wp) THEN
            velocity=0.0_wp
            RETURN
        END IF

        ! C_D(Re) is Schiller-Naumann, optionally including collective
        ! drag, through the physical Reynolds number Re=1000.
        ! Above that point C_D stays constant at its transition value.
        drag_transition=24.0_wp*(1.0_wp+0.15_wp*transition_re**0.687_wp)/transition_re
        IF (mass_config%deposition%collective_settling_flag) drag_transition=drag_transition+                          &
            mass_config%deposition%A_drag*(LOG(transition_re)-mass_config%deposition%B_drag)
        IF (drag_transition<=0.0_wp) CALL fatal_error('settling: nonpositive drag at Re=1000')

        ! Re^2*C_D(Re)=Re0^2: compare the Reynolds of the solution,
        ! not the original C_D=1 estimate. The upper branch is explicit.
        IF (initial_re>=transition_re*SQRT(drag_transition)) THEN
            velocity=const_part/SQRT(drag_transition)
            IF (PRESENT(reynolds_response)) reynolds_response=0.5_wp
            RETURN
        END IF

        ! Solve F(Re)=Re^2*C_D(Re)-Re0^2=0 on [0,1000].
        ! In this interval F(0)<0 and F(1000)>0. Schiller-Naumann
        ! has a unique root; the collective term is evaluated using its
        ! original logarithmic correction without approximating drag.
        initial_re_squared=initial_re*initial_re
        lower_re=0.0_wp
        upper_re=transition_re

        ! The Stokes estimate is the smaller asymptote below their analytic
        ! crossover. Only evaluate the fractional power above that point.
        ! Safeguarding below still brackets the root for collective drag.
        reynolds=MIN(transition_re,initial_re_squared/24.0_wp)

        IF (reynolds>stokes_inertial_crossover) THEN
            reynolds=MIN(reynolds,(initial_re_squared/3.6_wp)**(1.0_wp/1.687_wp))
        END IF

        reynolds=MAX(reynolds,TINY(reynolds))

        ! Safeguarded Newton: use the exact derivative of Re^2*C_D(Re),
        ! reject nonphysical or out-of-bracket Newton steps, and bisect
        ! when necessary. The rate and all updates remain strictly local.
        ! Solve the physical Reynolds-number balance inside a safeguarded bracket.
        DO iteration=1,64
            reynolds_squared=reynolds*reynolds
            residual=24.0_wp*reynolds*(1.0_wp+0.15_wp*reynolds**0.687_wp)                                              &
                -initial_re_squared
            derivative=24.0_wp+6.0732_wp*reynolds**0.687_wp
            IF (mass_config%deposition%collective_settling_flag) THEN
                residual=residual+mass_config%deposition%A_drag*reynolds_squared*                                      &
                    (LOG(reynolds)-mass_config%deposition%B_drag)
                derivative=derivative+mass_config%deposition%A_drag*reynolds*                                          &
                    (2.0_wp*(LOG(reynolds)-mass_config%deposition%B_drag)+1.0_wp)
            END IF
            IF (ABS(residual)<=solver_tolerance*initial_re_squared) EXIT
            IF (residual>0.0_wp) THEN
                upper_re=reynolds
            ELSE
                lower_re=reynolds
            END IF
            candidate=0.5_wp*(lower_re+upper_re)
            IF (derivative>0.0_wp) THEN
                ! Newton is accepted only when it preserves the bracket.
                ! This also avoids division by a nonpositive derivative.
                IF (reynolds-residual/derivative>lower_re .AND.                                                        &
                    reynolds-residual/derivative<upper_re) candidate=reynolds-residual/derivative
            END IF
            reynolds=candidate
        END DO
        IF (iteration>64) CALL fatal_error('settling: safeguarded Newton did not converge')

        velocity=reynolds/(particle_diameter*inverse_kinematic_viscosity)

        IF (PRESENT(reynolds_response)) THEN
            IF (derivative<=0.0_wp) CALL fatal_error('settling: nonpositive drag slope at root')
            reynolds_response=initial_re_squared/(reynolds*derivative)
        END IF
    END FUNCTION settling_velocity_real

    !> @brief First-order complex-step continuation of the converged terminal-speed law.
    !> @details Intended for infinitesimal imaginary perturbations, not finite complex states.
    !>          Differentiate the force balance using the REAL root and its existing drag slope.
    !>          At a nonsmooth branch boundary use the branch selected by the real state;
    !>          no two-sided derivative is asserted at neutral buoyancy or Re=1000.
    !> @param[in] mass_config Layer deposition drag closure.
    !> @param[in] particle_diameter Solid particle diameter [m].
    !> @param[in] solid_density Solid particle density [kg/m3].
    !> @param[in] carrier_density Carrier density [kg/m3] with a small imaginary perturbation.
    !> @param[in] inverse_kinematic_viscosity Inverse viscosity [s/m2] with a small imaginary perturbation.
    !> @return Real terminal speed and first-order imaginary response [m/s].
    COMPLEX(wp) FUNCTION settling_velocity_complex(mass_config,particle_diameter,solid_density,carrier_density,        &
            inverse_kinematic_viscosity) RESULT(velocity)
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config
        REAL(wp), INTENT(IN) :: particle_diameter,solid_density
        COMPLEX(wp), INTENT(IN) :: carrier_density,inverse_kinematic_viscosity
        REAL(wp) :: rho,inv_nu,ws,response,perturbation

        rho=REAL(carrier_density,wp)
        inv_nu=REAL(inverse_kinematic_viscosity,wp)
        ws=settling_velocity_real(mass_config,particle_diameter,solid_density,rho,inv_nu,response)
        velocity=CMPLX(ws,0.0_wp,wp)
        IF (ws==0.0_wp) RETURN

        perturbation=(2.0_wp*response-1.0_wp)*AIMAG(inverse_kinematic_viscosity)/inv_nu                                &
            -response*(solid_density/(solid_density-rho))*(AIMAG(carrier_density)/rho)
        velocity=CMPLX(ws,ws*perturbation,wp)
    END FUNCTION settling_velocity_complex

        !> @brief Select carrier density and inverse kinematic viscosity for settling.
        !> @details For lahar rheology use mixture density and the temperature/concentration
        !> dependent dynamic viscosity, so inverse kinematic viscosity is rho_m/mu.
        !> For other laws use the supplied carrier density and kinematic viscosity.
        !> @param[in] temperature Material temperature [K].
        !> @param[in] total_solid_fraction Total solid volume fraction.
        !> @param[in] mixture_density Mixture mass density [kg/m3].
        !> @param[in] carrier_density_fallback Carrier density from mixture properties [kg/m3].
        !> @param[in] kinematic_viscosity_fallback Default carrier kinematic viscosity [m2/s].
        !> @param[out] carrier_density Carrier density selected for the settling calculation
        !> [kg/m3].
        !> @param[out] inverse_kinematic_viscosity Inverse selected kinematic viscosity [s/m2].
    !> @param[in] config Physical configuration.
    SUBROUTINE eval_settling_fluid_properties(config, temperature, total_solid_fraction, mixture_density,              &
            carrier_density_fallback, kinematic_viscosity_fallback, carrier_density, inverse_kinematic_viscosity)
            TYPE(rheology_config_type), INTENT(IN) :: config

            REAL(wp), INTENT(IN) :: temperature, total_solid_fraction, mixture_density
            REAL(wp), INTENT(IN) :: carrier_density_fallback
            REAL(wp), INTENT(IN) :: kinematic_viscosity_fallback
            REAL(wp), INTENT(OUT) :: carrier_density, inverse_kinematic_viscosity
            REAL(wp) :: fluid_viscosity

            carrier_density = carrier_density_fallback

            IF (config%rheology_model .EQ. 'lahar') THEN
                    fluid_viscosity = eval_lahar_fluid_viscosity(config,                                               &
                        temperature,                                                                                   &
                                total_solid_fraction)
                    carrier_density = mixture_density
                    inverse_kinematic_viscosity = mixture_density / fluid_viscosity

            ELSE

                    inverse_kinematic_viscosity = 1.0_wp / kinematic_viscosity_fallback

            END IF

    END SUBROUTINE eval_settling_fluid_properties

        !> @brief Dispatch the selected solid settling/deposition closure.
        !> @details Select the direct inventory-limited flux for lahar; other model names
        !> use the concentration-dependent hindered flux. Output is a solid-equivalent
        !> volume rate per horizontal area [m/s].
        !> @param[in] model_name Canonical rheology closure identifier.
        !> @param[in] solid_fraction Volume fraction of the settling solid species.
        !> @param[in] settling_velocity Species terminal settling speed [m/s].
        !> @param[in] flow_depth Mobile flow thickness [m].
        !> @param[in] time_step Physical time-step duration [s].
        !> @param[in] total_solid_fraction Total solid volume fraction.
        !> @param[in] maximum_solid_fraction Packing concentration used by the hindrance closure.
        !> @param[in] hindered_settling_exponent Exponent controlling settling suppression at high
        !> concentration.
        !> @return Physical rate from the indicated constitutive closure.
    PURE FUNCTION eval_solid_deposition_rate(model_name, solid_fraction,                                               &
                    settling_velocity, flow_depth, time_step, total_solid_fraction,                                    &
                    maximum_solid_fraction, hindered_settling_exponent) RESULT(rate)

            CHARACTER(*), INTENT(IN) :: model_name
            REAL(wp), INTENT(IN) :: solid_fraction, settling_velocity
            REAL(wp), INTENT(IN) :: flow_depth, time_step, total_solid_fraction
            REAL(wp), INTENT(IN) :: maximum_solid_fraction, hindered_settling_exponent
            REAL(wp) :: rate

            IF (model_name .EQ. 'lahar') THEN
                    rate = eval_lahar_deposition_rate(solid_fraction, settling_velocity,                               &
                                flow_depth, time_step)

            ELSE

                    rate = eval_hindered_settling_deposition_rate(solid_fraction,                                      &
                                settling_velocity, flow_depth, time_step, total_solid_fraction,                        &
                                maximum_solid_fraction, hindered_settling_exponent)

            END IF

    END FUNCTION eval_solid_deposition_rate

        !> @brief Limit lahar settling flux by the mobile solid inventory per time step.
        !> @details Take the minimum of alpha_i*w_s and h*alpha_i/dt. The donor state is
        !> unchanged; this local cap requires positive dt.
        !> @param[in] solid_fraction Volume fraction of the settling solid species.
        !> @param[in] settling_velocity Species terminal settling speed [m/s].
        !> @param[in] flow_depth Mobile flow thickness [m].
        !> @param[in] time_step Physical time-step duration [s].
        !> @return Physical rate from the indicated constitutive closure.
    PURE FUNCTION eval_lahar_deposition_rate(solid_fraction, settling_velocity,                                        &
                    flow_depth, time_step) RESULT(deposition_rate)

            REAL(wp), INTENT(IN) :: solid_fraction, settling_velocity
            REAL(wp), INTENT(IN) :: flow_depth, time_step
            REAL(wp) :: deposition_rate

            deposition_rate = MIN(solid_fraction * settling_velocity,                                                  &
                        flow_depth * solid_fraction / time_step)

    END FUNCTION eval_lahar_deposition_rate

        !> @brief Apply concentration-dependent settling hindrance and inventory limiting.
        !> @details Multiply alpha_i*w_s by (1-min(1,alpha/alpha_max))**exponent,
        !> then cap by the available class inventory h*alpha_i/dt. Settling
        !> vanishes at or above the hindrance threshold. Requires positive dt.
        !> @param[in] solid_fraction Volume fraction of the settling solid species.
        !> @param[in] settling_velocity Species terminal settling speed [m/s].
        !> @param[in] flow_depth Mobile flow thickness [m].
        !> @param[in] time_step Physical time-step duration [s].
        !> @param[in] total_solid_fraction Total solid volume fraction.
        !> @param[in] maximum_solid_fraction Packing concentration used by the hindrance closure.
        !> @param[in] hindered_settling_exponent Exponent controlling settling suppression at high
        !> concentration.
        !> @return Physical rate from the indicated constitutive closure.
    PURE FUNCTION eval_hindered_settling_deposition_rate(solid_fraction,                                               &
                    settling_velocity, flow_depth, time_step, total_solid_fraction,                                    &
                    maximum_solid_fraction, hindered_settling_exponent) RESULT(rate)

            REAL(wp), INTENT(IN) :: solid_fraction, settling_velocity
            REAL(wp), INTENT(IN) :: flow_depth, time_step, total_solid_fraction
            REAL(wp), INTENT(IN) :: maximum_solid_fraction, hindered_settling_exponent
            REAL(wp) :: rate

            rate = solid_fraction * settling_velocity
            rate = rate * (1.0_wp - MIN(1.0_wp, total_solid_fraction /                                                 &
                        maximum_solid_fraction))**hindered_settling_exponent
            rate = MIN(rate, flow_depth * solid_fraction / time_step)

    END FUNCTION eval_hindered_settling_deposition_rate

END MODULE mass_exchange_deposition_2d
