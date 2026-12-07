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
        !> @details Basal deposition transfers settling particles and their companion pore carrier to the
        !> substrate. Removed mass carries sensible heat at the mobile temperature and additional gas
        !> species in carrier proportions. Bed growth includes solid and pore volumes. The coordinator
        !> enforces shared resource constraints.
        !> @param[in] config Layer rheology closure.
        !> @param[in] mass_config Layer mass-exchange closure.
        !> @param[in] state Local real physical state.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_deposition_explicit(config,mass_config,state,dt,r)

            !> Layer rheology closure.
            TYPE(rheology_config_type), INTENT(IN) :: config

            !> Layer mass-exchange closure.
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Physical step duration [s]; must be positive where used as a divisor.
            REAL(wp), INTENT(IN) :: dt

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            !> Total mobile solid volume fraction [-].
            REAL(wp) :: alpha_s_tot

            !> Gas mass fraction of the bulk mixture [-].
            REAL(wp) :: gas_phase_mass_fraction

            ! Initialize a zero process record before testing physical applicability.
            CALL reset_mass_exchange_rates(r)
            alpha_s_tot=SUM(state%alphas)
            ! Below the minimum mobile solid concentration this deposition law is inactive.
            IF (alpha_s_tot<=alphastot_min) RETURN
            gas_phase_mass_fraction=0.0_wp

            ! Recover the gas mass fraction from mixture composition; the liquid branch does not use it.
            IF (gas_flag) THEN
                gas_phase_mass_fraction=1.0_wp-SUM(state%xs)
                gas_phase_mass_fraction=MAX(0.0_wp,gas_phase_mass_fraction)

            END IF

            ! Evaluate settling before producing the conservative species, energy and bed terms.
            CALL eval_deposition_volume_kernel(config,mass_config,state%h,state%T,state%alphas,alpha_s_tot,   &
                state%rho_m,state%rho_c,gas_phase_mass_fraction,state%xg,dt,r%solid_deposition_rate)
            ! Convert solid deposition to companion pore-carrier volume using the bed porosity ratio.
            r%carrier_deposition_rate=coeff_porosity*SUM(r%solid_deposition_rate)
            ! Remove solid and carrier mass and their sensible heat at the mobile temperature.
            r%solid_mass_rate=-rho_s*r%solid_deposition_rate
            r%mixture_mass_rate=SUM(r%solid_mass_rate)-state%rho_c*r%carrier_deposition_rate
            r%energy_rate=state%T*(SUM(sp_heat_s*r%solid_mass_rate)-                                                   &
                        state%rho_c*state%cp_c*r%carrier_deposition_rate)
            ! Withdraw additional gas in carrier proportions only when a positive gas mass fraction
            ! exists.
            IF (gas_flag .AND. n_add_gas>0 .AND. gas_phase_mass_fraction>0.0_wp)                                       &
                        r%add_gas_mass_rate= -state%rho_c*r%carrier_deposition_rate*                                   &
                        state%xg/gas_phase_mass_fraction
            ! The deposited solid and pore volumes together determine bulk bed growth.
            r%dB_dt=SUM(r%solid_deposition_rate)+r%carrier_deposition_rate
    END SUBROUTINE eval_mass_exchange_deposition_explicit

        !> @brief Reject unsupported semi-implicit treatment for deposition.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_deposition_semi_implicit(state,dt,r)

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Physical step duration [s]; must be positive where used as a divisor.
            REAL(wp), INTENT(IN) :: dt

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('deposition: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_deposition_semi_implicit

        !> @brief Reject unsupported implicit treatment for sediment settling and deposition.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE eval_mass_exchange_deposition_implicit(state,dt,r)

            !> Local real physical state.
            TYPE(physical_state_complex), INTENT(IN) :: state

            !> Physical step duration [s]; must be positive where used as a divisor.
            REAL(wp), INTENT(IN) :: dt

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('deposition: unsupported physical treatment')
    END SUBROUTINE eval_mass_exchange_deposition_implicit

        !> @brief Reject unsupported analytic treatment for sediment settling and deposition.
        !> @details This entry point raises fatal_error; the rates are reset first.
        !> @param[in] state Local real physical state.
        !> @param[in] dt Physical step duration [s]; must be positive where used as a divisor.
        !> @param[in,out] r Process rate record; reset or overwritten by the selected treatment.
    SUBROUTINE solve_mass_exchange_deposition_analytic(state,dt,r)

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Physical step duration [s]; must be positive where used as a divisor.
            REAL(wp), INTENT(IN) :: dt

            !> Process rate record; reset or overwritten by the selected treatment.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

            ! Clear the process record before rejecting the unavailable treatment.
            CALL reset_mass_exchange_rates(r)
            CALL fatal_error('deposition: unsupported physical treatment')
    END SUBROUTINE solve_mass_exchange_deposition_analytic

        !> @brief Compute per-species settling and choose carrier-fluid properties.
        !> @details The shared basal and interlayer settling law uses class-specific terminal speed with the
        !> selected effective fluid properties. Lahar deposition uses a direct flux, whereas other
        !> rheologies use concentration-dependent hindrance with threshold 0.6 and exponent 4.65. The
        !> donor inventory limits each class over the source interval. No bed update occurs here.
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

        !> Layer rheology closure.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Layer mass-exchange closure.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

        !> Mobile flow thickness [m].
        REAL(wp), INTENT(IN) :: flow_depth

        !> Local flow temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Solid volume fractions by species.
        REAL(wp), INTENT(IN) :: solid_fractions(n_solid)

        !> Total solid volume fraction.
        REAL(wp), INTENT(IN) :: total_solid_fraction

        !> Mixture density [kg/m3].
        REAL(wp), INTENT(IN) :: mixture_density

        !> Carrier density [kg/m3].
        REAL(wp), INTENT(IN) :: carrier_density

        !> Physical step duration [s]; must be positive where used as a divisor.
        REAL(wp), INTENT(IN) :: time_step

        !> Total gas mass fraction of the bulk mixture.
        REAL(wp), INTENT(IN) :: gas_mass_fraction

        !> Additional-gas mass fractions of the bulk mixture.
        REAL(wp), INTENT(IN) :: additional_mass_fraction(:)

        !> Solid deposition thickness flux for each species [m/s].
        REAL(wp), INTENT(OUT) :: deposition_rate(n_solid)

        !> Optional interlayer override: the same physical law is evaluated without enabling
        !> external deposition in the donor layer.
        LOGICAL, INTENT(IN), OPTIONAL :: enable_settling

        !> Effective activation including the optional interlayer override.
        LOGICAL :: settling_enabled

        !> Solid volume fraction at which the hindered-settling factor vanishes [-].
        REAL(wp) :: hindrance_concentration

        !> Exponent of the concentration-dependent settling suppression [-].
        REAL(wp) :: hindered_settling_exponent

        !> Carrier kinematic viscosity before rheology-specific selection [m2/s].
        REAL(wp) :: nu_c

        !> Effective fluid density used in the terminal-speed closure [kg/m3].
        REAL(wp) :: rho_fluid_settling

        !> Inverse effective fluid kinematic viscosity [s/m2].
        REAL(wp) :: inv_nu_settling

        !> Terminal settling speed of the current solid class [m/s].
        REAL(wp) :: w_s_terminal

        !> Index of the current solid class.
        INTEGER :: i_s

        ! Retain the prescribed empirical hindrance parameters and default carrier viscosity.
        hindrance_concentration = 0.6_wp
        hindered_settling_exponent = 4.65_wp
        nu_c = kin_visc_c
        deposition_rate = 0.0_wp
        ! Interlayer settling can select this law independently of basal deposition.
        settling_enabled=mass_config%deposition%settling_flag
        IF (PRESENT(enable_settling)) settling_enabled=enable_settling
        ! An inactive closure leaves all class rates at zero.
        IF (.NOT.settling_enabled) RETURN

        ! Use the same gas composition and density as the local physical state.
        IF (gas_flag .AND. sutherland_flag) THEN
            nu_c=carrier_kinematic_viscosity(temperature,carrier_density,                           &
                gas_mass_fraction,additional_mass_fraction)
        END IF

        ! Select the effective settling fluid: the lahar closure differs from the ordinary carrier
        ! closure.
        CALL eval_settling_fluid_properties(config,temperature,total_solid_fraction,mixture_density,                   &
            carrier_density,nu_c,rho_fluid_settling,inv_nu_settling)

        ! Each present species has its own terminal speed and donor inventory cap.
        DO i_s=1,n_solid
            IF (solid_fractions(i_s)>0.0_wp .AND. settling_enabled) THEN
                w_s_terminal=settling_velocity(mass_config,diam_s(i_s),rho_s(i_s),                  &
                    rho_fluid_settling,inv_nu_settling)
                deposition_rate(i_s)=eval_solid_deposition_rate(config%rheology_model,                             &
                    solid_fractions(i_s),w_s_terminal,flow_depth,time_step,total_solid_fraction,        &
                        hindrance_concentration,hindered_settling_exponent)

                ! A negative deposition flux is inadmissible; report it rather than silently reversing
                ! transport.
                IF (deposition_rate(i_s)<0.0_wp) THEN
                    CALL fatal_error('negative solid deposition rate')
                END IF
            END IF
        END DO

    END SUBROUTINE eval_deposition_volume_kernel

    !> @brief Evaluate the terminal settling speed with continuous high-Re drag.
    !> @details The terminal force balance equates submerged particle weight with drag. With Re=d*w_s/nu and
    !> K=(4/3)*(rho_s/rho_c-1)*g*d**3/nu**2, it is Re**2*C_D(Re)=K. Schiller-Naumann drag, optionally
    !> corrected by collective drag, applies through Re=1000. Above this physical Reynolds number C_D is
    !> held at its transition value, so the speed is continuous. Neutral or negative buoyancy gives zero
    !> downward speed. The optional logarithmic response is d ln(Re)/d ln(K), used by the first-order
    !> complex continuation.
    !> @param[in] mass_config Layer deposition drag closure.
    !> @param[in] particle_diameter Solid particle diameter [m].
    !> @param[in] solid_density Solid particle density [kg/m3].
    !> @param[in] carrier_density Carrier density [kg/m3].
    !> @param[in] inverse_kinematic_viscosity Inverse carrier kinematic viscosity [s/m2].
    !> @param[out] reynolds_response Optional logarithmic response d ln(Re)/d ln(Re0**2).
    !> @return Nonnegative solid settling velocity [m/s].
    REAL(wp) FUNCTION settling_velocity_real(mass_config,particle_diameter, solid_density, carrier_density,            &
        inverse_kinematic_viscosity,reynolds_response) RESULT(velocity)

        !> Layer deposition drag closure.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

        !> Solid particle diameter [m].
        REAL(wp), INTENT(IN) :: particle_diameter

        !> Solid particle density [kg/m3].
        REAL(wp), INTENT(IN) :: solid_density

        !> Carrier density [kg/m3].
        REAL(wp), INTENT(IN) :: carrier_density

        !> Inverse carrier kinematic viscosity [s/m2].
        REAL(wp), INTENT(IN) :: inverse_kinematic_viscosity

        !> Optional logarithmic response d ln(Re)/d ln(Re0**2).
        REAL(wp), INTENT(OUT), OPTIONAL :: reynolds_response

        !> Physical Reynolds number at the constant-drag transition [-].
        REAL(wp), PARAMETER :: transition_re=1000.0_wp

        !> Relative force-balance residual tolerance [-].
        REAL(wp), PARAMETER :: solver_tolerance=1.0E-11_wp

        !> Reynolds number where the two initial asymptotic estimates coincide [-].
        REAL(wp), PARAMETER :: stokes_inertial_crossover=(24.0_wp/3.6_wp)**(1.0_wp/0.687_wp)

        !> Drag coefficient at the physical Reynolds transition [-].
        REAL(wp) :: drag_transition

        !> Reference Reynolds number obtained with unit drag coefficient [-].
        REAL(wp) :: reference_reynolds

        !> Squared reference Reynolds number defining the force-balance target [-].
        REAL(wp) :: reference_reynolds_squared

        !> Terminal speed obtained with unit drag coefficient [m/s].
        REAL(wp) :: unit_drag_speed

        !> Current iterate of the physical particle Reynolds number [-].
        REAL(wp) :: reynolds

        !> Lower endpoint of the safeguarded Reynolds bracket [-].
        REAL(wp) :: lower_re

        !> Upper endpoint of the safeguarded Reynolds bracket [-].
        REAL(wp) :: upper_re

        !> Residual of the dimensionless terminal force balance.
        REAL(wp) :: residual

        !> Derivative of the force-balance residual with respect to Reynolds number.
        REAL(wp) :: drag_balance_derivative

        !> Next safeguarded Reynolds iterate [-].
        REAL(wp) :: trial_reynolds

        !> Square of the current Reynolds iterate [-].
        REAL(wp) :: reynolds_squared

        !> Index of the safeguarded Newton iteration.
        INTEGER :: iteration

        ! Initialize the optional sensitivity to the inactive-branch value.
        IF (PRESENT(reynolds_response)) reynolds_response=0.0_wp

        ! Particles no denser than the fluid do not settle downward under this closure.
        IF (solid_density <= carrier_density) THEN
            velocity=0.0_wp
            RETURN
        END IF

        ! Form the unit-drag speed from submerged weight and its corresponding reference Reynolds number.
        unit_drag_speed=SQRT((4.0_wp/3.0_wp)*(solid_density/carrier_density-1.0_wp)*particle_diameter*grav)
        reference_reynolds=particle_diameter*unit_drag_speed*inverse_kinematic_viscosity
        ! A nonpositive reference Reynolds number gives zero terminal speed.
        IF (reference_reynolds<=0.0_wp) THEN
            velocity=0.0_wp
            RETURN
        END IF

        ! C_D(Re) is Schiller-Naumann, optionally including collective
        ! drag, through the physical Reynolds number Re=1000.
        ! Above that point C_D stays constant at its transition value.
        drag_transition=24.0_wp*(1.0_wp+0.15_wp*transition_re**0.687_wp)/transition_re
        IF (mass_config%deposition%collective_settling_flag) drag_transition=drag_transition+                          &
            mass_config%deposition%A_drag*(LOG(transition_re)-mass_config%deposition%B_drag)
        ! A nonpositive transition drag cannot define a physical constant-drag branch.
        IF (drag_transition<=0.0_wp) CALL fatal_error('settling: nonpositive drag at Re=1000')

        ! Re^2*C_D(Re)=Re0^2: compare the Reynolds of the solution,
        ! not the original C_D=1 estimate. The upper branch is explicit.
        IF (reference_reynolds>=transition_re*SQRT(drag_transition)) THEN
            velocity=unit_drag_speed/SQRT(drag_transition)
            IF (PRESENT(reynolds_response)) reynolds_response=0.5_wp
            RETURN
        END IF

        ! Solve F(Re)=Re^2*C_D(Re)-Re0^2=0 on [0,1000].
        ! In this interval F(0)<0 and F(1000)>0. Schiller-Naumann
        ! has a unique root; the collective term is evaluated using its
        ! original logarithmic correction without approximating drag.
        reference_reynolds_squared=reference_reynolds*reference_reynolds
        lower_re=0.0_wp
        upper_re=transition_re

        ! The Stokes estimate is the smaller asymptote below their analytic
        ! crossover. Only evaluate the fractional power above that point.
        ! Safeguarding below still brackets the root for collective drag.
        reynolds=MIN(transition_re,reference_reynolds_squared/24.0_wp)

        IF (reynolds>stokes_inertial_crossover) THEN
            reynolds=MIN(reynolds,(reference_reynolds_squared/3.6_wp)**(1.0_wp/1.687_wp))
        END IF

        reynolds=MAX(reynolds,TINY(reynolds))

        ! Safeguarded Newton: use the exact derivative of Re^2*C_D(Re),
        ! reject nonphysical or out-of-bracket Newton steps, and bisect
        ! when necessary. The rate and all updates remain strictly local.
        ! Solve the physical Reynolds-number balance inside a safeguarded bracket.
        DO iteration=1,64
            reynolds_squared=reynolds*reynolds
            residual=24.0_wp*reynolds*(1.0_wp+0.15_wp*reynolds**0.687_wp)                                              &
                -reference_reynolds_squared
            drag_balance_derivative=24.0_wp+6.0732_wp*reynolds**0.687_wp
            IF (mass_config%deposition%collective_settling_flag) THEN
                residual=residual+mass_config%deposition%A_drag*reynolds_squared*                                      &
                    (LOG(reynolds)-mass_config%deposition%B_drag)
                drag_balance_derivative=drag_balance_derivative+mass_config%deposition%A_drag*reynolds*                &
                    (2.0_wp*(LOG(reynolds)-mass_config%deposition%B_drag)+1.0_wp)
            END IF
            ! Accept convergence only when the relative force-balance residual meets the prescribed
            ! tolerance.
            IF (ABS(residual)<=solver_tolerance*reference_reynolds_squared) EXIT
            ! Update the bracket endpoint according to the residual sign.
            IF (residual>0.0_wp) THEN
                upper_re=reynolds
            ELSE
                lower_re=reynolds
            END IF
            ! Use the bracket midpoint as the safe fallback if Newton is inadmissible.
            trial_reynolds=0.5_wp*(lower_re+upper_re)
            IF (drag_balance_derivative>0.0_wp) THEN
                ! Newton is accepted only when it preserves the bracket.
                ! This also avoids division by a nonpositive derivative.
                IF (reynolds-residual/drag_balance_derivative>lower_re .AND.                                           &
                    reynolds-residual/drag_balance_derivative<upper_re) trial_reynolds=reynolds-residual/              &
                        drag_balance_derivative
            END IF
            reynolds=trial_reynolds
        END DO
        ! Reject a nonconverged force balance rather than returning an unverified terminal speed.
        IF (iteration>64) CALL fatal_error('settling: safeguarded Newton did not converge')

        ! Recover terminal speed from the converged physical Reynolds number.
        velocity=reynolds/(particle_diameter*inverse_kinematic_viscosity)

        ! Implicit differentiation gives K/(Re*G'(Re)), with G=Re**2*C_D. A positive slope is required.
        IF (PRESENT(reynolds_response)) THEN
            IF (drag_balance_derivative<=0.0_wp) CALL fatal_error('settling: nonpositive drag slope at root')
            reynolds_response=reference_reynolds_squared/(reynolds*drag_balance_derivative)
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

        !> Layer deposition drag closure.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

        !> Solid particle diameter [m].
        REAL(wp), INTENT(IN) :: particle_diameter

        !> Solid particle density [kg/m3].
        REAL(wp), INTENT(IN) :: solid_density

        !> Carrier density [kg/m3] with a small imaginary perturbation.
        COMPLEX(wp), INTENT(IN) :: carrier_density

        !> Inverse viscosity [s/m2] with a small imaginary perturbation.
        COMPLEX(wp), INTENT(IN) :: inverse_kinematic_viscosity

        !> Carrier density at the unperturbed real state [kg/m3].
        REAL(wp) :: rho_c_unperturbed

        !> Inverse kinematic viscosity at the real state [s/m2].
        REAL(wp) :: inv_nu_unperturbed

        !> Converged real terminal settling speed [m/s].
        REAL(wp) :: w_s_terminal_unperturbed

        !> Logarithmic Reynolds response d ln(Re)/d ln(K) [-].
        REAL(wp) :: reynolds_response

        !> First-order relative imaginary perturbation of terminal speed [-].
        REAL(wp) :: relative_speed_perturbation

        ! Reuse the real force-balance solver and its logarithmic derivative; do not solve a second drag
        ! equation.
        rho_c_unperturbed=REAL(carrier_density,wp)
        inv_nu_unperturbed=REAL(inverse_kinematic_viscosity,wp)
        w_s_terminal_unperturbed=settling_velocity_real(mass_config,particle_diameter,solid_density,                   &
            rho_c_unperturbed,inv_nu_unperturbed,reynolds_response)
        velocity=CMPLX(w_s_terminal_unperturbed,0.0_wp,wp)
        ! The zero-speed real branch has zero first-order continuation under the selected branch policy.
        IF (w_s_terminal_unperturbed==0.0_wp) RETURN

        ! Differentiate w_s=Re/(d*I), with I=1/nu and K proportional to (rho_s/rho_c-1)*I**2. Combine
        ! viscosity and density perturbations at the same real root.
        relative_speed_perturbation=(2.0_wp*reynolds_response-1.0_wp)*AIMAG(inverse_kinematic_viscosity)/              &
            inv_nu_unperturbed                                                                                     &
            -reynolds_response*(solid_density/(solid_density-rho_c_unperturbed))*(AIMAG(carrier_density)/           &
                rho_c_unperturbed)
        velocity=CMPLX(w_s_terminal_unperturbed,w_s_terminal_unperturbed*relative_speed_perturbation,wp)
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

            !> Physical configuration.
            TYPE(rheology_config_type), INTENT(IN) :: config

            !> Material temperature [K].
            REAL(wp), INTENT(IN) :: temperature

            !> Total solid volume fraction.
            REAL(wp), INTENT(IN) :: total_solid_fraction

            !> Mixture mass density [kg/m3].
            REAL(wp), INTENT(IN) :: mixture_density

            !> Carrier density from mixture properties [kg/m3].
            REAL(wp), INTENT(IN) :: carrier_density_fallback

            !> Default carrier kinematic viscosity [m2/s].
            REAL(wp), INTENT(IN) :: kinematic_viscosity_fallback

            !> Carrier density selected for the settling calculation [kg/m3].
            REAL(wp), INTENT(OUT) :: carrier_density

            !> Inverse selected kinematic viscosity [s/m2].
            REAL(wp), INTENT(OUT) :: inverse_kinematic_viscosity

            !> Effective dynamic viscosity of the lahar mixture [Pa s].
            REAL(wp) :: fluid_dynamic_viscosity

            ! Default to carrier properties for the non-lahar settling closures.
            carrier_density = carrier_density_fallback

            ! The lahar law treats the mixture as the effective settling fluid and uses its
            ! rheology-dependent dynamic viscosity.
            IF (config%rheology_model .EQ. 'lahar') THEN
                    fluid_dynamic_viscosity = eval_lahar_fluid_viscosity(config,                                       &
                        temperature,                                                                                   &
                                total_solid_fraction)
                    carrier_density = mixture_density
                    inverse_kinematic_viscosity = mixture_density / fluid_dynamic_viscosity

            ELSE

                    ! Other rheologies use the supplied carrier viscosity without a mixture correction.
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
        !> @return Solid deposition volume flux per unit horizontal area [m/s].
    PURE FUNCTION eval_solid_deposition_rate(model_name, solid_fraction,                                               &
                    settling_velocity, flow_depth, time_step, total_solid_fraction,                                    &
                    maximum_solid_fraction, hindered_settling_exponent) RESULT(rate)

            !> Canonical rheology closure identifier.
            CHARACTER(*), INTENT(IN) :: model_name

            !> Volume fraction of the settling solid species.
            REAL(wp), INTENT(IN) :: solid_fraction

            !> Species terminal settling speed [m/s].
            REAL(wp), INTENT(IN) :: settling_velocity

            !> Mobile flow thickness [m].
            REAL(wp), INTENT(IN) :: flow_depth

            !> Physical time-step duration [s].
            REAL(wp), INTENT(IN) :: time_step

            !> Total solid volume fraction.
            REAL(wp), INTENT(IN) :: total_solid_fraction

            !> Packing concentration used by the hindrance closure.
            REAL(wp), INTENT(IN) :: maximum_solid_fraction

            !> Exponent controlling settling suppression at high concentration.
            REAL(wp), INTENT(IN) :: hindered_settling_exponent

            !> Solid deposition volume flux per unit horizontal area [m/s].
            REAL(wp) :: rate

            ! Select direct lahar deposition or the concentration-dependent hindered-settling closure.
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
        !> @return Solid deposition volume flux per unit horizontal area [m/s].
    PURE FUNCTION eval_lahar_deposition_rate(solid_fraction, settling_velocity,                                        &
                    flow_depth, time_step) RESULT(deposition_rate)

            !> Volume fraction of the settling solid species.
            REAL(wp), INTENT(IN) :: solid_fraction

            !> Species terminal settling speed [m/s].
            REAL(wp), INTENT(IN) :: settling_velocity

            !> Mobile flow thickness [m].
            REAL(wp), INTENT(IN) :: flow_depth

            !> Physical time-step duration [s].
            REAL(wp), INTENT(IN) :: time_step

            !> Inventory-limited solid deposition volume flux [m/s].
            REAL(wp) :: deposition_rate

            ! Limit the terminal settling flux by the available class volume divided by the source
            ! duration.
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
        !> @return Solid deposition volume flux per unit horizontal area [m/s].
    PURE FUNCTION eval_hindered_settling_deposition_rate(solid_fraction,                                               &
                    settling_velocity, flow_depth, time_step, total_solid_fraction,                                    &
                    maximum_solid_fraction, hindered_settling_exponent) RESULT(rate)

            !> Volume fraction of the settling solid species.
            REAL(wp), INTENT(IN) :: solid_fraction

            !> Species terminal settling speed [m/s].
            REAL(wp), INTENT(IN) :: settling_velocity

            !> Mobile flow thickness [m].
            REAL(wp), INTENT(IN) :: flow_depth

            !> Physical time-step duration [s].
            REAL(wp), INTENT(IN) :: time_step

            !> Total solid volume fraction.
            REAL(wp), INTENT(IN) :: total_solid_fraction

            !> Packing concentration used by the hindrance closure.
            REAL(wp), INTENT(IN) :: maximum_solid_fraction

            !> Exponent controlling settling suppression at high concentration.
            REAL(wp), INTENT(IN) :: hindered_settling_exponent

            !> Hindered and inventory-limited solid deposition volume flux [m/s].
            REAL(wp) :: rate

            ! Form the unhindered class flux from concentration and terminal speed.
            rate = solid_fraction * settling_velocity
            ! Suppress settling as total concentration approaches the hindrance threshold; the factor
            ! vanishes at and above it.
            rate = rate * (1.0_wp - MIN(1.0_wp, total_solid_fraction /                                                 &
                        maximum_solid_fraction))**hindered_settling_exponent
            ! The donor cannot supply more solid volume than its current class inventory.
            rate = MIN(rate, flow_depth * solid_fraction / time_step)

    END FUNCTION eval_hindered_settling_deposition_rate

END MODULE mass_exchange_deposition_2d
