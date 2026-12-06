!> @file pore_pressure_darcy_2d.f90
!> @brief Frozen-coefficient Darcy pressure relaxation and carrier gas loss.
!> @details Implements analytic pressure and conservative mass evolution using fixed
!> or Kozeny-Carman permeability and air-based compressibility and viscosity.
!> Explicit and Newton treatments are unsupported.

!> @brief Darcy pore-pressure source evaluation.
!> @details Implements analytic pressure and conservative mass evolution using fixed
!> or Kozeny-Carman permeability and air-based compressibility and viscosity.
!> Explicit and Newton treatments are unsupported.
!> Darcy pore-pressure diffusion and optional interstitial carrier-gas loss.
!> The analytic operator integrates the frozen-state coupled mass-pressure system
!> and returns a complete conservative average rate.

MODULE pore_pressure_darcy_2d

    USE parameters_2d, ONLY : wp, n_solid, gas_flag,                                &
            n_eqns, n_add_gas, idx_totMassEqn, idx_uEqn, idx_vEqn, idx_engyEqn,                                        &
            idx_poreEqn, idx_addGasEqn_first, idx_solidEqn_first,                                                      &
            idx_solidEqn_last, sutherland_flag
    USE COMPLEXIFY
    USE diagnostics_2d, ONLY : fatal_error
    USE constitutive_parameters_2d, ONLY : kin_visc_c, sp_heat_a, sp_gas_const_a, pres, muRef_Suth, Tref_Suth, &
        S_mu
    USE solid_transport_parameters_2d, ONLY : diam_s, sphericity_s, maximum_solid_packing
    USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type, pore_pressure_cache_type
    USE geometry_2d, ONLY : pi_g
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE gas_transport_2d, ONLY : sutherland_viscosity
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: eval_pore_pressure_darcy_explicit
    PUBLIC :: eval_pore_pressure_darcy_semi_implicit
    PUBLIC :: eval_pore_pressure_darcy_implicit
    PUBLIC :: eval_pore_pressure_darcy_analytic

CONTAINS

    !> @brief Reject the unsupported explicit Darcy pressure treatment.
    !> @details Terminate with the unsupported-treatment diagnostic. Darcy requires
    !> an analytic step; this interface is retained for uniform dispatch.
    !> @param[in] config Layer Darcy configuration (unused by this unsupported method).
    !> @param[in] state Local real physical cell state.
    !> @param[out] rate Conservative source rate, unused before failure.
    !> @param[in] include_gas_loss Optional interstitial gas-loss selection.
    SUBROUTINE eval_pore_pressure_darcy_explicit(config,state,rate,include_gas_loss)
        TYPE(pore_pressure_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss
        CALL fatal_error('Darcy pore pressure supports ANALYTIC/STEP only (EXPLICIT unavailable)')
    END SUBROUTINE eval_pore_pressure_darcy_explicit

    !> @brief Reject the unsupported semi-implicit Darcy treatment.
    !> @details Terminate rather than evaluating an unsupported frozen Newton contribution.
    !> The analytic operator integrates pressure and optional gas loss together.
    !> @param[in] config Layer Darcy configuration (unused by this unsupported method).
    !> @param[in] state Local real physical cell state.
    !> @param[out] rate Conservative source rate, unused before failure.
    !> @param[in] include_gas_loss Optional interstitial gas-loss selection.
    SUBROUTINE eval_pore_pressure_darcy_semi_implicit(config,state,rate,include_gas_loss)
        TYPE(pore_pressure_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss
        CALL fatal_error('Darcy pore pressure supports ANALYTIC/STEP only (SEMI_IMPLICIT unavailable)')
    END SUBROUTINE eval_pore_pressure_darcy_semi_implicit

    !> @brief Reject the unsupported Newton Darcy treatment.
    !> @details Terminate on an unsupported Newton request. COMPLEX closure helpers
    !> are not evidence of an enabled Newton treatment.
    !> @param[in] config Layer Darcy configuration (unused by this unsupported method).
    !> @param[in] state Local complex physical cell state.
    !> @param[out] rate Complex conservative rate, unused before failure.
    !> @param[in] include_gas_loss Optional interstitial gas-loss selection.
    SUBROUTINE eval_pore_pressure_darcy_implicit(config,state,rate,include_gas_loss)
        TYPE(pore_pressure_config_type), INTENT(IN) :: config
        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate(n_eqns)
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss
        CALL fatal_error('Darcy pore pressure supports ANALYTIC/STEP only (NEWTON unavailable)')
    END SUBROUTINE eval_pore_pressure_darcy_implicit

    !> @brief Integrate frozen-coefficient Darcy directly and return the full
    !> conservative mean rate for the selected substep.
    !> @details Freeze diffusion and inhibition at group entry and form
    !> lambda=(pi/2)**2*D*I/(h*max(h,1e-10 m)). For positive pressure, integrate
    !> dp_e/dt=-lambda*p_e and optional gas loss dM/dt=-A*p_e. Use a small-step
    !> series for the pressure integral to avoid cancellation. Limit gas loss
    !> by available carrier mass and positive residual total mass. Remove
    !> momentum and carrier sensible heat with the lost gas, reducing additional
    !> gas masses proportionally. Store pressure as M_after*p_e_after and
    !> return the conservative difference divided by the interval. The caller
    !> handles the gas recipient in a coupled-layer configuration.
    !> @param[in] config Immutable Darcy closure parameters for this layer.
    !> @param[in] cache Immutable derived Pascal coefficients.
    !> @param[in] state Frozen physical cell state.
    !> @param[in] q_before Beginning conservative state.
    !> @param[in] interval Source substep duration [s].
    !> @param[out] rate Mean conservative source rate.
    !> @param[out] admissible True if the candidate is physically admissible.
    !> @param[in] include_gas_loss Optional gas-loss operator selection.
    SUBROUTINE eval_pore_pressure_darcy_analytic(config,cache,state,q_before,interval,rate,admissible, &
        include_gas_loss)
        TYPE(pore_pressure_config_type), INTENT(IN) :: config
        TYPE(pore_pressure_cache_type), INTENT(IN) :: cache
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: interval,q_before(n_eqns)
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        LOGICAL, INTENT(OUT) :: admissible
        REAL(wp) :: q_after(n_eqns)
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss
        LOGICAL :: do_gas_loss
        COMPLEX(wp) :: diffusion, inhibition
        REAL(wp) :: lambda, A, loss, mass_after, pressure_after, pressure_q
        REAL(wp) :: gas_inventory, gas_fraction
        REAL(wp) :: exponential_factor, pressure_integral, coefficient
        LOGICAL :: active
        COMPLEX(wp) :: solid_fractions(n_solid)
        REAL(wp), PARAMETER :: h_min=1.0e-10_wp
        REAL(wp), PARAMETER :: gas_h_min=1.0e-5_wp

        q_after=q_before
        rate=0.0_wp
        admissible=.FALSE.

        ! This kernel is invoked only for an explicitly selected Darcy source.
        IF (interval<0.0_wp .OR. .NOT.ieee_is_finite(interval)) RETURN
        IF (q_before(idx_totMassEqn)<=0.0_wp) RETURN

        IF (state%h<=0.0_wp .OR. state%T<=0.0_wp) THEN
        admissible=.TRUE.
        RETURN

        END IF

        ! Freeze diffusion and inhibition at the group entry state.
        solid_fractions=CMPLX(state%alphas,0.0_wp,wp)
        CALL eval_pore_pressure_diffusion_factors(config,cache,CMPLX(state%h,0.0_wp,wp),                            &
            CMPLX(state%T,0.0_wp,wp),solid_fractions, &
            diffusion, inhibition, active)
        lambda=0.0_wp
        IF (active) lambda=REAL((pi_g/2.0_wp)**2*diffusion*inhibition,wp) /                                            &
            (state%h*MAX(h_min,state%h))
        A=0.0_wp
        do_gas_loss=gas_flag .AND. config%gas_loss_flag
        IF (PRESENT(include_gas_loss)) do_gas_loss=do_gas_loss .AND. include_gas_loss
        IF (do_gas_loss .AND.                                                                                          &
            SUM(state%alphas)<maximum_solid_packing) THEN

        IF (state%exc_pore_pres>0.0_wp) THEN
            ! This velocity is linear in p_e with the frozen closures.
            ! Evaluate at p_e=1 Pa to obtain the mass-loss coefficient A.
            BLOCK
                COMPLEX(wp) :: gas_loss_coefficient
                CALL pore_gas_loss_complex(config,cache,CMPLX(state%h,0.0_wp,wp),                                     &
                    CMPLX(state%T,0.0_wp,wp), &
                    CMPLX(state%alphas,0.0_wp,wp),CMPLX(SUM(state%alphas),0.0_wp,wp),                                  &
                    CMPLX(state%rho_c,0.0_wp,wp), &
                    CMPLX(1.0_wp,0.0_wp,wp), gas_loss_coefficient)
                A=state%rho_c*REAL(gas_loss_coefficient,wp)

            END BLOCK

        END IF

        END IF

        mass_after=q_before(idx_totMassEqn)
        pressure_after=state%exc_pore_pres
        pressure_q=mass_after*pressure_after
        loss=0.0_wp
        IF (.NOT.ieee_is_finite(lambda) .OR. .NOT.ieee_is_finite(A) .OR.                                               &
            .NOT.ieee_is_finite(state%exc_pore_pres)) RETURN
        IF (lambda<0.0_wp .OR. A<0.0_wp) RETURN
        admissible=.TRUE.

        IF (state%exc_pore_pres>0.0_wp .AND. interval>0.0_wp) THEN
        IF (.NOT.ieee_is_finite(q_before(idx_totMassEqn)) .OR.                                                         &
                .NOT.ieee_is_finite(state%exc_pore_pres) .OR.                                                          &
                .NOT.ieee_is_finite(interval) .OR.                                                                     &
                .NOT.ieee_is_finite(lambda) .OR.                                                                       &
                .NOT.ieee_is_finite(A)) RETURN
        IF (q_before(idx_totMassEqn)<=0.0_wp .OR. interval<0.0_wp .OR.                                                 &
                lambda<0.0_wp .OR. A<0.0_wp) RETURN

        ! The existing v2/dev diffusion closure does not dissipate
        ! negative excess pore pressure; preserve that guard.

        exponential_factor=EXP(-lambda*interval)
        pressure_after=state%exc_pore_pres*exponential_factor

        coefficient=0.0_wp
        IF (do_gas_loss) coefficient=A

        IF (lambda>0.0_wp) THEN
            ! Stable evaluation of (1-exp(-lambda*dt))/lambda,
            ! including small lambda*dt without cancellation.
            IF (ABS(lambda*interval)<1.0e-5_wp) THEN
                pressure_integral=interval*(1.0_wp-0.5_wp*lambda*interval+                                             &
                    (lambda*interval)**2/6.0_wp-                                                                       &
                    (lambda*interval)**3/24.0_wp)
            ELSE
                pressure_integral=(1.0_wp-exponential_factor)/lambda

            END IF
        ELSE
            pressure_integral=interval

        END IF

        loss=coefficient*state%exc_pore_pres*pressure_integral
        mass_after=q_before(idx_totMassEqn)-loss
        IF (.NOT.ieee_is_finite(mass_after)) RETURN
        pressure_q=mass_after*pressure_after

        END IF

        ! Restrict integrated gas loss to the available carrier inventory.
        gas_inventory=q_before(idx_totMassEqn)
        gas_inventory=gas_inventory-SUM(q_before(                                                                      &
            idx_solidEqn_first:idx_solidEqn_last))

        IF (gas_inventory<0.0_wp) THEN
        admissible=.FALSE.
        RETURN

        END IF
        ! Independent Darcy inventory limiter: do not withdraw more carrier
        ! mass than the frozen state contains. Preserve a positive total mass.
        IF (loss>0.0_wp) THEN
        loss=MIN(loss,MAX(0.0_wp,gas_inventory),                                                                       &
                MAX(0.0_wp,q_before(idx_totMassEqn)-                                                                   &
                EPSILON(1.0_wp)*MAX(1.0_wp,q_before(idx_totMassEqn))))
        mass_after=q_before(idx_totMassEqn)-loss
        pressure_q=mass_after*pressure_after

        END IF

        IF (n_add_gas>0 .AND. loss>0.0_wp) THEN
        IF (ANY(q_before(idx_addGasEqn_first:                                                                          &
                idx_addGasEqn_first+n_add_gas-1)<0.0_wp)) THEN
            admissible=.FALSE.
            RETURN

        END IF

        END IF

        ! Assemble the coupled conservative candidate, including pressure inventory.
        q_after(idx_totMassEqn)=mass_after
        q_after(idx_poreEqn)=pressure_q
        q_after(idx_uEqn)=q_before(idx_uEqn)-state%u*loss
        q_after(idx_vEqn)=q_before(idx_vEqn)-state%v*loss

        IF (loss>0.0_wp) THEN
        ! No gas is removed from solid-class conservative masses.
        q_after(idx_engyEqn)=q_before(idx_engyEqn)-                                                                    &
                state%T*state%cp_c*loss

        IF (n_add_gas>0) THEN
            gas_fraction=loss/gas_inventory
            q_after(idx_addGasEqn_first:                                                                               &
                    idx_addGasEqn_first+n_add_gas-1)=                                                                  &
                    q_before(idx_addGasEqn_first:                                                                      &
                    idx_addGasEqn_first+n_add_gas-1)*(1.0_wp-gas_fraction)

        END IF

        END IF

        IF (interval>0.0_wp) rate=(q_after-q_before)/interval
    END SUBROUTINE eval_pore_pressure_darcy_analytic

    ! Internal Darcy closures and other auxiliary source calculations.







    !******************************************************************************
    !> \brief Evaluate the pore-gas loss rate from Darcy outflow.
    !> \details Computes an upward pore-gas velocity from local permeability,
    !>          kinematic viscosity, carrier density, flow depth and excess
    !>          pressure, then multiplies it by the configured solid-fraction
    !>          inhibition factor. The velocity is
    !>          \f$v_D=\frac{\pi k p_e}{2\nu_g\rho_c\max(10^{-5}\,\mathrm{m},h)}\f$,
    !>          and \f$\texttt{gas\_loss}=Iv_D\f$. The dynamic-permeability and Sutherland
    !>          options use the same mixture closures as pore-pressure diffusion.
    !> @param[in] config Immutable Darcy closure parameters.
    !> @param[in] cache Derived Pascal coefficients for inhibition.
    !> \param[in] flow_depth Flow depth h [m].
    !> \param[in] temperature Gas temperature T [K].
    !> \param[in] solid_fractions Per-class solid volume fractions.
    !> \param[in] total_solid_fraction Sum of solid volume fractions.
    !> \param[in] carrier_density Carrier-phase density [kg m^-3].
    !> \param[in] excess_pressure Excess pore pressure p_e [Pa].
    !> \param[out] gas_loss Inhibited upward carrier-gas loss velocity [m s^-1].
    !******************************************************************************


    SUBROUTINE pore_gas_loss_complex(config,cache,flow_depth,temperature,solid_fractions,                             &
        total_solid_fraction,carrier_density,                                                                     &
        excess_pressure, gas_loss)
        TYPE(pore_pressure_config_type), INTENT(IN) :: config
        TYPE(pore_pressure_cache_type), INTENT(IN) :: cache
        COMPLEX(wp), INTENT(IN) :: flow_depth,temperature
        COMPLEX(wp), INTENT(IN) :: solid_fractions(n_solid)
        COMPLEX(wp), INTENT(IN) :: total_solid_fraction,carrier_density,excess_pressure
        COMPLEX(wp), INTENT(OUT) :: gas_loss
        COMPLEX(wp) :: diffusion,inhibition,mobility,depth
        LOGICAL :: active

        gas_loss=CMPLX(0.0_wp,0.0_wp,wp)
        CALL eval_pore_pressure_diffusion_factors(config,cache,flow_depth,temperature,solid_fractions,                &
            diffusion,inhibition, &
            active, mobility)
        IF (.NOT.active) RETURN
        IF (REAL(carrier_density,wp)<=0.0_wp) RETURN
        depth=MERGE(flow_depth,CMPLX(1.0e-5_wp,0.0_wp,wp),                                                             &
            REAL(flow_depth,wp)>1.0e-5_wp)
        gas_loss=(pi_g/2.0_wp)*mobility*excess_pressure*inhibition/                                                    &
            (carrier_density*depth)
    END SUBROUTINE pore_gas_loss_complex

    !******************************************************************************
    !> \brief Compute pressure-diffusion and inhibition factors for a local mixture.
    !> \details Computes gas compressibility and density from the ideal-gas
    !>          closure, pore volume from phi=1-sum(alpha_i), and the diffusion
    !>          coefficient
    !>          \f$D=k/(\phi\nu_g\rho_gC_g)\f$. Permeability may be fixed
    !>          or evaluated from the Kozeny-Carman mixture closure using the Sauter
    !>          diameter and diameter-squared-weighted sphericity. The Sutherland
    !>          air viscosity law is used when configured; this is not Wilke mixing. The inhibition output
    !>          implements the selected OFF, STEP, STATIC or DYNAMIC closure.
    !> @param[in] config Immutable Darcy closure parameters.
    !> @param[in] cache Derived Pascal coefficients for inhibition.
    !> \param[in] flow_depth Complex-valued flow depth h [m].
    !> \param[in] temperature Complex-valued gas/mixture temperature T [K].
    !> \param[in] solid_fractions Complex-valued per-class solid volume fractions.
    !> \param[out] diffusion_coefficient Pressure-diffusion coefficient D [m^2 s^-1].
    !> \param[out] inhibition Dimensionless solid-fraction inhibition factor I.
    !> @param[out] mobility Optional permeability/kinematic-viscosity ratio [m].
    !> \param[out] active True when the state has carrier/pore volume for diffusion;
    !>                    otherwise both returned factors are their neutral defaults.
    !> \note Real parts select piecewise branches while smooth closure algebra retains
    !>       complex perturbations for complex-step differentiation.
    !******************************************************************************
    SUBROUTINE eval_pore_pressure_diffusion_factors(config,cache,flow_depth,temperature,solid_fractions,              &
        diffusion_coefficient,                                                                                     &
        inhibition, active, mobility)

        TYPE(pore_pressure_config_type), INTENT(IN) :: config
        TYPE(pore_pressure_cache_type), INTENT(IN) :: cache
        COMPLEX(wp), INTENT(IN) :: flow_depth, temperature
        COMPLEX(wp), INTENT(IN) :: solid_fractions(n_solid)
        COMPLEX(wp), INTENT(OUT) :: diffusion_coefficient, inhibition
        LOGICAL, INTENT(OUT) :: active
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: mobility

        COMPLEX(wp) :: gas_compressibility, gas_density, porosity
        COMPLEX(wp) :: dynamic_viscosity, local_permeability
        COMPLEX(wp) :: local_kinematic_viscosity, sauter_diam
        COMPLEX(wp) :: mean_sphericity, x, smoothstep
        COMPLEX(wp) :: normalized_fraction, term, width, dynamic_transition
        REAL(wp) :: gamma_gas
        INTEGER :: n

        diffusion_coefficient = CMPLX(0.0_wp, 0.0_wp, wp)
        inhibition = CMPLX(1.0_wp, 0.0_wp, wp)
        active = .FALSE.
        IF (PRESENT(mobility)) mobility=CMPLX(0.0_wp,0.0_wp,wp)

        IF (REAL(1.0_wp-SUM(solid_fractions),wp) .LE. EPSILON(1.0_wp)) RETURN

        IF (config%dynamic_permeability_flag) THEN
            IF (REAL(SUM(solid_fractions),wp) .LE. EPSILON(1.0_wp)) RETURN

        END IF

        active = .TRUE.

        local_permeability = CMPLX(config%hydraulic_permeability, 0.0_wp, wp)
        local_kinematic_viscosity = CMPLX(kin_visc_c, 0.0_wp, wp)
        gamma_gas = sp_heat_a / (sp_heat_a - sp_gas_const_a)
        gas_compressibility = 1.0_wp / (gamma_gas * pres)
        gas_density = pres / (sp_gas_const_a * temperature)
        porosity = 1.0_wp - SUM(solid_fractions)

        IF (config%dynamic_permeability_flag) THEN

            IF (n_solid .GT. 1) THEN
                sauter_diam = SUM(solid_fractions) / SUM(solid_fractions / diam_s)
                mean_sphericity = SUM(solid_fractions * diam_s**2 * sphericity_s) /                                    &
                    SUM(solid_fractions * diam_s**2)
            ELSE
                sauter_diam = diam_s(1)
                mean_sphericity = sphericity_s(1)

            END IF

            local_permeability = (porosity**3.0_wp *                                                                   &
                (sauter_diam * mean_sphericity)**2.0_wp) /                                                             &
                (150.0_wp * (1.0_wp - porosity)**2.0_wp)

        END IF

        IF (gas_flag .AND. sutherland_flag) THEN
            dynamic_viscosity = sutherland_viscosity(temperature,muRef_Suth,Tref_Suth,S_mu)
            local_kinematic_viscosity = dynamic_viscosity / gas_density

        END IF

        IF (PRESENT(mobility)) mobility=local_permeability/local_kinematic_viscosity
        diffusion_coefficient = local_permeability /                                                                   &
            (porosity * local_kinematic_viscosity * gas_density *                                                      &
            gas_compressibility)

        SELECT CASE (TRIM(ADJUSTL(config%f_inhibit_mode)))
        CASE ('OFF')
            inhibition = 1.0_wp

        CASE ('STEP')
            IF (REAL(SUM(solid_fractions),wp) .LT. maximum_solid_packing) THEN
                inhibition = 1.0_wp
            ELSE
                inhibition = 0.0_wp

            END IF

        CASE ('STATIC')
            IF (config%N_inh .LT. 0) THEN
                WRITE(*,*) 'ERROR: N_inh must be >= 0. N_inh=', config%N_inh
                STOP

            END IF

            x = SUM(solid_fractions)
            width = maximum_solid_packing - config%alpha_trans
            normalized_fraction = (x - config%alpha_trans) / width
            IF (REAL(normalized_fraction,wp) .LT. 0.0_wp) normalized_fraction = 0.0_wp
            IF (REAL(normalized_fraction,wp) .GT. 1.0_wp) normalized_fraction = 1.0_wp
            smoothstep = CMPLX(0.0_wp, 0.0_wp, wp)

            ! Evaluate the cached smoothstep on the clamped concentration.
            DO n = 0, config%N_inh
                term = cache%pascal_coeff(n) * normalized_fraction**(config%N_inh + n + 1)
                smoothstep = smoothstep + term

            END DO

            inhibition = 1.0_wp - smoothstep

        CASE ('DYNAMIC')
            dynamic_transition = 10.0_wp**(-0.28_wp) * flow_depth**0.12_wp

            IF (REAL(dynamic_transition,wp) .GE. maximum_solid_packing) THEN
                dynamic_transition = 0.99_wp * maximum_solid_packing

            END IF

            IF (config%N_inh .LT. 0) THEN
                WRITE(*,*) 'ERROR: N_inh must be >= 0. N_inh=', config%N_inh
                STOP

            END IF

            x = SUM(solid_fractions)
            width = maximum_solid_packing - dynamic_transition
            normalized_fraction = (x - dynamic_transition) / width
            IF (REAL(normalized_fraction,wp) .LT. 0.0_wp) normalized_fraction = 0.0_wp
            IF (REAL(normalized_fraction,wp) .GT. 1.0_wp) normalized_fraction = 1.0_wp
            smoothstep = CMPLX(0.0_wp, 0.0_wp, wp)

            ! Evaluate the cached smoothstep on the clamped concentration.
            DO n = 0, config%N_inh
                term = cache%pascal_coeff(n) * normalized_fraction**(config%N_inh + n + 1)
                smoothstep = smoothstep + term

            END DO

            inhibition = 1.0_wp - smoothstep

        END SELECT

    END SUBROUTINE eval_pore_pressure_diffusion_factors



END MODULE pore_pressure_darcy_2d
