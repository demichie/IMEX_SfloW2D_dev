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

        !> Layer Darcy configuration (unused by this unsupported method).
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Local real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative source rate, unused before failure.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Optional interstitial gas-loss selection.
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss

        ! The coupled Darcy evolution is available only through the analytic substep.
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

        !> Layer Darcy configuration (unused by this unsupported method).
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Local real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative source rate, unused before failure.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Optional interstitial gas-loss selection.
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss

        ! The coupled Darcy evolution is available only through the analytic substep.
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

        !> Layer Darcy configuration (unused by this unsupported method).
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Local complex physical cell state.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Complex conservative rate, unused before failure.
        COMPLEX(wp), INTENT(OUT) :: rate(n_eqns)

        !> Optional interstitial gas-loss selection.
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss

        ! The coupled Darcy evolution is available only through the analytic substep.
        CALL fatal_error('Darcy pore pressure supports ANALYTIC/STEP only (NEWTON unavailable)')
    END SUBROUTINE eval_pore_pressure_darcy_implicit

    !> @brief Integrate frozen-coefficient Darcy directly and return the full
    !> conservative mean rate for the selected substep.
    !> @details The frozen-state Darcy model relaxes positive excess pore pressure p_e
    !> according to dp_e/dt=-lambda*p_e. The vertical diffusion mode gives
    !> lambda=(pi/2)**2*D*I/(h*max(h,1e-10 m)), where D is diffusivity and I
    !> is the concentration inhibition factor. Optional gas loss obeys dM/dt=-A*p_e
    !> with frozen A. Gas carries local horizontal momentum and carrier sensible heat;
    !> solid mass is unaffected. The conservative pressure quantity is M*p_e.
    !> The mean conservative source describes the integrated substep, not an Euler
    !> approximation. In a coupled run the executor credits accepted gas loss to L2.
    !> @param[in] config Immutable Darcy closure parameters for this layer.
    !> @param[in] cache Immutable derived Pascal coefficients.
    !> @param[in] state Frozen physical cell state.
    !> @param[in] q_before Beginning conservative state.
    !> @param[in] interval Source substep duration [s].
    !> @param[out] rate Mean conservative source rate.
    !> @param[out] admissible True if the candidate is physically admissible.
    !> @param[in] include_gas_loss Optional gas-loss operator selection.
    SUBROUTINE eval_pore_pressure_darcy_analytic(config,cache,state,q_before,interval,rate,admissible,                 &
        include_gas_loss)

        !> Immutable Darcy closure parameters for this layer.
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Immutable derived Pascal coefficients.
        TYPE(pore_pressure_cache_type), INTENT(IN) :: cache

        !> Frozen physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Source substep duration [s].
        REAL(wp), INTENT(IN) :: interval

        !> Beginning conservative state.
        REAL(wp), INTENT(IN) :: q_before(n_eqns)

        !> Mean conservative source rate.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> True if the candidate is physically admissible.
        LOGICAL, INTENT(OUT) :: admissible

        !> Staged conservative state after the Darcy substep.
        REAL(wp) :: q_after(n_eqns)

        !> Optional gas-loss operator selection.
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss

        !> True when carrier-gas withdrawal is enabled for this substep.
        LOGICAL :: do_gas_loss

        !> Frozen pressure diffusivity [m2/s].
        COMPLEX(wp) :: D_p

        !> Frozen concentration-dependent inhibition factor [-].
        COMPLEX(wp) :: inhibition

        !> Frozen exponential pressure relaxation rate [1/s].
        REAL(wp) :: pressure_decay_rate

        !> Frozen carrier mass-flux coefficient per unit excess pressure [kg/(m2 s Pa)].
        REAL(wp) :: mass_loss_per_pressure

        !> Integrated carrier mass removed per unit horizontal area [kg/m2].
        REAL(wp) :: gas_mass_loss

        !> Mixture mass per unit area after gas withdrawal [kg/m2].
        REAL(wp) :: mass_after

        !> Excess pore pressure after relaxation [Pa].
        REAL(wp) :: pressure_after

        !> Conservative excess-pressure inventory after relaxation [kg Pa/m2].
        REAL(wp) :: pressure_inventory

        !> Initial gross carrier mass per unit horizontal area [kg/m2].
        REAL(wp) :: gas_inventory

        !> Fraction of initial carrier inventory removed by Darcy [-].
        REAL(wp) :: withdrawn_gas_fraction

        !> Exact frozen-coefficient pressure decay factor [-].
        REAL(wp) :: exponential_factor

        !> Time integral of the unit-amplitude exponential decay [s].
        REAL(wp) :: decay_integral

        !> Gas mass-flux coefficient after optional gas-loss selection [kg/(m2 s Pa)].
        REAL(wp) :: active_mass_loss_coefficient

        !> True when the diffusion closure is defined for the local pore volume.
        LOGICAL :: active

        !> Frozen solid volume fractions, represented with zero imaginary perturbation [-].
        COMPLEX(wp) :: alpha_s(n_solid)

        !> Minimum depth used in the second diffusion denominator factor [m].
        REAL(wp), PARAMETER :: diffusion_depth_floor=1.0e-10_wp

        !> Declared gas outflow depth scale [m]; the outflow helper uses its own literal.
        REAL(wp), PARAMETER :: gas_h_min=1.0e-5_wp

        ! Stage the candidate and initialize zero rates; the caller owns the actual state.
        q_after=q_before
        rate=0.0_wp
        admissible=.FALSE.

        ! This kernel is invoked only for an explicitly selected Darcy source.
        ! Reject a negative or nonfinite integration duration.
        IF (interval<0.0_wp .OR. .NOT.ieee_is_finite(interval)) RETURN
        ! A positive initial mixture mass is required by the conservative pressure inventory.
        IF (q_before(idx_totMassEqn)<=0.0_wp) RETURN

        ! The existing closure treats nonpositive depth or temperature as an accepted no-op.
        IF (state%h<=0.0_wp .OR. state%T<=0.0_wp) THEN
        admissible=.TRUE.
        RETURN

        END IF

        ! Freeze diffusion and inhibition at the group entry state.
        alpha_s=CMPLX(state%alphas,0.0_wp,wp)
        CALL eval_pore_pressure_diffusion_factors(config,cache,CMPLX(state%h,0.0_wp,wp),                               &
            CMPLX(state%T,0.0_wp,wp),alpha_s,                                                                  &
            D_p, inhibition, active)
        ! Convert diffusivity into a relaxation rate using the vertical diffusion mode and regularized
        ! depth.
        pressure_decay_rate=0.0_wp
        IF (active) pressure_decay_rate=REAL((pi_g/2.0_wp)**2*D_p*inhibition,wp) /                    &
            (state%h*MAX(diffusion_depth_floor,state%h))
        mass_loss_per_pressure=0.0_wp
        ! Gas withdrawal requires both a gas carrier and activation by the selected layer.
        do_gas_loss=gas_flag .AND. config%gas_loss_flag
        IF (PRESENT(include_gas_loss)) do_gas_loss=do_gas_loss .AND. include_gas_loss
        ! Do not withdraw carrier from a state at or above maximum solid packing.
        IF (do_gas_loss .AND.                                                                                          &
            SUM(state%alphas)<maximum_solid_packing) THEN

        IF (state%exc_pore_pres>0.0_wp) THEN
            ! This velocity is linear in p_e with the frozen closures.
            ! Evaluate at p_e=1 Pa to obtain the mass-loss coefficient A.
            BLOCK
                !> Darcy outflow velocity evaluated at unit excess pressure [m/s].
                COMPLEX(wp) :: unit_pressure_outflow
                CALL pore_gas_loss_complex(config,cache,CMPLX(state%h,0.0_wp,wp),                                      &
                    CMPLX(state%T,0.0_wp,wp),                                                                          &
                    CMPLX(state%alphas,0.0_wp,wp),CMPLX(SUM(state%alphas),0.0_wp,wp),                                  &
                    CMPLX(state%rho_c,0.0_wp,wp),                                                                      &
                    CMPLX(1.0_wp,0.0_wp,wp), unit_pressure_outflow)
                mass_loss_per_pressure=state%rho_c*REAL(unit_pressure_outflow,wp)

            END BLOCK

        END IF

        END IF

        ! Initialize the unchanged mass and excess-pressure inventory for inactive relaxation.
        mass_after=q_before(idx_totMassEqn)
        pressure_after=state%exc_pore_pres
        pressure_inventory=mass_after*pressure_after
        gas_mass_loss=0.0_wp
        ! The frozen coefficients and excess pressure must be finite.
        IF (.NOT.ieee_is_finite(pressure_decay_rate) .OR. .NOT.ieee_is_finite(mass_loss_per_pressure) .OR.             &
            .NOT.ieee_is_finite(state%exc_pore_pres)) RETURN
        ! Negative decay or withdrawal coefficients do not represent the dissipative closure.
        IF (pressure_decay_rate<0.0_wp .OR. mass_loss_per_pressure<0.0_wp) RETURN
        admissible=.TRUE.

        ! Only positive excess pressure evolves over a positive interval; negative excess pressure is
        ! retained.
        IF (state%exc_pore_pres>0.0_wp .AND. interval>0.0_wp) THEN
        ! Recheck finite initial data before evaluating the exponential solution.
        IF (.NOT.ieee_is_finite(q_before(idx_totMassEqn)) .OR.                                                         &
                .NOT.ieee_is_finite(state%exc_pore_pres) .OR.                                                          &
                .NOT.ieee_is_finite(interval) .OR.                                                                     &
                .NOT.ieee_is_finite(pressure_decay_rate) .OR.                                                          &
                .NOT.ieee_is_finite(mass_loss_per_pressure)) RETURN
        ! Retain the existing sign checks before integrating the coupled system.
        IF (q_before(idx_totMassEqn)<=0.0_wp .OR. interval<0.0_wp .OR.                                                 &
                pressure_decay_rate<0.0_wp .OR. mass_loss_per_pressure<0.0_wp) RETURN

        ! Integrate the frozen linear pressure equation exactly.
        exponential_factor=EXP(-pressure_decay_rate*interval)
        pressure_after=state%exc_pore_pres*exponential_factor

        ! Pressure may relax independently of carrier mass withdrawal.
        active_mass_loss_coefficient=0.0_wp
        IF (do_gas_loss) active_mass_loss_coefficient=mass_loss_per_pressure

        IF (pressure_decay_rate>0.0_wp) THEN
            ! Stable evaluation of (1-exp(-lambda*dt))/lambda,
            ! including small lambda*dt without cancellation.
            IF (ABS(pressure_decay_rate*interval)<1.0e-5_wp) THEN
                decay_integral=interval*(1.0_wp-0.5_wp*pressure_decay_rate*interval+                                   &
                    (pressure_decay_rate*interval)**2/6.0_wp-                                                          &
                    (pressure_decay_rate*interval)**3/24.0_wp)
            ELSE
                decay_integral=(1.0_wp-exponential_factor)/pressure_decay_rate

            END IF
        ELSE
            decay_integral=interval

        END IF

        ! Integrate mass withdrawal using the time-dependent excess pressure rather than its initial
        ! value alone.
        gas_mass_loss=active_mass_loss_coefficient*state%exc_pore_pres*decay_integral
        mass_after=q_before(idx_totMassEqn)-gas_mass_loss
        ! Do not assemble a nonfinite candidate mass.
        IF (.NOT.ieee_is_finite(mass_after)) RETURN
        pressure_inventory=mass_after*pressure_after

        END IF

        ! Restrict integrated gas loss to the available carrier inventory.
        gas_inventory=q_before(idx_totMassEqn)
        gas_inventory=gas_inventory-SUM(q_before(                                                                      &
            idx_solidEqn_first:idx_solidEqn_last))

        ! An inventory with more solid mass than total mass is inadmissible.
        IF (gas_inventory<0.0_wp) THEN
        admissible=.FALSE.
        RETURN

        END IF
        ! Independent Darcy inventory limiter: do not withdraw more carrier
        ! mass than the frozen state contains. Preserve a positive total mass.
        IF (gas_mass_loss>0.0_wp) THEN
        gas_mass_loss=MIN(gas_mass_loss,MAX(0.0_wp,gas_inventory),                                                     &
                MAX(0.0_wp,q_before(idx_totMassEqn)-                                                                   &
                EPSILON(1.0_wp)*MAX(1.0_wp,q_before(idx_totMassEqn))))
        mass_after=q_before(idx_totMassEqn)-gas_mass_loss
        pressure_inventory=mass_after*pressure_after

        END IF

        ! A withdrawal requires nonnegative initial additional-gas masses.
        IF (n_add_gas>0 .AND. gas_mass_loss>0.0_wp) THEN
        IF (ANY(q_before(idx_addGasEqn_first:                                                                          &
                idx_addGasEqn_first+n_add_gas-1)<0.0_wp)) THEN
            admissible=.FALSE.
            RETURN

        END IF

        END IF

        ! Assemble the coupled conservative candidate, including pressure inventory.
        q_after(idx_totMassEqn)=mass_after
        q_after(idx_poreEqn)=pressure_inventory
        ! Withdraw horizontal momentum at the frozen mobile velocity.
        q_after(idx_uEqn)=q_before(idx_uEqn)-state%u*gas_mass_loss
        q_after(idx_vEqn)=q_before(idx_vEqn)-state%v*gas_mass_loss

        IF (gas_mass_loss>0.0_wp) THEN
        ! No gas is removed from solid-class conservative masses.
        ! Remove carrier sensible heat at the frozen temperature and carrier heat capacity.
        q_after(idx_engyEqn)=q_before(idx_engyEqn)-                                                                    &
                state%T*state%cp_c*gas_mass_loss

        IF (n_add_gas>0) THEN
            ! Withdraw each additional gas in its initial carrier mass proportion.
            withdrawn_gas_fraction=gas_mass_loss/gas_inventory
            q_after(idx_addGasEqn_first:                                                                               &
                    idx_addGasEqn_first+n_add_gas-1)=                                                                  &
                    q_before(idx_addGasEqn_first:                                                                      &
                    idx_addGasEqn_first+n_add_gas-1)*(1.0_wp-withdrawn_gas_fraction)

        END IF

        END IF

        ! Return the exact integrated conservative difference as a mean source; zero duration leaves
        ! zero rates.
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

    SUBROUTINE pore_gas_loss_complex(config,cache,flow_depth,temperature,solid_fractions,                              &
        total_solid_fraction,carrier_density,                                                                          &
        excess_pressure, gas_loss)

        !> Immutable Darcy closure parameters.
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Derived Pascal coefficients for inhibition.
        TYPE(pore_pressure_cache_type), INTENT(IN) :: cache

        !> Flow depth h [m].
        COMPLEX(wp), INTENT(IN) :: flow_depth

        !> Gas temperature T [K].
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Per-class solid volume fractions.
        COMPLEX(wp), INTENT(IN) :: solid_fractions(n_solid)

        !> Sum of solid volume fractions.
        COMPLEX(wp), INTENT(IN) :: total_solid_fraction

        !> Carrier-phase density [kg m^-3].
        COMPLEX(wp), INTENT(IN) :: carrier_density

        !> Excess pore pressure p_e [Pa].
        COMPLEX(wp), INTENT(IN) :: excess_pressure

        !> Inhibited upward carrier-gas loss velocity [m s^-1].
        COMPLEX(wp), INTENT(OUT) :: gas_loss

        !> Pressure diffusivity returned by the shared closure [m2/s].
        COMPLEX(wp) :: D_p

        !> Solid concentration inhibition factor [-].
        COMPLEX(wp) :: inhibition

        !> Ratio of permeability to kinematic viscosity [s].
        COMPLEX(wp) :: mobility

        !> Flow depth bounded below by the outflow regularization [m].
        COMPLEX(wp) :: effective_depth

        !> True when the pore-volume closure is defined.
        LOGICAL :: active

        ! Initialize zero outflow before checking the local closure.
        gas_loss=CMPLX(0.0_wp,0.0_wp,wp)
        CALL eval_pore_pressure_diffusion_factors(config,cache,flow_depth,temperature,solid_fractions,                 &
            D_p,inhibition,                                                                           &
            active, mobility)
        ! No admissible pore volume or dynamic permeability implies no Darcy outflow.
        IF (.NOT.active) RETURN
        ! The outflow law requires positive carrier density in its denominator.
        IF (REAL(carrier_density,wp)<=0.0_wp) RETURN
        ! Use the real depth to select the regularization branch while retaining complex perturbations
        ! on the smooth branch.
        effective_depth=MERGE(flow_depth,CMPLX(1.0e-5_wp,0.0_wp,wp),                                                   &
            REAL(flow_depth,wp)>1.0e-5_wp)
        ! Convert the excess pressure gradient to inhibited upward Darcy velocity.
        gas_loss=(pi_g/2.0_wp)*mobility*excess_pressure*inhibition/                                                    &
            (carrier_density*effective_depth)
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
    !> @param[out] mobility Optional permeability/kinematic-viscosity ratio [s].
    !> \param[out] active True when the state has carrier/pore volume for diffusion;
    !>                    otherwise both returned factors are their neutral defaults.
    !> \note Real parts select piecewise branches while smooth closure algebra retains
    !>       complex perturbations for complex-step differentiation.
    !******************************************************************************
    SUBROUTINE eval_pore_pressure_diffusion_factors(config,cache,flow_depth,temperature,solid_fractions,               &
        diffusion_coefficient,                                                                                         &
        inhibition, active, mobility)

        !> Immutable Darcy closure parameters.
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Derived Pascal coefficients for inhibition.
        TYPE(pore_pressure_cache_type), INTENT(IN) :: cache

        !> Complex-valued flow depth h [m].
        COMPLEX(wp), INTENT(IN) :: flow_depth

        !> Complex-valued gas/mixture temperature T [K].
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Complex-valued per-class solid volume fractions.
        COMPLEX(wp), INTENT(IN) :: solid_fractions(n_solid)

        !> Pressure-diffusion coefficient D [m^2 s^-1].
        COMPLEX(wp), INTENT(OUT) :: diffusion_coefficient

        !> Dimensionless solid-fraction inhibition factor I.
        COMPLEX(wp), INTENT(OUT) :: inhibition

        !> True when the state has carrier/pore volume for diffusion; otherwise both returned
        !> factors are their neutral defaults.
        LOGICAL, INTENT(OUT) :: active

        !> Optional permeability/kinematic-viscosity ratio [s].
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: mobility

        !> Adiabatic ideal-air compressibility at atmospheric pressure [1/Pa].
        COMPLEX(wp) :: gas_compressibility

        !> Ideal-air density at the local temperature and atmospheric pressure [kg/m3].
        COMPLEX(wp) :: rho_g

        !> Mobile pore-volume fraction, one minus total solid volume fraction [-].
        COMPLEX(wp) :: porosity

        !> Dynamic viscosity from the air Sutherland law [Pa s].
        COMPLEX(wp) :: mu_dyn

        !> Fixed or state-dependent intrinsic permeability [m2].
        COMPLEX(wp) :: permeability

        !> Selected gas kinematic viscosity [m2/s].
        COMPLEX(wp) :: nu

        !> Solid-volume-weighted Sauter mean particle diameter [m].
        COMPLEX(wp) :: d32

        !> Diameter-squared and solid-volume-weighted particle sphericity [-].
        COMPLEX(wp) :: mean_sphericity

        !> Total solid volume fraction [-].
        COMPLEX(wp) :: alpha_s_tot

        !> Polynomial transition from zero to one [-].
        COMPLEX(wp) :: smoothstep

        !> Clamped concentration coordinate across the inhibition transition [-].
        COMPLEX(wp) :: normalized_fraction

        !> Current term of the smoothstep polynomial [-].
        COMPLEX(wp) :: polynomial_term

        !> Concentration interval over which the diffusion multiplier decreases [-].
        COMPLEX(wp) :: transition_width

        !> Depth-dependent concentration at inhibition onset [-].
        COMPLEX(wp) :: dynamic_transition

        !> Ideal-air ratio of specific heats [-].
        REAL(wp) :: gamma_gas

        !> Index of a cached smoothstep coefficient.
        INTEGER :: i_coefficient

        ! Set neutral inhibition and zero diffusion for an inactive closure.
        diffusion_coefficient = CMPLX(0.0_wp, 0.0_wp, wp)
        inhibition = CMPLX(1.0_wp, 0.0_wp, wp)
        active = .FALSE.
        IF (PRESENT(mobility)) mobility=CMPLX(0.0_wp,0.0_wp,wp)

        ! A vanishing pore-volume fraction makes the diffusion denominator inadmissible.
        IF (REAL(1.0_wp-SUM(solid_fractions),wp) .LE. EPSILON(1.0_wp)) RETURN

        ! The dynamic permeability formula additionally requires nonzero solid volume.
        IF (config%dynamic_permeability_flag) THEN
            IF (REAL(SUM(solid_fractions),wp) .LE. EPSILON(1.0_wp)) RETURN

        END IF

        active = .TRUE.

        ! Use configured constant transport properties unless the selected closure replaces them.
        permeability = CMPLX(config%hydraulic_permeability, 0.0_wp, wp)
        nu = CMPLX(kin_visc_c, 0.0_wp, wp)
        ! Use atmospheric absolute pressure for ideal-air compressibility and density, not the excess
        ! pore pressure.
        gamma_gas = sp_heat_a / (sp_heat_a - sp_gas_const_a)
        gas_compressibility = 1.0_wp / (gamma_gas * pres)
        rho_g = pres / (sp_gas_const_a * temperature)
        porosity = 1.0_wp - SUM(solid_fractions)

        IF (config%dynamic_permeability_flag) THEN

            ! For a polydisperse mixture compute the Sauter diameter and weighted sphericity; a single
            ! class uses its own properties.
            IF (n_solid .GT. 1) THEN
                d32 = SUM(solid_fractions) / SUM(solid_fractions / diam_s)
                mean_sphericity = SUM(solid_fractions * diam_s**2 * sphericity_s) /                                    &
                    SUM(solid_fractions * diam_s**2)
            ELSE
                d32 = diam_s(1)
                mean_sphericity = sphericity_s(1)

            END IF

            ! Evaluate the Kozeny-Carman permeability using the effective grain size and pore fraction.
            permeability = (porosity**3.0_wp *                                                                   &
                (d32 * mean_sphericity)**2.0_wp) /                                                         &
                (150.0_wp * (1.0_wp - porosity)**2.0_wp)

        END IF

        ! The variable-viscosity option uses the air Sutherland correlation, not mixture Wilke
        ! viscosity.
        IF (gas_flag .AND. sutherland_flag) THEN
            mu_dyn = sutherland_viscosity(temperature,muRef_Suth,Tref_Suth,S_mu)
            nu = mu_dyn / rho_g

        END IF

        ! Return permeability divided by kinematic viscosity when requested by the outflow closure.
        IF (PRESENT(mobility)) mobility=permeability/nu
        ! Combine mobility, gas density, compressibility and pore volume into pressure diffusivity.
        diffusion_coefficient = permeability /                                                                   &
            (porosity * nu * rho_g *                                                      &
            gas_compressibility)

        ! Choose the configured concentration-dependent inhibition law.
        SELECT CASE (TRIM(ADJUSTL(config%f_inhibit_mode)))
        CASE ('OFF')
            inhibition = 1.0_wp

        ! The discontinuous inhibition law switches off diffusion at maximum packing.
        CASE ('STEP')
            IF (REAL(SUM(solid_fractions),wp) .LT. maximum_solid_packing) THEN
                inhibition = 1.0_wp
            ELSE
                inhibition = 0.0_wp

            END IF

        ! Use a fixed concentration for the onset of the smooth inhibition transition.
        CASE ('STATIC')
            ! A negative order cannot define the cached smoothstep polynomial.
            IF (config%N_inh .LT. 0) THEN
                WRITE(*,*) 'ERROR: N_inh must be >= 0. N_inh=', config%N_inh
                STOP

            END IF

            alpha_s_tot = SUM(solid_fractions)
            transition_width = maximum_solid_packing - config%alpha_trans
            ! Map concentration onto the unit interval; real parts select the clamped branches.
            normalized_fraction = (alpha_s_tot - config%alpha_trans) / transition_width
            IF (REAL(normalized_fraction,wp) .LT. 0.0_wp) normalized_fraction = 0.0_wp
            IF (REAL(normalized_fraction,wp) .GT. 1.0_wp) normalized_fraction = 1.0_wp
            smoothstep = CMPLX(0.0_wp, 0.0_wp, wp)

            ! Evaluate the cached smoothstep on the clamped concentration.
            DO i_coefficient = 0, config%N_inh
                polynomial_term = cache%pascal_coeff(i_coefficient) * normalized_fraction**(config%N_inh +             &
                    i_coefficient + 1)
                smoothstep = smoothstep + polynomial_term

            END DO

            inhibition = 1.0_wp - smoothstep

        ! Use the empirical depth-dependent concentration for inhibition onset.
        CASE ('DYNAMIC')
            dynamic_transition = 10.0_wp**(-0.28_wp) * flow_depth**0.12_wp

            ! Keep a positive transition width when the empirical onset reaches maximum packing.
            IF (REAL(dynamic_transition,wp) .GE. maximum_solid_packing) THEN
                dynamic_transition = 0.99_wp * maximum_solid_packing

            END IF

            IF (config%N_inh .LT. 0) THEN
                WRITE(*,*) 'ERROR: N_inh must be >= 0. N_inh=', config%N_inh
                STOP

            END IF

            alpha_s_tot = SUM(solid_fractions)
            transition_width = maximum_solid_packing - dynamic_transition
            ! Normalize concentration using the depth-dependent onset and clamp to the unit interval.
            normalized_fraction = (alpha_s_tot - dynamic_transition) / transition_width
            IF (REAL(normalized_fraction,wp) .LT. 0.0_wp) normalized_fraction = 0.0_wp
            IF (REAL(normalized_fraction,wp) .GT. 1.0_wp) normalized_fraction = 1.0_wp
            smoothstep = CMPLX(0.0_wp, 0.0_wp, wp)

            ! Evaluate the cached smoothstep on the clamped concentration.
            DO i_coefficient = 0, config%N_inh
                polynomial_term = cache%pascal_coeff(i_coefficient) * normalized_fraction**(config%N_inh +             &
                    i_coefficient + 1)
                smoothstep = smoothstep + polynomial_term

            END DO

            inhibition = 1.0_wp - smoothstep

        END SELECT

    END SUBROUTINE eval_pore_pressure_diffusion_factors

END MODULE pore_pressure_darcy_2d
