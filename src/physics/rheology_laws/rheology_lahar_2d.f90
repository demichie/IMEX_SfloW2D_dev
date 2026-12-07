!> @file rheology_lahar_2d.f90
!> @brief Combines concentration-dependent yield stress, viscosity and turbulent drag.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Lahar rheology: temperature-dependent viscosity, turbulent drag and yield stress.
!> \details With \f$T_C=T-273.15\f$, the carrier-fluid viscosity is
!> \f$\eta_f(T,C)=\alpha_1(T)\exp(\beta_1 C)\f$. Its piecewise temperature
!> factor is
!> \f[
!> \alpha_1(T)=\alpha_{1,\rm coeff}
!> \begin{cases}
!> 10^{-3}10^{1301/[998.333+8.1855(T_C-20)+0.00585(T_C-20)^2]-1.30223},
!>       & T_C<20,\\
!> 1.002\,10^{-3}10^{[1.3272(20-T_C)-0.001053(T_C-20)^2]/(T_C+105)},
!>       & T_C\ge20.
!> \end{cases}
!> \f]
!> The implicit momentum source
!> combines viscous and turbulent slope contributions,
!> \f[
!> S_v=\frac{\kappa\eta_f|\boldsymbol{u}|}
!>              {8\rho_m g h^2},\qquad
!> S_t=n_{td}^2|\boldsymbol{u}|^2h^{-4/3},\qquad
!> \boldsymbol{S}=-\frac{g\rho_mh(S_v+S_t)}
!>                       {|\boldsymbol{u}_h|}\boldsymbol{u}_h.
!> \f]
!> The semi-implicit yield term uses
!> \f$Y=\alpha_2[\exp(\beta_2 C)-1]\f$ and
!> \f$\boldsymbol{S}_y=-Y\boldsymbol{u}_h/|\boldsymbol{u}_h|\f$. The
!> \ref eval_rheology_lahar_implicit evaluates the viscous/turbulent drag and
!> \ref eval_rheology_lahar_semi_implicit evaluates the yield-stress term. The
!> real and complex overloads of \ref eval_lahar_fluid_viscosity implement
!> the same fluid-viscosity correlation.
!> \ref eval_rheology_lahar_analytic integrates the frozen polynomial
!> velocity source with depth, T and concentration explicit.
!********************************************************************************
MODULE rheology_lahar_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp, sp, four_thirds, neg_four_thirds
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE constitutive_parameters_2d, ONLY : grav, inv_grav
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                fatal_analytic_input_error, solve_exact_velocity_flow,                                                 &
                EXACT_FLOW_QUADRATIC_POLYNOMIAL
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_lahar_explicit
    PUBLIC :: eval_rheology_lahar_semi_implicit
    PUBLIC :: eval_rheology_lahar_implicit
    PUBLIC :: eval_rheology_lahar_implicit_real
    PUBLIC :: eval_rheology_lahar_analytic
    PUBLIC :: eval_lahar_fluid_viscosity
        INTERFACE eval_lahar_fluid_viscosity
            MODULE PROCEDURE eval_lahar_fluid_viscosity_real
            MODULE PROCEDURE eval_lahar_fluid_viscosity_complex
        END INTERFACE eval_lahar_fluid_viscosity

CONTAINS

    !> @brief Evaluate the complete explicit lahar momentum rate.
    !> @details Sum the REAL semi-implicit and implicit resistance terms evaluated at the
    !> same supplied physical state. No time integration or momentum update
    !> is performed by this rate evaluator.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_lahar_explicit(config, state, rate)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative horizontal momentum source vector [Pa].
        REAL(wp), INTENT(OUT) :: rate(2)

        !> Semi-implicit yield contribution to x-momentum [Pa].
        REAL(wp) :: semi_implicit_rate_x

        !> Semi-implicit yield contribution to y-momentum [Pa].
        REAL(wp) :: semi_implicit_rate_y

        !> Implicit viscous and, where applicable, turbulent x-momentum contribution [Pa].
        REAL(wp) :: implicit_rate_x

        !> Implicit viscous and, where applicable, turbulent y-momentum contribution [Pa].
        REAL(wp) :: implicit_rate_y

        ! Evaluate the two source partitions at the same physical state; no time advancement occurs.
        CALL eval_rheology_lahar_semi_implicit(config,state,semi_implicit_rate_x,semi_implicit_rate_y)
        CALL eval_rheology_lahar_implicit_real(config,state,implicit_rate_x,implicit_rate_y)
        rate=[semi_implicit_rate_x+implicit_rate_x,semi_implicit_rate_y+implicit_rate_y]
    END SUBROUTINE eval_rheology_lahar_explicit

    !> @brief Evaluate the semi-implicit lahar momentum rate.
    !> @details Evaluate yield strength alpha2*(exp(beta2*C)-1) from total solid volume
    !> fraction C. Divide by rho_m*g*max(h,1e-20 m) to form yield slope, then
    !> multiply by rho_m*g*h and project against horizontal velocity. Return
    !> zero at rest; the viscous and turbulent terms are evaluated separately.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_lahar_semi_implicit(config, state, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        !> Concentration-dependent yield stress [Pa].
        REAL(wp) :: tau_yield

        !> Dimensionless yield resistance slope [-].
        REAL(wp) :: yield_slope

        !> Yield resistance magnitude after depth regularization [Pa].
        REAL(wp) :: resistance_factor

        !> Depth floor used to regularize resistance denominators [m].
        REAL(wp), PARAMETER :: depth_threshold = 1.0E-20_wp

        !> Total solid volume fraction [-].
        REAL(wp) :: alphas_tot

        ! Compute the concentration controlling the yield strength.
        alphas_tot = SUM(state%alpha_s)
        rate_x = 0.0_wp
        rate_y = 0.0_wp
        ! A stationary state has no defined resistance direction; keep both rates zero.
        IF (.NOT. (state%mod_vel_tot>0.0_wp)) RETURN
        ! The exponential concentration law vanishes in the absence of solids.
        tau_yield = config%alpha2 * (EXP(config%beta2 * alphas_tot) - 1.0_wp)

        ! Regularize the denominator of the yield slope only; retain physical depth in the stress.
        IF (state%h .GT. depth_threshold) THEN
            yield_slope = tau_yield / (grav * state%rho_m * state%h)

        ELSE
            yield_slope = tau_yield / (grav * state%rho_m * depth_threshold)

        END IF

        ! Convert yield slope into basal stress and oppose horizontal motion.
        resistance_factor = grav * state%rho_m * state%h * yield_slope
        rate_x = -resistance_factor * state%u / state%mod_vel_hor
        rate_y = -resistance_factor * state%v / state%mod_vel_hor
    END SUBROUTINE eval_rheology_lahar_semi_implicit

    !> @brief Evaluate the COMPLEX implicit lahar momentum rate.
    !> @details Evaluate dynamic viscosity from temperature and solid volume fraction.
    !> Combine viscous and Manning-like turbulent slopes using the shared depth
    !> regularization (1e-10 m in single precision, 1e-20 m otherwise).
    !> Multiply by rho_m*g*h and project against horizontal velocity.
    !> Use the shared algebra with complex-step perturbations for Newton.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_lahar_implicit(config, state,rate_x,rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local COMPLEX physical state carrying Newton perturbations.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_y

        !> Effective lahar dynamic viscosity including the solid concentration factor [Pa s].
        COMPLEX(wp) :: mu_dyn

        !> Reciprocal physical flow depth on the unregularized branch [1/m].
        COMPLEX(wp) :: inverse_depth

        !> Dimensionless viscous resistance slope [-].
        COMPLEX(wp) :: viscous_slope

        !> Dimensionless Manning-like turbulent resistance slope [-].
        COMPLEX(wp) :: turbulent_slope

        !> Sum of viscous and turbulent resistance slopes [-].
        COMPLEX(wp) :: total_slope

        !> Total viscous and turbulent stress divided by horizontal speed [Pa s/m].
        COMPLEX(wp) :: resistance_factor

        !> Depth floor used to regularize resistance denominators [m].
        REAL(wp) :: depth_threshold

        INCLUDE 'rheology_lahar_drag.inc'
    END SUBROUTINE eval_rheology_lahar_implicit

    !> @brief Evaluate the REAL implicit lahar momentum rate.
    !> @details Evaluate dynamic viscosity from temperature and solid volume fraction.
    !> Combine viscous and Manning-like turbulent slopes using the shared depth
    !> regularization (1e-10 m in single precision, 1e-20 m otherwise).
    !> Multiply by rho_m*g*h and project against horizontal velocity.
    !> Use the same shared algebra as the COMPLEX Newton kernel.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_lahar_implicit_real(config, state,rate_x,rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        !> Effective lahar dynamic viscosity including the solid concentration factor [Pa s].
        REAL(wp) :: mu_dyn

        !> Reciprocal physical flow depth on the unregularized branch [1/m].
        REAL(wp) :: inverse_depth

        !> Dimensionless viscous resistance slope [-].
        REAL(wp) :: viscous_slope

        !> Dimensionless Manning-like turbulent resistance slope [-].
        REAL(wp) :: turbulent_slope

        !> Sum of viscous and turbulent resistance slopes [-].
        REAL(wp) :: total_slope

        !> Total viscous and turbulent stress divided by horizontal speed [Pa s/m].
        REAL(wp) :: resistance_factor

        !> Depth floor used to regularize resistance denominators [m].
        REAL(wp) :: depth_threshold

        INCLUDE 'rheology_lahar_drag.inc'
    END SUBROUTINE eval_rheology_lahar_implicit_real

    !> @brief Integrate lahar resistance with frozen non-velocity inputs.
    !> @details At fixed mixture density, depth, temperature, solid concentration and
    !> total-to-horizontal speed ratio, the lahar resistance gives a scalar equation
    !> dV/dt=-(a+b*V+c*V**2) for horizontal speed V. The constant term is yield
    !> resistance, the linear term is viscous drag and the quadratic term is turbulent
    !> drag. The solution stops at zero speed and preserves the initial direction.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_lahar_analytic(config, dt, state, speed_ratio, velocity_after)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Nonnegative source integration interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Frozen ratio of total speed to horizontal speed.
        REAL(wp), INTENT(IN) :: speed_ratio

        !> Updated horizontal Cartesian velocity [m/s].
        REAL(wp), INTENT(OUT) :: velocity_after(2)

        !> Horizontal Cartesian velocity at substep entry [m/s].
        REAL(wp) :: velocity_before(2)

        !> Total solid volume fraction [-].
        REAL(wp) :: alphas_tot

        !> Horizontal speed at substep entry [m/s].
        REAL(wp) :: mod_vel_hor_before

        !> Horizontal speed after frozen-coefficient integration [m/s].
        REAL(wp) :: mod_vel_hor_after

        !> Flow depth bounded below by the viscous regularization scale [m].
        REAL(wp) :: h_eff

        !> Depth floor used to regularize resistance denominators [m].
        REAL(wp) :: depth_threshold

        !> Effective lahar dynamic viscosity including the solid concentration factor [Pa s].
        REAL(wp) :: mu_dyn

        !> Concentration-dependent yield stress [Pa].
        REAL(wp) :: tau_yield

        !> Frozen yield deceleration coefficient [m/s2].
        REAL(wp) :: constant_drag

        !> Frozen linear speed decay coefficient [1/s].
        REAL(wp) :: linear_drag

        !> Frozen quadratic speed decay coefficient [1/m].
        REAL(wp) :: quadratic_drag

        ! Initialize the result to the original velocity and retain its horizontal direction.
        velocity_before = [state%u,state%v]
        alphas_tot = SUM(state%alpha_s)
        velocity_after = velocity_before
        mod_vel_hor_before = SQRT(SUM(velocity_before**2))
        ! Validate the duration and frozen state before evaluating inverse-depth or speed factors.
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, mod_vel_hor_before, 'lahar')
        ! Zero duration or initial rest requires no update; the initialized result is unchanged.
        IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN

        ! A positive mixture density is required to convert stress into acceleration.
        IF (state%rho_m .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive mixture density in lahar analytic solver')

        END IF

        ! Use the existing arithmetic-kind-dependent floor to limit inverse-depth powers.
        IF (wp .EQ. sp) THEN
            depth_threshold = 1.0E-10_wp

        ELSE
            depth_threshold = 1.0E-20_wp

        END IF

        ! Use the prescribed viscous depth floor without changing the physical layer mass.
        h_eff = MAX(state%h, depth_threshold)
        ! Evaluate the frozen temperature- and concentration-dependent viscosity.
        mu_dyn = eval_lahar_fluid_viscosity(config,state%T, alphas_tot)
        tau_yield = config%alpha2 * (EXP(config%beta2 * alphas_tot) - 1.0_wp)
        ! Divide yield resistance by mixture mass using the original yield-specific depth floor.
        constant_drag = tau_yield / (state%rho_m *                                                                &
                    MAX(state%h, 1.0E-20_wp))
        ! Convert viscous slope to linear speed decay with regularized depth.
        linear_drag = config%Kappa * mu_dyn * speed_ratio /                                                   &
                    (8.0_wp * state%rho_m * h_eff**2)
        ! Convert Manning-like turbulent resistance to quadratic speed decay.
        quadratic_drag = grav * (config%n_td**2) * speed_ratio**2 *                                                    &
                    h_eff**neg_four_thirds
        ! Integrate the scalar nonnegative speed with the shared exact-flow solver.
        CALL solve_exact_velocity_flow(EXACT_FLOW_QUADRATIC_POLYNOMIAL,                                                &
            [constant_drag, linear_drag, quadratic_drag], dt, mod_vel_hor_before, mod_vel_hor_after)
        ! Restore both Cartesian components along the initial direction.
        velocity_after = (mod_vel_hor_after / mod_vel_hor_before) * velocity_before
    END SUBROUTINE eval_rheology_lahar_analytic

    !> @brief Evaluate the REAL lahar dynamic viscosity.
    !> @details Use the shared piecewise water-temperature correlation and exponential
    !> solid-volume-fraction multiplier. The real temperature selects the branch;
    !> all intermediates remain in REAL arithmetic.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] T Local material temperature [K].
    !> @param[in] alphas_tot Total solid volume fraction.
    !> @return Dynamic viscosity [Pa s].
    FUNCTION eval_lahar_fluid_viscosity_real(config,T,alphas_tot) RESULT(mu_dyn)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Local material temperature [K].
        REAL(wp), INTENT(IN) :: T

        !> Total solid volume fraction.
        REAL(wp), INTENT(IN) :: alphas_tot

        !> Effective lahar dynamic viscosity including the solid concentration factor [Pa s].
        REAL(wp) :: mu_dyn

        !> Local temperature expressed in degrees Celsius [deg C].
        REAL(wp) :: temperature_celsius

        !> Base-ten exponent of the water viscosity correlation below 20 deg C [-].
        REAL(wp) :: cold_water_exponent

        !> Base-ten exponent of the water viscosity correlation at or above 20 deg C [-].
        REAL(wp) :: warm_water_exponent

        !> Temperature-dependent water viscosity scaled by alpha1_coeff [Pa s].
        REAL(wp) :: water_viscosity_scale

        INCLUDE 'rheology_lahar_viscosity.inc'
    END FUNCTION eval_lahar_fluid_viscosity_real

    !> @brief Evaluate the COMPLEX lahar dynamic viscosity.
    !> @details Use the shared piecewise water-temperature correlation and exponential
    !> solid-volume-fraction multiplier. The real temperature selects the branch;
    !> imaginary perturbations propagate through the active expression.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] T Local material temperature [K].
    !> @param[in] alphas_tot Total solid volume fraction.
    !> @return Complex dynamic viscosity [Pa s].
    FUNCTION eval_lahar_fluid_viscosity_complex(config,T,alphas_tot) RESULT(mu_dyn)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Local material temperature [K].
        COMPLEX(wp), INTENT(IN) :: T

        !> Total solid volume fraction.
        COMPLEX(wp), INTENT(IN) :: alphas_tot

        !> Effective lahar dynamic viscosity including the solid concentration factor [Pa s].
        COMPLEX(wp) :: mu_dyn

        !> Local temperature expressed in degrees Celsius [deg C].
        COMPLEX(wp) :: temperature_celsius

        !> Base-ten exponent of the water viscosity correlation below 20 deg C [-].
        COMPLEX(wp) :: cold_water_exponent

        !> Base-ten exponent of the water viscosity correlation at or above 20 deg C [-].
        COMPLEX(wp) :: warm_water_exponent

        !> Temperature-dependent water viscosity scaled by alpha1_coeff [Pa s].
        COMPLEX(wp) :: water_viscosity_scale

        INCLUDE 'rheology_lahar_viscosity.inc'
    END FUNCTION eval_lahar_fluid_viscosity_complex

END MODULE rheology_lahar_2d
