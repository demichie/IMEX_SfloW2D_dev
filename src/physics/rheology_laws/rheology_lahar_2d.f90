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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state


        REAL(wp), INTENT(OUT) :: rate(2)
        REAL(wp) :: sx,sy,ix,iy

        CALL eval_rheology_lahar_semi_implicit(config,state,sx,sy)
        CALL eval_rheology_lahar_implicit_real(config,state,ix,iy)
        rate=[sx+ix,sy+iy]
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
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state


        REAL(wp), INTENT(OUT) :: rate_x, rate_y
        REAL(wp) :: yield_strength, yield_slope, friction_term
        REAL(wp), PARAMETER :: depth_threshold = 1.0E-20_wp

        REAL(wp) :: alphas_tot

        alphas_tot = SUM(state%alphas)
        rate_x = 0.0_wp
        rate_y = 0.0_wp
        IF (.NOT. (state%mod_vel>0.0_wp)) RETURN
        yield_strength = config%alpha2 * (EXP(config%beta2 * alphas_tot) - 1.0_wp)

        IF (state%h .GT. depth_threshold) THEN
            yield_slope = yield_strength / (grav * state%rho_m * state%h)

        ELSE
            yield_slope = yield_strength / (grav * state%rho_m * depth_threshold)

        END IF

        friction_term = grav * state%rho_m * state%h * yield_slope
        rate_x = -friction_term * state%u / state%mod_vel_hor
        rate_y = -friction_term * state%v / state%mod_vel_hor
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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x,rate_y
        COMPLEX(wp) :: fluid_viscosity,inverse_depth,viscous_slope,turbulent_slope,total_slope,friction_term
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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(OUT) :: rate_x,rate_y
        REAL(wp) :: fluid_viscosity,inverse_depth,viscous_slope,turbulent_slope,total_slope,friction_term
        REAL(wp) :: depth_threshold

        INCLUDE 'rheology_lahar_drag.inc'
    END SUBROUTINE eval_rheology_lahar_implicit_real

    !> @brief Integrate lahar resistance with frozen non-velocity inputs.
    !> @details Freeze mixture density, depth, temperature, solid fraction and speed ratio.
    !> Form constant yield, linear viscous and quadratic turbulent decay terms
    !> using the implemented depth floors. Integrate the scalar polynomial flow,
    !> then recover both horizontal components along the original direction.
    !> A zero interval or initial rest leaves the supplied velocity unchanged.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_lahar_analytic(config, dt, state, speed_ratio, velocity_after)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: dt, speed_ratio
        REAL(wp), INTENT(OUT) :: velocity_after(2)
        REAL(wp) :: velocity_before(2), alphas_tot
        REAL(wp) :: speed_before, speed_after, effective_depth, depth_threshold
        REAL(wp) :: fluid_viscosity, yield_strength
        REAL(wp) :: constant_drag, linear_drag, quadratic_drag

        velocity_before = [state%u,state%v]
        alphas_tot = SUM(state%alphas)
        velocity_after = velocity_before
        speed_before = SQRT(SUM(velocity_before**2))
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, speed_before, 'lahar')
        IF (dt .EQ. 0.0_wp .OR. speed_before .EQ. 0.0_wp) RETURN

        IF (state%rho_m .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive mixture density in lahar analytic solver')

        END IF

        IF (wp .EQ. sp) THEN
            depth_threshold = 1.0E-10_wp

        ELSE
            depth_threshold = 1.0E-20_wp

        END IF

        effective_depth = MAX(state%h, depth_threshold)
        fluid_viscosity = eval_lahar_fluid_viscosity(config,state%T, alphas_tot)
        yield_strength = config%alpha2 * (EXP(config%beta2 * alphas_tot) - 1.0_wp)
        constant_drag = yield_strength / (state%rho_m *                                                                &
                    MAX(state%h, 1.0E-20_wp))
        linear_drag = config%Kappa * fluid_viscosity * speed_ratio /                                                   &
                    (8.0_wp * state%rho_m * effective_depth**2)
        quadratic_drag = grav * (config%n_td**2) * speed_ratio**2 *                                                    &
                    effective_depth**neg_four_thirds
        CALL solve_exact_velocity_flow(EXACT_FLOW_QUADRATIC_POLYNOMIAL,                                                &
            [constant_drag, linear_drag, quadratic_drag], dt, speed_before, speed_after)
        velocity_after = (speed_after / speed_before) * velocity_before
    END SUBROUTINE eval_rheology_lahar_analytic

    !> @brief Evaluate the REAL lahar dynamic viscosity.
    !> @details Use the shared piecewise water-temperature correlation and exponential
    !> solid-volume-fraction multiplier. The real temperature selects the branch;
    !> all intermediates remain in REAL arithmetic.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] T Local material temperature [K].
    !> @param[in] alphas_tot Total solid volume fraction.
    !> @return Dynamic viscosity [Pa s].
    FUNCTION eval_lahar_fluid_viscosity_real(config,T,alphas_tot) RESULT(fluid_viscosity)
        TYPE(rheology_config_type), INTENT(IN) :: config
        REAL(wp), INTENT(IN) :: T,alphas_tot
        REAL(wp) :: fluid_viscosity
        REAL(wp) :: temperature_celsius,exponent_a,exponent_b,alpha1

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
    FUNCTION eval_lahar_fluid_viscosity_complex(config,T,alphas_tot) RESULT(fluid_viscosity)
        TYPE(rheology_config_type), INTENT(IN) :: config
        COMPLEX(wp), INTENT(IN) :: T,alphas_tot
        COMPLEX(wp) :: fluid_viscosity
        COMPLEX(wp) :: temperature_celsius,exponent_a,exponent_b,alpha1

        INCLUDE 'rheology_lahar_viscosity.inc'
    END FUNCTION eval_lahar_fluid_viscosity_complex

END MODULE rheology_lahar_2d
