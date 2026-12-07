!> @file rheology_lava_2d.f90
!> @brief Evaluates temperature-dependent viscous and yield-stress basal resistance.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief temperature-dependent viscous and yield-stress lava rheology.
!> \details The implicit viscous drag uses a temperature-dependent kinematic
!> viscosity and a depth-averaged shear factor:
!> \f[
!> \gamma=\frac{3\nu_{\rm ref}}{h_*}
!>   \exp[-b(T-T_{\rm ref})],\qquad
!> \boldsymbol{S}_{v}=-\rho_m\gamma\boldsymbol{u}_h,
!> \f]
!> where \f$h_*=\max(h,10^{-10})\f$ in the depth branch selected by the
!> implementation. The semi-implicit yield-stress source is
!> \f$\boldsymbol{S}_{y}=-\tau_0\boldsymbol{u}_h/|\boldsymbol{u}|\f$.
!> \ref eval_rheology_lava_implicit evaluates the complex-valued viscous rate;
!> \ref eval_rheology_lava_semi_implicit evaluates the real-valued yield rate.
!> \c nu_ref, \c visc_par and \c tau0 are the model parameters. Thermal
!> cooling is owned by the thermal-source module, not by this rheology.
!> \ref eval_rheology_lava_analytic integrates the frozen affine velocity
!> source exactly with T and other non-velocity inputs explicit.
!********************************************************************************
MODULE rheology_lava_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                fatal_analytic_input_error, solve_exact_velocity_flow, EXACT_FLOW_AFFINE
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_lava_explicit
    PUBLIC :: eval_rheology_lava_semi_implicit
    PUBLIC :: eval_rheology_lava_implicit
    PUBLIC :: eval_rheology_lava_implicit_real
    PUBLIC :: eval_rheology_lava_analytic
    PUBLIC :: lava_kinematic_viscosity

CONTAINS

    !> @brief Evaluate the complete explicit lava momentum rate.
    !> @details Sum the REAL semi-implicit and implicit resistance terms evaluated at the
    !> same supplied physical state. No time integration or momentum update
    !> is performed by this rate evaluator.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_lava_explicit(config, state, rate)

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
        CALL eval_rheology_lava_semi_implicit(config,state,semi_implicit_rate_x,semi_implicit_rate_y)
        CALL eval_rheology_lava_implicit_real(config,state,implicit_rate_x,implicit_rate_y)
        rate=[semi_implicit_rate_x+implicit_rate_x,semi_implicit_rate_y+implicit_rate_y]
    END SUBROUTINE eval_rheology_lava_explicit

    !> @brief Evaluate the semi-implicit lava momentum rate.
    !> @details For a moving state, project the configured yield stress tau0 against the
    !> horizontal velocity normalized by total speed. Return zero at rest.
    !> The temperature-dependent viscous term belongs to the implicit kernel.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_lava_semi_implicit(config, state, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        rate_x = 0.0_wp
        rate_y = 0.0_wp
        ! The yield resistance has no defined direction at rest; return zero rates.
        IF (state%mod_vel_tot .LE. 0.0_wp) RETURN
        ! Project the prescribed yield stress against horizontal velocity using total speed.
        rate_x = -config%tau0 * state%u / state%mod_vel_tot
        rate_y = -config%tau0 * state%v / state%mod_vel_tot
    END SUBROUTINE eval_rheology_lava_semi_implicit

    !> @brief Evaluate the COMPLEX implicit lava momentum rate.
    !> @details Evaluate the common linear viscous kernel with temperature-dependent
    !> kinematic viscosity and inverse depth regularized at 1e-10 m. The rate
    !> remains linear in horizontal velocity at rest, retaining its derivative.
    !> Use the shared algebra with complex-step perturbations for Newton.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_lava_implicit(config, state, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local COMPLEX physical state carrying Newton perturbations.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_y

        !> Density-specific viscous resistance per unit horizontal speed [m/s].
        COMPLEX(wp) :: viscous_stress_per_speed

        !> Minimum depth in the viscous stress denominator [m].
        REAL(wp), PARAMETER :: viscous_depth_floor=1.0E-10_wp

        INCLUDE 'rheology_lava_viscous.inc'
    END SUBROUTINE eval_rheology_lava_implicit

    !> @brief Evaluate the REAL implicit lava momentum rate.
    !> @details Evaluate the common linear viscous kernel with temperature-dependent
    !> kinematic viscosity and inverse depth regularized at 1e-10 m. The rate
    !> remains linear in horizontal velocity at rest, retaining its derivative.
    !> Use the same shared algebra as the COMPLEX Newton kernel.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_lava_implicit_real(config, state, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        !> Density-specific viscous resistance per unit horizontal speed [m/s].
        REAL(wp) :: viscous_stress_per_speed

        !> Minimum depth in the viscous stress denominator [m].
        REAL(wp), PARAMETER :: viscous_depth_floor=1.0E-10_wp

        INCLUDE 'rheology_lava_viscous.inc'
    END SUBROUTINE eval_rheology_lava_implicit_real

    !> @brief Integrate lava resistance with frozen non-velocity inputs.
    !> @details At fixed temperature, density, depth and total-to-horizontal speed ratio,
    !> the lava law gives an affine speed equation dV/dt=-(a+b*V). The constant
    !> yield deceleration is tau0/(rho_m*h*speed_ratio), and the linear coefficient
    !> is 3*nu(T)/(h*max(h,1e-10 m)). The solution stops at rest without reversing
    !> direction. Thermal evolution and nonuniform-profile corrections belong to
    !> their respective operators, not to this uniform-profile law.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_lava_analytic(config, dt, state, speed_ratio, velocity_after)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Nonnegative source integration interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Frozen ratio of total speed to horizontal speed.
        REAL(wp), INTENT(IN) :: speed_ratio

        !> Horizontal Cartesian velocity at substep entry [m/s].
        REAL(wp) :: velocity_before(2)

        !> Updated horizontal Cartesian velocity [m/s].
        REAL(wp), INTENT(OUT) :: velocity_after(2)

        !> Minimum depth in the viscous stress denominator [m].
        REAL(wp), PARAMETER :: viscous_depth_floor = 1.0E-10_wp

        !> Horizontal speed at substep entry [m/s].
        REAL(wp) :: mod_vel_hor_before

        !> Horizontal speed after frozen-coefficient integration [m/s].
        REAL(wp) :: mod_vel_hor_after

        !> Flow depth bounded below by the viscous regularization scale [m].
        REAL(wp) :: h_eff

        !> Density-specific viscous resistance per unit horizontal speed [m/s].
        REAL(wp) :: viscous_stress_per_speed

        !> Frozen linear speed decay coefficient [1/s].
        REAL(wp) :: linear_drag

        !> Frozen yield deceleration coefficient [m/s2].
        REAL(wp) :: yield_drag

        ! Initialize the result to the original velocity and retain its horizontal direction.
        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        mod_vel_hor_before = SQRT(SUM(velocity_before**2))
        ! Validate the duration and frozen state before evaluating inverse-depth or speed factors.
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, mod_vel_hor_before, 'lava')
        ! Zero duration or initial rest requires no update; the initialized result is unchanged.
        IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN

        ! A positive mixture density is required to convert stress into acceleration.
        IF (state%rho_m .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive mixture density in lava analytic solver')

        END IF

        ! Use the prescribed viscous depth floor without changing the physical layer mass.
        h_eff = MAX(state%h, viscous_depth_floor)
        ! Evaluate the temperature-dependent viscous resistance with regularized depth.
        viscous_stress_per_speed = 3.0_wp * config%nu_ref / h_eff *                                          &
                    EXP(-config%visc_par * (state%T - config%T_ref))
        ! Divide the viscous stress coefficient by physical layer depth.
        linear_drag = viscous_stress_per_speed / state%h
        ! Convert yield stress to constant deceleration using mixture mass and the frozen speed ratio.
        yield_drag = config%tau0 / (state%rho_m * state%h * speed_ratio)
        ! Integrate the scalar nonnegative speed with the shared exact-flow solver.
        CALL solve_exact_velocity_flow(EXACT_FLOW_AFFINE, [yield_drag, linear_drag], dt, mod_vel_hor_before, &
            mod_vel_hor_after)
        ! Restore both Cartesian components along the initial direction.
        velocity_after = (mod_vel_hor_after / mod_vel_hor_before) * velocity_before
    END SUBROUTINE eval_rheology_lava_analytic

    !> @brief Evaluate the kinematic viscosity shared by rheology and deposition.
    !> @details Evaluate nu_ref*exp(-visc_par*(T-T_ref)) without depth or velocity
    !> regularization. This is a material property, not a momentum source.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] T Local material temperature [K].
    !> @return Kinematic viscosity [m2/s].
    PURE REAL(wp) FUNCTION lava_kinematic_viscosity(config,T) RESULT(nu)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Local material temperature [K].
        REAL(wp), INTENT(IN) :: T

        ! Evaluate the intrinsic kinematic viscosity without geometric depth regularization.
        nu=config%nu_ref*EXP(-config%visc_par*(T-config%T_ref))
    END FUNCTION lava_kinematic_viscosity

END MODULE rheology_lava_2d