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
    !> @param[out] rate Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_lava_explicit(config, state, rate)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Signed coefficient multiplying horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: rate

        REAL(wp) :: frozen,implicit_drag

        CALL eval_rheology_lava_semi_implicit(config,state,frozen)
        CALL eval_rheology_lava_implicit_real(config,state,implicit_drag)
        rate=frozen+implicit_drag
    END SUBROUTINE eval_rheology_lava_explicit

    !> @brief Evaluate the semi-implicit lava momentum rate.
    !> @details For a moving state, divide the signed yield stress by total speed. Return zero at rest.
    !> The temperature-dependent viscous term belongs to the implicit kernel.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] drag Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_lava_semi_implicit(config,state,drag)

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: drag
        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config
        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state
        drag=0.0_wp
        ! The yield resistance has no defined direction at rest; return zero rates.
        IF (state%mod_vel_tot .LE. 0.0_wp) RETURN
        ! Normalize the prescribed yield stress by total speed.
        drag=-config%tau0
        IF (ABS(state%mod_vel_tot)>0.0_wp) THEN
            drag=drag/state%mod_vel_tot
        ELSE
            drag=0.0_wp
        END IF
    END SUBROUTINE eval_rheology_lava_semi_implicit

    !> @brief Evaluate the COMPLEX implicit lava momentum rate.
    !> @details Evaluate the common linear viscous kernel with temperature-dependent
    !> kinematic viscosity and inverse depth regularized at 1e-10 m. The rate
    !> remains linear in horizontal velocity at rest, retaining its derivative.
    !> Use the shared algebra with complex-step perturbations for Newton.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[out] drag Signed resistance per unit horizontal velocity [Pa s/m].

    !> Signed coefficient multiplying unnormalized velocity.
    SUBROUTINE eval_rheology_lava_implicit(config,state,drag)

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        COMPLEX(wp), INTENT(OUT) :: drag

        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Physical state at the current stage.
        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp) :: viscous_stress_per_speed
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
    !> @param[out] drag Signed resistance per unit horizontal velocity [Pa s/m].

    !> Signed coefficient multiplying unnormalized velocity.
    SUBROUTINE eval_rheology_lava_implicit_real(config,state,drag)

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: drag

        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Physical state at the current stage.
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp) :: viscous_stress_per_speed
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
    !> @param[in] mod_vel_hor_before Initial horizontal speed [m/s].
    !> @param[out] mod_vel_hor_after Final horizontal speed [m/s].
    SUBROUTINE eval_rheology_lava_analytic(config,dt,state,speed_ratio,mod_vel_hor_before, &
            mod_vel_hor_after)

        !> Initial horizontal speed [m/s].
        REAL(wp), INTENT(IN) :: mod_vel_hor_before

        !> Final horizontal speed [m/s].
        REAL(wp), INTENT(OUT) :: mod_vel_hor_after
        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config
        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Nonnegative source integration interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Frozen ratio of total speed to horizontal speed.
        REAL(wp), INTENT(IN) :: speed_ratio
        REAL(wp), PARAMETER :: viscous_depth_floor = 1.0E-10_wp
        REAL(wp) :: h_eff
        REAL(wp) :: viscous_stress_per_speed
        REAL(wp) :: linear_drag
        REAL(wp) :: yield_drag
        ! Initialize the result to the original velocity and retain its horizontal direction.
        ! Validate the duration and frozen state before evaluating inverse-depth or speed factors.
        mod_vel_hor_after=mod_vel_hor_before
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
