!> @file rheology_plastic_2d.f90
!> @brief Evaluates constant-strength plastic resistance proportional to mixture density.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Constant-strength plastic basal-friction model.
!> \details The model applies a speed-independent resisting strength
!> \f$\tau\f$ opposite to the horizontal flow direction:
!> \f[
!> \boldsymbol{S}=-\rho_m\tau\,\boldsymbol{u}_h/|\boldsymbol{u}|.
!> \f]
!> The supplied total speed is the normalization used by the implementation. The
!> source is zero when the caller indicates that the flow is not moving.
!> \ref eval_rheology_plastic_semi_implicit supplies the entire frozen resistance
!> for the implicit solve, while \ref eval_rheology_plastic_analytic
!> integrates its frozen velocity source exactly.
!> \c tau stores the model strength.
!********************************************************************************
MODULE rheology_plastic_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                solve_exact_velocity_flow, EXACT_FLOW_CONSTANT
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: plastic_strength, eval_rheology_plastic_explicit
    PUBLIC :: eval_rheology_plastic_semi_implicit
    PUBLIC :: eval_rheology_plastic_implicit
    PUBLIC :: eval_rheology_plastic_implicit_real
    PUBLIC :: eval_rheology_plastic_analytic

CONTAINS

    !> Yield stress [Pa], independent of the trial momentum.
    !> @brief Compute the Plastic yield stress.
    !> @details Multiply the specific strength by the mixture density.
    !> @param[in] config Layer rheology coefficients.
    !> @param[in] state Physical state at the current stage.
    !> @return Yield stress in Pa.
    PURE REAL(wp) FUNCTION plastic_strength(config,state)

        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Physical state at the current stage.
        TYPE(physical_state_real), INTENT(IN) :: state
        INCLUDE 'rheology_plastic_yield.inc'
    END FUNCTION plastic_strength

    !> Complete explicit rate at the supplied stage state.
    !> @brief Evaluate the explicit Plastic coefficient.
    !> @details Use the frozen yield stress divided by total speed for a moving cell.
    !> @param[in] config Layer rheology coefficients.
    !> @param[in] state Physical state at the current stage.
    !> @param[out] rate Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_plastic_explicit(config,state,rate)

        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Physical state at the current stage.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: rate
        CALL eval_rheology_plastic_semi_implicit(config,state,rate)
    END SUBROUTINE eval_rheology_plastic_explicit

    !> Frozen coefficient [Pa s/m]. The pointwise rate vanishes at rest.
    !> @brief Evaluate the semi implicit Plastic coefficient.
    !> @details Use the frozen yield stress divided by total speed for a moving cell.
    !> @param[in] config Layer rheology coefficients.
    !> @param[in] state Physical state at the current stage.
    !> @param[out] drag Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_plastic_semi_implicit(config,state,drag)

        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Physical state at the current stage.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: drag
        drag=0.0_wp
        IF (state%mod_vel_tot>0.0_wp) drag=-plastic_strength(config,state)/state%mod_vel_tot
    END SUBROUTINE eval_rheology_plastic_semi_implicit

    !> No trial-state resistance or complex-step derivative remains.
    !> @brief Evaluate the implicit Plastic coefficient.
    !> @details Return zero because the frozen update accounts for the full yield stress.
    !> @param[in] config Layer rheology coefficients.
    !> @param[in] state Physical state at the current stage.
    !> @param[out] drag Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_plastic_implicit(config,state,drag)

        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Physical state at the current stage.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        COMPLEX(wp), INTENT(OUT) :: drag
        drag=0.0_wp
    END SUBROUTINE eval_rheology_plastic_implicit

    !> @brief Evaluate the implicit real Plastic coefficient.
    !> @details Return zero because the frozen update accounts for the full yield stress.
    !> @param[in] config Layer rheology coefficients.
    !> @param[in] state Physical state at the current stage.
    !> @param[out] drag Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_plastic_implicit_real(config,state,drag)

        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Physical state at the current stage.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: drag
        drag=0.0_wp
    END SUBROUTINE eval_rheology_plastic_implicit_real

    !> @brief Integrate plastic resistance with frozen non-velocity inputs.
    !> @details Plastic resistance is proportional to mixture density and a constant density-specific
    !> strength tau [m2/s2]. The horizontal source is -rho_m*tau*u_h/U, where U is total speed. For
    !> frozen depth and speed ratio, horizontal speed decreases at tau/(h*speed_ratio) until it
    !> reaches zero; reversal is excluded.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[in] mod_vel_hor_before Initial horizontal speed [m/s].
    !> @param[out] mod_vel_hor_after Final horizontal speed [m/s].
    SUBROUTINE eval_rheology_plastic_analytic(config,dt,state,speed_ratio,mod_vel_hor_before, &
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
        ! Preserve the initial direction and initialize the unchanged-state result.
        ! Check the frozen state and integration duration before using depth or speed as divisors.
        mod_vel_hor_after=mod_vel_hor_before
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, mod_vel_hor_before, 'plastic')
        ! A zero duration or initial rest needs no velocity update.
        IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN
        ! Integrate the scalar speed law using the common exact-flow solver.
        CALL solve_exact_velocity_flow(EXACT_FLOW_CONSTANT, [config%tau/(state%h*speed_ratio)], dt, mod_vel_hor_before,&
            mod_vel_hor_after)
    END SUBROUTINE eval_rheology_plastic_analytic

END MODULE rheology_plastic_2d
