!> @file rheology_analytic_utils_2d.f90
!> @brief Scalar frozen-coefficient velocity flow solvers.
!> @details Provides closed scalar decay maps, polynomial root helpers and safeguarded
!> reciprocal-rate integration for direction-preserving rheology substeps.

!********************************************************************************
!> @brief Scalar frozen-coefficient velocity flow solvers.
!> @details Solve the scalar autonomous speed equation dU/dt=-D(U) with non-velocity
!> inputs frozen by the caller. Simple laws use explicit formulas; other laws
!> invert separated elapsed-time integrals with closed primitives or adaptive
!> quadrature. Analytic integration here does not imply a closed formula for
!> every law or exact integration of the full coupled flow equations.
!********************************************************************************

MODULE rheology_analytic_utils_2d

    USE parameters_2d, ONLY : wp
    USE diagnostics_2d, ONLY : fatal_error
    USE, INTRINSIC :: iso_fortran_env, ONLY : error_unit
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: solve_quadratic_in_interval
    PUBLIC :: solve_cubic_in_interval
    PUBLIC :: lambert_w0
    PUBLIC :: solve_exact_velocity_flow
    PUBLIC :: EXACT_FLOW_CONSTANT, EXACT_FLOW_LINEAR, EXACT_FLOW_AFFINE
    PUBLIC :: EXACT_FLOW_QUADRATIC, EXACT_FLOW_QUADRATIC_POLYNOMIAL
    PUBLIC :: EXACT_FLOW_FROUDE, EXACT_FLOW_LUCAS
    PUBLIC :: EXACT_FLOW_MUI, EXACT_FLOW_MUI_VOELLMY
    PUBLIC :: validate_analytic_velocity_inputs
    PUBLIC :: fatal_analytic_input_error

    !> Constant deceleration.
    INTEGER, PARAMETER :: EXACT_FLOW_CONSTANT = 1
    !> Linear speed decay.
    INTEGER, PARAMETER :: EXACT_FLOW_LINEAR = 2
    !> Affine constant-plus-linear decay.
    INTEGER, PARAMETER :: EXACT_FLOW_AFFINE = 3
    !> Quadratic speed decay.
    INTEGER, PARAMETER :: EXACT_FLOW_QUADRATIC = 4
    !> Constant-plus-linear-plus-quadratic decay.
    INTEGER, PARAMETER :: EXACT_FLOW_QUADRATIC_POLYNOMIAL = 5
    !> Exponential Froude-dependent friction.
    INTEGER, PARAMETER :: EXACT_FLOW_FROUDE = 6
    !> Piecewise Lucas velocity weakening.
    INTEGER, PARAMETER :: EXACT_FLOW_LUCAS = 7
    !> Rational inertial-number friction.
    INTEGER, PARAMETER :: EXACT_FLOW_MUI = 8
    !> Rational inertial-number friction plus quadratic Voellmy drag.
    INTEGER, PARAMETER :: EXACT_FLOW_MUI_VOELLMY = 9

CONTAINS

        !> \brief Report a fatal error raised by an exact rheology flow routine.
        !> @details Forward the supplied failure to the shared fatal diagnostic routine.
        !> There is no recoverable local return from this error path.
        !> \param[in] message Diagnostic text describing the invalid input or failure.
    SUBROUTINE fatal_analytic_input_error(message)

            !> Diagnostic text describing the invalid input or failure.
            CHARACTER(LEN=*), INTENT(IN) :: message

            CALL fatal_error(message)

    END SUBROUTINE fatal_analytic_input_error

        !> \brief Validate inputs to a module-level exact velocity solve.
        !> \details Reject negative integration time, invalid depth or speed ratio, and nonfinite
        !> input
        !> before analytical source integration.
        !> \param[in] dt Exact-flow interval [s].
        !> \param[in] h Flow depth [m].
        !> \param[in] vel_ratio Ratio of total to horizontal speed.
        !> \param[in] mod_vel_hor_before Initial speed magnitude [m s^-1].
        !> \param[in] rheology_name Model name used to identify validation errors.
    SUBROUTINE validate_analytic_velocity_inputs(dt, h, vel_ratio, mod_vel_hor_before, rheology_name)

            !> Exact-flow interval [s].
            REAL(wp), INTENT(IN) :: dt

            !> Flow depth [m].
            REAL(wp), INTENT(IN) :: h

            !> Ratio of total to horizontal speed.
            REAL(wp), INTENT(IN) :: vel_ratio

            !> Initial speed magnitude [m s^-1].
            REAL(wp), INTENT(IN) :: mod_vel_hor_before

            !> Model name used to identify validation errors.
            CHARACTER(LEN=*), INTENT(IN) :: rheology_name

            IF (dt .LT. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Negative integration step in '//TRIM( rheology_name)//' exact solver')

            END IF

            ! No active integration requires the depth and direction scales.
            IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN

            IF (h .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Nonpositive flow depth in '//TRIM( rheology_name)//' analytic solver')

            END IF

            IF (vel_ratio .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Nonpositive mod_vel ratio in '//TRIM(                                 &
                        rheology_name)//' analytic solver')

            END IF

            IF (.NOT. ieee_is_finite(dt) .OR.                                                                          &
                        .NOT. ieee_is_finite(h) .OR.                                                                   &
                        .NOT. ieee_is_finite(vel_ratio) .OR.                                                           &
                        .NOT. ieee_is_finite(mod_vel_hor_before)) THEN
                CALL fatal_analytic_input_error('Nonfinite input in '//TRIM(rheology_name)// ' exact solver')

            END IF

    END SUBROUTINE validate_analytic_velocity_inputs

        !> \brief Integrate a frozen-coefficient, direction-preserving velocity source.
        !> @details Validate the model-specific coefficient count and finite inputs. Use closed
        !> constant, linear, affine and quadratic maps; delegate polynomial drag and
        !> remaining nonlinear cases to their scalar integrators. The Froude law has
        !> an explicit branch when the coefficient conditions permit it.
        !> \param[in] flow_model Exact-flow law identifier.
        !> \param[in] coefficients Model-specific frozen decay coefficients.
        !> \param[in] dt Integration interval [s].
        !> \param[in] mod_vel_hor_before Initial speed magnitude [m s^-1].
        !> \param[out] mod_vel_hor_after Integrated speed magnitude [m s^-1].
    SUBROUTINE solve_exact_velocity_flow(flow_model, coefficients, dt, mod_vel_hor_before, mod_vel_hor_after)

            !> Exact-flow law identifier.
            INTEGER, INTENT(IN) :: flow_model

            !> Model-specific frozen decay coefficients.
            REAL(wp), INTENT(IN) :: coefficients(:)

            !> Integration interval [s].
            REAL(wp), INTENT(IN) :: dt

            !> Initial speed magnitude [m s^-1].
            REAL(wp), INTENT(IN) :: mod_vel_hor_before

            !> Integrated speed magnitude [m s^-1].
            REAL(wp), INTENT(OUT) :: mod_vel_hor_after

            !> Constant deceleration coefficient [m/s2].
            REAL(wp) :: constant_drag

            !> Linear speed decay coefficient [1/s].
            REAL(wp) :: linear_drag

            !> Quadratic speed decay coefficient [1/m].
            REAL(wp) :: quadratic_drag

            !> Exponential decay factor [-].
            REAL(wp) :: exponent
            !> Amplitude of the shifted exponential friction term [-].
            REAL(wp) :: exponential_offset

            !> Frozen Froude normal acceleration [m/s2].
            REAL(wp) :: rate_constant

            !> Transformed scalar speed or constant friction coefficient, depending on branch.
            REAL(wp) :: value

            mod_vel_hor_after = mod_vel_hor_before

            IF (dt .LT. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Negative time step in exact velocity integrator')

            END IF

            IF (.NOT. ieee_is_finite(dt) .OR.                                                                          &
                        .NOT. ieee_is_finite(mod_vel_hor_before) .OR.                                                  &
                        .NOT. ALL(ieee_is_finite(coefficients))) THEN
                CALL fatal_analytic_input_error('Nonfinite input to exact velocity integrator')

            END IF

            ! Check the coefficient vector before evaluating any selected law.
            SELECT CASE (flow_model)
            CASE (EXACT_FLOW_CONSTANT, EXACT_FLOW_LINEAR, EXACT_FLOW_QUADRATIC)
                IF (SIZE(coefficients) .NE. 1)                                                                         &
                            CALL fatal_analytic_input_error('Invalid coefficient count for exact velocity flow')
            CASE (EXACT_FLOW_AFFINE)
                IF (SIZE(coefficients) .NE. 2)                                                                         &
                            CALL fatal_analytic_input_error('Invalid coefficient count for exact velocity flow')
            CASE (EXACT_FLOW_QUADRATIC_POLYNOMIAL)
                IF (SIZE(coefficients) .NE. 3)                                                                         &
                            CALL fatal_analytic_input_error('Invalid coefficient count for exact velocity flow')
            CASE (EXACT_FLOW_FROUDE)
                IF (SIZE(coefficients) .NE. 5)                                                                         &
                            CALL fatal_analytic_input_error('Invalid coefficient count for exact velocity flow')
            CASE (EXACT_FLOW_LUCAS)
                IF (SIZE(coefficients) .NE. 7)                                                                         &
                            CALL fatal_analytic_input_error('Invalid coefficient count for exact velocity flow')
            CASE (EXACT_FLOW_MUI)
                IF (SIZE(coefficients) .NE. 5)                                                                         &
                            CALL fatal_analytic_input_error('Invalid coefficient count for exact velocity flow')
            CASE (EXACT_FLOW_MUI_VOELLMY)
                IF (SIZE(coefficients) .NE. 6)                                                                         &
                            CALL fatal_analytic_input_error('Invalid coefficient count for exact velocity flow')
            CASE DEFAULT
                CALL fatal_analytic_input_error('Unknown exact velocity flow model')

            END SELECT

            ! After coefficient validation, zero duration or nonpositive speed is a no-op.
            IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .LE. 0.0_wp) RETURN

            SELECT CASE (flow_model)
            CASE (EXACT_FLOW_CONSTANT)
                mod_vel_hor_after = MAX(0.0_wp, mod_vel_hor_before - coefficients(1)*dt)
            CASE (EXACT_FLOW_LINEAR)
                mod_vel_hor_after = mod_vel_hor_before * EXP(-coefficients(1)*dt)
            CASE (EXACT_FLOW_AFFINE)
                constant_drag = coefficients(1)
                linear_drag = coefficients(2)

                ! Use the affine exponential map; its zero-linear limit is constant deceleration.
                IF (linear_drag .GT. 0.0_wp) THEN
                        exponent = EXP(-linear_drag*dt)
                        mod_vel_hor_after = MAX(0.0_wp, (mod_vel_hor_before + constant_drag/linear_drag)*              &
                                        exponent - constant_drag/linear_drag)

                ELSE
                        mod_vel_hor_after = MAX(0.0_wp, mod_vel_hor_before-constant_drag*dt)

                END IF

            CASE (EXACT_FLOW_QUADRATIC)
                quadratic_drag = coefficients(1)
                mod_vel_hor_after = mod_vel_hor_before /                                                               &
                            (1.0_wp + quadratic_drag*mod_vel_hor_before*dt)
            CASE (EXACT_FLOW_QUADRATIC_POLYNOMIAL)
                CALL solve_quadratic_polynomial_flow(coefficients, dt, mod_vel_hor_before, mod_vel_hor_after)
            CASE (EXACT_FLOW_FROUDE)
                ! A nonnegative shift and the prescribed coefficient ordering permit the explicit Froude map.
                IF (coefficients(3) .GE. 0.0_wp .AND.                                                                  &
                            coefficients(4) .GE. coefficients(5) .AND.                                                 &
                            coefficients(1) .GT. 0.0_wp) THEN
                        exponential_offset = (coefficients(4)-coefficients(5))*                                        &
                                        EXP(-coefficients(3))
                        rate_constant = coefficients(1)

                        ! A vanishing speed dependence reduces friction to a constant.
                        IF (coefficients(2) .LE. 0.0_wp .OR. exponential_offset .EQ. 0.0_wp) THEN
                                value = coefficients(5) + exponential_offset
                                mod_vel_hor_after = MAX(0.0_wp, mod_vel_hor_before-rate_constant*value*dt)

                        ! For positive limiting friction, the exponential speed transformation obeys an affine equation.
                        ! Use the existing small-denominator limit of the rational law.
                        ELSEIF (coefficients(5) .GT. 0.0_wp) THEN
                                value = coefficients(5)*EXP(coefficients(2)*mod_vel_hor_before) +                      &
                                            exponential_offset
                                value = value*EXP(-rate_constant*coefficients(2)*                                      &
                                            coefficients(5)*dt) - exponential_offset

                                ! The transformed solution has reached or crossed rest; stop before taking its
                                ! logarithm.
                                IF (value .LE. coefficients(5)) THEN
                                        mod_vel_hor_after = 0.0_wp

                                ELSE
                                        mod_vel_hor_after = LOG(value/coefficients(5))/coefficients(2)

                                END IF

                        ELSE
                                value = EXP(coefficients(2)*mod_vel_hor_before) -                                      &
                                            rate_constant*exponential_offset*coefficients(2)*dt

                                ! The zero-limiting-friction branch stops when the transformed speed reaches unity.
                                IF (value .LE. 1.0_wp) THEN
                                        mod_vel_hor_after = 0.0_wp

                                ELSE
                                        mod_vel_hor_after = LOG(value)/coefficients(2)

                                END IF

                        END IF

                ELSE
                        CALL solve_by_exact_time_integral(flow_model, coefficients, dt, mod_vel_hor_before,            &
                            mod_vel_hor_after)

                END IF

            CASE (EXACT_FLOW_LUCAS, EXACT_FLOW_MUI, EXACT_FLOW_MUI_VOELLMY)
                CALL solve_by_exact_time_integral(flow_model, coefficients, dt, mod_vel_hor_before, mod_vel_hor_after)

            END SELECT

    END SUBROUTINE solve_exact_velocity_flow

        !> \brief Select the largest real root of a quadratic in a closed interval.
        !> @details Handle linear and identically zero limits before the quadratic formula.
        !> Use a scaled discriminant tolerance and cancellation-resistant q formula,
        !> then select the largest root within the interval up to endpoint tolerance.
        !> \param[in] a Quadratic coefficient in a*x**2+b*x+c=0.
        !> \param[in] b Linear coefficient in a*x**2+b*x+c=0.
        !> \param[in] c Constant coefficient in a*x**2+b*x+c=0.
        !> \param[in] lower Lower bound of the closed root interval.
        !> \param[in] upper Upper bound of the closed root interval.
        !> \param[out] root Largest admissible root.
        !> \param[out] found True when at least one admissible real root exists.
    PURE SUBROUTINE solve_quadratic_in_interval(a, b, c, lower, upper, root, found)

            !> Quadratic coefficient in a*x**2+b*x+c=0.
            REAL(wp), INTENT(IN) :: a

            !> Linear coefficient in a*x**2+b*x+c=0.
            REAL(wp), INTENT(IN) :: b

            !> Constant coefficient in a*x**2+b*x+c=0.
            REAL(wp), INTENT(IN) :: c

            !> Lower bound of the closed root interval.
            REAL(wp), INTENT(IN) :: lower

            !> Upper bound of the closed root interval.
            REAL(wp), INTENT(IN) :: upper

            !> Largest admissible root.
            REAL(wp), INTENT(OUT) :: root

            !> True when at least one admissible real root exists.
            LOGICAL, INTENT(OUT) :: found

            !> Quadratic discriminant.
            REAL(wp) :: discriminant

            !> Roundoff-scaled discriminant tolerance.
            REAL(wp) :: discriminant_tolerance

            !> Nonnegative square root of the discriminant.
            REAL(wp) :: sqrt_discriminant
            !> Cancellation-resistant quadratic root numerator.
            REAL(wp) :: q

            !> Candidate real roots.
            REAL(wp) :: roots(2)

            !> Roundoff tolerance for interval endpoints.
            REAL(wp) :: interval_tolerance
            !> Candidate root index.
            INTEGER :: i

            root = 0.0_wp
            found = .FALSE.
            interval_tolerance = 32.0_wp * EPSILON(1.0_wp) *                                                           &
                        MAX(1.0_wp, ABS(lower), ABS(upper))

            ! A zero leading coefficient reduces the polynomial degree.
            IF (a .EQ. 0.0_wp) THEN

                IF (b .EQ. 0.0_wp) THEN

                        IF (c .EQ. 0.0_wp) THEN
                                root = upper
                                found = .TRUE.

                        END IF

                        RETURN

                END IF

                roots(1) = -c / b
                roots(2) = roots(1)

            ELSE
                discriminant = b*b - 4.0_wp*a*c
                discriminant_tolerance = 64.0_wp * EPSILON(1.0_wp) *                                                   &
                            MAX(TINY(1.0_wp), ABS(b*b), ABS(4.0_wp*a*c))
                ! Only negative discriminants beyond the arithmetic tolerance exclude real roots.
                IF (discriminant .LT. -discriminant_tolerance) RETURN
                discriminant = MAX(0.0_wp, discriminant)

                sqrt_discriminant = SQRT(discriminant)
                ! Choose the sign that avoids cancellation in the first quadratic root.
                q = -0.5_wp * (b + SIGN(sqrt_discriminant, b))

                ! The zero numerator requires the repeated-root formula instead of division by q.
                IF (q .EQ. 0.0_wp) THEN
                        roots = -b / (2.0_wp*a)

                ELSE
                        roots(1) = q / a
                        roots(2) = c / q

                END IF

            END IF

            DO i = 1, 2
                ! Reject candidates outside the closed interval, allowing only endpoint roundoff.
                IF (roots(i) .LT. lower - interval_tolerance) CYCLE
                IF (roots(i) .GT. upper + interval_tolerance) CYCLE

                IF (.NOT. found .OR. roots(i) .GT. root) THEN
                        root = MIN(upper, MAX(lower, roots(i)))
                        found = .TRUE.

                END IF

            END DO

    END SUBROUTINE solve_quadratic_in_interval

        !> \brief Select the largest real root of a cubic in a closed interval.
        !> @details Reduce to the quadratic helper for zero cubic coefficient. Depress the
        !> cubic and use Cardano or the trigonometric real-root formula depending on
        !> the scaled discriminant, including repeated roots. Select the largest
        !> admissible real root and clamp endpoint roundoff.
        !> \param[in] a Cubic coefficient in a*x**3+b*x**2+c*x+d=0.
        !> \param[in] b Quadratic coefficient in a*x**3+b*x**2+c*x+d=0.
        !> \param[in] c Linear coefficient in a*x**3+b*x**2+c*x+d=0.
        !> \param[in] d Constant coefficient in a*x**3+b*x**2+c*x+d=0.
        !> \param[in] lower Lower bound of the closed root interval.
        !> \param[in] upper Upper bound of the closed root interval.
        !> \param[out] root Largest admissible root.
        !> \param[out] found True when at least one admissible real root exists.
    PURE SUBROUTINE solve_cubic_in_interval(a, b, c, d, lower, upper, root, found)

            !> Cubic coefficient in a*x**3+b*x**2+c*x+d=0.
            REAL(wp), INTENT(IN) :: a

            !> Quadratic coefficient in a*x**3+b*x**2+c*x+d=0.
            REAL(wp), INTENT(IN) :: b

            !> Linear coefficient in a*x**3+b*x**2+c*x+d=0.
            REAL(wp), INTENT(IN) :: c

            !> Constant coefficient in a*x**3+b*x**2+c*x+d=0.
            REAL(wp), INTENT(IN) :: d

            !> Lower bound of the closed root interval.
            REAL(wp), INTENT(IN) :: lower

            !> Upper bound of the closed root interval.
            REAL(wp), INTENT(IN) :: upper

            !> Largest admissible root.
            REAL(wp), INTENT(OUT) :: root

            !> True when at least one admissible real root exists.
            LOGICAL, INTENT(OUT) :: found

            !> Largest admissible root of the degenerate quadratic.
            REAL(wp) :: quadratic_root

            !> Discriminant of the depressed cubic.
            REAL(wp) :: discriminant

            !> Roundoff-scaled discriminant tolerance.
            REAL(wp) :: discriminant_tolerance
            !> Linear coefficient of the depressed cubic.
            REAL(wp) :: p

            !> Constant coefficient of the depressed cubic.
            REAL(wp) :: q

            !> Translation from depressed to original cubic coordinate.
            REAL(wp) :: shift

            !> Trigonometric root angle [rad].
            REAL(wp) :: angle

            !> Amplitude of the three-real-root representation.
            REAL(wp) :: radius

            !> Real cube root in the repeated-root case.
            REAL(wp) :: u

            !> Candidate real roots.
            REAL(wp) :: roots(3)
            !> Roundoff tolerance for interval endpoints.
            REAL(wp) :: interval_tolerance
            !> True if the degenerate quadratic has an admissible root.
            LOGICAL :: quadratic_found
            !> Candidate root index.
            INTEGER :: i

            root = 0.0_wp
            found = .FALSE.

            ! A zero leading coefficient reduces the polynomial degree.
            IF (a .EQ. 0.0_wp) THEN
                CALL solve_quadratic_in_interval(b, c, d, lower, upper, quadratic_root, quadratic_found)
                root = quadratic_root
                found = quadratic_found
                RETURN

            END IF

            ! Translate to the depressed cubic before evaluating its discriminant.
            shift = b / (3.0_wp*a)
            p = c / a - 3.0_wp*shift**2
            q = 2.0_wp*shift**3 - shift*(c/a) + d/a
            discriminant = 0.25_wp*q*q + (p/3.0_wp)**3
            discriminant_tolerance = 64.0_wp * EPSILON(1.0_wp) *                                                       &
                        MAX(TINY(1.0_wp), ABS(0.25_wp*q*q), ABS((p/3.0_wp)**3))
            interval_tolerance = 32.0_wp * EPSILON(1.0_wp) *                                                           &
                        MAX(1.0_wp, ABS(lower), ABS(upper))

            ! Cardano's real cube roots give the unique real solution.
            IF (discriminant .GT. discriminant_tolerance) THEN
                roots(1) = SIGN(ABS(-0.5_wp*q + SQRT(discriminant))**(1.0_wp/3.0_wp),                                  &
                            -0.5_wp*q + SQRT(discriminant)) +                                                          &
                            SIGN(ABS(-0.5_wp*q - SQRT(discriminant))**(1.0_wp/3.0_wp),                                 &
                            -0.5_wp*q - SQRT(discriminant)) - shift
                roots(2:3) = roots(1)

            ! The discriminant tolerance selects the repeated-root limit.
            ELSEIF (discriminant .GE. -discriminant_tolerance) THEN
                u = SIGN(ABS(-0.5_wp*q)**(1.0_wp/3.0_wp), -0.5_wp*q)
                roots(1) = 2.0_wp*u - shift
                roots(2) = -u - shift
                roots(3) = roots(2)

            ELSE
                ! Use the trigonometric representation when three distinct real roots exist.
                radius = 2.0_wp * SQRT(-p/3.0_wp)
                angle = ACOS(MAX(-1.0_wp, MIN(1.0_wp,                                                                  &
                            (3.0_wp*q/(2.0_wp*p))*SQRT(-3.0_wp/p))))

                DO i = 1, 3
                        roots(i) = radius * COS((angle - 2.0_wp*ACOS(-1.0_wp)*                                         &
                                        REAL(i-1,wp))/3.0_wp) - shift

                END DO

            END IF

            DO i = 1, 3
                ! Reject candidates outside the closed interval, allowing only endpoint roundoff.
                IF (roots(i) .LT. lower - interval_tolerance) CYCLE
                IF (roots(i) .GT. upper + interval_tolerance) CYCLE

                IF (.NOT. found .OR. roots(i) .GT. root) THEN
                        root = MIN(upper, MAX(lower, roots(i)))
                        found = .TRUE.

                END IF

            END DO

    END SUBROUTINE solve_cubic_in_interval

        !> \brief Evaluate the principal real branch of Lambert W.
        !> \details Uses Halley's iteration to evaluate the special function defined
        !> by \f$W\exp(W)=x\f$ for \f$x\ge-1/e\f$.
        !> \param[in] argument Real argument.
        !> \param[out] value Principal real value \f$W_0(x)\f$.
        !> \param[out] success True when the real branch was evaluated.
    PURE SUBROUTINE lambert_w0(argument, value, success)

            !> Real argument.
            REAL(wp), INTENT(IN) :: argument

            !> Principal real value \f$W_0(x)\f$.
            REAL(wp), INTENT(OUT) :: value

            !> True when the real branch was evaluated.
            LOGICAL, INTENT(OUT) :: success

            !> Lower endpoint -1/e of the principal real branch.
            REAL(wp) :: branch_point

            !> Residual of W*exp(W)-argument.
            REAL(wp) :: residual

            !> Exponential of the current Lambert W iterate.
            REAL(wp) :: exponential_value

            !> Halley correction denominator.
            REAL(wp) :: denominator
            !> Halley update of the current iterate.
            REAL(wp) :: correction

            !> Relative arithmetic convergence tolerance.
            REAL(wp) :: tolerance

            !> Square-root expansion coordinate near the branch point.
            REAL(wp) :: p
            !> Halley iteration index.
            INTEGER :: iteration

            branch_point = -1.0_wp / EXP(1.0_wp)
            tolerance = 8.0_wp * EPSILON(1.0_wp)
            value = 0.0_wp
            success = .FALSE.

            ! No principal real Lambert W exists below the branch point.
            IF (argument .LT. branch_point - tolerance) RETURN

            ! W(0)=0 exactly, so no iteration is needed.
            IF (argument .EQ. 0.0_wp) THEN
                success = .TRUE.
                RETURN

            END IF

            ! Use the branch-point value directly within arithmetic tolerance.
            IF (argument .LE. branch_point + tolerance) THEN
                value = -1.0_wp
                success = .TRUE.
                RETURN

            END IF

            ! Initialize near the branch point using its square-root expansion; other ranges use logarithmic estimates.
            IF (argument .LT. -0.1_wp) THEN
                p = SQRT(2.0_wp * (EXP(1.0_wp)*argument + 1.0_wp))
                value = -1.0_wp + p - p*p/3.0_wp + 11.0_wp*p**3/72.0_wp

            ELSEIF (argument .LT. 1.0_wp) THEN
                value = LOG(1.0_wp + argument)

            ELSEIF (argument .LT. 3.0_wp) THEN
                value = 0.5_wp

            ELSE
                value = LOG(argument) - LOG(LOG(argument))

            END IF

            ! Refine the principal real branch with Halley's correction.
            DO iteration = 1, 100
                exponential_value = EXP(value)
                residual = value*exponential_value - argument
                denominator = exponential_value*(value + 1.0_wp) -                                                     &
                            (value + 2.0_wp)*residual/(2.0_wp*value + 2.0_wp)
                ! A zero Halley denominator cannot define a correction; retain failure status.
                IF (denominator .EQ. 0.0_wp) RETURN

                correction = residual / denominator
                value = value - correction

                ! Accept only a correction below the scaled arithmetic tolerance.
                IF (ABS(correction) .LE. tolerance * MAX(1.0_wp, ABS(value))) THEN
                        success = .TRUE.
                        RETURN

                END IF

            END DO

    END SUBROUTINE lambert_w0

        !> \brief Advance a polynomial drag law c + a*r + b*r**2.
        !> @details For nonnegative coefficients, handle vanishing constant or quadratic terms
        !> with closed limiting formulas. Otherwise subtract the requested time from
        !> the reciprocal-rate primitive and invert it by bisection on [0,U_before].
        !> Stop at zero if the interval exceeds the finite stopping time. Negative
        !> coefficients use the general integral solver.
        !> \param[in] coefficients Constant, linear, and quadratic drag coefficients.
        !> \param[in] dt Integration interval [s].
        !> \param[in] mod_vel_hor_before Initial speed magnitude [m s^-1].
        !> \param[out] mod_vel_hor_after Integrated speed magnitude [m s^-1].
    SUBROUTINE solve_quadratic_polynomial_flow(coefficients, dt, mod_vel_hor_before, mod_vel_hor_after)

            !> Constant, linear, and quadratic drag coefficients.
            REAL(wp), INTENT(IN) :: coefficients(:)

            !> Integration interval [s].
            REAL(wp), INTENT(IN) :: dt

            !> Initial speed magnitude [m s^-1].
            REAL(wp), INTENT(IN) :: mod_vel_hor_before

            !> Integrated speed magnitude [m s^-1].
            REAL(wp), INTENT(OUT) :: mod_vel_hor_after

            !> Maximum bisection iterations.
            INTEGER, PARAMETER :: max_iterations = 80
            !> Constant deceleration [m/s2].
            REAL(wp) :: constant_drag

            !> Linear speed decay coefficient [1/s].
            REAL(wp) :: linear_drag

            !> Quadratic speed decay coefficient [1/m].
            REAL(wp) :: quadratic_drag
            !> Lower endpoint of the final-speed bracket [m/s].
            REAL(wp) :: lower

            !> Upper endpoint of the final-speed bracket [m/s].
            REAL(wp) :: upper

            !> Trial final speed [m/s].
            REAL(wp) :: midpoint

            !> Required remaining time to rest [s].
            REAL(wp) :: target_primitive

            !> Primitive from zero speed to the current trial speed [s].
            REAL(wp) :: primitive
            !> Linear exponential decay factor [-].
            REAL(wp) :: exponential_factor

            !> Absolute speed-bracket convergence tolerance [m/s].
            REAL(wp) :: tolerance
            !> Bisection iteration index.
            INTEGER :: iteration

            constant_drag = coefficients(1)
            linear_drag = coefficients(2)
            quadratic_drag = coefficients(3)
            mod_vel_hor_after = mod_vel_hor_before

            ! Mixed-sign coefficients are delegated to the general reciprocal-rate solver.
            IF (MIN(constant_drag, linear_drag, quadratic_drag) .LT. 0.0_wp) THEN
                CALL solve_by_exact_time_integral(EXACT_FLOW_QUADRATIC_POLYNOMIAL, coefficients, dt,                   &
                    mod_vel_hor_before, mod_vel_hor_after)
                RETURN

            END IF

            ! The zero-yield limit has a closed linear-plus-quadratic map.
            IF (constant_drag .EQ. 0.0_wp) THEN

                IF (linear_drag .GT. 0.0_wp) THEN
                        exponential_factor = EXP(-linear_drag*dt)
                        mod_vel_hor_after = mod_vel_hor_before*exponential_factor /                                    &
                                        (1.0_wp + (quadratic_drag*mod_vel_hor_before/linear_drag)*                     &
                                        (1.0_wp-exponential_factor))

                ELSEIF (quadratic_drag .GT. 0.0_wp) THEN
                        mod_vel_hor_after = mod_vel_hor_before /                                                       &
                                        (1.0_wp+quadratic_drag*mod_vel_hor_before*dt)

                END IF

                RETURN

            END IF

            ! The zero-quadratic limit has a closed affine or constant map.
            IF (quadratic_drag .EQ. 0.0_wp) THEN

                IF (linear_drag .GT. 0.0_wp) THEN
                        exponential_factor = EXP(-linear_drag*dt)
                        mod_vel_hor_after = MAX(0.0_wp, (mod_vel_hor_before+constant_drag/linear_drag)*                &
                                        exponential_factor-constant_drag/linear_drag)

                ELSE
                        mod_vel_hor_after = MAX(0.0_wp, mod_vel_hor_before-constant_drag*dt)

                END IF

                RETURN

            END IF

            ! For positive yield and quadratic resistance, compute the time-to-rest primitive.
            primitive = quadratic_decay_time(mod_vel_hor_before, constant_drag,                                        &
                        linear_drag, quadratic_drag)
            target_primitive = primitive-dt

            ! The requested interval exhausts the stopping time; do not reverse velocity.
            IF (target_primitive .LE. 0.0_wp) THEN
                mod_vel_hor_after = 0.0_wp
                RETURN

            END IF

            lower = 0.0_wp
            upper = mod_vel_hor_before
            tolerance = 32.0_wp*EPSILON(1.0_wp)*MAX(1.0_wp, mod_vel_hor_before)

            ! Invert the elapsed-time relation within a physical speed bracket.
            DO iteration = 1, max_iterations
                midpoint = lower+0.5_wp*(upper-lower)
                ! No representable interior midpoint remains.
                IF (midpoint .EQ. lower .OR. midpoint .EQ. upper) EXIT
                primitive = quadratic_decay_time(midpoint, constant_drag,                                              &
                            linear_drag, quadratic_drag)

                ! The primitive increases with speed, so a smaller primitive raises the lower bracket.
                IF (primitive .LT. target_primitive) THEN
                        lower = midpoint

                ELSE
                        upper = midpoint

                END IF

                ! The speed bracket satisfies the prescribed arithmetic tolerance.
                IF (upper-lower .LE. tolerance) EXIT

            END DO

            IF (iteration .GT. max_iterations) THEN
                CALL fatal_analytic_input_error('Polynomial exact velocity inversion failed to converge')

            END IF

            mod_vel_hor_after = lower+0.5_wp*(upper-lower)

    END SUBROUTINE solve_quadratic_polynomial_flow

        !> \brief Evaluate the elapsed time for a quadratic polynomial decay law.
        !> @details Evaluate the integral from zero to the supplied speed of 1/(c+a*U+b*U**2).
        !> The discriminant 4*b*c-a**2 selects rational, arctangent or logarithmic
        !> primitives. The polynomial flow solver calls this in its nondegenerate
        !> positive-constant and positive-quadratic branch.
        !> \param[in] mod_vel_hor Speed at which to evaluate the separated time integral [m s^-1].
        !> \param[in] constant_drag Constant decay coefficient.
        !> \param[in] linear_drag Linear decay coefficient.
        !> \param[in] quadratic_drag Quadratic decay coefficient.
        !> \return Elapsed time from zero speed to the supplied speed [s].
    PURE FUNCTION quadratic_decay_time(mod_vel_hor, constant_drag, linear_drag,                                        &
                quadratic_drag) RESULT(time)

            !> Speed at which to evaluate the separated time integral [m s^-1].
            REAL(wp), INTENT(IN) :: mod_vel_hor

            !> Constant decay coefficient.
            REAL(wp), INTENT(IN) :: constant_drag

            !> Linear decay coefficient.
            REAL(wp), INTENT(IN) :: linear_drag

            !> Quadratic decay coefficient.
            REAL(wp), INTENT(IN) :: quadratic_drag

            !> Time to rest from the supplied speed [s].
            REAL(wp) :: time

            !> Quantity 4*b*c-a**2 selecting the primitive [1/s2].
            REAL(wp) :: discriminant

            !> Square root of the absolute discriminant [1/s].
            REAL(wp) :: root_discriminant

            !> Linear denominator derivative at the evaluation speed [1/s].
            REAL(wp) :: numerator

            !> Dimensionless logarithmic argument [-].
            REAL(wp) :: denominator

            discriminant = 4.0_wp*quadratic_drag*constant_drag-linear_drag**2
            ! Use the repeated-root primitive near the discriminant-zero limit.
            IF (ABS(discriminant) .LE. 64.0_wp*EPSILON(1.0_wp)*                                                        &
                        MAX(1.0_wp, linear_drag**2,                                                                    &
                        4.0_wp*quadratic_drag*constant_drag)) THEN
                time = 2.0_wp/linear_drag - 2.0_wp/                                                                    &
                            (2.0_wp*quadratic_drag*mod_vel_hor+linear_drag)

            ! A positive discriminant in this sign convention gives an arctangent primitive.
            ELSEIF (discriminant .GT. 0.0_wp) THEN
                root_discriminant = SQRT(discriminant)
                time = 2.0_wp/root_discriminant *                                                                      &
                            (ATAN((2.0_wp*quadratic_drag*mod_vel_hor+linear_drag)/                                     &
                            root_discriminant)-ATAN(linear_drag/root_discriminant))

            ELSE
                root_discriminant = SQRT(-discriminant)
                numerator = 2.0_wp*quadratic_drag*mod_vel_hor + linear_drag
                denominator = (numerator-root_discriminant) /                                                          &
                            (numerator+root_discriminant)
                time = (LOG(denominator)-LOG((linear_drag-root_discriminant)/                                          &
                            (linear_drag+root_discriminant)))/root_discriminant

            END IF

    END FUNCTION quadratic_decay_time

        !> \brief Invert the separated time integral for nonlinear velocity-decay laws.
        !> @details If the initial decay rate is nonpositive, retain the entry speed. When
        !> D(0)>0, compute the stopping time first. Bisect the final speed within
        !> [0,U_before] using the integral from that speed to U_before. Stop at an
        !> unrepresentable midpoint or a 32-epsilon scaled interval; failure after
        !> 80 iterations is fatal.
        !> \param[in] flow_model Exact-flow law identifier.
        !> \param[in] coefficients Model-specific frozen decay coefficients.
        !> \param[in] dt Integration interval [s].
        !> \param[in] mod_vel_hor_before Initial speed magnitude [m s^-1].
        !> \param[out] mod_vel_hor_after Integrated speed magnitude [m s^-1].
    SUBROUTINE solve_by_exact_time_integral(flow_model, coefficients, dt, mod_vel_hor_before, mod_vel_hor_after)

            !> Exact-flow law identifier.
            INTEGER, INTENT(IN) :: flow_model

            !> Model-specific frozen decay coefficients.
            REAL(wp), INTENT(IN) :: coefficients(:)

            !> Integration interval [s].
            REAL(wp), INTENT(IN) :: dt

            !> Initial speed magnitude [m s^-1].
            REAL(wp), INTENT(IN) :: mod_vel_hor_before

            !> Integrated speed magnitude [m s^-1].
            REAL(wp), INTENT(OUT) :: mod_vel_hor_after

            !> Maximum final-speed bisection iterations.
            INTEGER, PARAMETER :: max_iterations = 80
            !> Scaled arithmetic bracket tolerance factor [-].
            REAL(wp), PARAMETER :: relative_tolerance = 32.0_wp*EPSILON(1.0_wp)
            !> Lower endpoint of the final-speed bracket [m/s].
            REAL(wp) :: lower

            !> Upper endpoint of the final-speed bracket [m/s].
            REAL(wp) :: upper

            !> Trial final speed [m/s].
            REAL(wp) :: midpoint

            !> Integrated time from initial speed to trial speed [s].
            REAL(wp) :: elapsed

            !> Integrated time to zero speed [s].
            REAL(wp) :: stop_time

            !> Absolute speed-bracket tolerance [m/s].
            REAL(wp) :: tolerance
            !> Bisection iteration index.
            INTEGER :: iteration

            mod_vel_hor_after = mod_vel_hor_before

            ! The general decay solver does not advance an initially nonpositive resistance.
            IF (velocity_decay_rate(flow_model, coefficients, mod_vel_hor_before) .LE.                                 &
                        0.0_wp) RETURN

            ! Evaluate finite stopping time when the resistance at zero speed is positive.
            IF (velocity_decay_rate(flow_model, coefficients, 0.0_wp) .GT. 0.0_wp) THEN
                stop_time = integrate_inverse_decay_rate(flow_model, coefficients,                                     &
                            0.0_wp, mod_vel_hor_before)

                ! A step reaching rest returns zero speed.
                IF (dt .GE. stop_time) THEN
                        mod_vel_hor_after = 0.0_wp
                        RETURN

                END IF

            END IF

            lower = 0.0_wp
            upper = mod_vel_hor_before

            ! Invert the elapsed-time relation within a physical speed bracket.
            DO iteration = 1, max_iterations
                ! Bisect the current interval; reuse its existing endpoint and midpoint samples.
                midpoint = lower + 0.5_wp*(upper-lower)
                ! No representable interior midpoint remains.
                IF (midpoint .EQ. lower .OR. midpoint .EQ. upper) EXIT
                elapsed = integrate_inverse_decay_rate(flow_model, coefficients,                                       &
                            midpoint, mod_vel_hor_before)

                ! A longer elapsed time means the trial speed is too low.
                IF (elapsed .GT. dt) THEN
                        lower = midpoint

                ELSE
                        upper = midpoint

                END IF

                tolerance = relative_tolerance*MAX(1.0_wp, mod_vel_hor_before)
                ! The speed bracket satisfies the prescribed arithmetic tolerance.
                IF (upper-lower .LE. tolerance) EXIT

            END DO

            IF (iteration .GT. max_iterations) THEN
                CALL fatal_analytic_input_error('Exact velocity time-integral inversion failed to converge')

            END IF

            mod_vel_hor_after = lower + 0.5_wp*(upper-lower)

    END SUBROUTINE solve_by_exact_time_integral

        !> \brief Evaluate the frozen-coefficient scalar velocity-decay rate.
        !> \details Evaluate the nonnegative scalar drag rate for the selected exact-flow law.
        !> \param[in] flow_model Identifier of exact scalar flow law.
        !> \param[in] coefficients Frozen coefficients defining the scalar decay law.
        !> \param[in] mod_vel_hor Horizontal scalar speed used by the frozen decay law [m/s].
        !> \return Computed rate for the requested model and inputs.
    PURE FUNCTION velocity_decay_rate(flow_model, coefficients, mod_vel_hor)                                           &
                RESULT(rate)

            !> Identifier of exact scalar flow law.
            INTEGER, INTENT(IN) :: flow_model

            !> Frozen coefficients defining the scalar decay law.
            REAL(wp), INTENT(IN) :: coefficients(:)

            !> Horizontal scalar speed used by the frozen decay law [m/s].
            REAL(wp), INTENT(IN) :: mod_vel_hor

            !> Scalar resistance deceleration [m/s2].
            REAL(wp) :: rate

            !> Perturbed total speed entering the Lucas friction law [m/s].
            REAL(wp) :: friction_speed

            SELECT CASE (flow_model)
            CASE (EXACT_FLOW_QUADRATIC_POLYNOMIAL)
                rate = coefficients(1) + coefficients(2)*mod_vel_hor +                                                 &
                            coefficients(3)*mod_vel_hor**2
            CASE (EXACT_FLOW_FROUDE)
                ! Clamp the shifted Froude friction argument at zero.
                IF (coefficients(2)*mod_vel_hor+coefficients(3) .LE. 0.0_wp) THEN
                        rate = coefficients(1)*coefficients(4)

                ELSE
                        rate = coefficients(1) * (coefficients(5) +                                                    &
                                        (coefficients(4)-coefficients(5))*EXP(                                         &
                                        -coefficients(2)*mod_vel_hor-coefficients(3)))

                END IF

            CASE (EXACT_FLOW_LUCAS)
                ! Evaluate the Lucas law at the shifted total speed, not the horizontal speed alone.
                friction_speed = coefficients(2)*mod_vel_hor + coefficients(3)
                IF (coefficients(7) .GT. 0.5_wp .OR.                                                                   &
                            friction_speed .LT. coefficients(6)) THEN
                        rate = coefficients(1)*coefficients(4)

                ELSEIF (friction_speed .GT. 0.0_wp) THEN
                        rate = coefficients(1)*(coefficients(5) +                                                      &
                                        (coefficients(4)-coefficients(5))*coefficients(6)/friction_speed)

                ELSE
                        rate = coefficients(1)*coefficients(4)

                END IF

            CASE (EXACT_FLOW_MUI)
                IF (coefficients(4)+coefficients(5)*mod_vel_hor .GT. TINY(1.0_wp)) THEN
                        rate = (coefficients(1) + coefficients(2)*mod_vel_hor +                                        &
                                        coefficients(3)*mod_vel_hor**2) /                                              &
                                        (coefficients(4) + coefficients(5)*mod_vel_hor)

                ! Use the existing small-denominator limit of the rational law.
                ELSEIF (coefficients(5) .GT. 0.0_wp) THEN
                        rate = coefficients(2)/coefficients(5)

                ELSE
                        rate = 0.0_wp

                END IF

            CASE (EXACT_FLOW_MUI_VOELLMY)
                IF (coefficients(4)+coefficients(5)*mod_vel_hor .GT. TINY(1.0_wp)) THEN
                        rate = (coefficients(1) + coefficients(2)*mod_vel_hor +                                        &
                                        coefficients(3)*mod_vel_hor**2) /                                              &
                                        (coefficients(4) + coefficients(5)*mod_vel_hor) +                              &
                                        coefficients(6)*mod_vel_hor**2

                ! Use the existing small-denominator limit of the rational law.
                ELSEIF (coefficients(5) .GT. 0.0_wp) THEN
                        rate = coefficients(2)/coefficients(5) + coefficients(6)*mod_vel_hor**2

                ELSE
                        rate = 0.0_wp

                END IF

            CASE DEFAULT
                rate = 0.0_wp

            END SELECT

    END FUNCTION velocity_decay_rate

        !> \brief Integrate the reciprocal scalar decay rate.
        !> @details Use the closed definite primitive for the mu(I) law. Split Froude and
        !> Lucas integration at any internal branch transition, so each quadrature
        !> interval uses its appropriate rate expression. Empty intervals give zero.
        !> \param[in] flow_model Identifier of exact scalar flow law.
        !> \param[in] coefficients Frozen coefficients defining the scalar decay law.
        !> \param[in] lower Lower integration or search bound.
        !> \param[in] upper Upper integration or search bound.
        !> \return Computed integral for the requested model and inputs.
    FUNCTION integrate_inverse_decay_rate(flow_model, coefficients, lower,                                         &
                upper) RESULT(integral)

            !> Identifier of exact scalar flow law.
            INTEGER, INTENT(IN) :: flow_model

            !> Frozen coefficients defining the scalar decay law.
            REAL(wp), INTENT(IN) :: coefficients(:)

            !> Lower integration or search bound.
            REAL(wp), INTENT(IN) :: lower

            !> Upper integration or search bound.
            REAL(wp), INTENT(IN) :: upper

            !> Integrated elapsed time [s].
            REAL(wp) :: integral

            !> Internal speed at a constitutive branch transition [m/s].
            REAL(wp) :: branch_speed

            ! An empty or reversed integration interval contributes zero elapsed time.
            IF (upper .LE. lower) THEN
                integral = 0.0_wp
                RETURN

            END IF

            ! mu(I) has a rational inverse drag rate with an elementary
            ! primitive. Avoid quadrature of its sharp low-speed variation.
            IF (flow_model==EXACT_FLOW_MUI) THEN
                integral = integrate_inverse_mui_closed(coefficients,lower,upper)
                RETURN
            END IF

            IF (flow_model==EXACT_FLOW_MUI_VOELLMY) THEN
                integral = integrate_inverse_mui_voellmy(coefficients, lower, upper)
                RETURN
            END IF

            ! Initialize a sentinel outside the physical interval; only some laws have an internal transition.
            branch_speed = -HUGE(1.0_wp)

            SELECT CASE (flow_model)
            CASE (EXACT_FLOW_FROUDE)
                IF (coefficients(2) .GT. 0.0_wp)                                                                       &
                            branch_speed = -coefficients(3)/coefficients(2)
            CASE (EXACT_FLOW_LUCAS)
                IF (coefficients(2) .GT. 0.0_wp .AND. coefficients(7) .LE. 0.5_wp)                                     &
                            branch_speed = (coefficients(6)-coefficients(3))/coefficients(2)

            END SELECT

            ! Split quadrature at the constitutive branch transition to avoid integrating across its change of formula.
            IF (branch_speed .GT. lower .AND. branch_speed .LT. upper) THEN
                integral = integrate_inverse_interval(flow_model, coefficients,                                        &
                            lower, branch_speed) + integrate_inverse_interval(flow_model,                              &
                            coefficients, branch_speed, upper)

            ELSE
                integral = integrate_inverse_interval(flow_model, coefficients,                                        &
                            lower, upper)

            END IF

    END FUNCTION integrate_inverse_decay_rate

    !> Integrate the hybrid inverse rate on panels resolving the low-speed scales.
    !> For nonnegative coefficients, P(v)=a+b*v+c*v**2+k*v**2*(d+e*v)
    !> varies by at most a factor eight on [r/2,r]. Extend the last panel
    !> to zero only when its variable terms sum to at most its constant term.
    !> For d=0 cancel the common v first (a=0 for the physical law).
    !> @brief Integrate reciprocal hybrid resistance.
    !> @details Resolve small speed scales by splitting the interval into geometric panels.
    !> @param[in] coefficients Five granular coefficients followed by the turbulent coefficient.
    !> @param[in] lower Lower horizontal speed [m/s].
    !> @param[in] upper Upper horizontal speed [m/s].
    !> @return Elapsed time in seconds.
    FUNCTION integrate_inverse_mui_voellmy(coefficients, lower, upper) RESULT(integral)

        !> Five granular coefficients followed by the turbulent coefficient.
        REAL(wp), INTENT(IN) :: coefficients(:)

        !> Lower horizontal speed [m/s].
        REAL(wp), INTENT(IN) :: lower

        !> Upper horizontal speed [m/s].
        REAL(wp), INTENT(IN) :: upper

        !> Accumulated elapsed time [s].
        REAL(wp) :: integral

        !> Lower speed of the current panel [m/s].
        REAL(wp) :: left

        !> Upper speed of the current panel [m/s].
        REAL(wp) :: right

        !> True when the constant term bounds the remaining polynomial terms.
        LOGICAL :: resolved

        integral = 0.0_wp
        right = upper
        ASSOCIATE (a=>coefficients(1), b=>coefficients(2), c=>coefficients(3),                                         &
                    d=>coefficients(4), e=>coefficients(5), k=>coefficients(6))
            DO WHILE (right > lower)
                IF (d > 0.0_wp) THEN
                    resolved = right*(b + right*(c + k*(d + e*right))) <= a
                ELSE
                    resolved = right*(c + k*e*right) <= b
                END IF
                left = MAX(lower, 0.5_wp*right)
                IF (resolved .OR. left >= right) left = lower
                integral = integral + integrate_inverse_interval(EXACT_FLOW_MUI_VOELLMY, coefficients, left, right)
                right = left
            END DO
        END ASSOCIATE
    END FUNCTION integrate_inverse_mui_voellmy

    !> @brief Accurate log(1+x) for nonnegative increments.
    !> @details For small x, the atanh series avoids losing relative accuracy
    !> when evaluating the definite primitive over a narrow speed interval.
    !> @param[in] x Nonnegative dimensionless increment.
    !> @return Natural logarithm of 1+x.
    PURE FUNCTION positive_log_increment(x) RESULT(value)

        !> Nonnegative dimensionless increment.
        REAL(wp), INTENT(IN) :: x

        !> Computed logarithm of one plus the increment [-].
        REAL(wp) :: value

        !> Transformed logarithm argument x/(2+x) [-].
        REAL(wp) :: z

        !> Squared transformed argument [-].
        REAL(wp) :: z2

        !> Current odd power in the atanh series [-].
        REAL(wp) :: term
        !> Odd power index in the truncated series.
        INTEGER :: i

        ! For small nonnegative increments use log(1+x)=2*atanh(x/(2+x)).
        IF (x<0.125_wp) THEN
            z=x/(2.0_wp+x)
            z2=z*z
            term=z
            value=term
            ! Accumulate the established truncated odd-power series.
            DO i=3,13,2
                term=term*z2
                value=value+term/REAL(i,wp)
            END DO
            value=2.0_wp*value
        ELSE
            value=LOG(1.0_wp+x)
        END IF
    END FUNCTION positive_log_increment

    !> @brief Closed definite integral of the mu(I) inverse decay rate.
    !> @details For D(u)=(a+b*u+c*u**2)/(d+e*u), integrate 1/D
    !> with the interval shifted to zero. Distinct negative real roots
    !> use stable logarithmic increments; a repeated root, a complex-root
    !> quadratic and linear/constant limits have separate exact primitives.
    !> @param[in] coefficients Frozen [a,b,c,d,e] mu(I) decay coefficients.
    !> @param[in] lower Lower velocity bound [m/s].
    !> @param[in] upper Upper velocity bound [m/s].
    !> @return Elapsed time [s] over the specified speed interval.
    FUNCTION integrate_inverse_mui_closed(coefficients,lower,upper) RESULT(integral)

        !> Frozen [a,b,c,d,e] mu(I) decay coefficients.
        REAL(wp), INTENT(IN) :: coefficients(:)

        !> Lower velocity bound [m/s].
        REAL(wp), INTENT(IN) :: lower

        !> Upper velocity bound [m/s].
        REAL(wp), INTENT(IN) :: upper

        !> Integrated elapsed time [s].
        REAL(wp) :: integral

        !> Constant numerator coefficient of D [m/s2].
        REAL(wp) :: a

        !> Linear numerator coefficient of D [1/s].
        REAL(wp) :: b

        !> Quadratic numerator coefficient of D [1/m].
        REAL(wp) :: c

        !> Constant denominator coefficient of D [-].
        REAL(wp) :: d

        !> Linear denominator coefficient of D [s/m].
        REAL(wp) :: e

        !> Constant denominator coefficient of the shifted reciprocal rate [m/s2].
        REAL(wp) :: q0

        !> Linear denominator coefficient of the shifted reciprocal rate [1/s].
        REAL(wp) :: q1

        !> Constant numerator coefficient of the shifted reciprocal rate [-].
        REAL(wp) :: n0

        !> Speed interval width [m/s].
        REAL(wp) :: width

        !> Quadratic discriminant [1/s2].
        REAL(wp) :: discriminant
        !> Square root of absolute discriminant [1/s].
        REAL(wp) :: sqrt_discriminant

        !> Positive magnitude of the nearer negative root [m/s].
        REAL(wp) :: near_root

        !> Positive magnitude of the farther negative root [m/s].
        REAL(wp) :: far_root

        !> Partial-fraction residue of the nearer pole [s].
        REAL(wp) :: residue_near

        !> Partial-fraction residue of the farther pole [s].
        REAL(wp) :: residue_far

        !> Integral of the reciprocal shifted quadratic alone [s].
        REAL(wp) :: j_integral

        a=coefficients(1)
        b=coefficients(2)
        c=coefficients(3)
        d=coefficients(4)
        e=coefficients(5)
        width=upper-lower
        ! Translate the reciprocal-rate rational function to the local coordinate starting at zero.
        q0=a+lower*(b+c*lower)
        q1=b+2.0_wp*c*lower
        n0=d+e*lower

        ! Reject coefficient combinations outside the supported positive-denominator primitive.
        IF (q0<=0.0_wp .OR. q1<0.0_wp .OR. c<0.0_wp) &
            CALL fatal_analytic_input_error('Nonpositive mu(I) denominator in exact time integral')

        ! Reduce to a constant or linear denominator and use its elementary definite integral.
        IF (c==0.0_wp) THEN
            ! With a constant denominator the numerator integrates as a linear polynomial.
            IF (q1==0.0_wp) THEN
                integral=width*(n0+0.5_wp*e*width)/q0
            ELSE
                integral=e*width/q1+(n0-e*q0/q1)*positive_log_increment(q1*width/q0)/q1
            END IF
            RETURN
        END IF

        discriminant=q1*q1-4.0_wp*c*q0
        IF (discriminant>0.0_wp) THEN
            sqrt_discriminant=SQRT(discriminant)
            ! Separate negative roots only when their spacing is distinguishable at the prescribed threshold.
            IF (sqrt_discriminant>SQRT(EPSILON(1.0_wp))*q1) THEN
                ! Stable negative roots -near_root and -far_root.
                near_root=2.0_wp*q0/(q1+sqrt_discriminant)
                far_root=(q1+sqrt_discriminant)/(2.0_wp*c)
                residue_near=(n0-e*near_root)/(c*(far_root-near_root))
                residue_far=(e*far_root-n0)/(c*(far_root-near_root))
                integral=residue_near*positive_log_increment(width/near_root) + &
                    residue_far*positive_log_increment(width/far_root)
                RETURN
            END IF
        END IF

        ! Use the repeated-root limit for nearly coincident real roots.
        IF (discriminant>=0.0_wp) THEN
            ! Repeated-root primitive; the near-double-root case differs
            ! from this limit only by floating-point roundoff.
            near_root=q1/(2.0_wp*c)
            integral=(e/c)*positive_log_increment(width/near_root) + &
                (n0-e*near_root)/c*width/(near_root*(near_root+width))
        ELSE
            sqrt_discriminant=SQRT(-discriminant)
            ! Use the same repeated-root limit for sufficiently small negative discriminant.
            IF (sqrt_discriminant<=SQRT(EPSILON(1.0_wp))*q1) THEN
                near_root=q1/(2.0_wp*c)
                integral=(e/c)*positive_log_increment(width/near_root) + &
                    (n0-e*near_root)/c*width/(near_root*(near_root+width))
            ELSE
                ! Difference of arctangents evaluated as one ATAN2.
                j_integral=2.0_wp/sqrt_discriminant * &
                    ATAN2(2.0_wp*c*width*sqrt_discriminant, &
                    -discriminant+(q1+2.0_wp*c*width)*q1)
                integral=e/(2.0_wp*c)*positive_log_increment( &
                    (q1*width+c*width*width)/q0) + &
                    (n0-e*q1/(2.0_wp*c))*j_integral
            END IF
        END IF

        ! Reject a nonfinite or negative elapsed time in the final quadratic branches.
        IF (.NOT.ieee_is_finite(integral) .OR. integral<0.0_wp) &
            CALL fatal_analytic_input_error('Invalid mu(I) closed time integral')
    END FUNCTION integrate_inverse_mui_closed

        !> \brief Integrate reciprocal decay rate over a velocity interval.
        !> \details Evaluate a bounded reciprocal-decay integral with numerical safeguards around
        !> low
        !> rates.
        !> \param[in] flow_model Identifier of exact scalar flow law.
        !> \param[in] coefficients Frozen coefficients defining the scalar decay law.
        !> \param[in] lower Lower integration or search bound.
        !> \param[in] upper Upper integration or search bound.
        !> \return Computed integral for the requested model and inputs.
    FUNCTION integrate_inverse_interval(flow_model, coefficients, lower, upper)                                    &
                RESULT(integral)

            !> Identifier of exact scalar flow law.
            INTEGER, INTENT(IN) :: flow_model

            !> Frozen coefficients defining the scalar decay law.
            REAL(wp), INTENT(IN) :: coefficients(:)

            !> Lower integration or search bound.
            REAL(wp), INTENT(IN) :: lower

            !> Upper integration or search bound.
            REAL(wp), INTENT(IN) :: upper

            !> Integrated elapsed time [s].
            REAL(wp) :: integral

            !> Reciprocal decay rate at the lower endpoint [s2/m].
            REAL(wp) :: f_lower

            !> Reciprocal decay rate at the midpoint [s2/m].
            REAL(wp) :: f_middle

            !> Reciprocal decay rate at the upper endpoint [s2/m].
            REAL(wp) :: f_upper

            !> Initial Simpson panel estimate [s].
            REAL(wp) :: whole

            !> Absolute quadrature tolerance [s].
            REAL(wp) :: tolerance
            !> Midpoint speed [m/s].
            REAL(wp) :: middle

            ! Sample both endpoints and the midpoint to obtain the initial Simpson panel.
            f_lower = inverse_rate(flow_model, coefficients, lower)
            f_upper = inverse_rate(flow_model, coefficients, upper)
            middle = lower + 0.5_wp*(upper-lower)
            f_middle = inverse_rate(flow_model, coefficients, middle)
            whole = simpson_estimate(lower, upper, f_lower, f_middle, f_upper)
            ! Set the established scaled absolute tolerance before adaptive refinement.
            ! Positive hybrid panel integrals add without cancellation. Allocate
            ! relative error per panel, avoiding a one-second floor on each.
            IF (flow_model == EXACT_FLOW_MUI_VOELLMY) THEN
                tolerance = 2.0E-11_wp*ABS(whole)
            ELSE
                tolerance = 2.0E-11_wp*MAX(1.0_wp, ABS(whole))
            END IF
            integral = adaptive_simpson(flow_model, coefficients, lower, upper,                                        &
                        f_lower, f_middle, f_upper, whole, tolerance, 24, upper-lower)

    END FUNCTION integrate_inverse_interval

        !> \brief Refine the reciprocal-decay integral using adaptive Simpson quadrature.
        !> @details Compare the two half-panel estimates with the original panel. Accept the
        !> sum with the delta/15 correction when its estimated error meets tolerance;
        !> otherwise halve the tolerance for each recursive half. An unresolved error
        !> at the depth limit is fatal.
        !> \param[in] flow_model Identifier of exact scalar flow law.
        !> \param[in] coefficients Frozen coefficients defining the scalar decay law.
        !> \param[in] lower Lower integration or search bound.
        !> \param[in] upper Upper integration or search bound.
        !> \param[in] f_lower Reciprocal decay-rate integrand at the lower endpoint.
        !> \param[in] f_middle Reciprocal decay-rate integrand at the midpoint.
        !> \param[in] f_upper Reciprocal decay-rate integrand at the upper endpoint.
        !> \param[in] whole Simpson estimate over the current interval.
        !> \param[in] tolerance Requested absolute error tolerance of the current quadrature
        !> interval.
        !> \param[in] depth Remaining maximum recursion depth for adaptive integration.
        !> \return Computed integral for the requested model and inputs.
    !> @param[in] width Nominal panel width propagated by exact binary halving.
    RECURSIVE FUNCTION adaptive_simpson(flow_model, coefficients, lower, upper,                                    &
                f_lower, f_middle, f_upper, whole, tolerance, depth, width) RESULT(integral)

            !> Identifier of exact scalar flow law.
            INTEGER, INTENT(IN) :: flow_model

            !> Nominal Simpson panel width [m/s].
            REAL(wp), INTENT(IN) :: width

            !> Remaining maximum recursion depth for adaptive integration.
            INTEGER, INTENT(IN) :: depth

            !> Frozen coefficients defining the scalar decay law.
            REAL(wp), INTENT(IN) :: coefficients(:)

            !> Lower integration or search bound.
            REAL(wp), INTENT(IN) :: lower

            !> Upper integration or search bound.
            REAL(wp), INTENT(IN) :: upper

            !> Reciprocal decay-rate integrand at the lower endpoint.
            REAL(wp), INTENT(IN) :: f_lower

            !> Reciprocal decay-rate integrand at the midpoint.
            REAL(wp), INTENT(IN) :: f_middle

            !> Reciprocal decay-rate integrand at the upper endpoint.
            REAL(wp), INTENT(IN) :: f_upper

            !> Simpson estimate over the current interval.
            REAL(wp), INTENT(IN) :: whole

            !> Requested absolute error tolerance of the current quadrature interval.
            REAL(wp), INTENT(IN) :: tolerance

            !> Refined elapsed-time integral [s].
            REAL(wp) :: integral

            !> Midpoint speed of the left half-panel [m/s].
            REAL(wp) :: left_middle

            !> Midpoint speed of the right half-panel [m/s].
            REAL(wp) :: right_middle

            !> Reciprocal rate at the left midpoint [s2/m].
            REAL(wp) :: f_left

            !> Reciprocal rate at the right midpoint [s2/m].
            REAL(wp) :: f_right
            !> Simpson estimate on the left half-panel [s].
            REAL(wp) :: left_estimate

            !> Simpson estimate on the right half-panel [s].
            REAL(wp) :: right_estimate

            !> Change in integral estimate under panel subdivision [s].
            REAL(wp) :: delta

            !> Midpoint speed of the current panel [m/s].
            REAL(wp) :: midpoint

            ! Bisect the current interval; reuse its existing endpoint and midpoint samples.
            midpoint = lower + 0.5_wp*(upper-lower)
            left_middle = lower + 0.5_wp*(midpoint-lower)
            right_middle = midpoint + 0.5_wp*(upper-midpoint)
            f_left = inverse_rate(flow_model, coefficients, left_middle)
            f_right = inverse_rate(flow_model, coefficients, right_middle)
            IF (flow_model == EXACT_FLOW_MUI_VOELLMY) THEN
                ! Close to the starting speed, subtracting rounded abscissae
                ! can corrupt the error estimate even for a constant integrand.
                left_estimate = simpson_estimate(0.0_wp, 0.5_wp*width, f_lower, f_left, f_middle)
                right_estimate = simpson_estimate(0.0_wp, 0.5_wp*width, f_middle, f_right, f_upper)
            ELSE
                left_estimate = simpson_estimate(lower, midpoint, f_lower, f_left, f_middle)
                right_estimate = simpson_estimate(midpoint, upper, f_middle, f_right, f_upper)
            END IF
            ! Estimate quadrature error from the change under panel subdivision.
            delta = left_estimate + right_estimate - whole

            ! An unresolved error at the recursion limit is fatal; emit the coefficients and panel diagnostics.
            IF (depth .LE. 0 .AND. ABS(delta) .GT. 15.0_wp*tolerance) THEN
                WRITE(error_unit,'(A,I0,6(A,ES24.16))') 'EXACT_QUADRATURE_FAILURE model=',flow_model, &
                    ' lower=',lower,' upper=',upper,' whole=',whole, &
                    ' left=',left_estimate,' right=',right_estimate,' delta=',delta
                WRITE(error_unit,'(A,3(ES24.16,1X))') 'EXACT_QUADRATURE_TOLERANCE=', &
                    tolerance,ABS(delta),15.0_wp*tolerance
                WRITE(error_unit,'(A,*(ES24.16,1X))') 'EXACT_QUADRATURE_COEFFICIENTS=',coefficients
                FLUSH(error_unit)
                CALL fatal_analytic_input_error('Exact velocity time-integral quadrature failed to converge')

            END IF

            ! Accept the refined estimate with the standard Simpson delta/15 correction.
            IF (depth .LE. 0 .OR. ABS(delta) .LE. 15.0_wp*tolerance) THEN
                integral = left_estimate + right_estimate + delta/15.0_wp
                RETURN

            END IF

            ! Distribute half the error budget to each child panel.
            integral = adaptive_simpson(flow_model, coefficients, lower, midpoint,                                     &
                        f_lower, f_left, f_middle, left_estimate, 0.5_wp*tolerance, depth-1, 0.5_wp*width)   &
                        + adaptive_simpson(flow_model, coefficients, midpoint, upper,                                  &
                        f_middle, f_right, f_upper, right_estimate, 0.5_wp*tolerance, depth-1, 0.5_wp*width)

    END FUNCTION adaptive_simpson

        !> \brief Evaluate the reciprocal of the nonnegative speed-decay rate.
        !> \details Return 1/rate for a finite positive resistance; guard negative and nonfinite
        !> rates
        !> and avoid division by nearly zero.
        !> \param[in] flow_model Identifier of exact scalar flow law.
        !> \param[in] coefficients Frozen coefficients defining the scalar decay law.
        !> \param[in] mod_vel_hor Horizontal scalar speed used by the frozen decay law [m/s].
        !> \return Computed value for the requested model and inputs.
    FUNCTION inverse_rate(flow_model, coefficients, mod_vel_hor) RESULT(value)

            !> Identifier of exact scalar flow law.
            INTEGER, INTENT(IN) :: flow_model

            !> Frozen coefficients defining the scalar decay law.
            REAL(wp), INTENT(IN) :: coefficients(:)

            !> Horizontal scalar speed used by the frozen decay law [m/s].
            REAL(wp), INTENT(IN) :: mod_vel_hor

            !> Reciprocal decay rate [s2/m].
            REAL(wp) :: value

            !> Scalar resistance deceleration [m/s2].
            REAL(wp) :: rate

            rate = velocity_decay_rate(flow_model, coefficients, mod_vel_hor)

            IF (.NOT. ieee_is_finite(rate)) THEN
                CALL fatal_analytic_input_error('Nonfinite source rate in exact velocity integrator')

            END IF

            IF (rate .LT. -TINY(1.0_wp)) THEN
                CALL fatal_analytic_input_error('Negative decay rate in exact velocity integrator')

            END IF

            ! Represent nearly zero resistance by a large reciprocal instead of dividing by zero.
            IF (rate .LE. TINY(1.0_wp)) THEN
                value = HUGE(1.0_wp)

            ELSE
                value = 1.0_wp/rate

            END IF

    END FUNCTION inverse_rate

        !> \brief Evaluate Simpson's one-panel quadrature estimate.
        !> \details Compute the standard weighted one-panel Simpson approximation on the supplied
        !> interval.
        !> \param[in] lower Lower integration or search bound.
        !> \param[in] upper Upper integration or search bound.
        !> \param[in] f_lower Reciprocal decay-rate integrand at the lower endpoint.
        !> \param[in] f_middle Reciprocal decay-rate integrand at the midpoint.
        !> \param[in] f_upper Reciprocal decay-rate integrand at the upper endpoint.
        !> \return Computed value for the requested model and inputs.
    PURE FUNCTION simpson_estimate(lower, upper, f_lower, f_middle, f_upper)                                       &
                RESULT(value)

            !> Lower integration or search bound.
            REAL(wp), INTENT(IN) :: lower

            !> Upper integration or search bound.
            REAL(wp), INTENT(IN) :: upper

            !> Reciprocal decay-rate integrand at the lower endpoint.
            REAL(wp), INTENT(IN) :: f_lower

            !> Reciprocal decay-rate integrand at the midpoint.
            REAL(wp), INTENT(IN) :: f_middle

            !> Reciprocal decay-rate integrand at the upper endpoint.
            REAL(wp), INTENT(IN) :: f_upper

            !> One-panel elapsed-time estimate [s].
            REAL(wp) :: value

            value = (upper-lower)*(f_lower+4.0_wp*f_middle+f_upper)/6.0_wp

    END FUNCTION simpson_estimate

END MODULE rheology_analytic_utils_2d
