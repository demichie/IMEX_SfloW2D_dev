!> @file mass_boundary_injection_2d.f90
!> @brief Primitive inlet traces at the external spatial boundary.
!> @details Evaluates point-time source availability and prescribes depth, horizontal
!> velocity, temperature and composition on the boundary trace. This is not
!> an additive volumetric conservative source.

!> @brief Implement the four spatial boundary injection treatment interfaces.
!> @details Injection physics uses local state and geometric values; unsupported
!>          numerical treatments terminate with a diagnostic rather than silent rates.
MODULE mass_boundary_injection_2d
    USE parameters_2d, ONLY : idx_T, idx_h
    USE parameters_2d
    USE geometry_2d, ONLY : pi_g
    USE diagnostics_2d, ONLY : fatal_error
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_boundary_injection_explicit
    PUBLIC :: eval_boundary_injection_semi_implicit
    PUBLIC :: eval_boundary_injection_implicit
    PUBLIC :: eval_boundary_injection_analytic
CONTAINS
    !> @brief Evaluate explicit spatial boundary injection trace.
    !> @details Boundary injection prescribes a primitive trace rather than an additive cell source. A
    !> point-time periodic cosine window with an absolute cutoff scales depth by its activation and
    !> speed by its square root, preserving Richardson-number scaling at fixed composition. Inactive
    !> injection is represented by a dry trace at the source temperature.
    !> @param[in] t Current source evaluation time [s].
    !> @param[in] normal_x Boundary outward-normal x component.
    !> @param[in] normal_y Boundary outward-normal y component.
    !> @param[out] qp_source Primitive injection boundary trace.
    SUBROUTINE eval_boundary_injection_explicit( t, normal_x , normal_y , qp_source )

    USE parameters_2d, ONLY : h_source , vel_source , T_source , xs_source,                                            &
            xg_source, time_param

    USE geometry_2d, ONLY : pi_g

    IMPLICIT NONE

        !> Current source evaluation time [s].
        REAL(wp), INTENT(IN) :: t

        !> Boundary outward-normal x component.
        REAL(wp), INTENT(IN) :: normal_x

        !> Boundary outward-normal y component.
        REAL(wp), INTENT(IN) :: normal_y

        !> Primitive injection boundary trace.
        REAL(wp), INTENT(OUT) :: qp_source(n_vars)

        !> Time elapsed within the current forcing period [s].
        REAL(wp) :: pulse_time

        !> Dimensionless instantaneous or step-mean source activation [-].
        REAL(wp) :: time_weight

        ! Initialize an inactive dry trace while retaining the prescribed source temperature.
        qp_source = 0.0_wp
        qp_source(idx_T) = T_source

        ! The fourth time parameter is an absolute cutoff for boundary forcing.
        IF ( t .GE. time_param(4) ) THEN

            ! The cutoff leaves the initialized dry trace unchanged.
            RETURN

        END IF

        ! Evaluate the phase within the current period, without a bottom-source phase shift.
        pulse_time = MOD( t , time_param(1) )

        time_weight = 0.0_wp

        ! Select a rectangular pulse for zero ramp duration; otherwise use half-cosine ramps.
        IF ( time_param(3) .EQ. 0.0_wp ) THEN

            IF ( pulse_time .LE. time_param(2) ) time_weight = 1.0_wp

        ELSE

            IF ( pulse_time .LT. time_param(3) ) THEN

                time_weight = 0.5_wp * ( 1.0_wp - COS( pi_g * pulse_time / time_param(3) ) )

            ELSEIF ( pulse_time .LE. ( time_param(2) - time_param(3) ) ) THEN

                time_weight = 1.0_wp

            ELSEIF ( pulse_time .LE. time_param(2) ) THEN

                time_weight = 0.5_wp * ( 1.0_wp + COS( pi_g * ( ( pulse_time - time_param(2) )                         &
                    / time_param(3) + 1.0_wp ) ) )

            END IF

        END IF

        ! Preserve the common dry-state convention while the periodic source is
        ! inactive. In particular, no composition is attached to zero thickness.
        IF (time_weight .LE. EPSILON(1.0_wp)) RETURN

        ! The exponents of t_coeff are such that Ri does not depend on t_coeff
        qp_source(idx_h) = time_weight * h_source

        qp_source(idx_T) = T_source

        ! Attach the configured source composition only to the active trace.
        qp_source(idx_solid_first:idx_solid_last) = xs_source(1:n_solid)
        qp_source(idx_add_gas_first:idx_add_gas_last) = xg_source(1:n_add_gas)

        ! Scale speed by the square root of the depth factor so the Richardson-number scaling is
        ! unchanged.
        qp_source(idx_u) = time_weight**0.5_wp * vel_source * normal_x
        qp_source(idx_v) = time_weight**0.5_wp * vel_source * normal_y

        RETURN

    END SUBROUTINE eval_boundary_injection_explicit

    !> @brief Reject unsupported semi-implicit spatial boundary injection treatment.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] t Current source evaluation time [s].
    !> @param[in] normal_x Boundary outward-normal x component.
    !> @param[in] normal_y Boundary outward-normal y component.
    !> @param[out] qp_source Primitive injection boundary trace.
    SUBROUTINE eval_boundary_injection_semi_implicit(t, normal_x, normal_y, qp_source)

        !> Current source evaluation time [s].
        REAL(wp), INTENT(IN) :: t

        !> Boundary outward-normal x component.
        REAL(wp), INTENT(IN) :: normal_x

        !> Boundary outward-normal y component.
        REAL(wp), INTENT(IN) :: normal_y

        !> Primitive injection boundary trace.
        REAL(wp), INTENT(OUT) :: qp_source(n_vars)

        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('boundary_injection: semi_implicit treatment is unsupported')
    END SUBROUTINE eval_boundary_injection_semi_implicit

    !> @brief Reject unsupported implicit spatial boundary injection treatment.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] t Current source evaluation time [s].
    !> @param[in] normal_x Boundary outward-normal x component.
    !> @param[in] normal_y Boundary outward-normal y component.
    !> @param[out] qp_source Primitive injection boundary trace.
    SUBROUTINE eval_boundary_injection_implicit(t, normal_x, normal_y, qp_source)

        !> Current source evaluation time [s].
        REAL(wp), INTENT(IN) :: t

        !> Boundary outward-normal x component.
        REAL(wp), INTENT(IN) :: normal_x

        !> Boundary outward-normal y component.
        REAL(wp), INTENT(IN) :: normal_y

        !> Primitive injection boundary trace.
        REAL(wp), INTENT(OUT) :: qp_source(n_vars)

        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('boundary_injection: implicit treatment is unsupported')
    END SUBROUTINE eval_boundary_injection_implicit

    !> @brief Reject unsupported analytic spatial boundary injection treatment.
    !> @details This interface is preserved but fails explicitly when invoked.
    !> @param[in] t Current source evaluation time [s].
    !> @param[in] normal_x Boundary outward-normal x component.
    !> @param[in] normal_y Boundary outward-normal y component.
    !> @param[out] qp_source Primitive injection boundary trace.
    SUBROUTINE eval_boundary_injection_analytic(t, normal_x, normal_y, qp_source)

        !> Current source evaluation time [s].
        REAL(wp), INTENT(IN) :: t

        !> Boundary outward-normal x component.
        REAL(wp), INTENT(IN) :: normal_x

        !> Boundary outward-normal y component.
        REAL(wp), INTENT(IN) :: normal_y

        !> Primitive injection boundary trace.
        REAL(wp), INTENT(OUT) :: qp_source(n_vars)

        ! No physical law is implemented for this treatment; reject it explicitly.
        CALL fatal_error('boundary_injection: analytic treatment is unsupported')
    END SUBROUTINE eval_boundary_injection_analytic
END MODULE mass_boundary_injection_2d
