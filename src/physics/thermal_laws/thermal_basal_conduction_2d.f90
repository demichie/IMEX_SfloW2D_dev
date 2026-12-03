!> @brief Cell-local conductive exchange of mobile lava with ground or deposit.
MODULE thermal_basal_conduction_2d
    USE parameters_2d, ONLY : wp
    USE table_moments, ONLY : profile_is_finite
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_thermal_basal_conduction_explicit,eval_thermal_basal_conduction_semi_implicit
    PUBLIC :: eval_thermal_basal_conduction_implicit,eval_thermal_basal_conduction_analytic

    !> @brief Explicit evaluation uses the same real source as the Newton residual.
    INTERFACE eval_thermal_basal_conduction_explicit
        MODULE PROCEDURE basal_rate_real
    END INTERFACE eval_thermal_basal_conduction_explicit

    !> @brief Shared REAL/COMPLEX implicit conductive source.
    INTERFACE eval_thermal_basal_conduction_implicit
        MODULE PROCEDURE basal_rate_real,basal_rate_complex
    END INTERFACE eval_thermal_basal_conduction_implicit

CONTAINS

    !> @brief Evaluate the signed basal energy source using the shared contact resistance.
    !> @param[in] temperature Mean mobile temperature [K].
    !> @param[in] resistance Mobile-to-contact thermal resistance [m2 K/W].
    !> @param[in] external_temperature Frozen ground or deposit temperature [K].
    !> @param[out] rate Energy gain of mobile lava per unit area and time [W/m2].
    !> @param[out] accepted True for an admissible finite source evaluation.
    PURE SUBROUTINE basal_rate_real(temperature,resistance,external_temperature,rate,accepted)
        REAL(wp), INTENT(IN) :: temperature,resistance
        REAL(wp), INTENT(IN) :: external_temperature
        REAL(wp), INTENT(OUT) :: rate
        LOGICAL, INTENT(OUT) :: accepted

        INCLUDE 'thermal_basal_conduction_rate.inc'

    END SUBROUTINE basal_rate_real

    !> @brief Evaluate the signed basal energy source using the shared contact resistance.
    !> @param[in] temperature Mean mobile temperature [K].
    !> @param[in] resistance Mobile-to-contact thermal resistance [m2 K/W].
    !> @param[in] external_temperature Frozen ground or deposit temperature [K].
    !> @param[out] rate Energy gain of mobile lava per unit area and time [W/m2].
    !> @param[out] accepted True for an admissible finite source evaluation.
    PURE SUBROUTINE basal_rate_complex(temperature,resistance,external_temperature,rate,accepted)
        COMPLEX(wp), INTENT(IN) :: temperature,resistance
        REAL(wp), INTENT(IN) :: external_temperature
        COMPLEX(wp), INTENT(OUT) :: rate
        LOGICAL, INTENT(OUT) :: accepted

        INCLUDE 'thermal_basal_conduction_rate.inc'

    END SUBROUTINE basal_rate_complex

    !> @brief Basal conduction has no separately treated semi-implicit contribution.
    !> @param[out] rate Zero semi-implicit energy rate [W/m2].
    PURE SUBROUTINE eval_thermal_basal_conduction_semi_implicit(rate)
        REAL(wp), INTENT(OUT) :: rate

        rate=0.0_wp

    END SUBROUTINE eval_thermal_basal_conduction_semi_implicit

    !> @brief Integrate the frozen-contact basal source exactly over a Lie substep.
    !> @details Return the time-averaged rate without subtracting nearly equal energies.
    !>          The opposite accepted discrete transfer belongs to the deposit if present.
    !> @param[in] temperature Entry mean mobile temperature [K].
    !> @param[in] resistance Frozen mobile-to-contact resistance [m2 K/W].
    !> @param[in] external_temperature Frozen external temperature [K].
    !> @param[in] capacity Mobile areal heat capacity [J/(m2 K)].
    !> @param[in] interval Nonnegative substep duration [s].
    !> @param[out] rate Integrated energy gain divided by interval [W/m2]; zero at zero duration.
    !> @param[out] accepted True for an admissible finite source evaluation.
    PURE SUBROUTINE eval_thermal_basal_conduction_analytic(temperature,resistance,external_temperature,capacity,       &
        interval,rate,accepted)
        REAL(wp), INTENT(IN) :: temperature,resistance,external_temperature,capacity,interval
        REAL(wp), INTENT(OUT) :: rate
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: x,instantaneous,factor

        rate=0.0_wp
        CALL basal_rate_real(temperature,resistance,external_temperature,instantaneous,accepted)
        IF (.NOT.accepted) RETURN
        accepted=.FALSE.
        IF (ANY(.NOT.profile_is_finite([capacity,interval]))) RETURN
        IF (capacity<=0.0_wp .OR. interval<0.0_wp) RETURN

        IF (interval>0.0_wp .AND. instantaneous/=0.0_wp) THEN
            x=(interval/capacity)/resistance
            IF (.NOT.profile_is_finite(x)) RETURN

            ! (1-exp(-x))/x has the removable value one at zero.
            IF (x<1.0E-3_wp) THEN
                factor=1.0_wp-x*(0.5_wp-x*(1.0_wp/6.0_wp-x*(1.0_wp/24.0_wp-x/120.0_wp)))
            ELSE
                factor=(1.0_wp-EXP(-x))/x
            END IF

            rate=instantaneous*factor
        END IF

        accepted=profile_is_finite(rate)

    END SUBROUTINE eval_thermal_basal_conduction_analytic

END MODULE thermal_basal_conduction_2d
