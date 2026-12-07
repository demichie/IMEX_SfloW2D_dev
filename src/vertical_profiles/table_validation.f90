!> @file table_validation.f90
!> @brief Interpolation-error and basal-composition checks.
!> @details Provides the offline scaled discrepancy metric and a coupled bound on
!> basal solid volume from class-wise normalized endpoint factors. These
!> checks do not modify sampled profiles or solver inventories.

!> @brief Independent-grid interpolation checks and common coupled composition bounds.
!> @details Provides the offline scaled discrepancy metric and a coupled bound on
!> basal solid volume from class-wise normalized endpoint factors. These
!> checks do not modify sampled profiles or solver inventories.
MODULE table_validation
    USE parameters_2d, ONLY : wp
    USE table_moments, ONLY : mean_volume_fractions
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: compare_sample,basal_volume_bound

CONTAINS

    !> @brief Accumulate a worst scaled discrepancy against an independently evaluated state.
    !> @details Require finite vectors of matching length. Default scale is
    !> max(1,abs(reference)); fields marked relative require strictly positive
    !> reference and sample and use reference alone. Accumulate the maximum
    !> scaled absolute discrepancy over all fields and probes.
    !> @param[in] sample Interpolated dimensionless moments.
    !> @param[in] reference Independently calculated reference moments.
    !> @param[in,out] worst Maximum scaled error observed so far.
    !> @param[in] relative Optional mask of strictly positive moments requiring relative accuracy.
    SUBROUTINE compare_sample(sample,reference,worst,relative)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> Interpolated dimensionless moments.
        REAL(wp), INTENT(IN) :: sample(:)

        !> Independently calculated reference moments.
        REAL(wp), INTENT(IN) :: reference(:)

        !> Maximum scaled error observed so far.
        REAL(wp), INTENT(INOUT) :: worst

        !> Optional mask of strictly positive moments requiring relative accuracy.
        LOGICAL, INTENT(IN), OPTIONAL :: relative(:)
        REAL(wp) :: scale(SIZE(reference))

        IF (SIZE(sample)/=SIZE(reference)) ERROR STOP 'validation dimension mismatch'
        IF (ANY(.NOT.ieee_is_finite(sample)) .OR. ANY(.NOT.ieee_is_finite(reference))) ERROR STOP 'nonfinite sample'
        scale=MAX(1.0_wp,ABS(reference))

        IF (PRESENT(relative)) THEN
            IF (SIZE(relative)/=SIZE(reference)) ERROR STOP 'invalid relative accuracy mask'
            IF (ANY(relative .AND. (reference<=0.0_wp .OR. sample<=0.0_wp)))                                           &
                ERROR STOP 'nonpositive relative moment'
            WHERE (relative) scale=reference
        END IF

        worst=MAX(worst,MAXVAL(ABS(sample-reference)/scale))

    END SUBROUTINE compare_sample

    !> @brief Evaluate a conservative bound on combined basal solid volume fraction.
    !> @details Close residual carrier mass fraction, compute mixture density and mean
    !> solid volume fractions, then sum alpha_i*factor_i. Require positive
    !> material densities and upper factors at least unity; this bounds the
    !> combined basal concentration, not each class independently.
    !> @param[in] xs Integrated solid mass fractions.
    !> @param[in] rho_s Solid material densities [kg/m3].
    !> @param[in] rho_c Carrier density [kg/m3].
    !> @param[in] factors Upper bounds on basal-to-mean volume-fraction ratios by species.
    !> @return Upper bound on total basal solid volume fraction.
    REAL(wp) FUNCTION basal_volume_bound(xs,rho_s,rho_c,factors)

        !> Integrated solid mass fractions.
        REAL(wp), INTENT(IN) :: xs(:)

        !> Solid material densities [kg/m3].
        REAL(wp), INTENT(IN) :: rho_s(:)

        !> Carrier density [kg/m3].
        REAL(wp), INTENT(IN) :: rho_c

        !> Upper bounds on basal-to-mean volume-fraction ratios by species.
        REAL(wp), INTENT(IN) :: factors(:)
        REAL(wp) :: rho_m,alpha(SIZE(xs)+1)

        IF (SIZE(xs)/=SIZE(rho_s) .OR. SIZE(xs)/=SIZE(factors)) ERROR STOP 'invalid bound dimensions'
        IF (ANY(xs<0.0_wp) .OR. SUM(xs)>1.0_wp) ERROR STOP 'invalid integrated composition'
        IF (MINVAL(rho_s)<=0.0_wp .OR. rho_c<=0.0_wp .OR. ANY(factors<1.0_wp)) ERROR STOP 'invalid bound properties'
        CALL mean_volume_fractions([xs,1.0_wp-SUM(xs)],[rho_s,rho_c],rho_m,alpha)
        basal_volume_bound=SUM(alpha(:SIZE(xs))*factors)

    END FUNCTION basal_volume_bound

END MODULE table_validation
