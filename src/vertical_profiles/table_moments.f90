!> @file table_moments.f90
!> @brief Normalized profile moments and conservative mixture assembly.
!> @details Provides shared REAL/COMPLEX operations for vertically constant constituent
!> material densities. Form volume moments, close the residual carrier, and
!> convert to partial-mass moments before assembling conservative inventories
!> and optional advective corrections. Thin layers blend physical normalized
!> profiles with unity, not independent final conservative coefficients.

!> @brief Common moment assembly for constituents with vertically constant material density.
!> @details Normalized volume moments equal normalized partial-mass moments in this case.
MODULE table_moments
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: assemble_moments,require_close,mean_volume_fractions,boundary_volume_fractions
    PUBLIC :: valid_thickness_domain,thin_layer_weight,blend_profile_moments,blend_boundary_factor

    PUBLIC :: profile_is_finite

    !> @brief Select the REAL or COMPLEX thin layer weight kernel.
    INTERFACE thin_layer_weight
        MODULE PROCEDURE thin_layer_weight_real,thin_layer_weight_complex
    END INTERFACE thin_layer_weight

    !> @brief Select the REAL or COMPLEX blend profile moments kernel.
    INTERFACE blend_profile_moments
        MODULE PROCEDURE blend_profile_moments_real,blend_profile_moments_complex
    END INTERFACE blend_profile_moments

    !> @brief Select the REAL or COMPLEX blend boundary factor kernel.
    INTERFACE blend_boundary_factor
        MODULE PROCEDURE blend_boundary_factor_real,blend_boundary_factor_complex
    END INTERFACE blend_boundary_factor

    !> @brief Select the REAL or COMPLEX assemble moments kernel.
    INTERFACE assemble_moments
        MODULE PROCEDURE assemble_moments_real,assemble_moments_complex
    END INTERFACE assemble_moments

    !> @brief Select the REAL or COMPLEX mean volume fractions kernel.
    INTERFACE mean_volume_fractions
        MODULE PROCEDURE mean_volume_fractions_real,mean_volume_fractions_complex
    END INTERFACE mean_volume_fractions

    !> @brief Select the REAL or COMPLEX boundary volume fractions kernel.
    INTERFACE boundary_volume_fractions
        MODULE PROCEDURE boundary_volume_fractions_real,boundary_volume_fractions_complex
    END INTERFACE boundary_volume_fractions

    !> @brief Select the REAL or COMPLEX profile is finite kernel.
    INTERFACE profile_is_finite
        MODULE PROCEDURE profile_is_finite_real,profile_is_finite_complex
    END INTERFACE profile_is_finite

CONTAINS

    !> @brief Check the common nonuniform-profile thickness domain.
    !> @details Require finite h_min>0, h_max>h_min and transition_ratio>1. Guard the
    !> product against overflow and require h_min*transition_ratio to lie
    !> strictly above h_min and no higher than h_max in working precision.
    !> @param[in] h_min Thickness at or below which profiles are uniform [m].
    !> @param[in] h_max Maximum validated thickness [m].
    !> @param[in] transition_ratio Ratio of full-profile thickness to h_min.
    !> @return True for finite positive limits and a nonempty representable transition.
    LOGICAL FUNCTION valid_thickness_domain(h_min,h_max,transition_ratio) RESULT(valid)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> Thickness at or below which profiles are uniform [m].
        REAL(wp), INTENT(IN) :: h_min

        !> Maximum validated thickness [m].
        REAL(wp), INTENT(IN) :: h_max

        !> Ratio of full-profile thickness to h_min.
        REAL(wp), INTENT(IN) :: transition_ratio
        REAL(wp) :: h_transition

        valid=.FALSE.
        IF (ANY(.NOT.ieee_is_finite([h_min,h_max,transition_ratio]))) RETURN
        IF (h_min<=0.0_wp .OR. h_max<=h_min .OR. transition_ratio<=1.0_wp) RETURN
        IF (h_min>HUGE(h_min)/transition_ratio) RETURN
        h_transition=h_min*transition_ratio
        valid=h_transition>h_min .AND. h_transition<=h_max

    END FUNCTION valid_thickness_domain

    !> @brief Evaluate the smoothstep activation weight in a validated thickness domain.
    !> @details Return zero at or below h_min and one at or above the transition depth.
    !> In between use s**2*(3-2*s), with s the normalized depth increment.
    !> The activation and its first derivative match both limiting branches.
    !> @param[in] h Wet layer thickness [m].
    !> @param[in] h_min Uniform-profile threshold [m].
    !> @param[in] transition_ratio Full-profile thickness divided by h_min.
    !> @return Activation weight from zero to one; caller checks physical domain.
    PURE REAL(wp) FUNCTION thin_layer_weight_real(h,h_min,transition_ratio) RESULT(omega)

        !> Wet layer thickness [m].
        REAL(wp), INTENT(IN) :: h

        !> Uniform-profile threshold [m].
        REAL(wp), INTENT(IN) :: h_min

        !> Full-profile thickness divided by h_min.
        REAL(wp), INTENT(IN) :: transition_ratio
        REAL(wp) :: h_transition,s

        INCLUDE 'inc/thin_layer_weight.inc'

    END FUNCTION thin_layer_weight_real

    !> @brief Evaluate the smoothstep activation weight in a validated thickness domain.
    !> @details Use the same smoothstep and select the piece by real depth. Preserve
    !> the imaginary perturbation inside the transition; the exact limiting
    !> branches have zero depth derivative.
    !> @param[in] h Wet layer thickness [m].
    !> @param[in] h_min Uniform-profile threshold [m].
    !> @param[in] transition_ratio Full-profile thickness divided by h_min.
    !> @return Activation weight from zero to one; caller checks physical domain.
    PURE COMPLEX(wp) FUNCTION thin_layer_weight_complex(h,h_min,transition_ratio) RESULT(omega)

        !> Wet layer thickness [m].
        COMPLEX(wp), INTENT(IN) :: h

        !> Uniform-profile threshold [m].
        REAL(wp), INTENT(IN) :: h_min

        !> Full-profile thickness divided by h_min.
        REAL(wp), INTENT(IN) :: transition_ratio
        REAL(wp) :: h_transition
        COMPLEX(wp) :: s

        INCLUDE 'inc/thin_layer_weight.inc'

    END FUNCTION thin_layer_weight_complex

    !> @brief Blend raw normalized moments exactly as a convex blend of physical profiles.
    !> @details Valid for vertically constant material densities and unit mean velocity,
    !>          temperature and normalized constituent volume profiles.
    !> @param[in] omega Common activation weight in [0,1].
    !> @param[in,out] bulk Raw then blended whole-volume moments (f,f^2,theta,f*theta).
    !> @param[in,out] solid Raw then blended constituent moments in the same order.
    !> @param[in] conservative_only Optional; blend only moments 1 and 3, leaving 2 and 4 zero.
    PURE SUBROUTINE blend_profile_moments_real(omega,bulk,solid,conservative_only)

        !> Common activation weight in [0,1].
        REAL(wp), INTENT(IN) :: omega

        !> Raw then blended whole-volume moments (f,f^2,theta,f*theta).
        REAL(wp), INTENT(INOUT) :: bulk(4)

        !> Raw then blended constituent moments in the same order.
        REAL(wp), INTENT(INOUT) :: solid(:,:)

        !> Optional; blend only moments 1 and 3, leaving 2 and 4 zero.
        LOGICAL, INTENT(IN), OPTIONAL :: conservative_only
        LOGICAL :: advective
        REAL(wp) :: remaining,unit_pair,unit_triple,mixed,w2,w3,b2,b4,a,c
        INTEGER :: i

        INCLUDE 'inc/blend_profile_moments.inc'

    END SUBROUTINE blend_profile_moments_real

    !> @brief Blend raw normalized moments exactly as a convex blend of physical profiles.
    !> @details Valid for vertically constant material densities and unit mean velocity,
    !>          temperature and normalized constituent volume profiles.
    !> @param[in] omega Common activation weight in [0,1].
    !> @param[in,out] bulk Raw then blended whole-volume moments (f,f^2,theta,f*theta).
    !> @param[in,out] solid Raw then blended constituent moments in the same order.
    !> @param[in] conservative_only Optional; blend only moments 1 and 3, leaving 2 and 4 zero.
    PURE SUBROUTINE blend_profile_moments_complex(omega,bulk,solid,conservative_only)

        !> Common activation weight in [0,1].
        COMPLEX(wp), INTENT(IN) :: omega

        !> Raw then blended whole-volume moments (f,f^2,theta,f*theta).
        COMPLEX(wp), INTENT(INOUT) :: bulk(4)

        !> Raw then blended constituent moments in the same order.
        COMPLEX(wp), INTENT(INOUT) :: solid(:,:)

        !> Optional; blend only moments 1 and 3, leaving 2 and 4 zero.
        LOGICAL, INTENT(IN), OPTIONAL :: conservative_only
        LOGICAL :: advective
        COMPLEX(wp) :: remaining,unit_pair,unit_triple,mixed,w2,w3,b2,b4,a,c
        INTEGER :: i

        INCLUDE 'inc/blend_profile_moments.inc'

    END SUBROUTINE blend_profile_moments_complex

    !> @brief Apply the same physical blend to any normalized boundary factor.
    !> @details Blend the normalized boundary value as (1-omega)+omega*factor. Keep
    !> exact unity and original values at the two activation limits.
    !> @param[in] omega Common activation weight in [0,1].
    !> @param[in] factor Raw normalized boundary value.
    !> @return Blended factor, with exact uniform and original branches.
    PURE ELEMENTAL REAL(wp) FUNCTION blend_boundary_factor_real(omega,factor) RESULT(blended)

        !> Common activation weight in [0,1].
        REAL(wp), INTENT(IN) :: omega

        !> Raw normalized boundary value.
        REAL(wp), INTENT(IN) :: factor

        INCLUDE 'inc/blend_boundary_factor.inc'

    END FUNCTION blend_boundary_factor_real

    !> @brief Apply the same physical blend to any normalized boundary factor.
    !> @details Select the same endpoint branches using real omega and otherwise retain
    !> the complex perturbations of both weight and normalized factor.
    !> @param[in] omega Common activation weight in [0,1].
    !> @param[in] factor Raw normalized boundary value.
    !> @return Blended factor, with exact uniform and original branches.
    PURE ELEMENTAL COMPLEX(wp) FUNCTION blend_boundary_factor_complex(omega,factor) RESULT(blended)

        !> Common activation weight in [0,1].
        COMPLEX(wp), INTENT(IN) :: omega

        !> Raw normalized boundary value.
        COMPLEX(wp), INTENT(IN) :: factor

        INCLUDE 'inc/blend_boundary_factor.inc'

    END FUNCTION blend_boundary_factor_complex

    !> @brief Assemble conservative and advective quantities from nonredundant volume moments.
    !> @param[in] h Layer thickness [m].
    !> @param[in] speed Unweighted horizontal speed [m/s].
    !> @param[in] temperature Unweighted temperature [K].
    !> @param[in] x Integrated mass fractions: solids followed by all carrier constituents.
    !> @param[in] rho Material densities [kg/m3], constant with height.
    !> @param[in] cp Constituent specific heats [J/(kg K)].
    !> @param[in] bulk Volume averages of f, f^2, T/Tmean, f*T/Tmean.
    !> @param[in] solid Normalized moments in the same order, columns for solid classes.
    !> @param[out] q Total mass, momentum magnitude, thermal content and constituent masses.
    !> @param[out] flux Optional advective fluxes along the velocity direction.
    !> @param[out] coefficients Optional dimensionless corrections for mass, momentum, energy and species.
    !> @details Without flux or coefficients, only moment rows 1 and 3 are read.
    SUBROUTINE assemble_moments_real(h,speed,temperature,x,rho,cp,bulk,solid,q,flux,coefficients)

        !> Layer thickness [m].
        REAL(wp), INTENT(IN) :: h

        !> Unweighted horizontal speed [m/s].
        REAL(wp), INTENT(IN) :: speed

        !> Unweighted temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Integrated mass fractions: solids followed by all carrier constituents.
        REAL(wp), INTENT(IN) :: x(:)

        !> Material densities [kg/m3], constant with height.
        REAL(wp), INTENT(IN) :: rho(:)

        !> Constituent specific heats [J/(kg K)].
        REAL(wp), INTENT(IN) :: cp(:)

        !> Volume averages of f, f^2, T/Tmean, f*T/Tmean.
        REAL(wp), INTENT(IN) :: bulk(4)

        !> Normalized moments in the same order, columns for solid classes.
        REAL(wp), INTENT(IN) :: solid(:,:)

        !> Total mass, momentum magnitude, thermal content and constituent masses.
        REAL(wp), INTENT(OUT) :: q(:)

        !> Optional advective fluxes along the velocity direction.
        REAL(wp), INTENT(OUT), OPTIONAL :: flux(:)

        !> Optional dimensionless corrections for mass, momentum, energy and species.
        REAL(wp), INTENT(OUT), OPTIONAL :: coefficients(:)
        REAL(wp) :: rho_m,alpha(SIZE(x)),v(4,SIZE(x)),m(4,SIZE(x)),carrier(4),ac
        INTEGER :: n,i,stride,ns

        INCLUDE 'inc/assemble_moments.inc'

    END SUBROUTINE assemble_moments_real

    !> @brief Assemble conservative and advective quantities from nonredundant volume moments.
    !> @param[in] h Layer thickness [m].
    !> @param[in] speed Unweighted horizontal speed [m/s].
    !> @param[in] temperature Unweighted temperature [K].
    !> @param[in] x Integrated mass fractions: solids followed by all carrier constituents.
    !> @param[in] rho Material densities [kg/m3], constant with height.
    !> @param[in] cp Constituent specific heats [J/(kg K)].
    !> @param[in] bulk Volume averages of f, f^2, T/Tmean, f*T/Tmean.
    !> @param[in] solid Normalized moments in the same order, columns for solid classes.
    !> @param[out] q Total mass, momentum magnitude, thermal content and constituent masses.
    !> @param[out] flux Optional advective fluxes along the velocity direction.
    !> @param[out] coefficients Optional dimensionless corrections for mass, momentum, energy and species.
    !> @details Without flux or coefficients, only moment rows 1 and 3 are read.
    SUBROUTINE assemble_moments_complex(h,speed,temperature,x,rho,cp,bulk,solid,q,flux,coefficients)

        !> Layer thickness [m].
        COMPLEX(wp), INTENT(IN) :: h

        !> Unweighted horizontal speed [m/s].
        COMPLEX(wp), INTENT(IN) :: speed

        !> Unweighted temperature [K].
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Integrated mass fractions: solids followed by all carrier constituents.
        COMPLEX(wp), INTENT(IN) :: x(:)

        !> Material densities [kg/m3], constant with height.
        COMPLEX(wp), INTENT(IN) :: rho(:)

        !> Volume averages of f, f^2, T/Tmean, f*T/Tmean.
        COMPLEX(wp), INTENT(IN) :: bulk(4)

        !> Normalized moments in the same order, columns for solid classes.
        COMPLEX(wp), INTENT(IN) :: solid(:,:)

        !> Constituent specific heats [J/(kg K)].
        REAL(wp), INTENT(IN) :: cp(:)

        !> Total mass, momentum magnitude, thermal content and constituent masses.
        COMPLEX(wp), INTENT(OUT) :: q(:)

        !> Optional advective fluxes along the velocity direction.
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: flux(:)

        !> Optional dimensionless corrections for mass, momentum, energy and species.
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: coefficients(:)
        COMPLEX(wp) :: rho_m,alpha(SIZE(x)),v(4,SIZE(x)),m(4,SIZE(x)),carrier(4),ac
        INTEGER :: n,i,stride,ns

        INCLUDE 'inc/assemble_moments.inc'

    END SUBROUTINE assemble_moments_complex

    !> @brief Recover bulk density and mean volume fractions for constant material densities.
    !> @details Validate positive densities, nonnegative fractions and unit mass-fraction
    !> closure. Compute rho_m=1/sum(x/rho) and alpha_i=rho_m*x_i/rho_i.
    !> The material densities are constant through the vertical profile.
    !> @param[in] x Integrated mass fractions of all constituents.
    !> @param[in] rho Material densities [kg/m3].
    !> @param[out] rho_m Bulk mixture density [kg/m3].
    !> @param[out] alpha Unweighted mean volume fractions.
    SUBROUTINE mean_volume_fractions_real(x,rho,rho_m,alpha)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> Integrated mass fractions of all constituents.
        REAL(wp), INTENT(IN) :: x(:)

        !> Material densities [kg/m3].
        REAL(wp), INTENT(IN) :: rho(:)

        !> Bulk mixture density [kg/m3].
        REAL(wp), INTENT(OUT) :: rho_m

        !> Unweighted mean volume fractions.
        REAL(wp), INTENT(OUT) :: alpha(:)

        INCLUDE 'inc/mean_volume_fractions.inc'

    END SUBROUTINE mean_volume_fractions_real

    !> @brief Recover bulk density and mean volume fractions for constant material densities.
    !> @details Use the same reciprocal-density closure, retaining complex composition
    !> and density variations. Physical inequalities use the real base state.
    !> @param[in] x Integrated mass fractions of all constituents.
    !> @param[in] rho Material densities [kg/m3].
    !> @param[out] rho_m Bulk mixture density [kg/m3].
    !> @param[out] alpha Unweighted mean volume fractions.
    SUBROUTINE mean_volume_fractions_complex(x,rho,rho_m,alpha)

        !> Integrated mass fractions of all constituents.
        COMPLEX(wp), INTENT(IN) :: x(:)

        !> Material densities [kg/m3].
        COMPLEX(wp), INTENT(IN) :: rho(:)

        !> Bulk mixture density [kg/m3].
        COMPLEX(wp), INTENT(OUT) :: rho_m

        !> Unweighted mean volume fractions.
        COMPLEX(wp), INTENT(OUT) :: alpha(:)

        INCLUDE 'inc/mean_volume_fractions.inc'

    END SUBROUTINE mean_volume_fractions_complex

    !> @brief Recover local volume fractions at a vertical layer boundary.
    !> @details Multiply mean solid volume fractions by their normalized endpoint factors.
    !> Close the remaining volume by the carrier and distribute it between gas
    !> species by their mean carrier-volume shares. Reject inconsistent absence
    !> of carrier or a negative residual beyond tolerance.
    !> @param[in] x Integrated mass fractions: solids followed by all carrier constituents.
    !> @param[in] rho Material densities [kg/m3].
    !> @param[in] factors Local-to-mean volume-fraction ratios of solid classes.
    !> @param[out] alpha Local constituent volume fractions, closed to unity.
    SUBROUTINE boundary_volume_fractions_real(x,rho,factors,alpha)

        !> Integrated mass fractions: solids followed by all carrier constituents.
        REAL(wp), INTENT(IN) :: x(:)

        !> Material densities [kg/m3].
        REAL(wp), INTENT(IN) :: rho(:)

        !> Local-to-mean volume-fraction ratios of solid classes.
        REAL(wp), INTENT(IN) :: factors(:)

        !> Local constituent volume fractions, closed to unity.
        REAL(wp), INTENT(OUT) :: alpha(:)
        REAL(wp) :: rho_m,ac,residual
        INTEGER :: n,ns

        INCLUDE 'inc/boundary_volume_fractions.inc'

    END SUBROUTINE boundary_volume_fractions_real

    !> @brief Recover local volume fractions at a vertical layer boundary.
    !> @details Use the identical endpoint closure with perturbed means and factors.
    !> Reject an undefined absent-mixture derivative rather than dividing by zero.
    !> @param[in] x Integrated mass fractions: solids followed by all carrier constituents.
    !> @param[in] rho Material densities [kg/m3].
    !> @param[in] factors Local-to-mean volume-fraction ratios of solid classes.
    !> @param[out] alpha Local constituent volume fractions, closed to unity.
    SUBROUTINE boundary_volume_fractions_complex(x,rho,factors,alpha)

        !> Integrated mass fractions: solids followed by all carrier constituents.
        COMPLEX(wp), INTENT(IN) :: x(:)

        !> Material densities [kg/m3].
        COMPLEX(wp), INTENT(IN) :: rho(:)

        !> Local-to-mean volume-fraction ratios of solid classes.
        COMPLEX(wp), INTENT(IN) :: factors(:)

        !> Local constituent volume fractions, closed to unity.
        COMPLEX(wp), INTENT(OUT) :: alpha(:)
        COMPLEX(wp) :: rho_m,ac,residual
        INTEGER :: n,ns

        INCLUDE 'inc/boundary_volume_fractions.inc'

    END SUBROUTINE boundary_volume_fractions_complex

    !> @brief Check that a REAL profile quantity is finite.
    !> @details Elemental IEEE finite-value check used for scalars and arrays throughout
    !> profile validation and candidate evaluation.
    !> @param[in] value Real quantity.
    !> @return True for finite input.
    PURE ELEMENTAL LOGICAL FUNCTION profile_is_finite_real(value) RESULT(ok)

        !> Real quantity.
        REAL(wp), INTENT(IN) :: value

        ok=ieee_is_finite(value)

    END FUNCTION profile_is_finite_real

    !> @brief Check both components of a complex-step profile quantity.
    !> @details Check real and imaginary parts separately with the IEEE predicate;
    !> a finite real base alone does not establish a valid perturbation.
    !> @param[in] value Complex quantity.
    !> @return True when both components are finite.
    PURE ELEMENTAL LOGICAL FUNCTION profile_is_finite_complex(value) RESULT(ok)

        !> Complex quantity.
        COMPLEX(wp), INTENT(IN) :: value

        ok=ieee_is_finite(REAL(value,wp)) .AND. ieee_is_finite(AIMAG(value))

    END FUNCTION profile_is_finite_complex

    !> @brief Check a scaled scalar reference error, rejecting nonfinite results.
    !> @details Reject nonfinite actual or reference values, then require absolute error
    !> no greater than tol*max(1,abs(expected)). Print comparison data and stop
    !> on failure; this is a validation helper, not a runtime correction.
    !> @param[in] actual Calculated value.
    !> @param[in] expected Independent reference value.
    !> @param[in] tol Relative/absolute tolerance using a unit lower scale.
    SUBROUTINE require_close(actual,expected,tol)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> Calculated value.
        REAL(wp), INTENT(IN) :: actual

        !> Independent reference value.
        REAL(wp), INTENT(IN) :: expected

        !> Relative/absolute tolerance using a unit lower scale.
        REAL(wp), INTENT(IN) :: tol

        IF (.NOT.ieee_is_finite(actual) .OR. .NOT.ieee_is_finite(expected)) ERROR STOP 'nonfinite moment'
        IF (ABS(actual-expected)>tol*MAX(1.0_wp,ABS(expected))) THEN
            WRITE(*,*) 'moment comparison:',actual,expected,tol
            ERROR STOP 'moment accuracy check failed'
        END IF

    END SUBROUTINE require_close

END MODULE table_moments
