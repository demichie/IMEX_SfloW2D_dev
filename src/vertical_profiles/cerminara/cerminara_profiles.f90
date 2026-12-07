!> @file cerminara_profiles.f90
!> @brief Internal Cerminara prescribed-shape profile prototype.
!> @details Under development; cannot be activated by users. Evaluates isothermal
!> velocity and density-weighted solid profiles on a reduced composition
!> rectangle. Retained solely for internal numerical development and tests;
!> this is not an enabled solver closure.

!> @brief Prescribed-shape Cerminara velocity and local solid mass-fraction profiles.
!> @details Under development; cannot be activated by users. Evaluates isothermal
!> velocity and density-weighted solid profiles on a reduced composition
!> rectangle. Retained solely for internal numerical development and tests;
!> this is not an enabled solver closure.
!> @note This implementation is under development and cannot be activated by users.
!>       It is retained exclusively for internal numerical development and tests.
MODULE cerminara_profiles
    USE parameters_2d, ONLY : wp
    USE table_quadrature, ONLY : column_grid
    USE table_moments, ONLY : require_close
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: cerminara_moments

CONTAINS

    !> @brief Normalize profiles to unweighted speed and integrated solid mass fraction.
    !> @details Validate integrated solid fraction, density contrast and positive shape
    !> parameters. Evaluate the prototype on two quadrature resolutions and
    !> check all moments and endpoint factors with the scaled tolerance.
    !> These checks do not authorize runtime activation.
    !> @param[in] xs Integrated total solid mass fraction.
    !> @param[in] b Density contrast, 1-rho_carrier/rho_solid_equivalent.
    !> @param[in] a Power-Gaussian exponent.
    !> @param[in] chi Outer-layer thickness relative to peak-speed height.
    !> @param[in] phi Concentration decay parameter.
    !> @param[in] zeta Concentration decay exponent.
    !> @param[in] panels Quadrature panels for the coarse grid.
    !> @param[in] tol Scaled reference quadrature tolerance.
    !> @param[out] bulk Averages of f, f^2, T/Tmean and f*T/Tmean.
    !> @param[out] ends Bottom/top f and bottom/top T/Tmean.
    !> @param[out] solid Normalized solid moments f, f^2, T/Tmean and f*T/Tmean.
    !> @param[out] factors Bottom/top solid volume fraction divided by its depth mean.
    SUBROUTINE cerminara_moments(xs,b,a,chi,phi,zeta,panels,tol,bulk,ends,solid,factors)

        !> Integrated total solid mass fraction.
        REAL(wp), INTENT(IN) :: xs

        !> Density contrast, 1-rho_carrier/rho_solid_equivalent.
        REAL(wp), INTENT(IN) :: b

        !> Power-Gaussian exponent.
        REAL(wp), INTENT(IN) :: a

        !> Outer-layer thickness relative to peak-speed height.
        REAL(wp), INTENT(IN) :: chi

        !> Concentration decay parameter.
        REAL(wp), INTENT(IN) :: phi

        !> Concentration decay exponent.
        REAL(wp), INTENT(IN) :: zeta

        !> Scaled reference quadrature tolerance.
        REAL(wp), INTENT(IN) :: tol

        !> Quadrature panels for the coarse grid.
        INTEGER, INTENT(IN) :: panels

        !> Averages of f, f^2, T/Tmean and f*T/Tmean.
        REAL(wp), INTENT(OUT) :: bulk(4)

        !> Bottom/top f and bottom/top T/Tmean.
        REAL(wp), INTENT(OUT) :: ends(4)

        !> Normalized solid moments f, f^2, T/Tmean and f*T/Tmean.
        REAL(wp), INTENT(OUT) :: solid(4)

        !> Bottom/top solid volume fraction divided by its depth mean.
        REAL(wp), INTENT(OUT) :: factors(2)
        REAL(wp) :: v0(4),e0(4),s0(4),g0(2)
        INTEGER :: i

        IF (xs<0.0_wp .OR. xs>=1.0_wp .OR. b<0.0_wp .OR. b>=1.0_wp) ERROR STOP 'invalid Cerminara state'
        IF (a<=0.0_wp .OR. chi<=0.0_wp .OR. phi<0.0_wp .OR. zeta<=0.0_wp) ERROR STOP 'invalid profile shape'
        CALL evaluate(xs,b,a,chi,phi,zeta,panels,v0,e0,s0,g0)
        CALL evaluate(xs,b,a,chi,phi,zeta,2*panels,bulk,ends,solid,factors)

        DO i=1,4
            CALL require_close(bulk(i),v0(i),tol)
            CALL require_close(ends(i),e0(i),tol)
            CALL require_close(solid(i),s0(i),tol)
        END DO

        DO i=1,2
            CALL require_close(factors(i),g0(i),tol)
        END DO

    END SUBROUTINE cerminara_moments

    !> @brief Integrate and normalize on a single quadrature grid.
    !> @details Normalize the prescribed velocity shape to unit unweighted mean.
    !> Solve the solid amplitude by bisection on [0,1] using the density factor
    !> 1/(1-b*amp*g) to match the integrated mass fraction. Normalize the
    !> resulting solid-volume shape, compute its velocity moments and boundary
    !> factors, and return isothermal bulk moments.
    !> @param[in] xs Integrated total solid mass fraction.
    !> @param[in] b Material density contrast.
    !> @param[in] a Power exponent.
    !> @param[in] chi Relative outer-layer thickness.
    !> @param[in] phi Concentration decay parameter.
    !> @param[in] zeta Concentration decay exponent.
    !> @param[in] panels Number of quadrature panels.
    !> @param[out] bulk Whole-volume moments.
    !> @param[out] ends Velocity and temperature endpoint factors.
    !> @param[out] solid Solid-normalized volume moments.
    !> @param[out] factors Normalized solid volume-fraction endpoints.
    SUBROUTINE evaluate(xs,b,a,chi,phi,zeta,panels,bulk,ends,solid,factors)

        !> Integrated total solid mass fraction.
        REAL(wp), INTENT(IN) :: xs

        !> Material density contrast.
        REAL(wp), INTENT(IN) :: b

        !> Power exponent.
        REAL(wp), INTENT(IN) :: a

        !> Relative outer-layer thickness.
        REAL(wp), INTENT(IN) :: chi

        !> Concentration decay parameter.
        REAL(wp), INTENT(IN) :: phi

        !> Concentration decay exponent.
        REAL(wp), INTENT(IN) :: zeta

        !> Number of quadrature panels.
        INTEGER, INTENT(IN) :: panels

        !> Whole-volume moments.
        REAL(wp), INTENT(OUT) :: bulk(4)

        !> Velocity and temperature endpoint factors.
        REAL(wp), INTENT(OUT) :: ends(4)

        !> Solid-normalized volume moments.
        REAL(wp), INTENT(OUT) :: solid(4)

        !> Normalized solid volume-fraction endpoints.
        REAL(wp), INTENT(OUT) :: factors(2)
        REAL(wp), ALLOCATABLE :: z(:),w(:),eta(:),f(:),g(:),r(:)
        REAL(wp) :: lo,hi,amp,trial,norm,gnorm,gtop
        INTEGER :: i

        CALL column_grid(panels,1.0_wp,z,w)
        eta=(1.0_wp+chi)*z
        f=eta**a*EXP(-((eta-1.0_wp)/chi)**2-a*(eta-1.0_wp))
        norm=SUM(w*f)
        f=f/norm
        g=EXP(-phi*eta**zeta)
        lo=0.0_wp
        hi=1.0_wp
        r=1.0_wp/(1.0_wp-b*g)
        IF (SUM(w*r*g)/SUM(w*r)<xs) ERROR STOP 'Cerminara normalization has no admissible amplitude'

        ! Solve for the integrated, density-weighted mass fraction, not the spatial mean.
        ! Match integrated mass fraction through the density-weighted amplitude.
        DO i=1,60
            amp=0.5_wp*(lo+hi)
            r=1.0_wp/(1.0_wp-b*amp*g)
            trial=amp*SUM(w*r*g)/SUM(w*r)

            IF (trial<xs) THEN
                lo=amp
            ELSE
                hi=amp
            END IF
        END DO

        amp=0.5_wp*(lo+hi)
        IF (xs==0.0_wp) amp=0.0_wp
        r=1.0_wp/(1.0_wp-b*amp*g)
        CALL require_close(amp*SUM(w*r*g)/SUM(w*r),xs,1.0E-12_wp)
        ! Omitting the amplitude before normalization gives the continuous absent-solid limit.
        gnorm=SUM(w*r*g)
        g=r*g/gnorm
        gtop=EXP(-phi*(1.0_wp+chi)**zeta)
        factors=[1.0_wp/(1.0_wp-b*amp),gtop/(1.0_wp-b*amp*gtop)]/gnorm
        bulk=[1.0_wp,SUM(w*f*f),1.0_wp,1.0_wp]
        solid=[SUM(w*g*f),SUM(w*g*f*f),1.0_wp,SUM(w*g*f)]
        ends=[0.0_wp,(1.0_wp+chi)**a*EXP(-1.0_wp-a*chi)/norm,1.0_wp,1.0_wp]

    END SUBROUTINE evaluate

END MODULE cerminara_profiles
