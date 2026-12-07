!> @file pccu_2d.f90
!> @brief Hydrostatic path products and central-upwind face algebra.
!> @details Implements model-independent PCCU flux splitting, including paired interlayer
!> pressure corrections and profile-corrected inertial transport.

!********************************************************************************
!> @brief Path-conservative central-upwind algebra.
!> @details Supplies model-independent hydrostatic paths and oriented flux
!>          pairs; geometric and thermodynamic closures remain with callers.
!>
!> This module contains the model-independent PCCU building blocks.  The
!> thermodynamic endpoint coefficient Gamma and the slope coefficient G are
!> supplied by the caller; this module integrates the slope-corrected
!> hydrostatic one-form and builds the oriented face pair.
!********************************************************************************

MODULE pccu_2d

    USE parameters_2d, ONLY : wp, dry_thickness_tolerance
    USE nonconservative_2d, ONLY : eval_path_contribution
    USE nonconservative_2d, ONLY : PATH_DIR_X, PATH_DIR_Y

    IMPLICIT NONE

    PRIVATE

    !> Characteristic-speed threshold used when the upwind denominator vanishes [m/s].
    REAL(wp), PARAMETER, PUBLIC :: pccu_speed_tolerance = 1.0E-14_wp

    PUBLIC :: eval_hydrostatic_path
    PUBLIC :: eval_interlayer_pressure_path
    PUBLIC :: eval_interlayer_pressure_correction
    PUBLIC :: eval_interlayer_oriented_face
    PUBLIC :: eval_central_upwind_flux
    PUBLIC :: eval_pccu_advective_flux
    PUBLIC :: eval_oriented_pccu_pair

CONTAINS

    !******************************************************************************
    !> @brief Integrate the slope-corrected hydrostatic one-form between two endpoints.
    !> @details Integrate the one-form -G*(Gamma*h*deta + h**2*dGamma/2) on the straight
    !> extended-state path (h,Gamma,eta,G) using three-point Gauss quadrature.
    !> At a shared face G is constant; inside a cell it may vary linearly. Only
    !> the normal momentum equation receives a contribution.
    !>
    !> The returned vector is zero except in the momentum component normal to the
    !> selected direction.  In particular, the thermal component is identically
    !> zero by construction.  A face path passes the same shared G at both
    !> endpoints; a cell-internal path passes its two shared face values so that
    !> G varies linearly along the quadrature path.  The integrated one-form is
    !> -G*(Gamma*h*deta + 0.5*h**2*dGamma).
    !>
    !> @param[in] direction Cartesian path direction: PATH_DIR_X or PATH_DIR_Y.
    !> @param[in] h_left Depth at the negative/left path endpoint [m].
    !> @param[in] gamma_left Hydrostatic coefficient Gamma at the negative/left endpoint.
    !> @param[in] eta_left Free-surface elevation at the negative/left endpoint or stencil neighbour
    !>                     [m].
    !> @param[in] grav_coeff_left Large-slope factor G at the negative/left endpoint.
    !> @param[in] h_right Depth at the positive/right path endpoint [m].
    !> @param[in] gamma_right Hydrostatic coefficient Gamma at the positive/right endpoint.
    !> @param[in] eta_right Free-surface elevation at the positive/right endpoint or stencil
    !> neighbour
    !>                      [m].
    !> @param[in] grav_coeff_right Large-slope factor G at the positive/right endpoint.
    !> @param[out] path_contribution Integrated nonconservative path contribution, one entry per
    !>                               equation.
    !******************************************************************************

    SUBROUTINE eval_hydrostatic_path( direction, h_left, gamma_left, eta_left,                                         &
            grav_coeff_left, h_right, gamma_right, eta_right, grav_coeff_right,                                        &
            path_contribution )

        !> Cartesian path direction: PATH_DIR_X or PATH_DIR_Y.
        INTEGER, INTENT(IN) :: direction

        !> Depth at the negative/left path endpoint [m].
        REAL(wp), INTENT(IN) :: h_left

        !> Hydrostatic coefficient Gamma at the negative/left endpoint.
        REAL(wp), INTENT(IN) :: gamma_left

        !> Free-surface elevation at the negative/left endpoint or stencil neighbour [m].
        REAL(wp), INTENT(IN) :: eta_left

        !> Large-slope factor G at the negative/left endpoint.
        REAL(wp), INTENT(IN) :: grav_coeff_left

        !> Depth at the positive/right path endpoint [m].
        REAL(wp), INTENT(IN) :: h_right

        !> Hydrostatic coefficient Gamma at the positive/right endpoint.
        REAL(wp), INTENT(IN) :: gamma_right

        !> Free-surface elevation at the positive/right endpoint or stencil neighbour [m].
        REAL(wp), INTENT(IN) :: eta_right

        !> Large-slope factor G at the positive/right endpoint.
        REAL(wp), INTENT(IN) :: grav_coeff_right

        !> Integrated nonconservative path contribution, one entry per equation.
        REAL(wp), INTENT(OUT) :: path_contribution(:)

        !> Extended path state at the negative-side endpoint.
        REAL(wp) :: state_left(4)

        !> Extended path state at the positive-side endpoint.
        REAL(wp) :: state_right(4)

        state_left = [ h_left, gamma_left, eta_left, grav_coeff_left ]
        state_right = [ h_right, gamma_right, eta_right, grav_coeff_right ]

        CALL eval_path_contribution( direction, state_left, state_right,                                               &
            hydrostatic_integrand, path_contribution, n_quad=3 )

    END SUBROUTINE eval_hydrostatic_path

    !> @brief Integrate the two interlayer pressure products on the same spatial path.
    !> @details The inputs are the lower-layer depth h1, upper-layer load
    !> L=rho_m2*gprime2*h2 and shared bed-slope metric G at each endpoint.
    !> Along a straight path, the two contributions are
    !> S1=-G*h1*dL and S2=-L*d(G*h1). The common quadrature preserves
    !> S1+S2=-d(G*h1*L) in the absence of buoyancy clamping.
    !> The caller supplies the already selected load; this kernel does not
    !> choose a buoyancy regularization or inspect global layer states.
    !> @param[in] direction Cartesian path direction.
    !> Lower-layer depths [m].
    !> Upper-layer loads [Pa].
    !> Shared large-slope factors G.
    !> Full nonconservative momentum paths by layer.
    !> @param[out] path_l2_metric Optional -h1*L*dG path. When the L2 hydrostatic
    !>             operator uses eta2=B+h1+h2, its -G*L*dh1 term is already present;
    !>             only this metric component can be added without double counting.
    !>             This decomposition assumes a common straight path in (h1,L,G).
    !> @param[in] h1_left Lower-layer depth at the left endpoint [m].
    !> @param[in] load_left Upper-layer pressure load at the left endpoint [Pa].
    !> @param[in] metric_left Slope metric at the left endpoint.
    !> @param[in] h1_right Lower-layer depth at the right endpoint [m].
    !> @param[in] load_right Upper-layer pressure load at the right endpoint [Pa].
    !> @param[in] metric_right Slope metric at the right endpoint.
    !> @param[out] path_l1 Nonconservative momentum contribution in L1.
    !> @param[out] path_l2 Nonconservative momentum contribution in L2.
    SUBROUTINE eval_interlayer_pressure_path(direction,h1_left,load_left,metric_left, &
        h1_right,load_right,metric_right,path_l1,path_l2,path_l2_metric)

        !> Cartesian path direction. Lower-layer depths [m]. Upper-layer loads [Pa]. Shared
        !> large-slope factors G. Full nonconservative momentum paths by layer.
        INTEGER, INTENT(IN) :: direction

        !> Lower-layer depth at the left endpoint [m].
        REAL(wp), INTENT(IN) :: h1_left

        !> Upper-layer pressure load at the left endpoint [Pa].
        REAL(wp), INTENT(IN) :: load_left

        !> Slope metric at the left endpoint.
        REAL(wp), INTENT(IN) :: metric_left

        !> Lower-layer depth at the right endpoint [m].
        REAL(wp), INTENT(IN) :: h1_right

        !> Upper-layer pressure load at the right endpoint [Pa].
        REAL(wp), INTENT(IN) :: load_right

        !> Slope metric at the right endpoint.
        REAL(wp), INTENT(IN) :: metric_right

        !> Nonconservative momentum contribution in L1.
        REAL(wp), INTENT(OUT) :: path_l1(:)

        !> Nonconservative momentum contribution in L2.
        REAL(wp), INTENT(OUT) :: path_l2(:)

        !> Optional -h1*L*dG path. When the L2 hydrostatic operator uses eta2=B+h1+h2, its -G*L*dh1
        !> term is already present; only this metric component can be added without double counting.
        !> This decomposition assumes a common straight path in (h1,L,G).
        REAL(wp), INTENT(OUT), OPTIONAL :: path_l2_metric(:)

        !> Extended path state at the negative-side endpoint.
        REAL(wp) :: state_left(3)

        !> Extended path state at the positive-side endpoint.
        REAL(wp) :: state_right(3)

        !> Three integrated interlayer pressure one-form components.
        REAL(wp) :: contribution(3)

        !> Conservative equation index of the momentum normal to the path.
        INTEGER :: normal_momentum

        SELECT CASE(direction)
        CASE(PATH_DIR_X)
            normal_momentum=2
        CASE(PATH_DIR_Y)
            normal_momentum=3
        CASE DEFAULT
            ERROR STOP 'eval_interlayer_pressure_path: invalid direction'
        END SELECT

        IF (SIZE(path_l1)<normal_momentum .OR. SIZE(path_l2)<normal_momentum) &
            ERROR STOP 'eval_interlayer_pressure_path: missing momentum component'
        IF (PRESENT(path_l2_metric)) THEN
            IF (SIZE(path_l2_metric)<normal_momentum) &
                ERROR STOP 'eval_interlayer_pressure_path: missing metric path component'
        END IF

        state_left=[h1_left,load_left,metric_left]
        state_right=[h1_right,load_right,metric_right]
        CALL eval_path_contribution(direction,state_left,state_right, &
            interlayer_pressure_integrand,contribution,n_quad=3)

        path_l1=0.0_wp
        path_l2=0.0_wp
        path_l1(normal_momentum)=contribution(1)
        path_l2(normal_momentum)=contribution(2)
        IF (PRESENT(path_l2_metric)) THEN
            path_l2_metric=0.0_wp
            path_l2_metric(normal_momentum)=contribution(3)
        END IF
    END SUBROUTINE eval_interlayer_pressure_path

    !> @brief Return the interlayer paths to add when L2 already uses eta2=B+h1+h2.
    !> @details The existing L2 hydrostatic path already contains the pressure
    !> from the variation of h1 in eta2. Its exact discrete contribution is
    !> computed by evaluating that SAME hydrostatic path with and without h1
    !> in eta, using unchanged endpoint h2,Gamma2,G. Subtracting it from the
    !> full S_inter2 avoids double counting even when Gamma2 varies along the
    !> straight hydrostatic path differently from the linearly interpolated
    !> interlayer load L=Gamma2*h2.
    !> @param[in] direction Cartesian direction.
    !> Lower-layer endpoint depths.
    !> Upper-layer endpoint depths.
    !> Upper hydrostatic coefficients.
    !> Upper-surface endpoint elevations.
    !> Shared large-slope factors.
    !> @param[out] path_l1 Full L1 interlayer contribution.
    !> @param[out] correction_l2 L2 contribution not already in hydrostatic path.
    !> @param[in] h1_left Lower-layer left endpoint depth [m].
    !> @param[in] h2_left Upper-layer left endpoint depth [m].
    !> @param[in] gamma_left Upper hydrostatic coefficient at the left endpoint.
    !> @param[in] eta2_left Upper free-surface elevation at the left endpoint [m].
    !> @param[in] metric_left Slope metric at the left endpoint.
    !> @param[in] h1_right Lower-layer right endpoint depth [m].
    !> @param[in] h2_right Upper-layer right endpoint depth [m].
    !> @param[in] gamma_right Upper hydrostatic coefficient at the right endpoint.
    !> @param[in] eta2_right Upper free-surface elevation at the right endpoint [m].
    !> @param[in] metric_right Slope metric at the right endpoint.
    SUBROUTINE eval_interlayer_pressure_correction(direction, &
        h1_left,h2_left,gamma_left,eta2_left,metric_left, &
        h1_right,h2_right,gamma_right,eta2_right,metric_right, &
        path_l1,correction_l2)

        !> Cartesian direction. Lower-layer endpoint depths. Upper-layer endpoint depths. Upper
        !> hydrostatic coefficients. Upper-surface endpoint elevations. Shared large-slope factors.
        INTEGER, INTENT(IN) :: direction

        !> Lower-layer left endpoint depth [m].
        REAL(wp), INTENT(IN) :: h1_left

        !> Upper-layer left endpoint depth [m].
        REAL(wp), INTENT(IN) :: h2_left

        !> Upper hydrostatic coefficient at the left endpoint.
        REAL(wp), INTENT(IN) :: gamma_left

        !> Upper free-surface elevation at the left endpoint [m].
        REAL(wp), INTENT(IN) :: eta2_left

        !> Slope metric at the left endpoint.
        REAL(wp), INTENT(IN) :: metric_left

        !> Lower-layer right endpoint depth [m].
        REAL(wp), INTENT(IN) :: h1_right

        !> Upper-layer right endpoint depth [m].
        REAL(wp), INTENT(IN) :: h2_right

        !> Upper hydrostatic coefficient at the right endpoint.
        REAL(wp), INTENT(IN) :: gamma_right

        !> Upper free-surface elevation at the right endpoint [m].
        REAL(wp), INTENT(IN) :: eta2_right

        !> Slope metric at the right endpoint.
        REAL(wp), INTENT(IN) :: metric_right

        !> Full L1 interlayer contribution.
        REAL(wp), INTENT(OUT) :: path_l1(:)

        !> L2 contribution not already in hydrostatic path.
        REAL(wp), INTENT(OUT) :: correction_l2(:)

        !> Complete upper-layer interlayer pressure contribution before subtracting the included
        !> hydrostatic part.
        REAL(wp) :: full_l2(SIZE(correction_l2))

        !> Upper-layer hydrostatic contribution including the lower-layer free surface.
        REAL(wp) :: hydro_total(SIZE(correction_l2))

        !> Upper-layer hydrostatic contribution with lower-layer thickness removed from the
        !> elevation.
        REAL(wp) :: hydro_without_h1(SIZE(correction_l2))

        CALL eval_interlayer_pressure_path(direction, &
            h1_left,gamma_left*h2_left,metric_left, &
            h1_right,gamma_right*h2_right,metric_right,path_l1,full_l2)

        CALL eval_hydrostatic_path(direction,h2_left,gamma_left,eta2_left,metric_left, &
            h2_right,gamma_right,eta2_right,metric_right,hydro_total)
        CALL eval_hydrostatic_path(direction,h2_left,gamma_left,eta2_left-h1_left,metric_left, &
            h2_right,gamma_right,eta2_right-h1_right,metric_right,hydro_without_h1)
        correction_l2=full_l2-(hydro_total-hydro_without_h1)
    END SUBROUTINE eval_interlayer_pressure_correction

    !> @brief Evaluate the two layer-specific interlayer pressure contributions at one face.
    !> @details The two oriented PCCU pairs share explicit characteristic bounds.
    !> These must be supplied by the coupled solver: isolated-layer wave speeds
    !> are not a valid replacement. The L2 correction excludes the pressure
    !> already embedded in its eta2=B+h1+h2 hydrostatic path.
    !> The conservative numerical flux remains owned by each layer's HP operator.
    !> @param[in] direction Cartesian face normal.
    !> Lower-layer depths at face endpoints.
    !> Upper-layer depths at face endpoints.
    !> Upper-layer pressure coefficients.
    !> Reconstructed upper free-surface traces.
    !> @param[in] metric Shared bed-slope metric at the face.
    !> Validated coupled characteristic bounds.
    !> Oriented lower-layer pressure contributions.
    !> Oriented upper-layer correction contributions.
    !> @param[in] h1_left Lower-layer left-face depth [m].
    !> @param[in] h2_left Upper-layer left-face depth [m].
    !> @param[in] gamma_left Upper hydrostatic coefficient at the left face.
    !> @param[in] eta2_left Upper free-surface elevation at the left face [m].
    !> @param[in] h1_right Lower-layer right-face depth [m].
    !> @param[in] h2_right Upper-layer right-face depth [m].
    !> @param[in] gamma_right Upper hydrostatic coefficient at the right face.
    !> @param[in] eta2_right Upper free-surface elevation at the right face [m].
    !> @param[in] a_minus Negative-going coupled characteristic bound [m/s].
    !> @param[in] a_plus Positive-going coupled characteristic bound [m/s].
    !> @param[out] left_l1 Oriented L1 contribution for the left cell.
    !> @param[out] right_l1 Oriented L1 contribution for the right cell.
    !> @param[out] left_l2 Oriented L2 contribution for the left cell.
    !> @param[out] right_l2 Oriented L2 contribution for the right cell.
    SUBROUTINE eval_interlayer_oriented_face(direction, &
        h1_left,h2_left,gamma_left,eta2_left, &
        h1_right,h2_right,gamma_right,eta2_right,metric, &
        a_minus,a_plus,left_l1,right_l1,left_l2,right_l2)

        !> Cartesian face normal. Lower-layer depths at face endpoints. Upper-layer depths at face
        !> endpoints. Upper-layer pressure coefficients. Reconstructed upper free-surface traces.
        INTEGER, INTENT(IN) :: direction

        !> Lower-layer left-face depth [m].
        REAL(wp), INTENT(IN) :: h1_left

        !> Upper-layer left-face depth [m].
        REAL(wp), INTENT(IN) :: h2_left

        !> Upper hydrostatic coefficient at the left face.
        REAL(wp), INTENT(IN) :: gamma_left

        !> Upper free-surface elevation at the left face [m].
        REAL(wp), INTENT(IN) :: eta2_left

        !> Lower-layer right-face depth [m].
        REAL(wp), INTENT(IN) :: h1_right

        !> Upper-layer right-face depth [m].
        REAL(wp), INTENT(IN) :: h2_right

        !> Upper hydrostatic coefficient at the right face.
        REAL(wp), INTENT(IN) :: gamma_right

        !> Upper free-surface elevation at the right face [m].
        REAL(wp), INTENT(IN) :: eta2_right

        !> Shared bed-slope metric at the face. Validated coupled characteristic bounds. Oriented
        !> lower-layer pressure contributions. Oriented upper-layer correction contributions.
        REAL(wp), INTENT(IN) :: metric

        !> Negative-going coupled characteristic bound [m/s].
        REAL(wp), INTENT(IN) :: a_minus

        !> Positive-going coupled characteristic bound [m/s].
        REAL(wp), INTENT(IN) :: a_plus

        !> Oriented L1 contribution for the left cell.
        REAL(wp), INTENT(OUT) :: left_l1(:)

        !> Oriented L1 contribution for the right cell.
        REAL(wp), INTENT(OUT) :: right_l1(:)

        !> Oriented L2 contribution for the left cell.
        REAL(wp), INTENT(OUT) :: left_l2(:)

        !> Oriented L2 contribution for the right cell.
        REAL(wp), INTENT(OUT) :: right_l2(:)

        !> Integrated lower-layer pressure path contribution in equation order.
        REAL(wp) :: path_l1(SIZE(left_l1))

        !> Integrated upper-layer pressure correction in equation order.
        REAL(wp) :: path_l2(SIZE(left_l2))

        !> Zero conservative flux vector used to orient the lower-layer pressure contribution alone.
        REAL(wp) :: zero_l1(SIZE(left_l1))

        !> Zero conservative flux vector used to orient the upper-layer pressure contribution alone.
        REAL(wp) :: zero_l2(SIZE(left_l2))

        IF (SIZE(left_l1)/=SIZE(right_l1) .OR. SIZE(left_l2)/=SIZE(right_l2)) &
            ERROR STOP 'Interlayer face oriented sizes differ'
        IF (a_minus>0.0_wp .OR. a_plus<0.0_wp) &
            ERROR STOP 'Interlayer face needs signed coupled characteristic bounds'
        zero_l1=0.0_wp
        zero_l2=0.0_wp
        CALL eval_interlayer_pressure_correction(direction, &
            h1_left,h2_left,gamma_left,eta2_left,metric, &
            h1_right,h2_right,gamma_right,eta2_right,metric,path_l1,path_l2)

        ! The coupled bounds skip a dry layer individually. With either
        ! layer dry on both sides, no interlayer interface can carry a
        ! pressure path. Sub-tolerance traces may still produce roundoff.
        ! Do not silently drop a nonzero paired pressure path at a wet degenerate face.
        IF (a_plus-a_minus<=pccu_speed_tolerance) THEN
            IF (MAX(h1_left,h1_right)<=dry_thickness_tolerance .OR. &
                MAX(h2_left,h2_right)<=dry_thickness_tolerance) THEN
                left_l1=0.0_wp
                right_l1=0.0_wp
                left_l2=0.0_wp
                right_l2=0.0_wp
                RETURN
            END IF
            ! Retain the fatal check for a genuinely wet face without valid
            ! coupled characteristic bounds; no artificial speed is added.
            IF (ANY(path_l1/=0.0_wp) .OR. ANY(path_l2/=0.0_wp)) THEN
                WRITE(*,'(A,I0,A,3(ES24.16,1X))') 'INTERLAYER_DEGENERATE direction=',direction, &
                    ' a_minus,a_plus,tolerance=',a_minus,a_plus,pccu_speed_tolerance
                WRITE(*,'(A,4(ES24.16,1X))') 'INTERLAYER_DEGENERATE depths h1L,h2L,h1R,h2R=', &
                    h1_left,h2_left,h1_right,h2_right
                WRITE(*,'(A,4(ES24.16,1X))') 'INTERLAYER_DEGENERATE gammaL,gammaR,eta2L,eta2R=', &
                    gamma_left,gamma_right,eta2_left,eta2_right
                WRITE(*,'(A,ES24.16)') 'INTERLAYER_DEGENERATE gravity_metric=',metric
                WRITE(*,'(A,*(ES24.16,1X))') 'INTERLAYER_DEGENERATE path_L1=',path_l1
                WRITE(*,'(A,*(ES24.16,1X))') 'INTERLAYER_DEGENERATE path_L2=',path_l2
                ERROR STOP 'Nonzero interlayer pressure with degenerate characteristic bounds'
            END IF
            left_l1=0.0_wp
            right_l1=0.0_wp
            left_l2=0.0_wp
            right_l2=0.0_wp
            RETURN
        END IF

        CALL eval_oriented_pccu_pair(zero_l1,path_l1,a_minus,a_plus,left_l1,right_l1)
        CALL eval_oriented_pccu_pair(zero_l2,path_l2,a_minus,a_plus,left_l2,right_l2)
    END SUBROUTINE eval_interlayer_oriented_face

    !> @brief Contract the interlayer pressure one-forms with a straight-path tangent.
    !> @details For the straight path in (h1,L,G), return -G*h1*dL, -L*d(G*h1) and
    !> its metric-only part -L*h1*dG. The first two sum to the differential of
    !> negative G*h1*L. Reject invalid directions or inconsistent array sizes.
    !> @param[in] direction Cartesian direction of the interlayer pressure one-form.
    !> @param[in] path_state Path state containing lower depth, load and slope metric.
    !> @param[in] dstate_ds Derivative of the straight path with respect to its parameter.
    !> @param[out] integrand Pressure one-form contracted with the path tangent.
    SUBROUTINE interlayer_pressure_integrand(direction,path_state,dstate_ds,integrand)

        !> Cartesian direction of the interlayer pressure one-form.
        INTEGER, INTENT(IN) :: direction

        !> Path state containing lower depth, load and slope metric.
        REAL(wp), INTENT(IN) :: path_state(:)

        !> Derivative of the straight path with respect to its parameter.
        REAL(wp), INTENT(IN) :: dstate_ds(:)

        !> Pressure one-form contracted with the path tangent.
        REAL(wp), INTENT(OUT) :: integrand(:)

        !> Lower-layer thickness at the path quadrature point [m].
        REAL(wp) :: h1

        !> Upper-layer pressure load at the path quadrature point.
        REAL(wp) :: load

        !> Geometry multiplier at the path quadrature point [-].
        REAL(wp) :: metric

        IF (direction/=PATH_DIR_X .AND. direction/=PATH_DIR_Y) &
            ERROR STOP 'interlayer_pressure_integrand: invalid direction'
        IF (SIZE(path_state)/=3 .OR. SIZE(dstate_ds)/=3 .OR. SIZE(integrand)/=3) &
            ERROR STOP 'interlayer_pressure_integrand: inconsistent path sizes'

        h1=path_state(1)
        load=path_state(2)
        metric=path_state(3)
        integrand(1)=-metric*h1*dstate_ds(2)
        integrand(2)=-load*(metric*dstate_ds(1)+h1*dstate_ds(3))
        integrand(3)=-load*h1*dstate_ds(3)
    END SUBROUTINE interlayer_pressure_integrand

    !******************************************************************************
    !> @brief Split a numerical flux and path jump into the two cell-facing values.
    !> @details For signed bounds a_minus and a_plus, distribute the path jump using
    !> weights a_minus/(a_plus-a_minus) and a_plus/(a_plus-a_minus), added to
    !> the common numerical flux. At a degenerate speed interval return the common
    !> flux on both sides. The interlayer caller checks nonzero degenerate paths.
    !>
    !> @param[in] numerical_flux Central-upwind conservative flux before the path split.
    !> @param[in] path_contribution Integrated nonconservative path contribution, one entry per
    !>                              equation.
    !> @param[in] a_minus Nonpositive lower characteristic bound at the face [m s^-1].
    !> @param[in] a_plus Nonnegative upper characteristic bound at the face [m s^-1].
    !> @param[out] value_left Oriented face value consumed by the negative/left adjacent cell.
    !> @param[out] value_right Oriented face value consumed by the positive/right adjacent cell.
    !******************************************************************************

    SUBROUTINE eval_oriented_pccu_pair( numerical_flux, path_contribution, a_minus, a_plus, value_left, value_right )

        !> Central-upwind conservative flux before the path split.
        REAL(wp), INTENT(IN) :: numerical_flux(:)

        !> Integrated nonconservative path contribution, one entry per equation.
        REAL(wp), INTENT(IN) :: path_contribution(:)

        !> Nonpositive lower characteristic bound at the face [m s^-1].
        REAL(wp), INTENT(IN) :: a_minus

        !> Nonnegative upper characteristic bound at the face [m s^-1].
        REAL(wp), INTENT(IN) :: a_plus

        !> Oriented face value consumed by the negative/left adjacent cell.
        REAL(wp), INTENT(OUT) :: value_left(:)

        !> Oriented face value consumed by the positive/right adjacent cell.
        REAL(wp), INTENT(OUT) :: value_right(:)

        !> Width of the signed one-sided characteristic interval [m/s].
        REAL(wp) :: denominator

        IF ( ( SIZE(path_contribution) .NE. SIZE(numerical_flux) ) .OR.                                                &
            ( SIZE(value_left) .NE. SIZE(numerical_flux) ) .OR.                                                        &
            ( SIZE(value_right) .NE. SIZE(numerical_flux) ) ) THEN
            ERROR STOP 'eval_oriented_pccu_pair: inconsistent array sizes'

        END IF

        denominator = a_plus - a_minus

        IF ( denominator .GT. pccu_speed_tolerance ) THEN
            value_left = numerical_flux + a_minus/denominator * path_contribution
            value_right = numerical_flux + a_plus/denominator * path_contribution
        ELSE
            value_left = numerical_flux
            value_right = numerical_flux

        END IF

    END SUBROUTINE eval_oriented_pccu_pair

    !******************************************************************************
    !> @brief Combine inertial endpoint fluxes with central-upwind dissipation.
    !> @details Combine endpoint inertial fluxes and the conservative jump using the signed
    !> one-sided speed bounds. The dissipative coefficient is a_plus*a_minus divided
    !> by their difference. For a degenerate interval return the arithmetic mean
    !> of endpoint fluxes; vector dimensions must agree.
    !>
    !> @param[in] a_minus Nonpositive lower characteristic bound at the face [m s^-1].
    !> @param[in] a_plus Nonnegative upper characteristic bound at the face [m s^-1].
    !> @param[in] flux_left Inertial conservative flux of the negative/left endpoint state.
    !> @param[in] flux_right Inertial conservative flux of the positive/right endpoint state.
    !> @param[in] state_left Conservative state at the negative/left endpoint.
    !> @param[in] state_right Conservative state at the positive/right endpoint.
    !> @param[out] numerical_flux Central-upwind conservative flux before the path split.
    !******************************************************************************

    SUBROUTINE eval_central_upwind_flux( a_minus, a_plus, flux_left, flux_right,                                       &
            state_left, state_right, numerical_flux )

        !> Nonpositive lower characteristic bound at the face [m s^-1].
        REAL(wp), INTENT(IN) :: a_minus

        !> Nonnegative upper characteristic bound at the face [m s^-1].
        REAL(wp), INTENT(IN) :: a_plus

        !> Inertial conservative flux of the negative/left endpoint state.
        REAL(wp), INTENT(IN) :: flux_left(:)

        !> Inertial conservative flux of the positive/right endpoint state.
        REAL(wp), INTENT(IN) :: flux_right(:)

        !> Conservative state at the negative/left endpoint.
        REAL(wp), INTENT(IN) :: state_left(:)

        !> Conservative state at the positive/right endpoint.
        REAL(wp), INTENT(IN) :: state_right(:)

        !> Central-upwind conservative flux before the path split.
        REAL(wp), INTENT(OUT) :: numerical_flux(:)

        !> Width of the signed one-sided characteristic interval [m/s].
        REAL(wp) :: denominator

        IF ( ( SIZE(flux_right) .NE. SIZE(flux_left) ) .OR.                                                            &
            ( SIZE(state_left) .NE. SIZE(flux_left) ) .OR.                                                             &
            ( SIZE(state_right) .NE. SIZE(flux_left) ) .OR.                                                            &
            ( SIZE(numerical_flux) .NE. SIZE(flux_left) ) ) THEN
            ERROR STOP 'eval_central_upwind_flux: inconsistent array sizes'

        END IF

        denominator = a_plus - a_minus

        IF ( denominator .GT. pccu_speed_tolerance ) THEN
            numerical_flux = ( a_plus*flux_left - a_minus*flux_right                                                   &
                + a_plus*a_minus*(state_right-state_left) ) / denominator
        ELSE
            numerical_flux = 0.5_wp * ( flux_left + flux_right )

        END IF

    END SUBROUTINE eval_central_upwind_flux

    !> @brief Compute factored PCCU transport, preserving one-sided upwind limits.
    !> @details The effective normal velocity is corrected per equation.
    !>          The numerical dissipation still uses the integrated conservative jump.
    !>          Unity corrections recover the factored uniform expression.
    !> @param[in] a_minus Negative-going wave-speed bound [m/s].
    !> @param[in] a_plus Positive-going wave-speed bound [m/s].
    !> @param[in] u_left Left normal velocity [m/s].
    !> @param[in] u_right Right normal velocity [m/s].
    !> @param[in] q_left Conservative state on the left face trace.
    !> @param[in] q_right Conservative state on the right face trace.
    !> @param[in] flux_left Left physical advective flux.
    !> @param[in] flux_right Right physical advective flux.
    !> @param[out] flux Central-upwind advective flux through the face.
    !> @param[in] c_left Left dimensionless advective corrections in equation order.
    !> @param[in] c_right Right dimensionless advective corrections in equation order.
    SUBROUTINE eval_pccu_advective_flux(a_minus,a_plus,u_left,u_right, &
            q_left,q_right,flux_left,flux_right,flux,c_left,c_right)

        !> Negative-going wave-speed bound [m/s].
        REAL(wp), INTENT(IN) :: a_minus

        !> Positive-going wave-speed bound [m/s].
        REAL(wp), INTENT(IN) :: a_plus

        !> Left normal velocity [m/s].
        REAL(wp), INTENT(IN) :: u_left

        !> Right normal velocity [m/s].
        REAL(wp), INTENT(IN) :: u_right

        !> Conservative state on the left face trace.
        REAL(wp), INTENT(IN) :: q_left(:)

        !> Conservative state on the right face trace.
        REAL(wp), INTENT(IN) :: q_right(:)

        !> Left physical advective flux.
        REAL(wp), INTENT(IN) :: flux_left(:)

        !> Right physical advective flux.
        REAL(wp), INTENT(IN) :: flux_right(:)

        !> Left dimensionless advective corrections in equation order.
        REAL(wp), INTENT(IN) :: c_left(:)

        !> Right dimensionless advective corrections in equation order.
        REAL(wp), INTENT(IN) :: c_right(:)

        !> Central-upwind advective flux through the face.
        REAL(wp), INTENT(OUT) :: flux(:)

        !> Width of the signed one-sided characteristic interval [m/s].
        REAL(wp) :: denominator
        IF (SIZE(flux)/=SIZE(q_left) .OR. SIZE(q_right)/=SIZE(q_left) .OR. &
            SIZE(flux_left)/=SIZE(q_left) .OR. SIZE(flux_right)/=SIZE(q_left) .OR.                                     &
            SIZE(c_left)/=SIZE(q_left) .OR. SIZE(c_right)/=SIZE(q_left))                                               &
            ERROR STOP 'eval_pccu_advective_flux: inconsistent array sizes'
        denominator=a_plus-a_minus
        ! Retain the exact endpoint flux in one-sided propagation limits.
        IF (a_minus==0.0_wp .AND. a_plus>0.0_wp) THEN
            flux=flux_left
        ELSEIF (a_plus==0.0_wp .AND. a_minus<0.0_wp) THEN
            flux=flux_right
        ELSEIF (denominator>pccu_speed_tolerance) THEN
            flux=(a_plus*(u_left*c_left-a_minus)*q_left                                                                &
                -a_minus*(u_right*c_right-a_plus)*q_right)/denominator
        ELSE
            ! A degenerate characteristic interval uses the mean without division by its width.
            flux=0.5_wp*(flux_left+flux_right)
        END IF
    END SUBROUTINE eval_pccu_advective_flux

    !> @brief Evaluate the hydrostatic momentum one-form at a quadrature state.
    !> @details Contract the pressure one-form with the tangent of (h,Gamma,eta,G).
    !> Set every equation except the normal momentum to zero. Reject a malformed
    !> state, unsupported direction or output missing the normal momentum slot.
    !>
    !> @param[in] direction Cartesian path direction: PATH_DIR_X or PATH_DIR_Y.
    !> @param[in] path_state Extended state evaluated at the current path quadrature coordinate.
    !> @param[in] dstate_ds Derivative of the extended path state with respect to its unit-interval
    !>                      coordinate.
    !> @param[out] integrand Model one-form contracted with the path tangent, one entry per
    !> equation.

    SUBROUTINE hydrostatic_integrand( direction, path_state, dstate_ds, integrand )

        !> Cartesian path direction: PATH_DIR_X or PATH_DIR_Y.
        INTEGER, INTENT(IN) :: direction

        !> Extended state evaluated at the current path quadrature coordinate.
        REAL(wp), INTENT(IN) :: path_state(:)

        !> Derivative of the extended path state with respect to its unit-interval coordinate.
        REAL(wp), INTENT(IN) :: dstate_ds(:)

        !> Model one-form contracted with the path tangent, one entry per equation.
        REAL(wp), INTENT(OUT) :: integrand(:)

        !> Local flow thickness at the path quadrature point [m].
        REAL(wp) :: h

        !> Hydrostatic pressure coefficient at the path quadrature point.
        REAL(wp) :: gamma

        !> Dimensionless geometry-dependent gravity multiplier.
        REAL(wp) :: grav_coeff

        !> Conservative equation index of the momentum normal to the path.
        INTEGER :: normal_momentum

        IF ( SIZE(path_state) .NE. 4 .OR. SIZE(dstate_ds) .NE. 4 ) THEN
            ERROR STOP 'hydrostatic_integrand: expected state (h,Gamma,eta,G)'

        END IF

        SELECT CASE ( direction )
        CASE ( PATH_DIR_X )
            normal_momentum = 2
        CASE ( PATH_DIR_Y )
            normal_momentum = 3
        CASE DEFAULT
            ERROR STOP 'hydrostatic_integrand: invalid direction'

        END SELECT

        IF ( SIZE(integrand) .LT. normal_momentum ) THEN
            ERROR STOP 'hydrostatic_integrand: output has no normal momentum slot'

        END IF

        h = path_state(1)
        gamma = path_state(2)
        grav_coeff = path_state(4)
        integrand = 0.0_wp
        integrand(normal_momentum) = -grav_coeff * ( gamma*h*dstate_ds(3)                                              &
            + 0.5_wp*h*h*dstate_ds(2) )

    END SUBROUTINE hydrostatic_integrand

END MODULE pccu_2d
