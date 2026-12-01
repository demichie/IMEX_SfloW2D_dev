PROGRAM test_pccu

  USE parameters_2d, ONLY : wp
  USE nonconservative_2d, ONLY : PATH_DIR_X, PATH_DIR_Y
  USE pccu_2d, ONLY : eval_hydrostatic_path
  USE pccu_2d, ONLY : eval_central_upwind_flux,eval_pccu_advective_flux
  USE pccu_2d, ONLY : eval_oriented_pccu_pair

  IMPLICIT NONE

  CALL check_hydrostatic_path
  CALL check_slope_corrected_path
  CALL check_oriented_identity
  CALL check_degenerate_pair
  CALL check_tiny_upwind_flux

  WRITE(*,*) 'PASS: slope-corrected HP-PCCU algebra verified'

CONTAINS

  SUBROUTINE check_hydrostatic_path

    REAL(wp) :: path_x(6), path_y(6)
    REAL(wp) :: hL, hR, gammaL, gammaR, etaL, etaR
    REAL(wp) :: expected, mean_h_squared, tolerance

    hL = 0.7_wp
    hR = 1.6_wp
    gammaL = 8450.0_wp
    gammaR = 9320.0_wp
    etaL = 2.4_wp
    etaR = 2.9_wp

    CALL eval_hydrostatic_path(PATH_DIR_X,hL,gammaL,etaL,1.0_wp,             &
         hR,gammaR,etaR,1.0_wp,path_x)
    CALL eval_hydrostatic_path(PATH_DIR_Y,hL,gammaL,etaL,1.0_wp,             &
         hR,gammaR,etaR,1.0_wp,path_y)

    mean_h_squared = (hL*hL+hL*hR+hR*hR)/3.0_wp
    expected = -(etaR-etaL) * ( gammaL*hL                            &
         + 0.5_wp*(gammaL*(hR-hL)+(gammaR-gammaL)*hL)                &
         + (gammaR-gammaL)*(hR-hL)/3.0_wp )                         &
         - 0.5_wp*(gammaR-gammaL)*mean_h_squared

    ! The first parenthesis is the exact integral of Gamma(s)*h(s).
    tolerance = 2048.0_wp*EPSILON(1.0_wp)*MAX(1.0_wp,ABS(expected))
    CALL assert_small('x hydrostatic momentum',ABS(path_x(2)-expected),tolerance)
    CALL assert_small('y hydrostatic momentum',ABS(path_y(3)-expected),tolerance)
    CALL assert_small('x non-normal components',                            &
         MAXVAL(ABS(path_x([1,3,4,5,6]))),tolerance)
    CALL assert_small('y non-normal components',                            &
         MAXVAL(ABS(path_y([1,2,4,5,6]))),tolerance)
    CALL assert_small('thermal path component x',ABS(path_x(4)),0.0_wp)
    CALL assert_small('thermal path component y',ABS(path_y(4)),0.0_wp)

  END SUBROUTINE check_hydrostatic_path

  SUBROUTINE check_slope_corrected_path

    REAL(wp) :: path_face(6), path_cell(6)
    REAL(wp) :: hL, hR, gammaL, gammaR, etaL, etaR, GL, GR
    REAL(wp) :: dh, d_gamma, d_eta, dG, expected, tolerance
    REAL(wp) :: p0, p1, p2, p3, q0, q1, q2, q3

    hL = 0.8_wp
    hR = 1.7_wp
    gammaL = 8700.0_wp
    gammaR = 9400.0_wp
    etaL = 2.2_wp
    etaR = 3.1_wp
    GL = 0.35_wp
    GR = 0.75_wp
    dh = hR-hL
    d_gamma = gammaR-gammaL
    d_eta = etaR-etaL
    dG = GR-GL

    CALL eval_hydrostatic_path(PATH_DIR_X,hL,gammaL,etaL,GL,                &
         hR,gammaL,etaR,GL,path_face)
    expected = -GL*gammaL*d_eta*(hL+0.5_wp*dh)
    tolerance = 2048.0_wp*EPSILON(1.0_wp)*MAX(1.0_wp,ABS(expected))
    CALL assert_small('constant-G face path',ABS(path_face(2)-expected),tolerance)

    CALL eval_hydrostatic_path(PATH_DIR_X,hL,gammaL,etaL,GL,                &
         hR,gammaR,etaR,GR,path_cell)
    p0 = GL*gammaL*hL
    p1 = dG*gammaL*hL + GL*d_gamma*hL + GL*gammaL*dh
    p2 = dG*d_gamma*hL + dG*gammaL*dh + GL*d_gamma*dh
    p3 = dG*d_gamma*dh
    q0 = GL*hL*hL
    q1 = 2.0_wp*GL*hL*dh + dG*hL*hL
    q2 = GL*dh*dh + 2.0_wp*dG*hL*dh
    q3 = dG*dh*dh
    expected = -d_eta*(p0+0.5_wp*p1+p2/3.0_wp+0.25_wp*p3)                  &
         -0.5_wp*d_gamma*(q0+0.5_wp*q1+q2/3.0_wp+0.25_wp*q3)
    tolerance = 2048.0_wp*EPSILON(1.0_wp)*MAX(1.0_wp,ABS(expected))
    CALL assert_small('linearly varying-G cell path',                       &
         ABS(path_cell(2)-expected),tolerance)
    CALL assert_small('slope path non-normal components',                   &
         MAXVAL(ABS(path_cell([1,3,4,5,6]))),tolerance)

  END SUBROUTINE check_slope_corrected_path

  SUBROUTINE check_oriented_identity

    REAL(wp) :: fluxL(6), fluxR(6), qL(6), qR(6)
    REAL(wp) :: H(6), path(6), valueL(6), valueR(6), expected(6)
    REAL(wp) :: a_minus, a_plus, tolerance

    fluxL = [ 1.0_wp, -2.0_wp, 0.5_wp, 4.0_wp, -0.7_wp, 0.2_wp ]
    fluxR = [ 0.3_wp, 1.4_wp, -0.8_wp, 2.0_wp, 0.1_wp, -0.4_wp ]
    qL = [ 2.0_wp, -0.5_wp, 0.4_wp, 8.0_wp, 0.2_wp, 0.1_wp ]
    qR = [ 1.5_wp, 0.7_wp, -0.2_wp, 6.0_wp, 0.1_wp, 0.3_wp ]
    path = 0.0_wp
    path(2) = -3.75_wp
    a_minus = -1.2_wp
    a_plus = 2.8_wp

    CALL eval_central_upwind_flux(a_minus,a_plus,fluxL,fluxR,qL,qR,H)
    expected = (a_plus*fluxL-a_minus*fluxR+a_plus*a_minus*(qR-qL))           &
         / (a_plus-a_minus)
    tolerance = 512.0_wp*EPSILON(1.0_wp)*MAX(1.0_wp,MAXVAL(ABS(expected)))
    CALL assert_small('central-upwind flux',MAXVAL(ABS(H-expected)),tolerance)

    CALL eval_oriented_pccu_pair(H,path,a_minus,a_plus,valueL,valueR)
    CALL assert_small('oriented path identity',                              &
         MAXVAL(ABS(valueR-valueL-path)),tolerance)
    CALL assert_small('oriented equation 4',ABS(valueR(4)-valueL(4)),0.0_wp)

  END SUBROUTINE check_oriented_identity

  SUBROUTINE check_degenerate_pair

    REAL(wp) :: fluxL(4), fluxR(4), qL(4), qR(4)
    REAL(wp) :: H(4), path(4), valueL(4), valueR(4)

    fluxL = [ 1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp ]
    fluxR = [ 5.0_wp, 6.0_wp, 7.0_wp, 8.0_wp ]
    qL = 0.0_wp
    qR = 1.0_wp
    path = [ 0.0_wp, -2.0_wp, 0.0_wp, 0.0_wp ]

    CALL eval_central_upwind_flux(0.0_wp,0.0_wp,fluxL,fluxR,qL,qR,H)
    CALL assert_small('degenerate central flux',                            &
         MAXVAL(ABS(H-0.5_wp*(fluxL+fluxR))),0.0_wp)
    CALL eval_oriented_pccu_pair(H,path,0.0_wp,0.0_wp,valueL,valueR)
    CALL assert_small('degenerate oriented pair',MAXVAL(ABS(valueL-H)),0.0_wp)
    CALL assert_small('degenerate pair equality',MAXVAL(ABS(valueR-valueL)),0.0_wp)

  END SUBROUTINE check_degenerate_pair

  SUBROUTINE check_tiny_upwind_flux
    REAL(wp) :: qL(2),qR(2),fL(2),fR(2),flux(2),a,dt,dx,mass_after
    a=2.456726419282492E-21_wp
    qL=[3.393823216070676E-7_wp,1.227273366324432E-91_wp]
    qR=[3.393823216070676E-7_wp,2.933807629527778E-53_wp*qL(1)]
    fL=a*qL
    fR=a*qR
    CALL eval_pccu_advective_flux(0.0_wp,a,a,a,qL,qR,fL,fR,flux,[1.0_wp,1.0_wp],[1.0_wp,1.0_wp])
    CALL assert_small('tiny positive-speed upwind flux',MAXVAL(ABS(flux-fL)),0.0_wp)
    dt=6.188134955666986E-4_wp
    dx=0.15625_wp
    mass_after=qL(2)-dt*flux(2)/dx
    IF (mass_after<0.0_wp) ERROR STOP 'tiny positive-speed transport lost positivity'
    CALL eval_pccu_advective_flux(-a,0.0_wp,-a,-a,qL,qR,-fL,-fR,flux,[1.0_wp,1.0_wp],[1.0_wp,1.0_wp])
    CALL assert_small('tiny negative-speed upwind flux',MAXVAL(ABS(flux+fR)),0.0_wp)
    CALL eval_pccu_advective_flux(0.0_wp,0.0_wp,0.0_wp,0.0_wp,qL,qR, &
        0.0_wp*fL,0.0_wp*fR,flux,[1.0_wp,1.0_wp],[1.0_wp,1.0_wp])
    CALL assert_small('zero speed zero flux',MAXVAL(ABS(flux)),0.0_wp)
    WRITE(*,*) 'PASS: tiny one-sided PCCU flux preserves donor and tracer positivity'
  END SUBROUTINE check_tiny_upwind_flux

  SUBROUTINE assert_small(label,value,limit_value)

    CHARACTER(LEN=*), INTENT(IN) :: label
    REAL(wp), INTENT(IN) :: value, limit_value

    IF ( value .GT. limit_value ) THEN
       WRITE(*,*) 'FAIL: ',TRIM(label),value,' > ',limit_value
       ERROR STOP 1
    END IF

  END SUBROUTINE assert_small

END PROGRAM test_pccu
