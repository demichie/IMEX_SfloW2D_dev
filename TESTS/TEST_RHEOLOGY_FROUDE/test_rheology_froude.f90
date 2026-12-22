!> \brief Regression for the domain of the Froude-dependent basal friction law.
PROGRAM test_rheology_froude

  USE parameters_2d
  USE constitutive_parameters_2d
  USE solid_transport_parameters_2d
  USE rheology_parameters_2d, ONLY : rheology_config_type
  USE state_types, ONLY : physical_state_real, physical_state_complex, &
       initialize_physical_state_real, promote_physical_state
  USE state_physical, ONLY : build_physical_state_from_qp
  USE rheology_froude_2d, ONLY : eval_rheology_froude_semi_implicit, &
       eval_rheology_froude_implicit
  USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

  IMPLICIT NONE

  TYPE(rheology_config_type) :: rheo_config

  REAL(wp) :: qp(6), source(6), expected(6)
  COMPLEX(wp) :: complex_source(6)
  TYPE(physical_state_real) :: local_state
  TYPE(physical_state_complex) :: complex_state
  REAL(wp) :: Ri, rho_m, rho_c, g_reduced, cp_c, cp_mix
  REAL(wp) :: speed, Fr, friction, slope_x, slope_y, G, z
  INTEGER :: mode

  CALL initialize_properties
  CALL initialize_physical_state_real(local_state)

  ! Set the ambient density from the same thermodynamic closure, guaranteeing
  ! exact neutral buoyancy independently of compiler rounding of ideal-gas rho.
  CALL make_state(1.0_wp, T_ambient, 0.0_wp, 3.0_wp, -4.0_wp)
  CALL build_physical_state_from_qp(qp,local_state)
  Ri=local_state%Ri
  rho_m=local_state%rho_m
  rho_c=local_state%rho_c
  g_reduced=local_state%g_prime
  cp_c=local_state%cp_c
  cp_mix=local_state%cp_m
  rho_a_amb = rho_m

  DO mode = 0, 1
     rheo_config%stochastic_rheology_flag = mode == 1
     CALL make_state(1.0_wp, T_ambient, 0.0_wp, 3.0_wp, -4.0_wp)
     CALL assert_zero_source('moving neutral gas', 0.0_wp, 0.0_wp)

     ! Match the failing restart's tiny, but not machine-dry, ambient-gas tail.
     CALL make_state(3.3491779338939385E-12_wp, T_ambient, 0.0_wp,          &
          -3.8799233458989588E-10_wp, -3.7378768072356794E-6_wp)
     CALL assert_zero_source('neutral transported tail', 0.0_wp, 0.0_wp)

     CALL make_state(1.0_wp, 2.0_wp*T_ambient, 0.0_wp, 3.0_wp, -4.0_wp)
     CALL build_physical_state_from_qp(qp,local_state)
  Ri=local_state%Ri
  rho_m=local_state%rho_m
  rho_c=local_state%rho_c
  g_reduced=local_state%g_prime
  cp_c=local_state%cp_c
  cp_mix=local_state%cp_m
     IF (g_reduced >= 0.0_wp) ERROR STOP 'buoyant fixture is not buoyant'
     CALL assert_zero_source('moving buoyant gas', 0.35_wp, -0.22_wp)

     CALL make_state(0.0_wp, T_ambient, 0.5_wp, 3.0_wp, -4.0_wp)
     CALL assert_zero_source('dry cell', 0.0_wp, 0.0_wp)

     CALL make_state(1.0_wp, T_ambient, 0.5_wp, 0.0_wp, 0.0_wp)
     CALL assert_zero_source('dense cell at rest', 0.0_wp, 0.0_wp)
  END DO

  ! In the positive-gravity domain preserve the existing formula, with and
  ! without slope correction and with deterministic/shifted/clipped Froude.
  CALL make_state(2.0_wp, T_ambient, 0.5_wp, 3.0_wp, -4.0_wp)
  CALL build_physical_state_from_qp(qp,local_state)
  Ri=local_state%Ri
  rho_m=local_state%rho_m
  rho_c=local_state%rho_c
  g_reduced=local_state%g_prime
  cp_c=local_state%cp_c
  cp_mix=local_state%cp_m
  IF (g_reduced <= 0.0_wp) ERROR STOP 'dense fixture has no buoyancy load'
  DO mode = 0, 5
     slope_correction_flag = MOD(mode, 2) == 1
     rheo_config%stochastic_rheology_flag = mode >= 2
     slope_x = 0.35_wp
     slope_y = -0.22_wp
     G = 1.0_wp
     speed = 5.0_wp
     IF (slope_correction_flag) THEN
        G = 1.0_wp/(1.0_wp + slope_x**2 + slope_y**2)
        speed = SQRT(25.0_wp + (3.0_wp*slope_x - 4.0_wp*slope_y)**2)
     END IF
     z = 0.2_wp
     IF (mode >= 4) z = -100.0_wp
     Fr = speed/SQRT(g_reduced*qp(1))
     IF (rheo_config%stochastic_rheology_flag) Fr = MAX(0.0_wp, Fr + z)
     friction = rho_m*qp(1)*G*g_reduced                              &
          * (rheo_config%mu_inf + (rheo_config%mu_0 - rheo_config%mu_inf)*EXP(-Fr/rheo_config%Fr_0))
     expected = 0.0_wp
     expected(2:3) = -friction*[3.0_wp, -4.0_wp]/5.0_wp
     source=0.0_wp
     CALL build_physical_state_from_qp(qp,local_state,slope_x,slope_y,0.0_wp,0.0_wp,0.0_wp)
     BLOCK
       REAL(wp) :: drag
       CALL eval_rheology_froude_semi_implicit(rheo_config,local_state,G, &
    rheo_config%stochastic_rheology_flag,z,drag)
       source(2)=drag*local_state%u
       source(3)=drag*local_state%v
     END BLOCK
     CALL assert_finite(source)
     IF (MAXVAL(ABS(source-expected)) >                             &
          128.0_wp*EPSILON(1.0_wp)*MAX(1.0_wp, MAXVAL(ABS(expected)))) &
          ERROR STOP 'positive-gravity friction formula changed'
     IF (DOT_PRODUCT(source(2:3), qp(idx_u:idx_v)) >= 0.0_wp)        &
          ERROR STOP 'basal friction must dissipate momentum'
  END DO

  DEALLOCATE(rho_s, inv_rho_s, sp_heat_s, sp_heat_g, sp_gas_const_g)
  WRITE(*,*) 'PASS: Froude friction domain and dense-state formula verified'

CONTAINS

  !> \brief Configure one solid and one transported stochastic scalar.
  SUBROUTINE initialize_properties
    n_solid = 1
    n_add_gas = 0
    n_stoch_vars = 1
    n_pore_vars = 0
    n_vars = 6
    n_eqns = 6
    CALL configure_canonical_state_indices()
    ALLOCATE(rho_s(1), inv_rho_s(1), sp_heat_s(1))
    ALLOCATE(sp_heat_g(0), sp_gas_const_g(0))
    rho_s = 2000.0_wp
    inv_rho_s = 1.0_wp/rho_s
    sp_heat_s = 1617.0_wp
    sp_heat_a = 998.0_wp
    sp_gas_const_a = 287.051_wp
    pres = 101300.0_wp
    inv_pres = 1.0_wp/pres
    T_ambient = 300.0_wp
    rho_a_amb = pres/(sp_gas_const_a*T_ambient)
    grav = 9.81_wp
    eps_sing = 1.0E-8_wp
    eps_sing4 = eps_sing**4
    gas_flag = .TRUE.
    liquid_flag = .FALSE.
    rheology_flag = .TRUE.
    rheo_config%rheology_model='froude'
    slope_correction_flag = .FALSE.
    curvature_term_flag = .FALSE.
    rheo_config%mu_0 = 0.1_wp
    rheo_config%mu_inf = 0.5_wp
    rheo_config%Fr_0 = 1.0_wp
  END SUBROUTINE initialize_properties

  !> \brief Populate the canonical primitive state and cached velocities.
  !> \param[in] height Flow thickness [m].
  !> \param[in] temperature Gas temperature [K].
  !> \param[in] solid_fraction Solid mass fraction.
  !> \param[in] u,v Horizontal velocity components [m s^-1].
  SUBROUTINE make_state(height, temperature, solid_fraction, u, v)
    REAL(wp), INTENT(IN) :: height, temperature, solid_fraction, u, v
    qp = 0.0_wp
    qp(1) = height
    qp(idx_T) = temperature
    qp(5) = solid_fraction
    qp(idx_u) = u
    qp(idx_v) = v
  END SUBROUTINE make_state

  !> \brief Assert finite zero semi-implicit friction and both implicit API paths.
  !> \param[in] label Name printed on a failed assertion.
  !> \param[in] bx,by Bed slopes used by the friction evaluation.
  SUBROUTINE assert_zero_source(label, bx, by)
    CHARACTER(LEN=*), INTENT(IN) :: label
    REAL(wp), INTENT(IN) :: bx, by
    source=0.0_wp
    CALL build_physical_state_from_qp(qp,local_state,bx,by,0.0_wp,0.0_wp,0.0_wp)
    BLOCK
      REAL(wp) :: drag
      CALL eval_rheology_froude_semi_implicit(rheo_config,local_state,1.0_wp, &
    rheo_config%stochastic_rheology_flag,0.2_wp,drag)
      source(2)=drag*local_state%u
      source(3)=drag*local_state%v
    END BLOCK
    CALL assert_finite(source)
    IF (ANY(source /= 0.0_wp)) THEN
       WRITE(*,*) 'FAIL: ', label, source
       ERROR STOP 1
    END IF

    ! Froude has no implicit contribution. Exercise its physical complex API.
    CALL promote_physical_state(local_state,complex_state)
    complex_state%u=complex_state%u+CMPLX(0.0_wp,1.0E-20_wp,wp)
    complex_source=CMPLX(0.0_wp,0.0_wp,wp)
    BLOCK
      COMPLEX(wp) :: drag
      CALL eval_rheology_froude_implicit(rheo_config,complex_state,drag)
      complex_source(2)=drag*complex_state%u
      complex_source(3)=drag*complex_state%v
    END BLOCK
    CALL assert_finite(REAL(complex_source,wp))
    CALL assert_finite(AIMAG(complex_source))
    IF (ANY(complex_source /= CMPLX(0.0_wp,0.0_wp,wp))) &
         ERROR STOP 'complex implicit model 9 source'
  END SUBROUTINE assert_zero_source

  !> \brief Reject NaN/Inf, including optimized builds where comparisons can hide them.
  !> \param[in] values Source vector to inspect.
  SUBROUTINE assert_finite(values)
    REAL(wp), INTENT(IN) :: values(:)
    IF (.NOT. ALL(ieee_is_finite(values))) ERROR STOP 'nonfinite friction source'
  END SUBROUTINE assert_finite

END PROGRAM test_rheology_froude
