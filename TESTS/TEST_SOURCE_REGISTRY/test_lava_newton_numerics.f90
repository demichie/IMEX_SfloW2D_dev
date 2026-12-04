!> @brief Check Newton, complex-step and exact linear-drag updates for the lava viscous law.
!> @details With tau0=0, fixed temperature and h=1, the existing lava viscous law
!> is linear in velocity. No separate test-only constitutive law is registered.
PROGRAM test_lava_newton_numerics
    USE parameters_2d, ONLY : wp
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE source_catalog_2d, ONLY : source_term_descriptor_by_name, canonical_rheology_source_name,                 &
        source_term_type, rheology_name_has_role, SOURCE_ROLE_IMPLICIT, SOURCE_ROLE_SEMI_IMPLICIT
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_lava_2d, ONLY : eval_rheology_lava_implicit, eval_rheology_lava_implicit_real,                      &
        eval_rheology_lava_semi_implicit
    IMPLICIT NONE

    TYPE(source_term_type) :: term
    TYPE(rheology_config_type) :: config
    TYPE(physical_state_real) :: rs
    TYPE(physical_state_complex) :: cs
    REAL(wp), PARAMETER :: k=0.1_wp, eps=1.0E-24_wp
    REAL(wp) :: rho, velocity(2), q_before(2), q_after(2), expected(2), actual_real(2)
    REAL(wp) :: dt, analytic_jac(2,2), cs_jac(2,2), residual(2)
    REAL(wp) :: si_x,si_y,det,inverse_jac(2,2)
    COMPLEX(wp) :: complex_velocity(2), rate(2)
    INTEGER :: i,j,case_number

    term=source_term_descriptor_by_name('rheology_lava')
    IF (TRIM(term%name)/='rheology_lava') ERROR STOP 'Lava rheology missing from source catalog'
    IF (TRIM(canonical_rheology_source_name('lava'))/=TRIM(term%name)) &
        ERROR STOP 'Noncanonical lava rheology lookup'
    IF (.NOT.term%has_newton .OR. .NOT.term%has_explicit .OR. .NOT.term%has_analytic) &
        ERROR STOP 'Incorrect lava rheology capabilities'
    IF (.NOT.rheology_name_has_role(term%name,SOURCE_ROLE_IMPLICIT)) &
        ERROR STOP 'Lava implicit contribution not selected'
    IF (.NOT.rheology_name_has_role(term%name,SOURCE_ROLE_SEMI_IMPLICIT)) &
        ERROR STOP 'Lava semi-implicit contribution not selected'

    ! With h=1, T=T_ref and tau0=0, the existing viscous rate is -k*rho*u.
    config%nu_ref=k/3.0_wp
    config%visc_par=0.0_wp
    config%T_ref=300.0_wp
    config%tau0=0.0_wp
    rs%h=1.0_wp
    rs%T=config%T_ref
    cs%h=CMPLX(rs%h,0.0_wp,wp)
    cs%T=CMPLX(rs%T,0.0_wp,wp)

    DO case_number=1,4
        SELECT CASE(case_number)
        CASE(1)
            rho=1000.0_wp
            velocity=[3.0_wp,-4.0_wp]
            dt=0.75_wp
        CASE(2)
            rho=1800.0_wp
            velocity=[0.0_wp,0.0_wp]
            dt=0.25_wp
        CASE(3)
            rho=850.0_wp
            velocity=[-1.0E-5_wp,2.0E-5_wp]
            dt=10.0_wp
        CASE(4)
            rho=2750.0_wp
            velocity=[-8.0_wp,-6.0_wp]
            dt=0.001_wp
        END SELECT

        rs%rho_m=rho
        rs%u=velocity(1)
        rs%v=velocity(2)
        rs%mod_vel=SQRT(SUM(velocity**2))
        cs%rho_m=CMPLX(rho,0.0_wp,wp)
        complex_velocity=CMPLX(velocity,0.0_wp,wp)
        CALL set_complex_velocity(cs,complex_velocity)

        CALL eval_rheology_lava_semi_implicit(config,rs,si_x,si_y)
        IF (si_x/=0.0_wp .OR. si_y/=0.0_wp) ERROR STOP 'Zero-yield lava semi-implicit rate is nonzero'

        CALL eval_rheology_lava_implicit(config,cs,rate(1),rate(2))
        CALL eval_rheology_lava_implicit_real(config,rs,actual_real(1),actual_real(2))
        expected=-k*rho*velocity
        CALL close_vector(REAL(rate,wp),expected,'implicit rate')
        CALL close_vector(actual_real,expected,'real implicit rate')

        analytic_jac=0.0_wp
        analytic_jac(1,1)=-k*rho
        analytic_jac(2,2)=-k*rho

        DO j=1,2
            complex_velocity=CMPLX(velocity,0.0_wp,wp)
            complex_velocity(j)=complex_velocity(j)+CMPLX(0.0_wp,eps,wp)
            CALL set_complex_velocity(cs,complex_velocity)
            CALL eval_rheology_lava_implicit(config,cs,rate(1),rate(2))
            cs_jac(:,j)=AIMAG(rate)/eps
            CALL close_vector(cs_jac(:,j),analytic_jac(:,j),'complex-step column')
        END DO

        ! For fixed density, (I-dt*dS/dq)*q_after=q_before with dS/dq=-k*I.
        q_before=rho*velocity
        q_after=q_before
        DO i=1,5
            complex_velocity=CMPLX(q_after/rho,0.0_wp,wp)
            CALL set_complex_velocity(cs,complex_velocity)
            CALL eval_rheology_lava_implicit(config,cs,rate(1),rate(2))
            residual=q_after-q_before-dt*REAL(rate,wp)
            inverse_jac=0.0_wp
            det=(1.0_wp+k*dt)**2
            inverse_jac(1,1)=(1.0_wp+k*dt)/det
            inverse_jac(2,2)=(1.0_wp+k*dt)/det
            q_after=q_after-MATMUL(inverse_jac,residual)
        END DO

        expected=q_before/(1.0_wp+k*dt)
        CALL close_vector(q_after,expected,'Newton 2x2 versus exact step')
        complex_velocity=CMPLX(q_after/rho,0.0_wp,wp)
        CALL set_complex_velocity(cs,complex_velocity)
        CALL eval_rheology_lava_implicit(config,cs,rate(1),rate(2))
        residual=q_after-q_before-dt*REAL(rate,wp)
        CALL close_vector(residual,[0.0_wp,0.0_wp],'Newton final residual')
    END DO

    WRITE(*,'(A)') 'PASS: lava viscous Newton, REAL/COMPLEX rate, complex-step Jacobian, exact map (4 cases)'

    CALL check_basal_thermal_group()

CONTAINS

    !> @brief Exercise registered basal conduction through the production Newton and analytic paths.
    SUBROUTINE check_basal_thermal_group()
        USE parameters_2d, ONLY : n_layers,n_solid,n_add_gas,n_stoch_vars,n_pore_vars,n_vars,n_eqns,                  &
            gas_flag,liquid_flag,lava_flag,configure_canonical_state_indices,idx_poreEqn
        USE constitutive_parameters_2d, ONLY : rho_l,sp_heat_l,T_ambient
        USE solid_transport_parameters_2d, ONLY : sp_heat_s
        USE thermal_parameters_2d, ONLY : thermal_l1
        USE substrate_parameters_2d, ONLY : substrate
        USE profile_configuration_2d, ONLY : read_layer_profiles
        USE source_registry_2d, ONLY : source_group_type,source_registry_type
        USE source_catalog_2d, ONLY : SOURCE_METHOD_EXPLICIT,SOURCE_METHOD_NEWTON,SOURCE_METHOD_ANALYTIC
        USE source_terms_2d, ONLY : source_cell_context_type,eval_source_implicit_real,eval_source_analytic
        USE nonlinear_solver_2d, ONLY : solve_backward_euler_group
        USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type,pore_pressure_cache_type
        TYPE(source_registry_type) :: registry
        TYPE(source_group_type) :: groups(2)
        TYPE(source_group_type), ALLOCATABLE :: validated(:)
        TYPE(source_cell_context_type) :: contact
        TYPE(rheology_config_type) :: rheology
        TYPE(pore_pressure_config_type) :: pore
        TYPE(pore_pressure_cache_type) :: cache
        REAL(wp), PARAMETER :: h=0.15_wp,t0=1200.0_wp,dt=100.0_wp
        REAL(wp) :: q(4),q0(4),rates(4),capacity,resistance,t_ref
        CHARACTER(256) :: error
        INTEGER :: unit,iterations,info,status
        LOGICAL :: accepted,converged,search_failed

        n_layers=1
        n_solid=0
        n_add_gas=0
        n_stoch_vars=0
        n_pore_vars=0
        n_vars=4
        n_eqns=4
        gas_flag=.FALSE.
        liquid_flag=.FALSE.
        lava_flag=.TRUE.
        CALL configure_canonical_state_indices()
        IF (ALLOCATED(sp_heat_s)) DEALLOCATE(sp_heat_s)
        ALLOCATE(sp_heat_s(0))
        rho_l=2600.0_wp
        sp_heat_l=1150.0_wp
        T_ambient=300.0_wp
        thermal_l1%thermal_conductivity=2.0_wp
        thermal_l1%enne=2.0_wp
        thermal_l1%emme=2.0_wp
        substrate%T_ground=300.0_wp
        substrate%thermal_conductivity=0.83_wp
        OPEN(NEWUNIT=unit,STATUS='SCRATCH',FORM='FORMATTED')
        WRITE(unit,'(A)') "&vertical_profiles_parameters profile_model='biagioli',"
        WRITE(unit,'(A)') ' profile_h_min=0.1, profile_h_max=10.0 /'
        CALL read_layer_profiles(unit)
        CLOSE(unit)

        groups(1)%id=0
        groups(1)%method=SOURCE_METHOD_EXPLICIT
        ALLOCATE(groups(1)%source_names(0))
        groups(1)%equation_ids=[1,2,3,4]
        groups(2)%id=1
        groups(2)%method=SOURCE_METHOD_NEWTON
        groups(2)%source_names=[CHARACTER(64)::'thermal_basal_conduction']
        groups(2)%equation_ids=[4]
        CALL registry%initialize(n_eqns,idx_poreEqn,groups,error)
        IF (LEN_TRIM(error)/=0) ERROR STOP 'Basal Newton registry failed'
        validated=registry%groups()
        capacity=rho_l*h*sp_heat_l
        q0=[rho_l*h,rho_l*h,0.0_wp,capacity*t0]
        resistance=h/4.0_wp*0.75_wp+2.0_wp*h/0.83_wp
        CALL eval_source_implicit_real(0.0_wp,0.0_wp,0.0_wp,q0,rates,validated(2),accepted=accepted,                  &
            thermal=thermal_l1,rheology=rheology,stochastic_enabled=.FALSE.,context=contact)
        IF (.NOT.accepted) ERROR STOP 'Basal implicit rate rejected'
        IF (ABS(rates(4)+(t0-300.0_wp)/resistance)>1.0E-9_wp) ERROR STOP 'Incorrect basal implicit rate'
        q=q0
        CALL solve_backward_euler_group(validated(2),q,dt,0.0_wp,0.0_wp,1.0_wp,0.0_wp,iterations,converged,          &
            info,search_failed,thermal=thermal_l1,rheology=rheology,pore_enabled=.FALSE.,                           &
            stochastic_enabled=.FALSE.,context=contact)
        IF (.NOT.converged) ERROR STOP 'Basal Newton solve failed'
        t_ref=300.0_wp+(t0-300.0_wp)/(1.0_wp+dt/(capacity*resistance))
        IF (ABS(q(4)/capacity-t_ref)>1.0E-5_wp) ERROR STOP 'Incorrect basal backward-Euler solution'
        IF (ANY(q(1:3)/=q0(1:3))) ERROR STOP 'Basal Newton changed mass or momentum'

        groups(2)%method=SOURCE_METHOD_ANALYTIC
        groups(2)%equation_ids=[INTEGER::]
        CALL registry%initialize(n_eqns,idx_poreEqn,groups,error)
        IF (LEN_TRIM(error)/=0) ERROR STOP 'Basal analytic registry failed'
        validated=registry%groups()
        CALL eval_source_analytic(validated(2),q0,contact,dt,rates,status,thermal=thermal_l1,rheology=rheology,       &
            pore_pressure=pore,pore_cache=cache,pore_enabled=.FALSE.,stochastic_enabled=.FALSE.)
        IF (status/=0) ERROR STOP 'Basal analytic update rejected'
        t_ref=300.0_wp+(t0-300.0_wp)*EXP(-dt/(capacity*resistance))
        IF (ABS((q0(4)+dt*rates(4))/capacity-t_ref)>1.0E-10_wp) ERROR STOP 'Incorrect exact basal solution'
        IF (ANY(rates(1:3)/=0.0_wp)) ERROR STOP 'Basal analytic changed mass or momentum'
        WRITE(*,'(A)') 'PASS: registered Biagioli basal Newton and analytic updates'
    END SUBROUTINE check_basal_thermal_group

    !> @brief Update complex velocity and its derived norms for a local physical state.
    !> @param[in,out] state Local complex physical state to update.
    !> @param[in] velocity Two horizontal velocity components.
    SUBROUTINE set_complex_velocity(state,velocity)
        TYPE(physical_state_complex), INTENT(INOUT) :: state
        COMPLEX(wp), INTENT(IN) :: velocity(2)

        state%u=velocity(1)
        state%v=velocity(2)
        state%mod_vel2=SUM(velocity**2)
        state%mod_vel_hor=SQRT(state%mod_vel2)
        state%mod_vel=state%mod_vel_hor
    END SUBROUTINE set_complex_velocity

    !> @brief Assert that a two-component rate matches the independent expected value.
    !> @param[in] actual Computed rate or Newton residual.
    !> @param[in] reference Independently derived rate or residual.
    !> @param[in] label Name of the verified numerical invariant.
    SUBROUTINE close_vector(actual,reference,label)
        REAL(wp), INTENT(IN) :: actual(2),reference(2)
        CHARACTER(*), INTENT(IN) :: label
        REAL(wp) :: tolerance

        tolerance=3.0E-11_wp*MAX(1.0_wp,MAXVAL(ABS(reference)))
        IF (ANY(ABS(actual-reference)>tolerance)) THEN
            WRITE(*,*) 'FAIL ',label,actual,reference
            ERROR STOP 'Lava Newton regression failed'
        END IF
    END SUBROUTINE close_vector
END PROGRAM test_lava_newton_numerics
