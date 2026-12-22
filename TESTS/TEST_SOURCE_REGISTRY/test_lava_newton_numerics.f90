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
    REAL(wp) :: frozen_drag,det,inverse_jac(2,2)
    COMPLEX(wp) :: complex_velocity(2), rate(2)
    COMPLEX(wp) :: drag
    REAL(wp) :: real_drag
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
        rs%mod_vel_tot=SQRT(SUM(velocity**2))
        cs%rho_m=CMPLX(rho,0.0_wp,wp)
        complex_velocity=CMPLX(velocity,0.0_wp,wp)
        CALL set_complex_velocity(cs,complex_velocity)

        CALL eval_rheology_lava_semi_implicit(config,rs,frozen_drag)
        IF (frozen_drag/=0.0_wp) ERROR STOP 'Zero-yield lava semi-implicit rate is nonzero'

        CALL eval_rheology_lava_implicit(config,cs,drag)
        rate=drag*[cs%u,cs%v]
        CALL eval_rheology_lava_implicit_real(config,rs,real_drag)
        actual_real=real_drag*[rs%u,rs%v]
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
            CALL eval_rheology_lava_implicit(config,cs,drag)
            rate=drag*[cs%u,cs%v]
            cs_jac(:,j)=AIMAG(rate)/eps
            CALL close_vector(cs_jac(:,j),analytic_jac(:,j),'complex-step column')
        END DO

        ! For fixed density, (I-dt*dS/dq)*q_after=q_before with dS/dq=-k*I.
        q_before=rho*velocity
        q_after=q_before
        DO i=1,5
            complex_velocity=CMPLX(q_after/rho,0.0_wp,wp)
            CALL set_complex_velocity(cs,complex_velocity)
            CALL eval_rheology_lava_implicit(config,cs,drag)
            rate=drag*[cs%u,cs%v]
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
        CALL eval_rheology_lava_implicit(config,cs,drag)
        rate=drag*[cs%u,cs%v]
        residual=q_after-q_before-dt*REAL(rate,wp)
        CALL close_vector(residual,[0.0_wp,0.0_wp],'Newton final residual')
    END DO

    WRITE(*,'(A)') 'PASS: lava viscous Newton, REAL/COMPLEX rate, complex-step Jacobian, exact map (4 cases)'

    CALL check_basal_thermal_group()
    CALL check_deposit_executor()

CONTAINS

    !> @brief Exercise registered basal conduction through the production Newton and analytic paths.
    SUBROUTINE check_basal_thermal_group()
        USE parameters_2d, ONLY : n_layers,n_solid,n_add_gas,n_stoch_vars,n_pore_vars,n_vars,n_eqns,                  &
            gas_flag,liquid_flag,lava_flag,configure_canonical_state_indices,idx_poreEqn,eps_sing,eps_sing4
        USE constitutive_parameters_2d, ONLY : rho_l,sp_heat_l,T_ambient,inv_rho_l,rho_a_amb,grav
        USE solid_transport_parameters_2d, ONLY : sp_heat_s,inv_rho_s
        USE thermal_parameters_2d, ONLY : thermal_l1
        USE substrate_parameters_2d, ONLY : substrate
        USE profile_configuration_2d, ONLY : read_layer_profiles
        USE source_registry_2d, ONLY : source_group_type,source_registry_type
        USE source_catalog_2d, ONLY : SOURCE_METHOD_EXPLICIT,SOURCE_METHOD_NEWTON,SOURCE_METHOD_ANALYTIC
        USE source_terms_2d, ONLY : source_cell_context_type,eval_source_implicit_real,eval_source_analytic
        USE source_terms_2d, ONLY : assemble_lie_explicit_transaction,assemble_lie_explicit_transaction_budget
        USE parameters_2d, ONLY : mass_exchange_rates_type,bottom_radial_source_flag,bottom_fissural_source_flag,      &
            slope_correction_flag,curvature_term_flag,n_fissures,time_param_fissures,linear_vel_fissures,T_fissures
        USE thermal_parameters_2d, ONLY : thermal_config_type,thermal_radiative_coefficient,                           &
            thermal_convective_coefficient
        USE thermal_laws_2d, ONLY : eval_lava_thermal_rate
        USE biagioli_profiles, ONLY : biagioli_moments
        USE mass_injection_coefficients_2d, ONLY : set_source_time_coefficients
        USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
        USE mass_injection_coefficients_2d, ONLY : injection_material_set_type
        USE nonlinear_solver_2d, ONLY : solve_backward_euler_group
        USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type,pore_pressure_cache_type
        TYPE(source_registry_type) :: registry
        TYPE(source_group_type) :: groups(2)
        TYPE(source_group_type), ALLOCATABLE :: validated(:)
        TYPE(source_cell_context_type) :: contact
        TYPE(rheology_config_type) :: rheology
        TYPE(pore_pressure_config_type) :: pore
        TYPE(pore_pressure_cache_type) :: cache
        TYPE(mass_exchange_rates_type) :: transfer
        TYPE(mass_exchange_config_type) :: mass_config
        TYPE(injection_material_set_type) :: materials
        REAL(wp), PARAMETER :: h=0.15_wp,t0=1200.0_wp,dt=100.0_wp
        REAL(wp) :: q(4),q0(4),rates(4),capacity,resistance,t_ref
        CHARACTER(256) :: error
        INTEGER :: unit,iterations,info,status
        LOGICAL :: accepted,converged,search_failed,has_exchange
        REAL(wp) :: qp_eval(4),recipient(4),preexisting(4),depth,delta,tb,tt,integral,omega,flux,rl
        REAL(wp) :: q_after(4),deposited_depth,deposited_energy,budget_parts(4)
        REAL(wp) :: rc,cc,rate_ref,basal_ref,derivative,bulk(4),ends(4),source_mass
        COMPLEX(wp) :: complex_rate
        TYPE(thermal_config_type) :: saved_thermal
        INTEGER :: j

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
        IF (ALLOCATED(inv_rho_s)) DEALLOCATE(inv_rho_s)
        ALLOCATE(inv_rho_s(0))
        rho_l=2600.0_wp
        inv_rho_l=1.0_wp/rho_l
        rho_a_amb=1.2_wp
        grav=9.81_wp
        bottom_radial_source_flag=.FALSE.
        bottom_fissural_source_flag=.FALSE.
        slope_correction_flag=.FALSE.
        curvature_term_flag=.FALSE.
        eps_sing=1.0E-10_wp
        eps_sing4=eps_sing**4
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

        ! Exact Etna failure witness, and a nearby precision-limited equilibrium
        ! with nonzero atmospheric heating. Check the represented temperature,
        ! not an unattainable dimensional residual at extreme stiffness.
        BLOCK
            REAL(wp), PARAMETER :: etna_dt=8.9379843113412993E-1_wp
            REAL(wp) :: q_thin(4),thin_capacity,thin_h,thin_resistance,thin_dt,thin_ref
            REAL(wp) :: convective,initial_temperature
            INTEGER :: test_case

            saved_thermal=thermal_l1
            thermal_l1%thermal_conductivity=4.0_wp
            thermal_l1%enne=4.0_wp
            thermal_l1%emme=12.0_wp
            thermal_l1%emissivity=0.8_wp
            thermal_l1%atm_heat_transf_coeff=70.0_wp
            thermal_l1%exp_area_fract=0.5_wp
            groups(2)%source_names=[CHARACTER(64)::'thermal_basal_conduction','thermal_cooling']
            CALL registry%initialize(n_eqns,idx_poreEqn,groups,error)
            IF (LEN_TRIM(error)/=0) ERROR STOP 'Thin thermal Newton registry failed'
            validated=registry%groups()

            q_thin=[9.3664910551340772E-13_wp,-1.8643639705166249E-28_wp,                                              &
                1.8643639705166249E-28_wp,3.2314394140214353E-7_wp]
            thin_capacity=q_thin(1)*sp_heat_l
            thin_h=q_thin(1)/rho_l
            thin_resistance=(thin_h/4.0_wp)/4.0_wp*(1.0_wp-0.5_wp/4.0_wp)+12.0_wp*thin_h/0.83_wp

            DO test_case=1,3
                T_ambient=300.0_wp
                q=q_thin
                thin_dt=etna_dt
                thin_ref=300.0_wp

                IF (test_case==2) THEN
                    ! Linear atmosphere and basal conduction have a closed BE root
                    ! displaced from the ground temperature by only a few ULPs.
                    thermal_l1%emissivity=0.0_wp
                    T_ambient=350.0_wp
                    convective=thermal_convective_coefficient(thermal_l1)
                    thin_ref=300.0_wp+(thin_capacity*(q_thin(4)/thin_capacity-300.0_wp)+                               &
                        thin_dt*convective*(T_ambient-300.0_wp))/                                                      &
                        (thin_capacity+thin_dt*(1.0_wp/thin_resistance+convective))
                ELSE IF (test_case==3) THEN
                    ! A tiny inventory is not a reason to accept the initial
                    ! state for a step that actually changes its temperature.
                    thermal_l1%atm_heat_transf_coeff=0.0_wp
                    thermal_l1%emissivity=0.0_wp
                    initial_temperature=1200.0_wp
                    q(4)=thin_capacity*initial_temperature
                    thin_dt=thin_capacity*thin_resistance
                    thin_ref=300.0_wp+0.5_wp*(initial_temperature-300.0_wp)
                END IF

                CALL solve_backward_euler_group(validated(2),q,thin_dt,0.0_wp,0.0_wp,1.0_wp,0.0_wp,                    &
                    iterations,converged,info,search_failed,thermal=thermal_l1,rheology=rheology,                      &
                    pore_enabled=.FALSE.,stochastic_enabled=.FALSE.,context=contact)
                IF (.NOT.converged .OR. search_failed .OR. info/=0) ERROR STOP 'Thin thermal Newton solve failed'
                IF (iterations<1) ERROR STOP 'Thin thermal Newton did not iterate'
                IF (ABS(q(4)/thin_capacity-thin_ref)>8.0_wp*EPSILON(1.0_wp)*thin_ref)                                  &
                    ERROR STOP 'Incorrect represented thin thermal solution'
                IF (ANY(q(1:3)/=q_thin(1:3))) ERROR STOP 'Thin thermal Newton changed mass or momentum'
            END DO

            T_ambient=300.0_wp
            thermal_l1=saved_thermal
            WRITE(*,'(A)') 'PASS: Etna thin-cell Newton witness and precision-limited thermal roots'
        END BLOCK

        ! Exercise the production two- and three-equation solves at very
        ! different conservative magnitudes. Viscosity is fixed, so the
        ! momentum solution follows the scalar linear backward-Euler map.
        BLOCK
            REAL(wp) :: q_small(4),small_rate(4),expected_small(4),drag
            INTEGER :: test_case

            rheology%nu_ref=1.0_wp
            rheology%visc_par=0.0_wp
            rheology%T_ref=t0
            rheology%tau0=0.0_wp

            DO test_case=1,4
                groups(2)%source_names=[CHARACTER(64)::'rheology_lava']
                groups(2)%equation_ids=[2,3]

                IF (test_case>=2) THEN
                    groups(2)%source_names=[CHARACTER(64)::'rheology_lava','thermal_basal_conduction']
                    groups(2)%equation_ids=[2,3,4]
                END IF

                CALL registry%initialize(n_eqns,idx_poreEqn,groups,error)
                IF (LEN_TRIM(error)/=0) ERROR STOP 'Scaled Newton registry failed'
                validated=registry%groups()
                q_small=q0
                q_small(2:3)=[1.0E-14_wp,-2.0E-14_wp]
                IF (test_case==3) q_small(2:3)=0.0_wp
                IF (test_case==4) q_small(2:3)=[1.e-245_wp,-2.e-245_wp]
                CALL eval_source_implicit_real(0.0_wp,0.0_wp,0.0_wp,q_small,small_rate,validated(2),                   &
                    accepted=accepted,thermal=thermal_l1,rheology=rheology,                                            &
                    stochastic_enabled=.FALSE.,context=contact)
                IF (.NOT.accepted) ERROR STOP 'Scaled Newton entry rate rejected'
                expected_small=q_small

                IF (test_case/=3) THEN
                    drag=-small_rate(2)/q_small(2)
                    IF (drag<=0.0_wp) ERROR STOP 'Scaled momentum drag must be positive'
                    expected_small(2:3)=q_small(2:3)/(1.0_wp+dt*drag)
                END IF

                IF (test_case>=2) expected_small(4)=capacity*(300.0_wp+                                                &
                    (t0-300.0_wp)/(1.0_wp+dt/(capacity*resistance)))
                q=q_small
                CALL solve_backward_euler_group(validated(2),q,dt,0.0_wp,0.0_wp,1.0_wp,0.0_wp,                         &
                    iterations,converged,info,search_failed,thermal=thermal_l1,rheology=rheology,                      &
                    pore_enabled=.FALSE.,stochastic_enabled=.FALSE.,context=contact)
                IF (.NOT.converged .OR. search_failed .OR. info/=0) ERROR STOP 'Scaled coupled Newton failed'
                IF (q(1)/=q_small(1)) ERROR STOP 'Scaled coupled Newton changed mass'
                IF (ANY(ABS(q(2:3)-expected_small(2:3))>1.0E-9_wp*ABS(expected_small(2:3))))                           &
                    ERROR STOP 'Scaled coupled momentum solution'
                IF (ABS(q(4)-expected_small(4))>1.0E-9_wp*expected_small(4))                                           &
                    ERROR STOP 'Scaled coupled energy solution'
            END DO

            WRITE(*,'(A)') 'PASS: scaled production two- and three-equation Newton groups'
        END BLOCK

        ! Exercise the actual rheology group at the second Etna failure state.
        ! This is an affine conservative source despite the near-dry velocity
        ! regularization. The reference is the exact backward-Euler map, not
        ! an exponential update or an artificial zero-momentum cutoff.
        BLOCK
            REAL(wp), PARAMETER :: etna_dt=9.0328440632100782E-1_wp
            REAL(wp) :: q_thin(4),expected_thin(2),drag,thin_dt,thin_temperature,thin_h
            REAL(wp) :: stiffness,thin_rate(4),thin_residual(2),thin_scale
            TYPE(rheology_config_type) :: thin_rheology
            TYPE(source_cell_context_type) :: thin_contact
            CHARACTER(96) :: reason
            INTEGER :: test_case,component

            thin_rheology=rheology
            thin_rheology%nu_ref=0.038_wp
            thin_rheology%visc_par=0.001_wp
            thin_rheology%T_ref=1538.0_wp
            thin_rheology%tau0=0.0_wp
            thin_contact=contact
            thin_contact%source_cell=.FALSE.
            thin_contact%deposit_depth=1.1371321563027413E-14_wp
            thin_contact%deposit_temperature=300.0_wp
            groups(2)%source_names=[CHARACTER(64)::'rheology_lava']
            groups(2)%equation_ids=[2,3]
            CALL registry%initialize(n_eqns,idx_poreEqn,groups,error)
            IF (LEN_TRIM(error)/=0) ERROR STOP 'Thin rheology Newton registry failed'
            validated=registry%groups()

            DO test_case=1,13
                q_thin=[4.7439141668579511E-12_wp,2.5200564076837968E-29_wp,                                           &
                    4.9669459895371072E-30_wp,1.6366503875893232E-6_wp]
                IF (test_case==11) &
                    q_thin=[5.0408773865457846e-11_wp,0._wp,-1.0692414820233163e-290_wp,1.739102803791745e-5_wp]
                IF (test_case==12) &
                    q_thin=[3.9565761037015919e-9_wp,1.0543064696705744e-311_wp, &
                        -1.8968815692675375e-309_wp,1.3650187557770501e-3_wp]
                thin_h=q_thin(1)/rho_l
                thin_temperature=q_thin(4)/(q_thin(1)*sp_heat_l)
                drag=rho_l*(3.0_wp*thin_rheology%nu_ref/MAX(thin_h,1.0E-10_wp))*                                       &
                    EXP(-thin_rheology%visc_par*(thin_temperature-thin_rheology%T_ref))*                               &
                    SQRT(2.0_wp)*q_thin(1)/SQRT(q_thin(1)**4+eps_sing4)
                IF (q_thin(1)>eps_sing) THEN
                    drag=rho_l*(3.0_wp*thin_rheology%nu_ref/MAX(thin_h,1.0E-10_wp))* &
                        EXP(-thin_rheology%visc_par*(thin_temperature-thin_rheology%T_ref))/q_thin(1)
                END IF
                thin_dt=etna_dt

                SELECT CASE(test_case)
                CASE(2)
                    thin_dt=1.0E-6_wp/drag
                CASE(3)
                    thin_dt=1.0_wp/drag
                CASE(4)
                    thin_dt=1.0E12_wp/drag
                CASE(5)
                    thin_dt=1.0E30_wp/drag
                CASE(6)
                    ! Arithmetic stress only: the original squared merit
                    ! underflows before the dimensional residual converges.
                    thin_dt=1.0E180_wp/drag
                CASE(7)
                    ! Speed squared underflows although viscous rates remain representable.
                    q_thin(2:3)=[1.0E-180_wp,-2.0E-180_wp]
                CASE(8)
                    q_thin(2)=0.0_wp
                CASE(9)
                    q_thin(2:3)=0.0_wp
                CASE(10)
                    ! The Jacobian probe exceeds the physical momentum.
                    q_thin(2:3)=[1.e-260_wp,-2.e-260_wp]
                CASE(11)
                    ! Etna, 5 m, after semi-implicit limiting.
                    thin_dt=4.1186007734612379e-1_wp
                CASE(12)
                    ! Etna, 2.5 m. Both roots round to zero.
                    thin_dt=2.1239299368286951e-1_wp
                CASE(13)
                    ! A few tens of representable steps above zero.
                    q_thin(2:3)=[1.e-300_wp,-2.e-300_wp]
                END SELECT

                stiffness=thin_dt*drag
                expected_thin=q_thin(2:3)/(1.0_wp+stiffness)
                q=q_thin
                CALL solve_backward_euler_group(validated(2),q,thin_dt,0.0_wp,0.0_wp,1.0_wp,0.0_wp,                    &
                    iterations,converged,info,search_failed,thermal=thermal_l1,rheology=thin_rheology,                 &
                    pore_enabled=.FALSE.,stochastic_enabled=.FALSE.,context=thin_contact,                              &
                    failure_reason=reason)
                IF (.NOT.converged .OR. search_failed .OR. info/=0 .OR. LEN_TRIM(reason)/=0) THEN
                    WRITE(*,*) 'Thin rheology Newton case, stiffness, reason: ',test_case,stiffness,TRIM(reason)
                    ERROR STOP 'Thin rheology Newton failed'
                END IF

                IF (q(1)/=q_thin(1) .OR. q(4)/=q_thin(4)) ERROR STOP 'Thin rheology changed inactive coordinates'
                IF (test_case>=11) WRITE(*,*) 'Root check',test_case,q(2:3),expected_thin
                IF (test_case>=12) THEN
                    IF (ANY(ABS(q(2:3)-expected_thin)>NEAREST(0._wp,1._wp))) &
                        ERROR STOP 'Subnormal root differs by more than one ULP'
                    CYCLE
                END IF
                DO component=1,2
                    IF (expected_thin(component)==0.0_wp) THEN
                        IF (q(component+1)/=0.0_wp) ERROR STOP 'Thin rheology changed zero momentum'
                    ELSE
                        IF (ABS(q(component+1)-expected_thin(component))/ABS(expected_thin(component))>2.0E-5_wp)      &
                            ERROR STOP 'Incorrect thin rheology backward-Euler root'
                    END IF
                END DO

                CALL eval_source_implicit_real(0.0_wp,0.0_wp,0.0_wp,q,thin_rate,validated(2),accepted=accepted,        &
                    thermal=thermal_l1,rheology=thin_rheology,stochastic_enabled=.FALSE.,context=thin_contact)
                IF (.NOT.accepted) ERROR STOP 'Thin rheology final rate rejected'
                thin_scale=MAXVAL(ABS(q_thin(2:3)))
                thin_residual=(q(2:3)-q_thin(2:3))-thin_dt*thin_rate(2:3)
                IF (ANY(ABS(thin_residual)>2.0E-5_wp*thin_scale)) ERROR STOP 'Thin rheology backward-Euler residual'
            END DO

            WRITE(*,'(A)') 'PASS: Etna thin rheology witness and extreme-stiffness conservative Newton roots'
        END BLOCK

        groups(2)%source_names=[CHARACTER(64)::'thermal_basal_conduction']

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
        ! Exercise the final production explicit limiter with a partially
        ! immobilized lower thermal layer and a reduced pre-existing donor inventory.
        groups(2)%method=SOURCE_METHOD_EXPLICIT
        groups(2)%source_names=[CHARACTER(64)::'mass_exchange_lava_deposition']
        groups(2)%equation_ids=[1,2,3,4]
        CALL registry%initialize(n_eqns,idx_poreEqn,groups,error)
        IF (LEN_TRIM(error)/=0) ERROR STOP 'Lava deposition registry failed'
        validated=registry%groups()
        rheology%nu_ref=1.0_wp
        rheology%visc_par=0.0_wp
        rheology%T_ref=t0
        mass_config%lava_deposition%flag=.TRUE.
        mass_config%lava_deposition%model='CONSTANT'
        qp_eval=[h,1.0_wp,0.0_wp,t0]
        delta=h/2.0_wp
        omega=0.5_wp
        rl=h/4.0_wp*0.75_wp
        flux=(t0-300.0_wp)/resistance
        tb=t0-omega*flux*rl
        tt=t0+omega*flux*h/16.0_wp

        DO j=1,3
            recipient=q0
            preexisting=q0
            mass_config%lava_deposition%rate=0.25_wp*h/dt

            IF (j==2) THEN
                mass_config%lava_deposition%rate=h/dt
                preexisting=0.4_wp*q0
            ELSE IF (j==3) THEN
                mass_config%lava_deposition%rate=h/dt
            END IF

            CALL assemble_lie_explicit_transaction(qp_eval,recipient,dt,0.0_wp,validated(2),[REAL(wp)::],              &
                rates,transfer,has_exchange,accepted,0.0_wp,0,contact,0.0_wp,[REAL(wp)::],                             &
                0.0_wp,0.0_wp,0.0_wp,1.0_wp,0,.TRUE.,q_preexisting=preexisting,                                        &
                materials=materials,thermal=thermal_l1,rheology=rheology,                                              &
                mass_config=mass_config,transport_stochastic=.FALSE.,pore_enabled=.FALSE.,                             &
                stochastic_enabled=.FALSE.,terrain_exposed=.TRUE.,atmosphere_exposed=.TRUE.,                           &
                q_after=q_after,lava_depth_increment=deposited_depth,lava_energy_increment=deposited_energy)
            IF (.NOT.accepted .OR. .NOT.has_exchange) ERROR STOP 'Profiled deposition transaction rejected'
            depth=dt*transfer%lava_deposit_rate
            IF (j==2 .AND. ABS(depth-0.4_wp*h)>1.0E-12_wp*h)                                                           &
                ERROR STOP 'Lava deposition was not limited by the pre-existing inventory'
            IF (j==3 .AND. ABS(depth-h)>1.0E-12_wp) ERROR STOP 'Full lava deposition was not tested'

            IF (depth<=delta) THEN
                integral=tb*depth+0.5_wp*(tt-tb)*depth**2/delta
            ELSE
                integral=0.5_wp*(tb+tt)*delta+tt*(depth-delta)
            END IF

            t_ref=rho_l*sp_heat_l*integral/dt
            IF (ABS(transfer%lava_deposit_energy_rate-t_ref)>1.0E-9_wp*MAX(1.0_wp,ABS(t_ref)))                         &
                ERROR STOP 'Incorrect accepted partial-depth deposition integral'
            IF (rates(4)/=-transfer%lava_deposit_energy_rate) ERROR STOP 'Unpaired deposition energy'
            IF (ABS(rates(1)+rho_l*transfer%lava_deposit_rate)>1.0E-12_wp) ERROR STOP 'Unpaired deposition mass'
        END DO

        ! The S1 wet/dry regression exposed roundoff energy in a massless
        ! cell after complete immobilization. Use an exactly saturating
        ! binary time interval and a shallow, nonzero conservative inventory.
        qp_eval=[5.303461538461538E-9_wp,1.0_wp,0.0_wp,970.000123_wp]
        recipient(1)=rho_l*qp_eval(1)
        recipient(2)=recipient(1)*qp_eval(2)
        recipient(3)=0.0_wp
        recipient(4)=recipient(1)*sp_heat_l*qp_eval(4)
        mass_config%lava_deposition%rate=0.003_wp
        CALL assemble_lie_explicit_transaction(qp_eval,recipient,0.25_wp,0.0_wp,validated(2),[REAL(wp)::],             &
            rates,transfer,has_exchange,accepted,0.0_wp,0,contact,0.0_wp,[REAL(wp)::],                                 &
            0.0_wp,0.0_wp,0.0_wp,1.0_wp,0,.TRUE.,q_preexisting=recipient,                                              &
            materials=materials,thermal=thermal_l1,rheology=rheology,                                                  &
            mass_config=mass_config,transport_stochastic=.FALSE.,pore_enabled=.FALSE.,                                 &
            stochastic_enabled=.FALSE.,terrain_exposed=.TRUE.,atmosphere_exposed=.TRUE.,                               &
            q_after=q_after,lava_depth_increment=deposited_depth,lava_energy_increment=deposited_energy)
        IF (.NOT.accepted .OR. .NOT.has_exchange) ERROR STOP 'S1 complete immobilization rejected'
        IF (ANY(q_after/=0.0_wp)) ERROR STOP 'Complete immobilization left a mobile inventory'
        IF (deposited_energy/=recipient(4)) ERROR STOP 'Complete immobilization did not transfer exact heat'
        IF (deposited_depth/=recipient(1)/rho_l) ERROR STOP 'Complete immobilization did not transfer exact depth'

        ! A rounded depth can request slightly more than the conservative
        ! mass. The common rate limiter then leaves a positive trace of
        ! order 4096 epsilon, which is not physical incomplete removal.
        ! The same state with a genuinely smaller pre-existing cap must
        ! retain its positive mass AND thermal content.
        recipient(1)=5.00003E-8_wp
        recipient(2)=0.0_wp
        recipient(3)=0.0_wp
        recipient(4)=recipient(1)*sp_heat_l*1000.0_wp
        qp_eval=[recipient(1)*inv_rho_l,0.0_wp,0.0_wp,1000.0_wp]
        DO j=1,2
            preexisting=recipient
            IF (j==2) preexisting(1)=recipient(1)*(1.0_wp-1.0E-10_wp)
            CALL assemble_lie_explicit_transaction(qp_eval,recipient,0.125_wp,0.0_wp,validated(2),[REAL(wp)::],        &
                rates,transfer,has_exchange,accepted,0.0_wp,0,contact,0.0_wp,[REAL(wp)::],                             &
                0.0_wp,0.0_wp,0.0_wp,1.0_wp,0,.TRUE.,q_preexisting=preexisting,                                        &
                materials=materials,thermal=thermal_l1,rheology=rheology,                                              &
                mass_config=mass_config,transport_stochastic=.FALSE.,pore_enabled=.FALSE.,                             &
                stochastic_enabled=.FALSE.,terrain_exposed=.TRUE.,atmosphere_exposed=.TRUE.,                           &
                q_after=q_after,lava_depth_increment=deposited_depth,lava_energy_increment=deposited_energy)
            IF (.NOT.accepted .OR. .NOT.has_exchange) ERROR STOP 'Near-dry deposition transaction rejected'
            IF (j==1) THEN
                IF (ANY(q_after/=0.0_wp)) ERROR STOP 'Saturated near-dry withdrawal left a trace'
                IF (deposited_energy/=recipient(4)) ERROR STOP 'Saturated near-dry withdrawal lost heat'
            ELSE
                IF (q_after(1)<=0.0_wp .OR. q_after(4)<=0.0_wp) ERROR STOP 'Limited trace inventory lost'
                IF (rho_l*deposited_depth>preexisting(1)*(1.0_wp+8.0_wp*EPSILON(1.0_wp)))                              &
                    ERROR STOP 'Near-dry deposition exceeded pre-existing inventory'
                t_ref=recipient(4)*(q_after(1)/recipient(1))
                IF (ABS(q_after(4)-t_ref)>1.0E-12_wp*t_ref) ERROR STOP 'Limited trace heat inconsistent'
                IF (ABS(q_after(4)+deposited_energy-recipient(4))>8.0_wp*EPSILON(1.0_wp)*recipient(4))                 &
                    ERROR STOP 'Limited near-dry deposition heat budget'
            END IF
        END DO

        WRITE(*,'(A)') 'PASS: limited and full Biagioli deposition energy transactions'

        ! Source cells have uniform temperature, even with a pre-existing
        ! deposit. Check the atmospheric law and complex-step derivative.
        saved_thermal=thermal_l1
        thermal_l1%emissivity=0.8_wp
        thermal_l1%exp_area_fract=1.0_wp
        thermal_l1%atm_heat_transf_coeff=10.0_wp
        rc=thermal_radiative_coefficient(thermal_l1)
        cc=thermal_convective_coefficient(thermal_l1)
        CALL eval_lava_thermal_rate(h,t0,0.2_wp,1400.0_wp,thermal_l1,substrate,0.1_wp,10.0_wp,2.0_wp,                  &
            T_ambient,.TRUE.,.TRUE.,rates(4),accepted,basal_ref,source_cell=.TRUE.)
        IF (.NOT.accepted .OR. basal_ref/=0.0_wp) ERROR STOP 'Source-cell basal heat must vanish'
        rate_ref=-(rc*(t0**4-T_ambient**4)+cc*(t0-T_ambient))
        IF (ABS(rates(4)-rate_ref)>1.0E-11_wp*ABS(rate_ref)) ERROR STOP 'Source-cell atmosphere budget'
        CALL eval_lava_thermal_rate(CMPLX(h,0.0_wp,wp),CMPLX(t0,eps,wp),0.2_wp,1400.0_wp,                              &
            thermal_l1,substrate,0.1_wp,10.0_wp,2.0_wp,T_ambient,.TRUE.,.TRUE.,                                        &
            complex_rate,accepted,source_cell=.TRUE.)
        IF (.NOT.accepted) ERROR STOP 'Source-cell complex thermal rate rejected'
        derivative=-(4.0_wp*rc*t0**3+cc)
        IF (ABS(AIMAG(complex_rate)/eps-derivative)>1.0E-11_wp*ABS(derivative))                                        &
            ERROR STOP 'Source-cell thermal derivative'

        CALL biagioli_moments(h,t0,0.0_wp,0.0_wp,300.0_wp,2.0_wp,2.0_wp,2.0_wp,0.83_wp,omega,                          &
            bulk,ends,basal_ref,accepted,uniform_temperature=.TRUE.)
        IF (.NOT.accepted .OR. basal_ref/=0.0_wp .OR. bulk(4)/=1.0_wp .OR. ANY(ends(3:4)/=1.0_wp))                     &
            ERROR STOP 'Isothermal vent profile'
        IF (ABS(bulk(2)-(1.0_wp+omega**2/5.0_wp))>1.0E-14_wp) ERROR STOP 'Vent velocity profile changed'
        thermal_l1=saved_thermal

        ! A cell with any geometric coverage is exempt from deposition,
        ! independently of the injection schedule or requested removal rate.
        qp_eval=[h,1.0_wp,0.0_wp,t0]
        recipient=q0
        preexisting=q0
        contact%source_cell=.TRUE.
        DO j=1,2
            mass_config%lava_deposition%rate=REAL(j,wp)*h/dt
            CALL assemble_lie_explicit_transaction(qp_eval,recipient,dt,0.0_wp,validated(2),[REAL(wp)::],              &
                rates,transfer,has_exchange,accepted,0.0_wp,0,contact,0.25_wp,[0.25_wp],                               &
                0.0_wp,0.0_wp,0.0_wp,1.0_wp,0,.TRUE.,q_preexisting=preexisting,                                        &
                materials=materials,thermal=thermal_l1,rheology=rheology,                                              &
                mass_config=mass_config,transport_stochastic=.FALSE.,pore_enabled=.FALSE.,                             &
                stochastic_enabled=.FALSE.,terrain_exposed=.TRUE.,atmosphere_exposed=.TRUE.,                           &
                q_after=q_after,lava_depth_increment=deposited_depth,lava_energy_increment=deposited_energy)
            IF (.NOT.accepted .OR. .NOT.has_exchange) ERROR STOP 'Source-cell deposition group rejected'
            IF (deposited_depth/=0.0_wp .OR. deposited_energy/=0.0_wp) ERROR STOP 'Source cell deposited lava'
            IF (ANY(q_after/=recipient)) ERROR STOP 'Source cell lost mobile inventory'
        END DO

        ! The original group-zero source adds only mass and thermal content.
        ! A temporal ramp or cessation changes injection, never thermal contact.
        bottom_fissural_source_flag=.TRUE.
        n_fissures=1
        time_param_fissures(:,1)=[100.0_wp,40.0_wp,5.0_wp,0.0_wp]
        linear_vel_fissures(1)=0.01_wp
        T_fissures(1)=1500.0_wp
        groups(1)%source_names=[CHARACTER(64)::'bottom_fissural_injection']
        CALL registry%initialize(n_eqns,idx_poreEqn,groups,error)
        IF (LEN_TRIM(error)/=0) ERROR STOP 'Fissural injection registry failed'
        validated=registry%groups()
        ALLOCATE(materials%fissure(1))
        ALLOCATE(materials%fissure(1)%x_s(0),materials%fissure(1)%x_g(0))
        materials%fissure(1)%rho_m=rho_l
        materials%fissure(1)%cp_m=sp_heat_l
        materials%fissure(1)%g_prime=grav
        DO j=1,2
            t_ref=10.0_wp
            IF (j==2) t_ref=50.0_wp
            contact%source_cell=.TRUE.
            CALL set_source_time_coefficients(t_ref,2.0_wp)
            CALL assemble_lie_explicit_transaction_budget(qp_eval,recipient,2.0_wp,t_ref,validated(1),[REAL(wp)::], &
                rates,transfer,has_exchange,accepted,0.0_wp,0,contact,0.25_wp,[0.25_wp],                               &
                0.0_wp,0.0_wp,0.0_wp,1.0_wp,validated(1)%source_mask,.FALSE.,                                          &
                materials=materials,thermal=thermal_l1,rheology=rheology,                                              &
                mass_config=mass_config,transport_stochastic=.FALSE.,pore_enabled=.FALSE.,                             &
                stochastic_enabled=.FALSE.,terrain_exposed=.TRUE.,atmosphere_exposed=.TRUE.,                           &
                q_after=q_after,lava_depth_increment=deposited_depth,lava_energy_increment=deposited_energy, &
                source_parts=budget_parts)
            IF (.NOT.accepted .OR. has_exchange) ERROR STOP 'Fissural injection rejected'
            source_mass=rho_l*0.25_wp*linear_vel_fissures(1)*2.0_wp
            IF (j==2) source_mass=0.0_wp
            IF (ABS(budget_parts(1)-source_mass)>1.0E-12_wp*MAX(1.0_wp,source_mass)) &
                ERROR STOP 'Diagnostic fissural mass'
            IF (ABS(budget_parts(2)-source_mass*sp_heat_l*T_fissures(1))> &
                1.0E-12_wp*MAX(1.0_wp,source_mass*sp_heat_l*T_fissures(1))) ERROR STOP 'Diagnostic fissural energy'
            IF (ANY(budget_parts(3:4)/=0.0_wp)) ERROR STOP 'Spurious fissural heat exchange'
            IF (ABS(q_after(1)-recipient(1)-source_mass)>1.0E-12_wp*recipient(1)) ERROR STOP 'Injected mass budget'
            IF (ANY(q_after(2:3)/=recipient(2:3))) ERROR STOP 'Bottom injection added momentum'
            IF (ABS(q_after(4)-recipient(4)-source_mass*sp_heat_l*T_fissures(1))>1.0E-12_wp*recipient(4))              &
                ERROR STOP 'Injected thermal content budget'
        END DO
        bottom_fissural_source_flag=.FALSE.
        n_fissures=0
        WRITE(*,'(A)') 'PASS: permanent source-cell thermal closure, deposition and injection budgets'
    END SUBROUTINE check_basal_thermal_group

    !> @brief Exercise accepted coupled deposit inventories and the independent deposit workset.
    !> @details The previous test has initialized the canonical pure-lava configuration.
    SUBROUTINE check_deposit_executor()
        USE parameters_2d, ONLY : radial_source_flag,sea_mass_removal_flag,eps_sing,eps_sing4,                         &
            n_thickness_levels,n_dyn_pres_levels,bottom_radial_source_flag,bottom_fissural_source_flag,                &
            n_fissures,linear_vel_fissures,time_param_fissures,T_fissures,xs_fissures,xg_fissures,                     &
            n_intervals,time_param,vel_source,T_source
        USE mass_injection_coefficients_2d, ONLY : set_source_time_coefficients
        USE geometry_2d, ONLY : bottom_source_area_ratio
        USE geometry_2d, ONLY : comp_cells_x,comp_cells_y,comp_cells_xy,comp_interfaces_x,comp_interfaces_y,dx,dy
        USE geometry_2d, ONLY : B_prime_x_geom,B_prime_y_geom,B_second_xx_geom,B_second_xy_geom,B_second_yy_geom,      &
            grav_coeff,B_zone,cell_source_fractions,cell_fissure_fractions,cell_arc_perim,cell_arc_n_x,cell_arc_n_y
        USE model_layout_2d, ONLY : model_layout_type
        USE state_fields, ONLY : state_type
        USE domain_2d, ONLY : domain_type
        USE source_registry_2d, ONLY : source_registry_type,source_group_type
        USE source_catalog_2d, ONLY : SOURCE_METHOD_EXPLICIT,SOURCE_METHOD_NEWTON,SOURCE_METHOD_ANALYTIC
        USE lie_source_executor_2d, ONLY : lie_source_executor_type,initialize_lie_source_executor,                    &
            execute_lie_source_groups,execute_lie_source_groups_budget,finalize_lie_source_executor
        USE runtime_2d, ONLY : conservation_budget_type,BUDGET_LAVA_DEPOSITION,BUDGET_GROUND, &
            BUDGET_DEPOSIT_CONTACT,BUDGET_ATMOSPHERE
        USE constitutive_parameters_2d, ONLY : rho_l,sp_heat_l,T_ambient
        USE substrate_parameters_2d, ONLY : substrate
        USE thermal_parameters_2d, ONLY : thermal_l1
        USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
        USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type,pore_pressure_cache_type
        TYPE(model_layout_type) :: layout
        TYPE(state_type) :: state
        TYPE(domain_type) :: domain
        TYPE(source_registry_type) :: registry
        TYPE(source_group_type) :: groups(3)
        TYPE(lie_source_executor_type) :: executor
        TYPE(conservation_budget_type) :: ledger
        TYPE(mass_exchange_config_type) :: mass_config
        TYPE(rheology_config_type) :: rheology
        TYPE(pore_pressure_config_type) :: pore
        TYPE(pore_pressure_cache_type) :: cache
        REAL(wp), PARAMETER :: h=0.15_wp,dt=100.0_wp,t0=1200.0_wp,d=0.01_wp
        REAL(wp), PARAMETER :: tg=300.0_wp,kl=2.0_wp,kg=0.83_wp,n=2.0_wp,m=2.0_wp,omega=0.5_wp
        REAL(wp), PARAMETER :: rtol=2.0E-8_wp
        REAL(wp) :: q_work(4,1,3,1),qp_work(4,1,3,1)
        REAL(wp) :: hd0(3),ed0(3),expected_h(3),expected_e(3),expected_mobile(3)
        REAL(wp) :: rho_cp,capacity,rl,rt,r,external,td,tm,flux,forcing,integral,entry,rd,cd,eq,a,c
        CHARACTER(256) :: error,message
        INTEGER :: method_case,j
        LOGICAL :: failed

        comp_cells_x=3
        comp_cells_y=1
        comp_cells_xy=3
        comp_interfaces_x=4
        comp_interfaces_y=2
        dx=1.0_wp
        dy=1.0_wp
        radial_source_flag=.FALSE.
        sea_mass_removal_flag=.FALSE.
        substrate%topo_change_flag=.FALSE.
        substrate%erodible_deposit_flag=.FALSE.
        eps_sing=1.0E-10_wp
        eps_sing4=eps_sing**4
        n_thickness_levels=0
        n_dyn_pres_levels=0
        ALLOCATE(B_prime_x_geom(3,1),B_prime_y_geom(3,1),B_second_xx_geom(3,1),B_second_xy_geom(3,1),                  &
            B_second_yy_geom(3,1),grav_coeff(3,1),B_zone(3,1),cell_source_fractions(3,1),                              &
            cell_fissure_fractions(3,1,0),cell_arc_perim(3,1),cell_arc_n_x(3,1),cell_arc_n_y(3,1))
        B_prime_x_geom=0.0_wp
        B_prime_y_geom=0.0_wp
        B_second_xx_geom=0.0_wp
        B_second_xy_geom=0.0_wp
        B_second_yy_geom=0.0_wp
        grav_coeff=1.0_wp
        B_zone=0
        cell_source_fractions=0.0_wp
        cell_arc_perim=0.0_wp
        cell_arc_n_x=0.0_wp
        cell_arc_n_y=0.0_wp
        ALLOCATE(domain%j_cent(3),domain%k_cent(3))
        domain%j_cent=[1,2,3]
        domain%k_cent=1
        CALL layout%initialize(1,4,4,0,0,0,0)
        CALL state%initialize(layout)
        rho_cp=rho_l*sp_heat_l
        capacity=rho_cp*h
        rl=h/(n*kl)*(1.0_wp-0.5_wp/n)
        rt=h/(2.0_wp*n*n*kl)
        rheology%nu_ref=1.0_wp
        rheology%visc_par=0.0_wp
        rheology%T_ref=t0
        mass_config%lava_deposition%flag=.TRUE.
        mass_config%lava_deposition%rate=d/dt
        thermal_l1%emissivity=0.0_wp
        thermal_l1%atm_heat_transf_coeff=10.0_wp
        thermal_l1%exp_area_fract=1.0_wp
        groups(1)%id=0
        groups(1)%method=SOURCE_METHOD_EXPLICIT
        ALLOCATE(groups(1)%source_names(0))
        groups(1)%equation_ids=[1,2,3,4]
        groups(2)%id=1
        groups(3)%id=2
        groups(3)%method=SOURCE_METHOD_EXPLICIT
        groups(3)%source_names=[CHARACTER(64)::'mass_exchange_lava_deposition']
        groups(3)%equation_ids=[1,2,3,4]

        DO method_case=1,4
            ledger=conservation_budget_type()
            groups(2)%source_names=[CHARACTER(64)::'thermal_basal_conduction']
            SELECT CASE(method_case)
            CASE(1)
                groups(2)%method=SOURCE_METHOD_EXPLICIT
                groups(2)%equation_ids=[1,2,3,4]
            CASE(2)
                groups(2)%method=SOURCE_METHOD_ANALYTIC
                groups(2)%equation_ids=[INTEGER::]
            CASE(3,4)
                groups(2)%method=SOURCE_METHOD_NEWTON
                groups(2)%equation_ids=[4]
                IF (method_case==4) groups(2)%source_names=[CHARACTER(64)::'thermal_basal_conduction','thermal_cooling']
            END SELECT
            CALL registry%initialize(4,0,groups,error)
            IF (LEN_TRIM(error)>0) ERROR STOP 'Coupled deposit registry rejected'
            CALL initialize_lie_source_executor(executor,registry)

            ! Cell 1 exchanges with an existing hotter or colder deposit.
            ! Cell 2 has no deposit initially; cell 3 is outside the mobile workset.
            td=850.0_wp
            IF (MOD(method_case,2)==0) td=1400.0_wp
            hd0=[0.2_wp,0.0_wp,0.3_wp]
            ed0=rho_cp*hd0*[td,0.0_wp,900.0_wp]
            state%deposit_tot(:,1)=hd0
            state%deposit_thermal_energy(:,1)=ed0
            state%q=0.0_wp
            state%qp=0.0_wp
            state%qp(4,:,:,:)=T_ambient
            DO j=1,2
                state%q(:,1,j,1)=[rho_l*h,0.0_wp,0.0_wp,capacity*t0]
                state%qp(:,1,j,1)=[h,0.0_wp,0.0_wp,t0]
            END DO
            domain%solve_cells=2
            CALL executor%initialize_deposits(state)
            IF (executor%deposit_count/=2) ERROR STOP 'Incorrect initial deposit workset'
            IF (ANY(executor%deposit_cells(1:2)/=[1,3])) ERROR STOP 'Incorrect initial deposit indices'

            ! A late source rejection must not publish the new deposit or its heat.
            IF (method_case==1) THEN
                executor%reject_active=.TRUE.
                q_work=state%q
                qp_work=state%qp
                CALL execute_lie_source_groups_budget(executor,state,q_work,qp_work,dt,domain, &
                    q_original=state%q,qp_original=state%qp,step_failed=failed,failure_message=message,                &
                    thermal=[thermal_l1],rheology=[rheology],pore_pressure=[pore],pore_cache=[cache],                  &
                    mass_config=[mass_config],transport_stochastic=[.FALSE.],pore_enabled=[.FALSE.],                   &
                    stochastic_enabled=[.FALSE.],budget=ledger)
                IF (.NOT.failed) ERROR STOP 'Late deposit rejection did not propagate'
                IF (ANY(ledger%source_change/=0.0_wp) .OR. ledger%deposit_ground_heat/=0.0_wp) &
                    ERROR STOP 'Rejected transaction published diagnostic sources'
                IF (ANY(state%deposit_tot(:,1)/=hd0)) ERROR STOP 'Rejected deposit thickness published'
                IF (ANY(state%deposit_thermal_energy(:,1)/=ed0)) ERROR STOP 'Rejected deposit energy published'
                IF (executor%deposit_count/=2) ERROR STOP 'Rejected deposit list published'
                executor%reject_active=.FALSE.
            END IF

            q_work=state%q
            qp_work=state%qp
            CALL execute_lie_source_groups_budget(executor,state,q_work,qp_work,dt,domain, &
                q_original=state%q,qp_original=state%qp,step_failed=failed,failure_message=message,                    &
                thermal=[thermal_l1],rheology=[rheology],pore_pressure=[pore],pore_cache=[cache],                      &
                mass_config=[mass_config],transport_stochastic=[.FALSE.],pore_enabled=[.FALSE.],                       &
                stochastic_enabled=[.FALSE.],budget=ledger)
            IF (failed) THEN
                WRITE(*,'(A)') TRIM(message)
                ERROR STOP 'Coupled deposit Lie sweep rejected'
            END IF

            IF (ABS(ledger%source_change(1,BUDGET_LAVA_DEPOSITION,1)+2.0_wp*rho_l*d)>1.0E-10_wp) &
                ERROR STOP 'Diagnostic lava deposition mass'
            IF (ABS(SUM(q_work(4,1,:,1))+SUM(state%deposit_thermal_energy(:,1))-2.0_wp*capacity*t0-SUM(ed0)- &
                ledger%source_change(2,BUDGET_ATMOSPHERE,1)-ledger%source_change(2,BUDGET_GROUND,1)- &
                ledger%deposit_ground_heat)>rtol*(2.0_wp*capacity*t0+SUM(ed0))) &
                ERROR STOP 'Independent coupled thermal budget'
            IF (ledger%deposit_ground_heat>=0.0_wp) ERROR STOP 'Missing deposit ground heat loss'
            IF (method_case==4) THEN
                IF (ledger%source_change(2,BUDGET_ATMOSPHERE,1)>=0.0_wp) ERROR STOP 'Missing atmospheric loss'
            ELSE
                IF (ledger%source_change(2,BUDGET_ATMOSPHERE,1)/=0.0_wp) ERROR STOP 'Spurious atmospheric exchange'
            END IF
            IF (ABS(ledger%source_change(2,BUDGET_DEPOSIT_CONTACT,1))<=0.0_wp) &
                ERROR STOP 'Missing paired deposit heat transfer'

            expected_h=hd0
            expected_mobile=0.0_wp
            DO j=1,3
                forcing=0.0_wp
                entry=ed0(j)
                tm=0.0_wp
                IF (j<=2) THEN
                    external=tg
                    r=rl+m*h/kg
                    IF (hd0(j)>0.0_wp) THEN
                        external=ed0(j)/(rho_cp*hd0(j))
                        r=rl+0.5_wp*hd0(j)/kl
                    END IF
                    SELECT CASE(method_case)
                    CASE(1)
                        tm=t0-dt*(t0-external)/(capacity*r)
                        flux=dt*(t0-external)/r
                    CASE(2)
                        tm=external+(t0-external)*EXP(-dt/(capacity*r))
                        flux=capacity*(t0-tm)
                    CASE(3)
                        tm=external+(t0-external)/(1.0_wp+dt/(capacity*r))
                        flux=capacity*(t0-tm)
                    CASE(4)
                        a=omega*rt/r
                        c=10.0_wp
                        tm=(t0+dt/capacity*(external/r+c*(T_ambient+a*external)))/                                     &
                            (1.0_wp+dt/capacity*(1.0_wp/r+c*(1.0_wp+a)))
                        flux=dt*(tm-external)/r
                    END SELECT
                    IF (hd0(j)>0.0_wp) forcing=flux
                    ! The lower interval d is entirely inside the boundary layer.
                    flux=(tm-external)/r
                    integral=d*(tm-omega*flux*rl)+0.5_wp*omega*flux*(rl+rt)*d*d/(h/n)
                    entry=entry+rho_cp*integral
                    expected_mobile(j)=capacity*tm-rho_cp*integral
                    expected_h(j)=hd0(j)+d
                    tm=h-d
                END IF
                cd=rho_cp*expected_h(j)
                rd=0.5_wp*expected_h(j)/kl+m*(tm+expected_h(j))/kg
                eq=tg+forcing*rd/dt
                expected_e(j)=cd*(eq+(entry/cd-eq)*EXP(-dt/(cd*rd)))
            END DO

            IF (MAXVAL(ABS(state%deposit_tot(:,1)-expected_h))>1.0E-12_wp) ERROR STOP 'Incorrect deposit depth'
            IF (ANY(ABS(state%deposit_thermal_energy(:,1)-expected_e)>rtol*expected_e))                                &
                ERROR STOP 'Incorrect coupled deposit energy'
            IF (ANY(ABS(q_work(4,1,:,1)-expected_mobile)>rtol*MAX(1.0_wp,expected_mobile)))                            &
                ERROR STOP 'Incorrect paired mobile energy'
            IF (executor%deposit_count/=3) ERROR STOP 'New deposit missing or duplicated'
            IF (ANY(executor%deposit_cells(1:3)/=[1,3,2])) ERROR STOP 'Deposit append order changed'
            IF (domain%solve_cells/=2) ERROR STOP 'Deposit loop expanded mobile workset'

            ! Rebuild from the canonical inventory as on restart; then evolve
            ! the deposits with no mobile work at all. No new entries are made.
            CALL executor%initialize_deposits(state)
            IF (executor%deposit_count/=3) ERROR STOP 'Deposit rebuild changed count'
            IF (ANY(executor%deposit_cells(1:3)/=[1,2,3])) ERROR STOP 'Deposit rebuild is not unique'
            domain%solve_cells=0
            state%q=0.0_wp
            state%qp=0.0_wp
            state%qp(4,:,:,:)=T_ambient
            ed0=state%deposit_thermal_energy(:,1)
            ledger=conservation_budget_type()
            q_work=state%q
            qp_work=state%qp
            CALL execute_lie_source_groups_budget(executor,state,q_work,qp_work,dt,domain, &
                q_original=state%q,qp_original=state%qp,step_failed=failed,failure_message=message,                    &
                thermal=[thermal_l1],rheology=[rheology],pore_pressure=[pore],pore_cache=[cache],                      &
                mass_config=[mass_config],transport_stochastic=[.FALSE.],pore_enabled=[.FALSE.],                       &
                stochastic_enabled=[.FALSE.],budget=ledger)
            IF (failed) ERROR STOP 'Deposit-only Lie sweep rejected'
            IF (ANY(ledger%source_change/=0.0_wp)) ERROR STOP 'Dry deposit created mobile sources'
            IF (ABS(SUM(state%deposit_thermal_energy(:,1)-ed0)-ledger%deposit_ground_heat)>rtol*SUM(ed0)) &
                ERROR STOP 'Independent dry-deposit thermal budget'
            DO j=1,3
                cd=rho_cp*expected_h(j)
                rd=0.5_wp*expected_h(j)/kl+m*expected_h(j)/kg
                expected_e(j)=cd*(tg+(ed0(j)/cd-tg)*EXP(-dt/(cd*rd)))
            END DO
            IF (ANY(ABS(state%deposit_thermal_energy(:,1)-expected_e)>rtol*expected_e))                                &
                ERROR STOP 'Incorrect deposit-only cooling'
            IF (executor%deposit_count/=3 .OR. domain%solve_cells/=0) ERROR STOP 'Deposit-only workset changed'
            CALL finalize_lie_source_executor(executor)
            CALL registry%finalize()
        END DO

        ! L4: two fixed multi-step columns reuse the verified production
        ! executor and physical fixture, not a second solver implementation.
        BLOCK
            INTEGER, PARAMETER :: resolutions(3)=[16,32,64]
            REAL(wp), PARAMETER :: duration=4096.0_wp
            REAL(wp) :: y0(6),reference(6),coarse_ref(6),error_t(3),budget_error(3)
            REAL(wp) :: rate_d,step_dt,temperature(2),thermal_change,energy0,energy_now,energy_previous
            INTEGER :: experiment,level,step

            groups(2)%method=SOURCE_METHOD_NEWTON
            groups(2)%source_names=[CHARACTER(64)::'thermal_basal_conduction','thermal_cooling']
            groups(2)%equation_ids=[4]
            domain%solve_cells=1

            DO experiment=1,2
                rate_d=0.0_wp
                y0=[h,0.2_wp,t0,850.0_wp,0.0_wp,0.0_wp]

                IF (experiment==2) THEN
                    rate_d=0.04_wp/duration
                    y0(4)=1400.0_wp
                END IF

                mass_config%lava_deposition%rate=rate_d
                CALL column_reference(y0,rate_d,duration,4096,rho_cp,coarse_ref)
                CALL column_reference(y0,rate_d,duration,8192,rho_cp,reference)
                IF (ANY(ABS(reference-coarse_ref)>1.0E-9_wp*MAX(1.0_wp,ABS(reference))))                               &
                    ERROR STOP 'L4 column reference integration did not converge'

                energy0=rho_cp*(y0(1)*y0(3)+y0(2)*y0(4))
                thermal_change=MAXVAL(ABS(reference(3:4)-y0(3:4)))

                DO level=1,SIZE(resolutions)
                    step_dt=duration/REAL(resolutions(level),wp)
                    state%q=0.0_wp
                    state%qp=0.0_wp
                    state%qp(4,:,:,:)=T_ambient
                    state%deposit_tot=0.0_wp
                    state%deposit_thermal_energy=0.0_wp
                    state%q(:,1,1,1)=[rho_l*y0(1),0.0_wp,0.0_wp,rho_cp*y0(1)*y0(3)]
                    state%qp(:,1,1,1)=[y0(1),0.0_wp,0.0_wp,y0(3)]
                    state%deposit_tot(1,1)=y0(2)
                    state%deposit_thermal_energy(1,1)=rho_cp*y0(2)*y0(4)
                    CALL registry%initialize(4,0,groups,error)
                    IF (LEN_TRIM(error)>0) ERROR STOP 'L4 column registry rejected'
                    CALL initialize_lie_source_executor(executor,registry)
                    CALL executor%initialize_deposits(state)
                    energy_previous=energy0

                    DO step=1,resolutions(level)
                        q_work=state%q
                        qp_work=state%qp
                        CALL execute_lie_source_groups(executor,state,q_work,qp_work,step_dt,domain,                   &
                            q_original=state%q,qp_original=state%qp,step_failed=failed,failure_message=message,        &
                            thermal=[thermal_l1],rheology=[rheology],pore_pressure=[pore],pore_cache=[cache],          &
                            mass_config=[mass_config],transport_stochastic=[.FALSE.],pore_enabled=[.FALSE.],           &
                            stochastic_enabled=[.FALSE.])
                        IF (failed) THEN
                            WRITE(*,'(A)') TRIM(message)
                            ERROR STOP 'L4 column Lie sweep rejected'
                        END IF

                        state%q=q_work
                        state%qp=qp_work
                        IF (ABS(state%q(1,1,1,1)/rho_l+state%deposit_tot(1,1)-SUM(y0(1:2)))>                           &
                            1.0E-10_wp*SUM(y0(1:2))) ERROR STOP 'L4 column mass budget'
                        IF (MIN(state%qp(1,1,1,1),state%qp(4,1,1,1),state%deposit_tot(1,1),                            &
                            state%deposit_thermal_energy(1,1))<=0.0_wp) ERROR STOP 'L4 column inadmissible state'
                        IF (ANY(state%q(2:3,1,1,1)/=0.0_wp)) ERROR STOP 'L4 column gained momentum'
                        IF (executor%deposit_count/=1) ERROR STOP 'L4 column deposit workset changed'
                        energy_now=state%q(4,1,1,1)+state%deposit_thermal_energy(1,1)
                        IF (energy_now>energy_previous+1.0E-10_wp*energy0) ERROR STOP 'L4 column gained total heat'
                        energy_previous=energy_now
                    END DO

                    temperature=[state%qp(4,1,1,1),state%deposit_thermal_energy(1,1)/                                  &
                        (rho_cp*state%deposit_tot(1,1))]
                    IF (ABS(state%qp(1,1,1,1)-reference(1))>1.0E-10_wp*SUM(y0(1:2)) .OR.                               &
                        ABS(state%deposit_tot(1,1)-reference(2))>1.0E-10_wp*SUM(y0(1:2)))                              &
                        ERROR STOP 'L4 column final geometry'
                    error_t(level)=MAXVAL(ABS(temperature-reference(3:4)))
                    ! Compare the combined inventory change with independently
                    ! integrated external atmospheric and ground losses.
                    budget_error(level)=ABS(energy_now-energy0+SUM(reference(5:6)))/SUM(reference(5:6))
                    WRITE(*,'(A,I0,A,I0,A,ES13.5,A,ES13.5)') 'L4 C',experiment,' steps=',resolutions(level),           &
                        ' max_temperature_error_K=',error_t(level),                                                    &
                        ' external_budget_relative_error=',budget_error(level)
                    CALL finalize_lie_source_executor(executor)
                    CALL registry%finalize()
                END DO

                IF (ANY(error_t(2:3)>error_t(1:2)/1.8_wp)) ERROR STOP 'L4 column temperature convergence'
                IF (ANY(budget_error(2:3)>budget_error(1:2)/1.8_wp)) ERROR STOP 'L4 column energy convergence'
                IF (error_t(3)>0.01_wp*thermal_change) ERROR STOP 'L4 column temperature tolerance'
                IF (budget_error(3)>0.002_wp) ERROR STOP 'L4 column external heat budget tolerance'
            END DO

            WRITE(*,'(A)') 'PASS: L4 C1 and C2 fixed column trajectories and external heat budgets'
        END BLOCK

        ! Exercise the actual geometry-to-context path on both bottom
        ! source families. The same partially covered cells are protected
        ! during feeding and after cessation. Ordinary cells still deposit.
        BLOCK
            REAL(wp), PARAMETER :: step_dt=2.0_wp
            REAL(wp) :: start_time,injected,old_energy
            INTEGER :: family,phase

            groups(2)%method=SOURCE_METHOD_NEWTON
            groups(2)%source_names=[CHARACTER(64)::'thermal_basal_conduction']
            groups(2)%equation_ids=[4]
            mass_config%lava_deposition%rate=d/dt
            domain%solve_cells=3
            cell_source_fractions(:,1)=[0.25_wp,0.5_wp,0.0_wp]
            n_fissures=1
            DEALLOCATE(cell_fissure_fractions)
            ALLOCATE(cell_fissure_fractions(3,1,1))
            cell_fissure_fractions(:,:,1)=cell_source_fractions
            IF (ALLOCATED(xs_fissures)) DEALLOCATE(xs_fissures)
            IF (ALLOCATED(xg_fissures)) DEALLOCATE(xg_fissures)
            ALLOCATE(xs_fissures(0,1),xg_fissures(0,1))
            linear_vel_fissures(1)=0.01_wp
            T_fissures(1)=1500.0_wp
            time_param_fissures(:,1)=[100.0_wp,40.0_wp,0.0_wp,0.0_wp]
            n_intervals=0
            time_param=time_param_fissures(:,1)
            vel_source=linear_vel_fissures(1)
            T_source=T_fissures(1)
            bottom_source_area_ratio=1.0_wp

            DO family=1,2
                bottom_fissural_source_flag=family==1
                bottom_radial_source_flag=family==2
                IF (family==1) THEN
                    groups(1)%source_names=[CHARACTER(64)::'bottom_fissural_injection']
                ELSE
                    groups(1)%source_names=[CHARACTER(64)::'bottom_circular_injection']
                END IF

                CALL registry%initialize(4,0,groups,error)
                IF (LEN_TRIM(error)>0) ERROR STOP 'Bottom injection registry rejected'
                CALL initialize_lie_source_executor(executor,registry)

                DO phase=1,2
                    start_time=10.0_wp
                    IF (phase==2) start_time=50.0_wp
                    state%deposit_tot(:,1)=[0.2_wp,0.0_wp,0.0_wp]
                    state%deposit_thermal_energy(:,1)=rho_cp*state%deposit_tot(:,1)*850.0_wp
                    old_energy=state%deposit_thermal_energy(1,1)

                    DO j=1,3
                        state%q(:,1,j,1)=[rho_l*h,0.0_wp,0.0_wp,capacity*t0]
                        state%qp(:,1,j,1)=[h,0.0_wp,0.0_wp,t0]
                    END DO

                    CALL executor%initialize_deposits(state)
                    CALL set_source_time_coefficients(start_time,step_dt)
                    q_work=state%q
                    qp_work=state%qp
                    CALL execute_lie_source_groups(executor,state,q_work,qp_work,step_dt,domain,                       &
                        step_start_time=start_time,q_original=state%q,qp_original=state%qp,                            &
                        step_failed=failed,failure_message=message,thermal=[thermal_l1],rheology=[rheology],           &
                        pore_pressure=[pore],pore_cache=[cache],mass_config=[mass_config],                             &
                        transport_stochastic=[.FALSE.],pore_enabled=[.FALSE.],stochastic_enabled=[.FALSE.])
                    IF (failed) THEN
                        WRITE(*,'(A)') TRIM(message)
                        ERROR STOP 'Permanent source-cell Lie sweep rejected'
                    END IF

                    DO j=1,2
                        injected=rho_l*cell_source_fractions(j,1)*vel_source*step_dt
                        IF (phase==2) injected=0.0_wp
                        IF (ABS(q_work(1,1,j,1)-rho_l*h-injected)>1.0E-12_wp*rho_l*h)                                  &
                            ERROR STOP 'Source-cell mass budget'
                        IF (ABS(q_work(4,1,j,1)-capacity*t0-injected*sp_heat_l*T_source)>1.0E-12_wp*capacity*t0)       &
                            ERROR STOP 'Source-cell basal exchange or deposition changed heat'
                        IF (ANY(q_work(2:3,1,j,1)/=0.0_wp)) ERROR STOP 'Source-cell momentum changed'
                    END DO

                    IF (ANY(state%deposit_tot(1:2,1)/=[0.2_wp,0.0_wp])) ERROR STOP 'Source cell deposited lava'
                    IF (state%deposit_thermal_energy(1,1)/=old_energy .OR.                                             &
                        state%deposit_thermal_energy(2,1)/=0.0_wp) ERROR STOP 'Source-cell deposit exchanged heat'
                    IF (state%deposit_tot(3,1)<=0.0_wp) ERROR STOP 'Ordinary cell did not deposit'
                    IF (executor%deposit_count/=2) ERROR STOP 'Unexpected source-cell deposit workset'
                END DO

                CALL finalize_lie_source_executor(executor)
                CALL registry%finalize()
            END DO

            bottom_fissural_source_flag=.FALSE.
            bottom_radial_source_flag=.FALSE.
            n_fissures=0
            DEALLOCATE(xs_fissures,xg_fissures)
            WRITE(*,'(A)') 'PASS: permanent source-cell geometry during and after bottom feeding'
        END BLOCK

        CALL state%finalize()
        DEALLOCATE(domain%j_cent,domain%k_cent)
        DEALLOCATE(B_prime_x_geom,B_prime_y_geom,B_second_xx_geom,B_second_xy_geom,B_second_yy_geom,                   &
            grav_coeff,B_zone,cell_source_fractions,cell_fissure_fractions,cell_arc_perim,cell_arc_n_x,cell_arc_n_y)
        WRITE(*,'(A)') 'PASS: paired basal methods, deposition, rejected publication, rebuild and dry deposit cooling'

    END SUBROUTINE check_deposit_executor

    !> @brief Independently integrate the continuous two-reservoir column with classical RK4.
    !> @param[in] y0 Initial mobile/deposit depths, mean temperatures and accumulated external losses.
    !> @param[in] rate_d Constant deposition thickness rate [m/s].
    !> @param[in] duration Integration interval [s].
    !> @param[in] steps Number of equal reference steps.
    !> @param[in] rho_cp Lava volumetric heat capacity [J/(m3 K)].
    !> @param[out] y Final reference state in the same order as y0.
    SUBROUTINE column_reference(y0,rate_d,duration,steps,rho_cp,y)
        REAL(wp), INTENT(IN) :: y0(6),rate_d,duration,rho_cp
        INTEGER, INTENT(IN) :: steps
        REAL(wp), INTENT(OUT) :: y(6)
        REAL(wp) :: dt_ref,k1(6),k2(6),k3(6),k4(6)
        INTEGER :: i

        dt_ref=duration/REAL(steps,wp)
        y=y0

        DO i=1,steps
            CALL column_reference_rhs(y,rate_d,rho_cp,k1)
            CALL column_reference_rhs(y+0.5_wp*dt_ref*k1,rate_d,rho_cp,k2)
            CALL column_reference_rhs(y+0.5_wp*dt_ref*k2,rate_d,rho_cp,k3)
            CALL column_reference_rhs(y+dt_ref*k3,rate_d,rho_cp,k4)
            y=y+dt_ref*(k1+2.0_wp*k2+2.0_wp*k3+k4)/6.0_wp
        END DO

    END SUBROUTINE column_reference

    !> @brief Continuous column balances, independent of production kernels and Lie splitting.
    !> @param[in] y Mobile/deposit depths [m], temperatures [K], external losses [J/m2].
    !> @param[in] rate_d Constant deposition thickness rate [m/s].
    !> @param[in] rho_cp Lava volumetric heat capacity [J/(m3 K)].
    !> @param[out] rhs Continuous derivative of the six reference components.
    PURE SUBROUTINE column_reference_rhs(y,rate_d,rho_cp,rhs)
        REAL(wp), INTENT(IN) :: y(6),rate_d,rho_cp
        REAL(wp), INTENT(OUT) :: rhs(6)
        REAL(wp), PARAMETER :: n=2.0_wp,m=2.0_wp,kl=2.0_wp,kg=0.83_wp,tg=300.0_wp,c=10.0_wp
        REAL(wp) :: h,hd,tm,td,rl,rt,w,qb,qa,qg,tb

        h=y(1)
        hd=y(2)
        tm=y(3)
        td=y(4)
        rl=h/(n*kl)*(1.0_wp-0.5_wp/n)
        rt=h/(2.0_wp*n*n*kl)
        w=MAX(0.0_wp,MIN(1.0_wp,(h-0.1_wp)/0.1_wp))
        w=w*w*(3.0_wp-2.0_wp*w)
        qb=(tm-td)/(rl+0.5_wp*hd/kl)
        tb=tm-w*rl*qb
        qa=c*(tm+w*rt*qb-tg)
        qg=(td-tg)/(0.5_wp*hd/kl+m*(h+hd)/kg)

        rhs(1)=-rate_d
        rhs(2)=rate_d
        rhs(3)=(-qb-qa+rho_cp*rate_d*(tm-tb))/(rho_cp*h)
        rhs(4)=(qb-qg+rho_cp*rate_d*(tb-td))/(rho_cp*hd)
        rhs(5)=qa
        rhs(6)=qg

    END SUBROUTINE column_reference_rhs

    !> @brief Update complex velocity and its derived norms for a local physical state.
    !> @param[in,out] state Local complex physical state to update.
    !> @param[in] velocity Two horizontal velocity components.
    SUBROUTINE set_complex_velocity(state,velocity)
        TYPE(physical_state_complex), INTENT(INOUT) :: state
        COMPLEX(wp), INTENT(IN) :: velocity(2)

        state%u=velocity(1)
        state%v=velocity(2)
        state%mod_vel_tot_sq=SUM(velocity**2)
        state%mod_vel_hor=SQRT(state%mod_vel_tot_sq)
        state%mod_vel_tot=state%mod_vel_hor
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
