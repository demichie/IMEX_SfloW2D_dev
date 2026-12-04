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
    CALL check_deposit_executor()

CONTAINS

    !> @brief Exercise registered basal conduction through the production Newton and analytic paths.
    SUBROUTINE check_basal_thermal_group()
        USE parameters_2d, ONLY : n_layers,n_solid,n_add_gas,n_stoch_vars,n_pore_vars,n_vars,n_eqns,                  &
            gas_flag,liquid_flag,lava_flag,configure_canonical_state_indices,idx_poreEqn
        USE constitutive_parameters_2d, ONLY : rho_l,sp_heat_l,T_ambient,inv_rho_l,rho_a_amb,grav
        USE solid_transport_parameters_2d, ONLY : sp_heat_s,inv_rho_s
        USE thermal_parameters_2d, ONLY : thermal_l1
        USE substrate_parameters_2d, ONLY : substrate
        USE profile_configuration_2d, ONLY : read_layer_profiles
        USE source_registry_2d, ONLY : source_group_type,source_registry_type
        USE source_catalog_2d, ONLY : SOURCE_METHOD_EXPLICIT,SOURCE_METHOD_NEWTON,SOURCE_METHOD_ANALYTIC
        USE source_terms_2d, ONLY : source_cell_context_type,eval_source_implicit_real,eval_source_analytic
        USE source_terms_2d, ONLY : assemble_lie_explicit_transaction
        USE parameters_2d, ONLY : mass_exchange_rates_type,bottom_radial_source_flag,bottom_fissural_source_flag,      &
            slope_correction_flag,curvature_term_flag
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
                stochastic_enabled=.FALSE.,terrain_exposed=.TRUE.,atmosphere_exposed=.TRUE.)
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

        WRITE(*,'(A)') 'PASS: limited and full Biagioli deposition energy transactions'
    END SUBROUTINE check_basal_thermal_group

    !> @brief Exercise accepted coupled deposit inventories and the independent deposit workset.
    !> @details The previous test has initialized the canonical pure-lava configuration.
    SUBROUTINE check_deposit_executor()
        USE parameters_2d, ONLY : radial_source_flag,sea_mass_removal_flag,eps_sing,eps_sing4,                         &
            n_thickness_levels,n_dyn_pres_levels
        USE geometry_2d, ONLY : comp_cells_x,comp_cells_y,comp_cells_xy,comp_interfaces_x,comp_interfaces_y,dx,dy
        USE geometry_2d, ONLY : B_prime_x_geom,B_prime_y_geom,B_second_xx_geom,B_second_xy_geom,B_second_yy_geom,      &
            grav_coeff,B_zone,cell_source_fractions,cell_fissure_fractions,cell_arc_perim,cell_arc_n_x,cell_arc_n_y
        USE model_layout_2d, ONLY : model_layout_type
        USE state_fields, ONLY : state_type
        USE domain_2d, ONLY : domain_type
        USE source_registry_2d, ONLY : source_registry_type,source_group_type
        USE source_catalog_2d, ONLY : SOURCE_METHOD_EXPLICIT,SOURCE_METHOD_NEWTON,SOURCE_METHOD_ANALYTIC
        USE lie_source_executor_2d, ONLY : lie_source_executor_type,initialize_lie_source_executor,                    &
            execute_lie_source_groups,finalize_lie_source_executor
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
                CALL execute_lie_source_groups(executor,state,q_work,qp_work,dt,domain,                                &
                    q_original=state%q,qp_original=state%qp,step_failed=failed,failure_message=message,                &
                    thermal=[thermal_l1],rheology=[rheology],pore_pressure=[pore],pore_cache=[cache],                  &
                    mass_config=[mass_config],transport_stochastic=[.FALSE.],pore_enabled=[.FALSE.],                   &
                    stochastic_enabled=[.FALSE.])
                IF (.NOT.failed) ERROR STOP 'Late deposit rejection did not propagate'
                IF (ANY(state%deposit_tot(:,1)/=hd0)) ERROR STOP 'Rejected deposit thickness published'
                IF (ANY(state%deposit_thermal_energy(:,1)/=ed0)) ERROR STOP 'Rejected deposit energy published'
                IF (executor%deposit_count/=2) ERROR STOP 'Rejected deposit list published'
                executor%reject_active=.FALSE.
            END IF

            q_work=state%q
            qp_work=state%qp
            CALL execute_lie_source_groups(executor,state,q_work,qp_work,dt,domain,                                    &
                q_original=state%q,qp_original=state%qp,step_failed=failed,failure_message=message,                    &
                thermal=[thermal_l1],rheology=[rheology],pore_pressure=[pore],pore_cache=[cache],                      &
                mass_config=[mass_config],transport_stochastic=[.FALSE.],pore_enabled=[.FALSE.],                       &
                stochastic_enabled=[.FALSE.])
            IF (failed) THEN
                WRITE(*,'(A)') TRIM(message)
                ERROR STOP 'Coupled deposit Lie sweep rejected'
            END IF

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
            q_work=state%q
            qp_work=state%qp
            CALL execute_lie_source_groups(executor,state,q_work,qp_work,dt,domain,                                    &
                q_original=state%q,qp_original=state%qp,step_failed=failed,failure_message=message,                    &
                thermal=[thermal_l1],rheology=[rheology],pore_pressure=[pore],pore_cache=[cache],                      &
                mass_config=[mass_config],transport_stochastic=[.FALSE.],pore_enabled=[.FALSE.],                       &
                stochastic_enabled=[.FALSE.])
            IF (failed) ERROR STOP 'Deposit-only Lie sweep rejected'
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

        CALL state%finalize()
        DEALLOCATE(domain%j_cent,domain%k_cent)
        DEALLOCATE(B_prime_x_geom,B_prime_y_geom,B_second_xx_geom,B_second_xy_geom,B_second_yy_geom,                   &
            grav_coeff,B_zone,cell_source_fractions,cell_fissure_fractions,cell_arc_perim,cell_arc_n_x,cell_arc_n_y)
        WRITE(*,'(A)') 'PASS: paired basal methods, deposition, rejected publication, rebuild and dry deposit cooling'

    END SUBROUTINE check_deposit_executor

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
