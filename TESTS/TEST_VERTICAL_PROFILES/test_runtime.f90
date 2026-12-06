!> @brief Standalone REAL/COMPLEX table and production state-conversion regressions.
PROGRAM test_runtime
    USE omp_lib, ONLY : omp_get_wtime,omp_get_num_threads,omp_get_max_threads
    USE parameters_2d, ONLY : wp,sutherland_flag,n_layers,n_solid,n_add_gas,gas_flag,liquid_flag,lava_flag
    USE parameters_2d, ONLY : n_vars,n_eqns,n_stoch_vars,n_pore_vars,configure_canonical_state_indices,                &
        idx_h,idx_u,idx_v,idx_T,idx_solid_first,idx_solid_last,idx_add_gas_first,idx_add_gas_last,idx_stoch,idx_pore,  &
        eps_sing,eps_sing4,slope_correction_flag,curvature_term_flag
    USE state_conversions, ONLY : primitive_to_conservative,conservative_to_primitive,favre_to_geometric_velocity
    USE equation_terms_2d, ONLY : eval_inertial_flux,eval_reduced_profile_speeds,eval_local_speeds_direction
    USE pccu_2d, ONLY : eval_pccu_advective_flux,eval_central_upwind_flux,eval_oriented_pccu_pair
    USE state_physical, ONLY : build_physical_state_from_q,evaluate_temperature_from_q
    USE state_types, ONLY : physical_state_real,physical_state_complex,                                                &
        initialize_physical_state_real,initialize_physical_state_complex
    USE solid_transport_parameters_2d, ONLY : rho_s,diam_s,sp_heat_s,maximum_solid_packing,inv_rho_s
    USE substrate_parameters_2d, ONLY : substrate
    USE thermal_parameters_2d, ONLY : thermal_l1,thermal_config_type
    USE profile_configuration_2d, ONLY : read_layer_profiles,write_layer_profiles,layer_profiles,has_nonuniform_profiles
    USE profile_configuration_2d, ONLY : validate_layer_profile_rheology
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE constitutive_parameters_2d, ONLY : grav,pres,sp_gas_const_a,muRef_Suth,Tref_Suth,S_mu
    USE constitutive_parameters_2d, ONLY : gas_viscosity_model,kin_visc_c
    USE constitutive_parameters_2d, ONLY : inv_pres,rho_l,inv_rho_l,rho_a_amb,T_ambient,                               &
        sp_heat_l,sp_heat_a,sp_heat_g,sp_gas_const_g
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity
    USE gas_transport_2d, ONLY : carrier_kinematic_viscosity
    USE table_interpolation, ONLY : profile_table_type,load_profile_table,evaluate_profile,                            &
        locate_interval,interpolate_tensor
    USE table_moments, ONLY : require_close,assemble_moments,thin_layer_weight,                                        &
        blend_profile_moments,blend_boundary_factor,boundary_volume_fractions
    USE table_inversion, ONLY : invert_profile,solve_inverse,inversion_stats_type
    USE biagioli_profiles, ONLY : biagioli_moments
    USE cerminara_profiles, ONLY : cerminara_moments
    USE keim_profiles, ONLY : keim_moments
    IMPLICIT NONE
    TYPE(profile_table_type) :: table
    !> @brief Test-only constitutive data, independent of the inversion algorithm.
    TYPE :: test_material_type
        !> Constant reference material densities.
        REAL(wp), ALLOCATABLE :: rho(:)
        !> Gas density times temperature; zero means constant carrier density.
        REAL(wp) :: gas_constant=0.0_wp
    END TYPE test_material_type
    CHARACTER(32), PARAMETER :: keys(*)=[CHARACTER(32) :: 'pressure','air_gas_constant','gravity','sutherland_flag',   &
        'muRef_Suth','Tref_Suth','S_mu','rho_s_1','diam_s_1','cp_s_1','rho_s_2','diam_s_2','cp_s_2',                   &
        'ks','cf','kappa','beta']
    REAL(wp), PARAMETER :: expected(*)=[101325.0_wp,287.0_wp,9.81_wp,1.0_wp,1.716E-5_wp,273.15_wp,110.4_wp,            &
        1500.0_wp,0.0001_wp,800.0_wp,2500.0_wp,0.0004_wp,900.0_wp,0.1_wp,0.01_wp,0.4_wp,1.0_wp]
    CHARACTER(1) :: no_keys(0)
    REAL(wp) :: no_values(0),bad_values(SIZE(expected))
    CHARACTER(64) :: mode
    CHARACTER(1024) :: path,input_path,output_path
    CHARACTER(32) :: family
    INTEGER :: i

    CALL GET_COMMAND_ARGUMENT(1,mode)
    CALL GET_COMMAND_ARGUMENT(2,path)

    SELECT CASE (TRIM(mode))
    CASE ('wrong_carrier')
        CALL load_profile_table('biagioli.nc',table,'air','stationary thermal interface with ground',                  &
            2,no_keys,no_values)
        ERROR STOP 'unexpected acceptance of carrier'
    CASE ('wrong_basal')
        CALL load_profile_table('biagioli.nc',table,'lava','mobile interface',2,no_keys,no_values)
        ERROR STOP 'unexpected acceptance of basal condition'
    CASE ('wrong_parameter')
        bad_values=expected
        bad_values(9)=2.0_wp*bad_values(9)
        CALL load_profile_table('keim.nc',table,'air','fixed rough bed',2,keys,bad_values)
        ERROR STOP 'unexpected acceptance of catalog'
    CASE ('missing_parameter')
        CALL load_profile_table('keim.nc',table,'air','fixed rough bed',2,no_keys,no_values)
        ERROR STOP 'unexpected acceptance of missing parameters'
    CASE ('invalid_file')
        CALL load_profile_table(TRIM(path),table,'air','fixed rough bed',2,keys,expected)
        ERROR STOP 'unexpected acceptance of invalid file'
    CASE ('configuration')
        CALL GET_COMMAND_ARGUMENT(3,family)
        CALL test_configuration(TRIM(path),TRIM(family))
    CASE ('inverse_study')
        CALL GET_COMMAND_ARGUMENT(3,family)
        CALL GET_COMMAND_ARGUMENT(4,input_path)
        CALL GET_COMMAND_ARGUMENT(5,output_path)
        CALL run_inverse_study(TRIM(path),TRIM(family),TRIM(input_path),TRIM(output_path))
    CASE ('benchmark')
        CALL GET_COMMAND_ARGUMENT(3,family)
        CALL GET_COMMAND_ARGUMENT(4,input_path)
        CALL GET_COMMAND_ARGUMENT(5,output_path)
        CALL run_benchmark(TRIM(path),TRIM(family),TRIM(input_path),TRIM(output_path))
    CASE ('full_range')
        CALL load_profile_table(TRIM(path),table,'air','fixed rough bed',2,keys,expected)
        DO i=0,7
            CALL compare_keim(MERGE(500.0_wp,0.001_wp,BTEST(i,0)),MERGE(300.0_wp,0.001_wp,BTEST(i,1)),                 &
                MERGE(1500.0_wp,250.0_wp,BTEST(i,2)),0.001_wp,2.0_wp)
        END DO

        CALL compare_keim(0.0015_wp,0.002_wp,700.0_wp,0.001_wp,2.0_wp)
        CALL compare_keim(0.47442_wp,20.0_wp,750.0_wp,0.001_wp,2.0_wp)
        CALL compare_keim(10.0_wp,0.005_wp,1000.0_wp,0.001_wp,2.0_wp)
        WRITE(*,*) 'PASS: REAL runtime across full physical coverage'
    CASE ('')
        CALL test_interpolation()
        CALL test_coupled_inverse()
        CALL test_slow_inverse()
        CALL test_uniform()
        CALL test_biagioli()
        CALL test_cerminara()
        CALL test_keim()
        CALL test_complex_profiles()
        CALL test_state_conversions()
        CALL test_mixed_keim()
        CALL test_reduced_wave_limits()
        WRITE(*,*) 'PASS: standalone REAL and COMPLEX profile runtime regressions'
    CASE DEFAULT
        ERROR STOP 'unknown runtime test mode'
    END SELECT

CONTAINS

    !> @brief Exercise canonical profile setup with actual generator files and material settings.
    !> @param[in] input_file Input fixture containing optional layer profile groups.
    !> @param[in] mode Physical phase and expected successful selection or deliberate mismatch.
    SUBROUTINE test_configuration(input_file,mode)
        CHARACTER(*), INTENT(IN) :: input_file,mode
        INTEGER :: unit,layer
        REAL(wp) :: bulk(4),solid(4,2)
        REAL(wp), ALLOCATABLE :: test_x(:),test_rho(:)
        LOGICAL :: ok
        TYPE(rheology_config_type) :: rheology

        n_layers=1
        IF (mode=='mixed' .OR. mode=='both_gas' .OR. mode=='wrong_two_layer' .OR.                                      &
            mode=='rheology_l2' .OR. mode=='rheology_l2_cf') n_layers=2
        n_solid=2
        n_add_gas=0
        gas_flag=mode/='lava' .AND. mode/='liquid' .AND. mode/='bad_soil'
        lava_flag=mode=='lava' .OR. mode=='bad_soil' .OR. mode=='rheology_lava' .OR. mode=='rheology_yield'
        IF (lava_flag) gas_flag=.FALSE.
        liquid_flag=mode=='liquid'
        sutherland_flag=.TRUE.
        grav=9.81_wp
        pres=101325.0_wp
        sp_gas_const_a=287.0_wp
        muRef_Suth=1.716E-5_wp
        Tref_Suth=273.15_wp
        S_mu=110.4_wp
        rho_s=[1500.0_wp,2500.0_wp]
        diam_s=[0.0001_wp,0.0004_wp]
        sp_heat_s=[800.0_wp,900.0_wp]
        maximum_solid_packing=0.64_wp
        substrate%T_ground=300.0_wp
        IF (mode=='extra_gas') n_add_gas=1
        IF (INDEX(mode,'gas_ternary')==1) THEN
            n_add_gas=2
            sp_gas_const_g=[461.52_wp,188.92_wp]
            gas_viscosity_model=[CHARACTER(16) :: 'H2O','CO2']
            IF (mode=='gas_ternary_bad_r') sp_gas_const_g(1)=460.0_wp
            IF (mode=='gas_ternary_bad_model') gas_viscosity_model(1)='CO2'
        END IF
        IF (mode=='bad_density') rho_s(1)=1600.0_wp
        IF (mode=='bad_viscosity') muRef_Suth=2.0E-5_wp
        IF (mode=='bad_soil') substrate%T_ground=310.0_wp
        IF (mode=='bad_packing') maximum_solid_packing=0.01_wp

        IF (INDEX(mode,'analytic')==1) THEN
            gas_flag=.FALSE.
            lava_flag=.TRUE.
            n_solid=0
            rho_l=2600.0_wp
            sp_heat_l=1150.0_wp
            thermal_l1=thermal_config_type()
            thermal_l1%thermal_conductivity=4.0_wp
            thermal_l1%enne=4.0_wp
            thermal_l1%emme=12.0_wp
            substrate%thermal_conductivity=0.83_wp
            IF (mode=='analytic_bad_conductivity') substrate%thermal_conductivity=0.0_wp
            IF (mode=='analytic_bad_ratio') thermal_l1%emme=0.5_wp
            IF (mode=='analytic_particles') n_solid=2
        END IF

        OPEN(NEWUNIT=unit,FILE=input_file,STATUS='old',ACTION='read')
        CALL read_layer_profiles(unit)
        CLOSE(unit)

        IF (INDEX(mode,'rheology_')==1) THEN
            rheology%rheology_model='quadratic'
            rheology%friction_factor=0.01_wp
            IF (mode=='rheology_wrong') rheology%rheology_model='none'
            IF (mode=='rheology_cf' .OR. mode=='rheology_l2_cf') rheology%friction_factor=0.02_wp
            IF (mode=='rheology_stochastic') rheology%stochastic_rheology_flag=.TRUE.

            IF (lava_flag) THEN
                rheology%rheology_model='lava'
                rheology%nu_ref=1.0_wp
                rheology%tau0=0.0_wp
                IF (mode=='rheology_yield') rheology%tau0=1.0_wp
            END IF

            DO layer=1,n_layers
                CALL validate_layer_profile_rheology(layer,mode/='rheology_disabled',rheology)
            END DO

            WRITE(*,*) 'PASS: profile rheology compatibility: ',mode
            RETURN
        END IF

        SELECT CASE (mode)
        CASE ('analytic')
            IF (.NOT.layer_profiles(1)%analytic_lava .OR. .NOT.has_nonuniform_profiles(1))                             &
                ERROR STOP 'missing analytic lava selection'
            IF (ANY([(ALLOCATED(layer_profiles(layer)%table),layer=1,2)])) ERROR STOP 'analytic lava owns table'
            IF (layer_profiles(1)%h_min/=0.1_wp .OR. layer_profiles(1)%h_max/=10.0_wp .OR.                             &
                layer_profiles(1)%transition_ratio/=2.0_wp) ERROR STOP 'analytic lava domain'
            rheology%rheology_model='lava'
            rheology%nu_ref=1.0_wp
            rheology%tau0=0.0_wp
            CALL validate_layer_profile_rheology(1,.TRUE.,rheology)
        CASE ('absent','empty')
            IF (ANY([(ALLOCATED(layer_profiles(layer)%table),layer=1,2)])) ERROR STOP 'unexpected allocated table'
            IF (has_nonuniform_profiles(1) .OR. has_nonuniform_profiles(2)) ERROR STOP 'unexpected nonuniform selection'
        CASE ('uniform')
            IF (.NOT.ALLOCATED(layer_profiles(1)%table)) ERROR STOP 'uniform file not validated'
            IF (has_nonuniform_profiles(1)) ERROR STOP 'uniform table activated nonuniform profiles'
        CASE ('gas','lava','extra_gas','gas_ternary')
            IF (.NOT.has_nonuniform_profiles(1)) ERROR STOP 'missing selected table'
            IF (ALLOCATED(layer_profiles(2)%table)) ERROR STOP 'inactive layer owns a table'
        CASE ('mixed')
            IF (ALLOCATED(layer_profiles(1)%table)) ERROR STOP 'uniform layer owns a table'
            IF (.NOT.has_nonuniform_profiles(2)) ERROR STOP 'missing L2 table'
        CASE ('both_gas')
            IF (.NOT.has_nonuniform_profiles(1) .OR. .NOT.has_nonuniform_profiles(2)) ERROR STOP 'missing layer table'
        CASE DEFAULT
            ERROR STOP 'unexpected configuration acceptance'
        END SELECT

        ! Query each loaded table independently at a thin state; no copies are needed.
        ALLOCATE(test_x(3+n_add_gas),test_rho(3+n_add_gas))
        test_x=0.0_wp
        test_x(:2)=[0.01_wp,0.02_wp]
        test_x(SIZE(test_x))=0.97_wp
        test_rho=1.0_wp
        test_rho(:2)=[1500.0_wp,2500.0_wp]
        DO layer=1,n_layers
            IF (.NOT.ALLOCATED(layer_profiles(layer)%table)) CYCLE
            CALL evaluate_profile(layer_profiles(layer)%table,0.0_wp,0.0_wp,300.0_wp,                                  &
                test_x,test_rho,bulk,solid,ok)
            IF (.NOT.ok .OR. ANY(bulk/=1.0_wp) .OR. ANY(solid/=1.0_wp)) ERROR STOP 'thin uniform bypass failed'
        END DO

        ! Backup round trip must preserve selections and reset inactive or absent tables.
        OPEN(NEWUNIT=unit,STATUS='scratch',FORM='formatted',DELIM='quote')
        CALL write_layer_profiles(unit)
        CALL read_layer_profiles(unit)
        CLOSE(unit)

        IF (mode=='mixed') THEN
            IF (ALLOCATED(layer_profiles(1)%table) .OR. .NOT.has_nonuniform_profiles(2)) ERROR STOP 'backup selection'
        ELSE IF (mode=='both_gas') THEN
            IF (.NOT.has_nonuniform_profiles(1) .OR. .NOT.has_nonuniform_profiles(2)) ERROR STOP 'backup layer tables'
        ELSE IF (mode=='gas' .OR. mode=='lava' .OR. mode=='extra_gas' .OR. mode=='gas_ternary') THEN
            IF (.NOT.has_nonuniform_profiles(1)) ERROR STOP 'backup nonuniform selection'
        ELSE IF (mode=='analytic') THEN
            IF (.NOT.layer_profiles(1)%analytic_lava .OR. ALLOCATED(layer_profiles(1)%table))                          &
                ERROR STOP 'backup analytic selection'
            IF (layer_profiles(1)%h_min/=0.1_wp .OR. layer_profiles(1)%h_max/=10.0_wp)                                 &
                ERROR STOP 'backup analytic domain'
        ELSE IF (mode=='uniform') THEN
            IF (.NOT.ALLOCATED(layer_profiles(1)%table)) ERROR STOP 'backup uniform file'
        END IF

        OPEN(NEWUNIT=unit,STATUS='scratch',FORM='formatted')
        CALL read_layer_profiles(unit)
        CLOSE(unit)
        IF (ANY([(ALLOCATED(layer_profiles(layer)%table),layer=1,2)])) ERROR STOP 'stale table after reset'
        IF (ANY(layer_profiles%analytic_lava)) ERROR STOP 'stale analytic selection after reset'
        WRITE(*,*) 'PASS: canonical profile configuration: ',mode

    END SUBROUTINE test_configuration

    !> @brief Initialize authoritative IMEX material and component settings for conversion regressions.
    !> @param[in] gas True for gas-particle cases; otherwise use the incompressible lava carrier.
    !> @param[in] ng Number of additional gas components.
    SUBROUTINE setup_conversion_material(gas,ng)
        LOGICAL, INTENT(IN) :: gas
        INTEGER, INTENT(IN) :: ng

        gas_flag=gas
        lava_flag=.NOT.gas
        liquid_flag=.FALSE.
        n_solid=2
        n_add_gas=ng
        n_stoch_vars=1
        n_pore_vars=1
        n_vars=4+n_solid+n_add_gas+n_stoch_vars+n_pore_vars
        n_eqns=n_vars
        CALL configure_canonical_state_indices()
        grav=9.81_wp
        pres=101325.0_wp
        inv_pres=1.0_wp/pres
        sp_gas_const_a=287.0_wp
        T_ambient=300.0_wp
        rho_a_amb=pres/(sp_gas_const_a*T_ambient)
        sp_heat_a=1000.0_wp
        rho_l=2600.0_wp
        inv_rho_l=1.0_wp/rho_l
        sp_heat_l=1100.0_wp
        rho_s=[1500.0_wp,2500.0_wp]
        sp_heat_s=[800.0_wp,900.0_wp]
        diam_s=[0.0001_wp,0.0004_wp]

        IF (.NOT.gas) THEN
            rho_s=[2800.0_wp,3000.0_wp]
            sp_heat_s=[900.0_wp,800.0_wp]
        END IF

        inv_rho_s=1.0_wp/rho_s

        IF (ng==0) THEN
            sp_gas_const_g=[REAL(wp) ::]
            sp_heat_g=[REAL(wp) ::]
        ELSE
            sp_gas_const_g=[190.0_wp]
            sp_heat_g=[1250.0_wp]
        END IF

        eps_sing=1.0E-8_wp
        eps_sing4=eps_sing**4
        slope_correction_flag=.FALSE.
        curvature_term_flag=.FALSE.

    END SUBROUTINE setup_conversion_material

    !> @brief Exercise actual IMEX conversion and physical-state entry points for every supported family.
    SUBROUTINE test_state_conversions()
        REAL(wp) :: t,b,rc,rho_c

        CALL setup_conversion_material(.FALSE.,0)
        CALL load_profile_table('biagioli.nc',table,'lava','stationary thermal interface with ground',                 &
            2,no_keys,no_values)
        CALL check_state_conversion([1.23_wp,4.2_wp,-5.7_wp,1234.56_wp],[0.2_wp,0.3_wp],[REAL(wp) ::],.TRUE.)
        CALL check_state_conversion([0.0014321_wp,0.0_wp,0.0_wp,1234.56_wp],[0.2_wp,0.3_wp],[REAL(wp) ::],.TRUE.)
        CALL check_uniform_conversion(0.0005_wp,1234.56_wp,[0.2_wp,0.3_wp],[REAL(wp) ::])

        CALL setup_conversion_material(.TRUE.,0)
        CALL load_profile_table('cerminara.nc',table,'gas_uniform_composition','prescribed no-slip velocity shape',    &
            2,no_keys,no_values)
        b=0.99883_wp
        rho_c=(1.0_wp-b)*0.5_wp/SUM([0.3_wp,0.2_wp]/rho_s)
        t=pres/(sp_gas_const_a*rho_c)
        CALL check_state_conversion([1.23_wp,-7.12_wp,9.3_wp,t],[0.3_wp,0.2_wp],[REAL(wp) ::],.TRUE.)
        CALL check_state_conversion([1.23_wp,0.0_wp,0.0_wp,t],[0.3_wp,0.2_wp],[REAL(wp) ::],.TRUE.)
        CALL check_state_conversion([1.23_wp,2.0_wp,-3.0_wp,t],[0.0_wp,0.0_wp],[REAL(wp) ::],.FALSE.)

        ! A gas-mixture closure uses the aggregate carrier density and one
        ! shared volume profile but retains every gas inventory and heat capacity.
        CALL setup_conversion_material(.TRUE.,1)
        rc=(0.33_wp*sp_gas_const_a+0.17_wp*sp_gas_const_g(1))/0.5_wp
        t=pres/(rc*rho_c)
        CALL check_state_conversion([1.23_wp,-7.12_wp,9.3_wp,t],[0.3_wp,0.2_wp],[0.17_wp],.TRUE.)
        CALL check_state_conversion([1.23_wp,0.0_wp,0.0_wp,t],[0.3_wp,0.2_wp],[0.17_wp],.TRUE.)
        CALL check_carrier_partition(t)

        CALL setup_conversion_material(.TRUE.,0)
        CALL load_profile_table('keim.nc',table,'air','fixed rough bed',2,keys,expected)
        CALL check_state_conversion([0.64123_wp,12.0_wp,-12.49_wp,455.123_wp],                                         &
            [0.01_wp,0.02_wp],[REAL(wp) ::],.TRUE.)
        CALL check_state_conversion([0.68731_wp,-12.0_wp,12.49_wp,455.123_wp],                                         &
            [0.01_wp,0.02_wp],[REAL(wp) ::],.TRUE.)
        CALL check_uniform_conversion(0.3_wp,455.123_wp,[0.01_wp,0.02_wp],[REAL(wp) ::])
        CALL check_invalid_conversion()
        WRITE(*,*) 'PASS: IMEX REAL/COMPLEX state conversion, corrected Cartesian flux and PCCU regressions'

    END SUBROUTINE test_state_conversions

    !> @brief Verify binary and ternary Keim tables against direct physical moments and IMEX conversions.
    SUBROUTINE test_mixed_keim()
        TYPE(mass_exchange_config_type) :: config
        CHARACTER(32), PARAMETER :: files(4)=[CHARACTER(32) :: 'keim_h2o.nc','keim_co2.nc',                            &
            'keim_ternary.nc','keim_constant.nc']
        REAL(wp) :: x(5),rho(5),y(2),bulk(4),solid(4,2),ends(4),factors(2,2)
        REAL(wp) :: ref_bulk(4),ref_solid(4,2),ref_ends(4),ref_factors(2,2),rc,nu,ws,omega,h,u,t
        INTEGER :: mode,ng,n,k,i
        LOGICAL :: ok

        config%deposition%collective_settling_flag=.FALSE.
        DO mode=1,4
            ng=MERGE(1,2,mode<=2)
            n=ng+3
            CALL setup_conversion_material(.TRUE.,ng)
            sutherland_flag=mode/=4
            muRef_Suth=1.716E-5_wp
            Tref_Suth=273.15_wp
            S_mu=110.4_wp
            kin_visc_c=1.48E-5_wp

            SELECT CASE (mode)
            CASE (1)
                sp_gas_const_g=[461.52_wp]
                sp_heat_g=[1850.0_wp]
                gas_viscosity_model=[CHARACTER(16) :: 'H2O']
            CASE (2)
                sp_gas_const_g=[188.92_wp]
                sp_heat_g=[850.0_wp]
                gas_viscosity_model=[CHARACTER(16) :: 'CO2']
            CASE DEFAULT
                sp_gas_const_g=[461.52_wp,188.92_wp]
                sp_heat_g=[1850.0_wp,850.0_wp]
                gas_viscosity_model=[CHARACTER(16) :: 'H2O','CO2']
            END SELECT

            IF (sutherland_flag) THEN
                CALL load_profile_table(TRIM(files(mode)),table,'gas_mixture','fixed rough bed',2,keys,expected,       &
                    sp_gas_const_g,gas_viscosity_model)
            ELSE
                CALL load_profile_table(TRIM(files(mode)),table,'gas_mixture','fixed rough bed',2,                     &
                    [CHARACTER(32) :: keys(:4),'kin_visc_c',keys(8:)],                                                 &
                    [expected(:3),0.0_wp,kin_visc_c,expected(8:)],sp_gas_const_g)
            END IF

            DO k=0,4
                y=0.0_wp
                SELECT CASE (k)
                CASE (1)
                    y(1)=1.0_wp
                CASE (2)
                    y(ng)=1.0_wp
                CASE (3)
                    y(:ng)=1.0E-12_wp
                CASE (4)
                    y=[0.1731_wp,0.2681_wp]
                    IF (ng==1) y(2)=0.0_wp
                END SELECT
                h=0.64123_wp+0.009_wp*k
                u=17.321_wp
                t=455.123_wp
                x(:2)=[0.01_wp,0.02_wp]
                x(3:n-1)=0.97_wp*y(:ng)
                x(n)=0.97_wp*(1.0_wp-SUM(y(:ng)))
                rho(:2)=rho_s
                rho(3:n-1)=pres/(sp_gas_const_g*t)
                rho(n)=pres/(sp_gas_const_a*t)
                rc=SUM(x(3:n))/SUM(x(3:n)/rho(3:n))
                nu=carrier_kinematic_viscosity(t,rc,SUM(x(3:n)),x(3:n-1))

                DO i=1,2
                    ws=settling_velocity(config,diam_s(i),rho_s(i),rc,1.0_wp/nu)
                    CALL keim_moments(h,ws/u,0.1_wp,0.01_wp,0.4_wp,1.0_wp,32,1.0E-8_wp,                                &
                        ref_bulk,ref_ends,ref_solid(:,i),ref_factors(:,i))
                END DO
                omega=thin_layer_weight(h,0.6_wp,1.1_wp)
                CALL blend_profile_moments(omega,ref_bulk,ref_solid)
                ref_ends=blend_boundary_factor(omega,ref_ends)
                ref_factors=blend_boundary_factor(omega,ref_factors)
                CALL evaluate_profile(table,h,u,t,x(:n),rho(:n),bulk,solid,ok,ends,factors)
                IF (.NOT.ok) ERROR STOP 'mixed Keim reference rejected'
                IF (MAXVAL(ABS(bulk-ref_bulk)/MAX(1.0_wp,ABS(ref_bulk)))>0.004_wp) ERROR STOP 'mixed bulk moment'
                IF (MAXVAL(ABS(solid-ref_solid)/MAX(1.0_wp,ABS(ref_solid)))>0.004_wp) ERROR STOP 'mixed solid moment'
                IF (MAXVAL(ABS(ends-ref_ends)/MAX(1.0_wp,ABS(ref_ends)))>0.004_wp) ERROR STOP 'mixed bulk endpoint'
                IF (MAXVAL(ABS(factors-ref_factors)/MAX(1.0_wp,ABS(ref_factors)))>0.004_wp)                            &
                    ERROR STOP 'mixed solid factor'
            END DO

            ! Interior composition and temperature exercise all Cartesian complex-step directions.
            y=[0.1731_wp,0.2681_wp]
            CALL check_state_conversion([0.68731_wp,12.0_wp,-12.49_wp,455.123_wp],                                     &
                [0.01_wp,0.02_wp],0.97_wp*y(:ng),.TRUE.)
            CALL check_uniform_conversion(0.3_wp,455.123_wp,[0.01_wp,0.02_wp],0.97_wp*y(:ng))
        END DO

        WRITE(*,*) 'PASS: mixed Keim moments, pure and trace gas limits, Cartesian REAL/COMPLEX inverse'
    END SUBROUTINE test_mixed_keim

    !> @brief Compare production Cartesian conversions and physical state against the scalar table map.
    !> @param[in] primitives Thickness, Cartesian velocities and geometrical temperature.
    !> @param[in] xs Integrated solid fractions.
    !> @param[in] xg Integrated additional-gas fractions.
    !> @param[in] derivatives Check complex steps and independent centered finite differences.
    SUBROUTINE check_state_conversion(primitives,xs,xg,derivatives)
        REAL(wp), INTENT(IN) :: primitives(4),xs(:),xg(:)
        LOGICAL, INTENT(IN) :: derivatives
        REAL(wp) :: qp(n_vars),q(n_vars),recovered(n_vars),qplus(n_vars),qminus(n_vars),dir(n_vars)
        REAL(wp) :: x(n_solid+n_add_gas+1),rho(SIZE(x)),cp(SIZE(x)),mapped(SIZE(x)+3),bulk(4),solid(4,n_solid)
        REAL(wp) :: speed,t,pdyn,fd(n_vars),scale(n_vars)
        REAL(wp) :: coefficients(n_vars),qfull(n_vars),cplus(n_vars),cminus(n_vars),fplus(n_vars),fminus(n_vars)
        REAL(wp) :: scalar_flux(SIZE(x)+3),expected(n_vars),actual(n_vars),normal
        INTEGER :: axis
        COMPLEX(wp) :: cq(n_vars),cqp(n_vars),cback(n_vars),ct,cc(n_vars),cf(n_vars)
        TYPE(physical_state_real) :: physical
        TYPE(physical_state_complex) :: cphysical
        REAL(wp), PARAMETER :: step=1.0E-30_wp,delta=1.0E-6_wp
        INTEGER :: j,n
        LOGICAL :: ok

        qp=0.0_wp
        qp(:4)=primitives
        qp(idx_solid_first:idx_solid_last)=xs
        qp(idx_add_gas_first:idx_add_gas_last)=xg
        qp(idx_stoch)=0.37_wp
        qp(idx_pore)=0.1_wp
        n=SIZE(x)
        x=[xs,xg,1.0_wp-(SUM(xs)+SUM(xg))]
        rho(:n_solid)=rho_s
        cp(:n_solid)=sp_heat_s

        IF (gas_flag) THEN
            rho(n_solid+1:n-1)=pres/(sp_gas_const_g*qp(idx_T))
            cp(n_solid+1:n-1)=sp_heat_g
            rho(n)=pres/(sp_gas_const_a*qp(idx_T))
            cp(n)=sp_heat_a
        ELSE
            rho(n)=rho_l
            cp(n)=sp_heat_l
        END IF

        speed=HYPOT(qp(idx_u),qp(idx_v))
        CALL evaluate_profile(table,qp(idx_h),speed,qp(idx_T),x,rho,bulk,solid,ok,conservative_only=.TRUE.)
        IF (.NOT.ok) ERROR STOP 'invalid conversion reference state'
        CALL assemble_moments(qp(idx_h),speed,qp(idx_T),x,rho,cp,bulk,solid,mapped)
        CALL primitive_to_conservative(qp,q,ok,profile=table)
        IF (.NOT.ok) ERROR STOP 'profile encode rejected'
        CALL require_close(q(1),mapped(1),1.0E-12_wp)
        CALL require_close(HYPOT(q(2),q(3)),mapped(2),1.0E-12_wp)
        CALL require_close(q(4),mapped(3),1.0E-12_wp)
        IF (MAXVAL(ABS(q(5:idx_add_gas_last)-mapped(4:n+2)))>1.0E-12_wp*MAX(1.0_wp,q(1)))                              &
            ERROR STOP 'profile constituent inventory mismatch'

        ! Independently assemble scalar directional fluxes; the production
        ! coefficient path must recover them without changing the conservative map.
        CALL primitive_to_conservative(qp,qfull,ok,profile=table,coefficients=coefficients)
        IF (.NOT.ok .OR. ANY(qfull/=q)) ERROR STOP 'full moment path changed conservative state'
        CALL evaluate_profile(table,qp(idx_h),speed,qp(idx_T),x,rho,bulk,solid,ok)
        IF (.NOT.ok) ERROR STOP 'full profile reference rejected'
        CALL assemble_moments(qp(idx_h),speed,qp(idx_T),x,rho,cp,bulk,solid,mapped,scalar_flux)

        DO axis=1,2
            normal=qp(idx_u+axis-1)
            expected=0.0_wp

            IF (speed>0.0_wp) THEN
                expected(1)=scalar_flux(1)*(normal/speed)
                expected(2:3)=scalar_flux(2)*(normal/speed)*(qp(2:3)/speed)
                expected(4)=scalar_flux(3)*(normal/speed)
                expected(5:idx_add_gas_last)=scalar_flux(4:n+2)*(normal/speed)
                expected(idx_stoch)=expected(1)*qp(idx_stoch)
                expected(idx_pore)=expected(1)*qp(idx_pore)
            END IF

            CALL eval_inertial_flux(q,qp,axis,actual,coefficients)
            IF (MAXVAL(ABS(actual-expected)/MAX(1.0_wp,ABS(expected)))>1.0E-12_wp)                                     &
                ERROR STOP 'corrected Cartesian flux disagrees with moment integral'
            CALL require_close(actual(1),q(idx_u+axis-1),1.0E-12_wp)
        END DO

        ! Prescribe the two mass-weighted velocity components from independent moments.
        ! Recover geometric velocity while leaving every scalar primitive exactly fixed.
        recovered=qp
        recovered(idx_u:idx_v)=q(2:3)/q(1)
        CALL favre_to_geometric_velocity(recovered,table,ok)
        IF (.NOT.ok) ERROR STOP 'Favre boundary velocity conversion rejected'
        IF (MAXVAL(ABS(recovered(idx_u:idx_v)-qp(idx_u:idx_v))/MAX(1.0_wp,ABS(qp(idx_u:idx_v))))>1.0E-8_wp)            &
            ERROR STOP 'Favre boundary velocity round trip mismatch'
        IF (recovered(idx_h)/=qp(idx_h) .OR. ANY(recovered(idx_T:)/=qp(idx_T:)))                                       &
            ERROR STOP 'Favre conversion changed prescribed scalar primitives'

        CALL check_profile_pccu(qp,q,coefficients)
        CALL check_profile_waves(qp,q,coefficients)

        CALL conservative_to_primitive(q,recovered,ok,pdyn,table)
        IF (.NOT.ok) ERROR STOP 'profile inverse rejected'
        scale=MAX(1.0_wp,ABS(qp))
        IF (MAXVAL(ABS(recovered-qp)/scale)>1.0E-8_wp) ERROR STOP 'Cartesian inverse mismatch'
        CALL require_close(pdyn,0.5_wp*q(1)/qp(idx_h)*speed**2,1.0E-8_wp)
        CALL initialize_physical_state_real(physical)
        CALL build_physical_state_from_q(q,physical,accepted=ok,profile=table)
        IF (.NOT.ok) ERROR STOP 'profile physical state rejected'
        IF (MAXVAL(ABS([physical%h,physical%u,physical%v,physical%T]-qp(:4))/scale(:4))>1.0E-8_wp)                     &
            ERROR STOP 'physical state disagrees with inverse'
        CALL evaluate_temperature_from_q(q,t,ok,profile=table)
        IF (.NOT.ok) ERROR STOP 'profile temperature rejected'
        CALL require_close(t,qp(idx_T),1.0E-8_wp)

        IF (.NOT.derivatives) RETURN
        CALL initialize_physical_state_complex(cphysical)

        DO j=1,n_vars
            dir=0.0_wp
            dir(j)=MAX(ABS(qp(j)),0.01_wp)
            cqp=CMPLX(qp,step*dir,wp)
            CALL primitive_to_conservative(cqp,cq,ok,profile=table,coefficients=cc)
            IF (.NOT.ok) ERROR STOP 'complex Cartesian encode rejected'
            CALL primitive_to_conservative(qp+delta*dir,qplus,ok,profile=table,coefficients=cplus)
            IF (.NOT.ok) ERROR STOP 'positive finite-difference state rejected'
            CALL primitive_to_conservative(qp-delta*dir,qminus,ok,profile=table,coefficients=cminus)
            IF (.NOT.ok) ERROR STOP 'negative finite-difference state rejected'
            fd=(qplus-qminus)/(2.0_wp*delta)
            IF (MAXVAL(ABS(AIMAG(cq)/step-fd)/MAX(1.0_wp,ABS(q),ABS(fd)))>1.0E-6_wp)                                   &
                ERROR STOP 'Cartesian complex-step derivative mismatch'
            DO axis=1,2
                cf=(cqp(idx_u+axis-1)*cc)*cq
                fplus=((qp(idx_u+axis-1)+delta*dir(idx_u+axis-1))*cplus)*qplus
                fminus=((qp(idx_u+axis-1)-delta*dir(idx_u+axis-1))*cminus)*qminus
                fd=(fplus-fminus)/(2.0_wp*delta)
                IF (MAXVAL(ABS(AIMAG(cf)/step-fd)/MAX(1.0_wp,ABS(REAL(cf,wp)),ABS(fd)))>1.0E-6_wp)                     &
                    ERROR STOP 'Cartesian advective complex-step derivative mismatch'
            END DO

            CALL conservative_to_primitive(cq,cback,ok,profile=table)
            IF (.NOT.ok) THEN
                WRITE(*,*) 'Rejected complex Cartesian inverse at state/direction ',qp,j
                ERROR STOP 'complex Cartesian inverse rejected'
            END IF

            IF (MAXVAL(ABS(REAL(cback,wp)-qp)/scale)>1.0E-8_wp .OR.                                                    &
                MAXVAL(ABS(AIMAG(cback)/step-dir)/scale)>1.0E-7_wp) ERROR STOP 'complex Cartesian inverse mismatch'
            CALL build_physical_state_from_q(cq,cphysical,accepted=ok,profile=table)
            IF (.NOT.ok) ERROR STOP 'complex physical state rejected'
            IF (MAXVAL(ABS(AIMAG([cphysical%h,cphysical%u,cphysical%v,cphysical%T])/step-dir(:4))/scale(:4))           &
                >1.0E-7_wp) ERROR STOP 'complex physical state derivative mismatch'
            CALL evaluate_temperature_from_q(cq,ct,ok,profile=table)
            IF (.NOT.ok) ERROR STOP 'complex profile temperature rejected'
            IF (ABS(AIMAG(ct)/step-dir(idx_T))>1.0E-7_wp*scale(idx_T)) ERROR STOP 'complex temperature mismatch'
        END DO

    END SUBROUTINE check_state_conversion

    !> @brief Compare production factored PCCU with the general central-upwind flux.
    !> @param[in] qp Left canonical primitive trace.
    !> @param[in] q Left integrated conservative trace.
    !> @param[in] coefficients Left advective correction vector.
    SUBROUTINE check_profile_pccu(qp,q,coefficients)
        REAL(wp), INTENT(IN) :: qp(n_vars),q(n_vars),coefficients(n_vars)
        REAL(wp) :: qr(n_vars),pr(n_vars),cr(n_vars),fleft(n_vars),fright(n_vars),flux(n_vars),reference(n_vars)
        REAL(wp) :: path(n_vars),left(n_vars),right(n_vars),am,ap,ul,ur
        INTEGER :: axis,k,side
        LOGICAL :: ok

        ! Reflect the direction and vary the thickness, keeping admissible speed
        ! and composition. Also exercise a wet/dry pair with a zero conservative trace.
        DO side=1,2
            pr=qp
            pr(idx_h)=0.99_wp*qp(idx_h)
            pr(idx_u:idx_v)=-qp(idx_u:idx_v)
            IF (side==2) pr(idx_h)=0.0_wp
            CALL primitive_to_conservative(pr,qr,ok,profile=table,coefficients=cr)
            IF (.NOT.ok) ERROR STOP 'right PCCU profile trace rejected'

            DO axis=1,2
                CALL eval_inertial_flux(q,qp,axis,fleft,coefficients)
                CALL eval_inertial_flux(qr,pr,axis,fright,cr)
                ul=qp(idx_u+axis-1)
                ur=pr(idx_u+axis-1)
                IF (side==2) ur=0.0_wp

                DO k=1,4
                    am=-25.0_wp
                    ap=30.0_wp
                    IF (k==2 .OR. k==4) am=0.0_wp
                    IF (k==3 .OR. k==4) ap=0.0_wp
                    CALL eval_pccu_advective_flux(am,ap,ul,ur,q,qr,fleft,fright,flux,coefficients,cr)
                    CALL eval_central_upwind_flux(am,ap,fleft,fright,q,qr,reference)
                    IF (MAXVAL(ABS(flux-reference)/MAX(1.0_wp,ABS(reference)))>1.0E-12_wp)                             &
                        ERROR STOP 'factored profile PCCU disagrees with uncorrected conservative jump'
                    IF (k==2 .AND. ANY(flux/=fleft)) ERROR STOP 'profile left upwind limit'
                    IF (k==3 .AND. ANY(flux/=fright)) ERROR STOP 'profile right upwind limit'
                    path=0.0_wp
                    path(idx_u+axis-1)=7.0_wp
                    CALL eval_oriented_pccu_pair(flux,path,am,ap,left,right)
                    IF (k/=4) THEN
                        IF (MAXVAL(ABS(right-left-path)/MAX(1.0_wp,ABS(left),ABS(right)))>1.0E-12_wp)                  &
                            ERROR STOP 'profile oriented path identity'
                    END IF
                END DO
            END DO
        END DO

    END SUBROUTINE check_profile_pccu

    !> @brief Check both reduced eigenvalues against the characteristic polynomial of the 2x2 matrix.
    !> @param[in] qp Admissible canonical reconstructed primitive trace.
    !> @param[in] q Integrated conservative trace from the same moment evaluation.
    !> @param[in] coefficients Equation-ordered advective corrections.
    SUBROUTINE check_profile_waves(qp,q,coefficients)
        REAL(wp), INTENT(IN) :: qp(n_vars),q(n_vars),coefficients(n_vars)
        REAL(wp) :: density,redgrav,cm,cp,velocity,beta,v,metric,lo,hi,gamma
        REAL(wp) :: a21,a22,eigenvalue,residual,scale,expected_lo,expected_hi
        INTEGER :: axis,root
        LOGICAL :: accepted

        density=q(1)/qp(idx_h)
        redgrav=(density-rho_a_amb)/density*grav
        cm=coefficients(1)
        cp=coefficients(2)
        metric=0.83_wp

        DO axis=1,2
            velocity=qp(idx_u+axis-1)
            ! The L2 pressure clamp is an existing closure. It allows dilute
            ! buoyant test states to exercise the real reduced wave pair.
            CALL eval_local_speeds_direction(qp,metric,idx_u+axis-1,lo,hi,gamma,                                       &
                [cm,cp],density,clamp_buoyant_pressure=.TRUE.)
            CALL eval_reduced_profile_speeds(qp(idx_h),velocity,metric,MAX(0.0_wp,redgrav),cm,cp,                      &
                expected_lo,expected_hi,accepted)
            IF (.NOT.accepted) ERROR STOP 'admissible reduced profile waves rejected'
            CALL require_close(lo,expected_lo,1.0E-12_wp)
            CALL require_close(hi,expected_hi,1.0E-12_wp)
            IF (cm/=1.0_wp .OR. cp/=1.0_wp)                                                                            &
                CALL require_close(gamma,density*MAX(0.0_wp,redgrav),1.0E-12_wp)
            beta=cp/cm
            v=cm*velocity
            a21=metric*MAX(0.0_wp,redgrav)*qp(idx_h)-beta*v*v
            a22=2.0_wp*beta*v

            ! The trace and the characteristic polynomial fix both roots,
            ! even when they coincide or the normal momentum is zero.
            CALL require_close(lo+hi,a22,1.0E-12_wp)
            DO root=1,2
                eigenvalue=lo
                IF (root==2) eigenvalue=hi
                residual=eigenvalue*(eigenvalue-a22)-a21
                scale=MAX(1.0_wp,eigenvalue**2,ABS(a21),ABS(a22*eigenvalue))
                IF (ABS(residual)>1.0E-12_wp*scale) ERROR STOP 'reduced wave eigenvalue residual'
            END DO
        END DO

    END SUBROUTINE check_profile_waves

    !> @brief Check the reduced-wave admissibility rules independently of table interpolation.
    SUBROUTINE test_reduced_wave_limits()
        REAL(wp) :: lo,hi
        LOGICAL :: accepted

        CALL eval_reduced_profile_speeds(2.0_wp,3.0_wp,0.5_wp,8.0_wp,1.0_wp,1.0_wp,lo,hi,accepted)
        IF (.NOT.accepted) ERROR STOP 'uniform reduced wave rejected'
        CALL require_close(lo,3.0_wp-SQRT(8.0_wp),1.0E-14_wp)
        CALL require_close(hi,3.0_wp+SQRT(8.0_wp),1.0E-14_wp)
        CALL eval_reduced_profile_speeds(1.0_wp,0.0_wp,1.0_wp,-1.0_wp,1.0_wp,1.2_wp,lo,hi,accepted)
        IF (accepted) ERROR STOP 'non-real reduced wave accepted'
        CALL eval_reduced_profile_speeds(1.0_wp,10.0_wp,1.0_wp,-1.0_wp,1.0_wp,1.2_wp,lo,hi,accepted)
        IF (.NOT.accepted) ERROR STOP 'real reduced wave with negative gravity rejected'
        CALL eval_reduced_profile_speeds(1.0_wp,1.0_wp,1.0_wp,9.81_wp,1.2_wp,1.0_wp,lo,hi,accepted)
        IF (accepted) ERROR STOP 'inconsistent mass and momentum moments accepted'
        CALL eval_reduced_profile_speeds(1.0_wp,0.0_wp,1.0_wp,0.0_wp,1.0_wp,1.2_wp,lo,hi,accepted)
        IF (.NOT.accepted .OR. lo/=0.0_wp .OR. hi/=0.0_wp) ERROR STOP 'zero reduced wave rejected'
        WRITE(*,*) 'PASS: reduced profile eigenvalues and real-wave admissibility'

    END SUBROUTINE test_reduced_wave_limits

    !> @brief Verify exact uniform-path preservation below the table threshold, including dry states.
    !> @param[in] h Positive thickness below the profile threshold.
    !> @param[in] t Geometrical temperature.
    !> @param[in] xs Integrated solid fractions.
    !> @param[in] xg Integrated additional gas fractions.
    SUBROUTINE check_uniform_conversion(h,t,xs,xg)
        REAL(wp), INTENT(IN) :: h,t,xs(:),xg(:)
        REAL(wp) :: qp(n_vars),q(n_vars),with_table(n_vars),back(n_vars),reference(n_vars)
        REAL(wp) :: coefficients(n_vars),f1(n_vars),f2(n_vars)
        REAL(wp) :: lo,hi,reflo,refhi,gamma,refgamma
        LOGICAL :: ok

        qp=0.0_wp
        qp(:4)=[h,3.0_wp,-4.0_wp,t]
        qp(idx_solid_first:idx_solid_last)=xs
        qp(idx_add_gas_first:idx_add_gas_last)=xg
        CALL primitive_to_conservative(qp,q,ok)
        IF (.NOT.ok) ERROR STOP 'uniform reference rejected'
        CALL primitive_to_conservative(qp,with_table,ok,profile=table,coefficients=coefficients)
        IF (.NOT.ok .OR. ANY(q/=with_table) .OR. ANY(coefficients/=1.0_wp)) ERROR STOP 'uniform encoding changed'
        CALL eval_inertial_flux(q,qp,1,f1)
        CALL eval_inertial_flux(with_table,qp,1,f2,coefficients)
        IF (ANY(f1/=f2)) ERROR STOP 'uniform physical flux changed'
        CALL eval_local_speeds_direction(qp,1.0_wp,idx_u,reflo,refhi,refgamma)
        CALL eval_local_speeds_direction(qp,1.0_wp,idx_u,lo,hi,gamma,coefficients(1:2),q(1)/h)
        IF (lo/=reflo .OR. hi/=refhi .OR. gamma/=refgamma) ERROR STOP 'uniform wave arithmetic changed'
        CALL conservative_to_primitive(q,reference,ok)
        IF (.NOT.ok) ERROR STOP 'uniform reference inverse rejected'
        CALL conservative_to_primitive(q,back,ok,profile=table)
        IF (.NOT.ok .OR. ANY(back/=reference)) ERROR STOP 'uniform decoding changed'
        qp(idx_h)=0.0_wp
        CALL primitive_to_conservative(qp,q,ok,profile=table,coefficients=coefficients)
        IF (.NOT.ok .OR. ANY(q/=0.0_wp) .OR. ANY(coefficients/=1.0_wp)) ERROR STOP 'dry encoding changed'
        qp(idx_u:idx_v)=0.0_wp
        CALL eval_local_speeds_direction(qp,1.0_wp,idx_u,lo,hi,gamma,coefficients(1:2),0.0_wp)
        IF (lo/=0.0_wp .OR. hi/=0.0_wp .OR. gamma/=0.0_wp) ERROR STOP 'dry profile waves changed'
        CALL conservative_to_primitive(q,back,ok,profile=table)
        IF (.NOT.ok .OR. back(idx_T)/=T_ambient .OR. ANY(back(:3)/=0.0_wp)) ERROR STOP 'dry decoding changed'

    END SUBROUTINE check_uniform_conversion

    !> @brief Compare separated gas constituents with an independently aggregated carrier.
    !> @param[in] t Temperature at the tested mixture state.
    SUBROUTINE check_carrier_partition(t)
        REAL(wp), INTENT(IN) :: t
        REAL(wp) :: x(4),rho(4),cp(4),xa(3),ra(3),ca(3)
        REAL(wp) :: bulk(4),solid(4,2),qa(6),q(7),fa(6),flux(7),ends(4),factors(2,2),alpha(4),aa(3)
        LOGICAL :: ok

        x=[0.3_wp,0.2_wp,0.17_wp,0.33_wp]
        rho=[rho_s,pres/(sp_gas_const_g(1)*t),pres/(sp_gas_const_a*t)]
        cp=[sp_heat_s,sp_heat_g,sp_heat_a]
        xa=[x(:2),SUM(x(3:))]
        ra=[rho(:2),xa(3)/SUM(x(3:)/rho(3:))]
        ca=[cp(:2),SUM(x(3:)*cp(3:))/xa(3)]
        CALL evaluate_profile(table,1.23_wp,12.12_wp,t,x,rho,bulk,solid,ok,ends,factors)
        IF (.NOT.ok) ERROR STOP 'separated gas profile rejected'
        CALL assemble_moments(1.23_wp,12.12_wp,t,x,rho,cp,bulk,solid,q,flux)
        CALL boundary_volume_fractions(x,rho,factors(1,:),alpha)
        CALL evaluate_profile(table,1.23_wp,12.12_wp,t,xa,ra,bulk,solid,ok,ends,factors)
        IF (.NOT.ok) ERROR STOP 'aggregate gas profile rejected'
        CALL assemble_moments(1.23_wp,12.12_wp,t,xa,ra,ca,bulk,solid,qa,fa)
        CALL boundary_volume_fractions(xa,ra,factors(1,:),aa)
        IF (MAXVAL(ABS(q(:5)-qa(:5))/MAX(1.0_wp,ABS(qa(:5))))>1.0E-12_wp) ERROR STOP 'aggregate conservative mismatch'
        IF (MAXVAL(ABS(flux(:5)-fa(:5))/MAX(1.0_wp,ABS(fa(:5))))>1.0E-12_wp) ERROR STOP 'aggregate flux mismatch'
        CALL require_close(SUM(q(6:)),qa(6),1.0E-12_wp)
        CALL require_close(SUM(flux(6:)),fa(6),1.0E-12_wp)
        CALL require_close(flux(6)/flux(7),x(3)/x(4),1.0E-12_wp)
        CALL require_close(SUM(alpha(3:)),aa(3),1.0E-12_wp)
        CALL require_close(alpha(3)/alpha(4),(x(3)/rho(3))/(x(4)/rho(4)),1.0E-12_wp)

    END SUBROUTINE check_carrier_partition

    !> @brief Reject unsupported wet zero-speed Keim states rather than substituting uniform profiles.
    SUBROUTINE check_invalid_conversion()
        REAL(wp) :: qp(n_vars),q(n_vars),back(n_vars)
        LOGICAL :: ok

        qp=0.0_wp
        qp(:4)=[0.68731_wp,0.0_wp,0.0_wp,455.123_wp]
        qp(idx_solid_first:idx_solid_last)=[0.01_wp,0.02_wp]
        CALL primitive_to_conservative(qp,q,ok,profile=table)
        IF (ok) ERROR STOP 'inadmissible nonuniform zero speed accepted'
        CALL primitive_to_conservative(qp,q,ok)
        IF (.NOT.ok) ERROR STOP 'uniform invalid-case fixture rejected'
        CALL conservative_to_primitive(q,back,ok,profile=table)
        IF (ok) ERROR STOP 'inadmissible nonuniform zero momentum accepted'

    END SUBROUTINE check_invalid_conversion

    !> @brief Verify interpolation ranks zero through three and inclusive interval search.
    SUBROUTINE test_interpolation()
        REAL(wp) :: data(2,2,2),point(3),w(3),v
        REAL(wp), PARAMETER :: nodes(3)=[0.0_wp,0.3_wp,2.0_wp]
        INTEGER :: i,j,k,lo(3),rank
        LOGICAL :: ok

        CALL locate_interval(nodes,0.3_wp,i,v,ok)
        IF (.NOT.ok .OR. i/=2 .OR. v/=0.0_wp) ERROR STOP 'interior-node interval'
        CALL locate_interval(nodes,2.0_wp,i,v,ok)
        IF (.NOT.ok .OR. i/=2 .OR. v/=1.0_wp) ERROR STOP 'upper endpoint'
        CALL locate_interval(nodes,-1.0_wp,i,v,ok)
        IF (ok) ERROR STOP 'extrapolation accepted'
        lo=1
        w=[0.2_wp,0.6_wp,0.7_wp]

        DO rank=0,3
            DO k=1,2
                DO j=1,2
                    DO i=1,2
                        point=REAL([i-1,j-1,k-1],wp)
                        IF (rank<3) point(rank+1:)=0.0_wp
                        data(i,j,k)=2.0_wp+PRODUCT(1.0_wp+point)+SUM(point)
                    END DO
                END DO
            END DO

            point=w
            IF (rank<3) point(rank+1:)=0.0_wp
            v=2.0_wp+PRODUCT(1.0_wp+point)+SUM(point)
            CALL require_close(interpolate_tensor(data,rank,lo,w),v,1.0E-14_wp)
        END DO

        WRITE(*,*) 'PASS: nonuniform intervals and mixed-rank interpolation'

    END SUBROUTINE test_interpolation

    !> @brief Verify uniform conservative quantities and exact zero-speed fluxes.
    SUBROUTINE test_uniform()
        REAL(wp) :: bulk(4),solid(4,2),ends(4),factors(2,2),q(6),flux(6),rho(3),cp(3),x(3)
        LOGICAL :: ok

        CALL load_profile_table('uniform.nc',table,'liquid','',2,no_keys,no_values)
        x=[0.0_wp,0.25_wp,0.75_wp]
        rho=[1500.0_wp,2500.0_wp,1000.0_wp]
        cp=[800.0_wp,900.0_wp,4200.0_wp]
        CALL evaluate_profile(table,1000.0_wp,0.0_wp,300.0_wp,x,rho,bulk,solid,ok,ends,factors)
        IF (.NOT.ok) ERROR STOP 'uniform profile rejected'
        IF (ANY(bulk/=1.0_wp) .OR. ANY(solid/=1.0_wp)) ERROR STOP 'nonunit uniform moments'
        IF (ANY(ends/=1.0_wp) .OR. ANY(factors/=1.0_wp)) ERROR STOP 'nonunit uniform boundaries'
        CALL assemble_moments(1000.0_wp,0.0_wp,300.0_wp,x,rho,cp,bulk,solid,q,flux)
        IF (q(2)/=0.0_wp .OR. ANY(flux/=0.0_wp)) ERROR STOP 'uniform zero-speed flux'
        CALL require_close(q(1),1000.0_wp/SUM(x/rho),1.0E-14_wp)
        CALL require_close(q(3),q(1)*300.0_wp*SUM(x*cp),1.0E-14_wp)
        IF (ANY(q(4:)/=q(1)*x)) ERROR STOP 'uniform inventory closure'
        CALL evaluate_profile(table,1000.0_wp,0.0_wp,300.0_wp,x,rho,bulk,solid,ok,conservative_only=.TRUE.)
        IF (.NOT.ok .OR. ANY(bulk(1:4:2)/=1.0_wp)) ERROR STOP 'selective uniform moments'
        IF (ANY(bulk(2:4:2)/=0.0_wp) .OR. ANY(solid(2:4:2,:)/=0.0_wp)) ERROR STOP 'selective uniform rows'
        CALL assemble_moments(1000.0_wp,0.0_wp,300.0_wp,x,rho,cp,bulk,solid,flux)
        IF (ANY(flux/=q)) ERROR STOP 'selective uniform conservative state'
        CALL check_inverse([1000.0_wp,0.0_wp,300.0_wp],x,rho,cp,q)
        WRITE(*,*) 'PASS: exact uniform runtime closure'

    END SUBROUTINE test_uniform

    !> @brief Compare lava results with analytic moments through the thin-layer transition.
    SUBROUTINE test_biagioli()
        REAL(wp), PARAMETER :: x(3)=[0.2_wp,0.3_wp,0.5_wp],rho(3)=[2800.0_wp,3000.0_wp,2600.0_wp]
        REAL(wp), PARAMETER :: cp(3)=[900.0_wp,800.0_wp,1100.0_wp],temperature=1234.0_wp
        REAL(wp) :: bulk(4),solid(4,2),ends(4),factors(2,2),h,omega,basal_flux
        INTEGER :: i
        LOGICAL :: ok

        CALL load_profile_table('biagioli.nc',table,'lava','stationary thermal interface with ground',                 &
            2,no_keys,no_values)

        DO i=0,12
            h=0.001_wp*(0.9_wp+0.1_wp*i)
            omega=thin_layer_weight(h,0.001_wp,2.0_wp)
            CALL biagioli_moments(h,temperature,0.0_wp,0.0_wp,300.0_wp,2.0_wp,2.0_wp,2.0_wp,0.83_wp,omega,             &
                bulk,ends,basal_flux,ok)
            IF (.NOT.ok) ERROR STOP 'analytic Biagioli reference rejected'
            solid=SPREAD(bulk,2,2)
            factors=1.0_wp
            CALL compare_state(h,7.0_wp,temperature,x,rho,cp,bulk,solid,ends,factors,0.001_wp)
        END DO

        CALL evaluate_profile(table,0.001_wp,0.0_wp,100.0_wp,x,rho,bulk,solid,ok,ends,factors)
        IF (.NOT.ok .OR. ANY(bulk/=1.0_wp) .OR. ANY(ends/=1.0_wp)) ERROR STOP 'thin uniform bypass failed'
        CALL evaluate_profile(table,0.00101_wp,7.0_wp,100.0_wp,x,rho,bulk,solid,ok)
        IF (ok) ERROR STOP 'temperature extrapolation accepted'
        CALL evaluate_profile(table,501.0_wp,7.0_wp,temperature,x,rho,bulk,solid,ok)
        IF (ok) ERROR STOP 'thickness extrapolation accepted'
        WRITE(*,*) 'PASS: lava moments and smooth thin-layer transition'

    END SUBROUTINE test_biagioli

    !> @brief Verify reduced composition coordinates and the solid-free limit.
    SUBROUTINE test_cerminara()
        REAL(wp) :: x(3),rho(3),cp(3),bulk(4),solid(4,2),ends(4),factors(2,2),b,t
        LOGICAL :: ok

        CALL load_profile_table('cerminara.nc',table,'gas_uniform_composition','prescribed no-slip velocity shape',    &
            2,no_keys,no_values)
        b=0.9988_wp
        x=[0.3_wp,0.2_wp,0.5_wp]
        rho(:2)=[1500.0_wp,2500.0_wp]
        rho(3)=(1.0_wp-b)*SUM(x(:2))/SUM(x(:2)/rho(:2))
        t=101325.0_wp/(287.0_wp*rho(3))
        cp=[800.0_wp,900.0_wp,1000.0_wp]
        CALL cerminara_moments(SUM(x(:2)),b,0.2374_wp,3.6_wp,0.0498_wp,1.74_wp,32,1.0E-8_wp,                           &
            bulk,ends,solid(:,1),factors(:,1))
        solid(:,2)=solid(:,1)
        factors(:,2)=factors(:,1)
        CALL compare_state(1.2_wp,12.0_wp,t,x,rho,cp,bulk,solid,ends,factors,0.002_wp,gas_density=.TRUE.)
        x=[0.0_wp,0.0_wp,1.0_wp]
        CALL evaluate_profile(table,1.2_wp,12.0_wp,t,x,rho,bulk,solid,ok,ends,factors)
        IF (.NOT.ok .OR. ANY(solid/=1.0_wp) .OR. ANY(factors/=1.0_wp)) ERROR STOP 'invalid solid-free limit'
        IF (bulk(2)<=1.0_wp) ERROR STOP 'solid-free velocity profile lost'
        x=[0.5_wp,0.3_wp,0.2_wp]
        CALL evaluate_profile(table,1.2_wp,12.0_wp,t,x,rho,bulk,solid,ok)
        IF (ok) ERROR STOP 'invalid reduced composition accepted'
        WRITE(*,*) 'PASS: reduced composition and solid-free profile'

    END SUBROUTINE test_cerminara

    !> @brief Verify class-dependent lookup and rejection of inadmissible wet states.
    SUBROUTINE test_keim()
        REAL(wp) :: x(3),rho(3),bulk(4),solid(4,2),ends(4),factors(2,2)
        LOGICAL :: ok

        CALL load_profile_table('keim.nc',table,'air','fixed rough bed',2,keys,expected)
        CALL compare_keim(0.6_wp,17.3_wp,455.0_wp,0.6_wp,1.1_wp)
        CALL compare_keim(0.63_wp,17.3_wp,455.0_wp,0.6_wp,1.1_wp)
        CALL compare_keim(0.66_wp,17.3_wp,455.0_wp,0.6_wp,1.1_wp)
        CALL compare_keim(0.69_wp,17.3_wp,455.0_wp,0.6_wp,1.1_wp)
        rho=[1500.0_wp,2500.0_wp,101325.0_wp/(287.0_wp*455.0_wp)]
        x=[0.01_wp,0.02_wp,0.97_wp]
        CALL evaluate_profile(table,0.6_wp,0.0_wp,300.0_wp,x,rho,bulk,solid,ok,ends,factors)
        IF (.NOT.ok .OR. ANY(bulk/=1.0_wp) .OR. ANY(solid/=1.0_wp)) ERROR STOP 'Keim thin uniform bypass'
        CALL evaluate_profile(table,0.61_wp,0.0_wp,455.0_wp,x,rho,bulk,solid,ok)
        IF (ok) ERROR STOP 'zero-speed nonuniform state accepted'
        CALL evaluate_profile(table,0.69_wp,17.3_wp,600.0_wp,x,rho,bulk,solid,ok)
        IF (ok) ERROR STOP 'invalid settling temperature accepted'
        x=[0.49_wp,0.51_wp,0.0_wp]
        CALL evaluate_profile(table,0.69_wp,17.3_wp,455.0_wp,x,rho,bulk,solid,ok)
        IF (ok) ERROR STOP 'invalid coupled basal concentration accepted'
        CALL evaluate_profile(table,0.69_wp,17.3_wp,455.0_wp,x,rho,bulk,solid,ok,conservative_only=.TRUE.)
        IF (ok) ERROR STOP 'selective evaluation bypassed basal domain'
        WRITE(*,*) 'PASS: derived coordinates and coupled basal domain'

    END SUBROUTINE test_keim

    !> @brief Construct a dilute state and compare with directly integrated Keim moments.
    !> @param[in] h Layer thickness [m].
    !> @param[in] u Mean horizontal speed [m/s].
    !> @param[in] t Mean temperature [K].
    !> @param[in] h_min Uniform thickness threshold [m].
    !> @param[in] transition_ratio Full-activation thickness ratio.
    SUBROUTINE compare_keim(h,u,t,h_min,transition_ratio)
        REAL(wp), INTENT(IN) :: h,u,t,h_min,transition_ratio
        TYPE(mass_exchange_config_type) :: config
        REAL(wp) :: rho(3),cp(3),x(3),alpha(3),bulk(4),solid(4,2),ends(4),factors(2,2),ws,omega
        REAL(wp), PARAMETER :: diam(2)=[0.0001_wp,0.0004_wp]
        INTEGER :: i

        grav=9.81_wp
        pres=101325.0_wp
        sp_gas_const_a=287.0_wp
        muRef_Suth=1.716E-5_wp
        Tref_Suth=273.15_wp
        S_mu=110.4_wp
        sutherland_flag=.TRUE.
        config%deposition%collective_settling_flag=.FALSE.
        rho=[1500.0_wp,2500.0_wp,pres/(sp_gas_const_a*t)]
        cp=[800.0_wp,900.0_wp,1000.0_wp]

        DO i=1,2
            ws=settling_velocity(config,diam(i),rho(i),rho(3),                                                         &
                1.0_wp/carrier_kinematic_viscosity(t,rho(3),1.0_wp,[REAL(wp) ::]))
            CALL keim_moments(h,ws/u,0.1_wp,0.01_wp,0.4_wp,1.0_wp,32,1.0E-8_wp,                                        &
                bulk,ends,solid(:,i),factors(:,i))
            alpha(i)=0.001_wp/factors(1,i)
        END DO

        alpha(3)=1.0_wp-SUM(alpha(:2))
        x=rho*alpha
        x=x/SUM(x)
        omega=thin_layer_weight(h,h_min,transition_ratio)
        CALL blend_profile_moments(omega,bulk,solid)
        ends=blend_boundary_factor(omega,ends)
        factors=blend_boundary_factor(omega,factors)
        CALL compare_state(h,u,t,x,rho,cp,bulk,solid,ends,factors,0.003_wp,gas_density=.TRUE.)

    END SUBROUTINE compare_keim

    !> @brief Compare moments, conservative quantities, fluxes and optional endpoints.
    !> @param[in] h Layer thickness [m].
    !> @param[in] u Mean speed [m/s].
    !> @param[in] t Mean temperature [K].
    !> @param[in] x Integrated mass fractions.
    !> @param[in] rho Constituent material densities.
    !> @param[in] cp Constituent heat capacities.
    !> @param[in] ref_bulk Reference bulk moments.
    !> @param[in] ref_solid Reference solid moments.
    !> @param[in] ref_ends Reference endpoint velocity and temperature factors.
    !> @param[in] ref_factors Reference solid endpoint factors.
    !> @param[in] tolerance Scaled reference comparison tolerance.
    !> @param[in] gas_density Optional ideal-gas test density dependence on trial temperature.
    SUBROUTINE compare_state(h,u,t,x,rho,cp,ref_bulk,ref_solid,ref_ends,ref_factors,tolerance,gas_density)
        REAL(wp), INTENT(IN) :: h,u,t,x(3),rho(3),cp(3),ref_bulk(4),ref_solid(4,2)
        REAL(wp), INTENT(IN) :: ref_ends(4),ref_factors(2,2),tolerance
        LOGICAL, INTENT(IN), OPTIONAL :: gas_density
        REAL(wp) :: bulk(4),solid(4,2),ends(4),factors(2,2),bulk_no_ends(4),solid_no_ends(4,2)
        REAL(wp) :: q(6),flux(6),rq(6),rf(6),q_only(6)
        LOGICAL :: ok
        INTEGER :: i,j

        CALL evaluate_profile(table,h,u,t,x,rho,bulk,solid,ok,ends,factors)
        IF (.NOT.ok) THEN
            WRITE(*,*) 'Rejected reference state:',h,u,t,x
            ERROR STOP 'reference runtime state rejected'
        END IF

        CALL evaluate_profile(table,h,u,t,x,rho,bulk_no_ends,solid_no_ends,ok)
        IF (.NOT.ok .OR. ANY(bulk_no_ends/=bulk) .OR. ANY(solid_no_ends/=solid))                                       &
            ERROR STOP 'endpoint selection changed moments'
        DO i=1,4
            CALL require_close(bulk(i),ref_bulk(i),tolerance)
            CALL require_close(ends(i),ref_ends(i),tolerance)
            DO j=1,2
                CALL require_close(solid(i,j),ref_solid(i,j),tolerance)
            END DO
        END DO

        DO i=1,2
            DO j=1,2
                CALL require_close(factors(i,j),ref_factors(i,j),tolerance)
            END DO
        END DO

        CALL assemble_moments(h,u,t,x,rho,cp,bulk,solid,q,flux)
        CALL evaluate_profile(table,h,u,t,x,rho,bulk_no_ends,solid_no_ends,ok,conservative_only=.TRUE.)
        IF (.NOT.ok) ERROR STOP 'conservative-only evaluation rejected'
        IF (ANY(bulk_no_ends(1:4:2)/=bulk(1:4:2))) ERROR STOP 'selective bulk moments changed'
        IF (ANY(solid_no_ends(1:4:2,:)/=solid(1:4:2,:))) ERROR STOP 'selective solid moments changed'
        IF (ANY(bulk_no_ends(2:4:2)/=0.0_wp)) ERROR STOP 'unrequested bulk moments evaluated'
        IF (ANY(solid_no_ends(2:4:2,:)/=0.0_wp)) ERROR STOP 'unrequested solid moments evaluated'
        CALL assemble_moments(h,u,t,x,rho,cp,bulk_no_ends,solid_no_ends,q_only)
        IF (ANY(q_only/=q)) ERROR STOP 'conservative-only assembly changed state'
        CALL assemble_moments(h,u,t,x,rho,cp,ref_bulk,ref_solid,rq,rf)
        DO i=1,6
            CALL require_close(q(i),rq(i),tolerance)
            CALL require_close(flux(i),rf(i),tolerance)
        END DO

        IF (ANY(q(4:)/=q(1)*x) .OR. flux(1)/=q(2)) ERROR STOP 'runtime conservative identity'
        CALL require_close(SUM(flux(4:)),flux(1),1.0E-12_wp)
        IF (mode/='full_range') CALL check_inverse([h,u,t],x,rho,cp,q,gas_density)

    END SUBROUTINE compare_state

    !> @brief Compare both inversion modes on a genuinely coupled manufactured conservative map.
    SUBROUTINE test_coupled_inverse()
        REAL(wp), PARAMETER :: reference(3)=[1.3_wp,2.1_wp,1.7_wp],composition(3)=[0.2_wp,0.0_wp,0.8_wp]
        REAL(wp) :: q(6),w(3),x(3),seed(3)
        TYPE(inversion_stats_type) :: plain,accelerated
        LOGICAL :: ok
        INTEGER :: i

        CALL coupled_map(1,reference,composition,q,ok)
        IF (.NOT.ok) ERROR STOP 'invalid manufactured reference'
        seed=[0.8_wp,1.1_wp,2.5_wp]
        CALL solve_inverse(coupled_map,1,q,seed,1.0E-10_wp,200,.FALSE.,w,x,ok,plain)
        IF (.NOT.ok) ERROR STOP 'unaccelerated coupled inversion failed'

        DO i=1,3
            CALL require_close(w(i),reference(i),1.0E-8_wp)
        END DO

        CALL solve_inverse(coupled_map,1,q,seed,1.0E-10_wp,200,.TRUE.,w,x,ok,accelerated)
        IF (.NOT.ok) ERROR STOP 'accelerated coupled inversion failed'
        WRITE(*,*) 'Accepted/rejected Aitken:',accelerated%accelerated,accelerated%rejected
        IF (accelerated%accelerated==0) ERROR STOP 'coupled test did not accept acceleration'
        IF (accelerated%rejected==0) ERROR STOP 'coupled test did not reject a poor acceleration'

        DO i=1,3
            CALL require_close(w(i),reference(i),1.0E-8_wp)
            CALL require_close(x(i),composition(i),1.0E-14_wp)
        END DO

        WRITE(*,*) 'Coupled inverse sweeps/evaluations without Aitken:',plain%sweeps,plain%evaluations
        WRITE(*,*) 'Coupled inverse sweeps/evaluations with Aitken:',accelerated%sweeps,accelerated%evaluations
        CALL solve_inverse(coupled_map,1,q,seed,1.0E-14_wp,1,.FALSE.,w,x,ok,plain)
        IF (ok) ERROR STOP 'unconverged inverse accepted'
        q(4)=0.0_wp
        CALL solve_inverse(coupled_map,1,q,seed,1.0E-10_wp,200,.TRUE.,w,x,ok,plain)
        IF (ok) ERROR STOP 'inconsistent constituent inventories accepted'
        WRITE(*,*) 'PASS: coupled inverse and failure detection'

    END SUBROUTINE test_coupled_inverse

    !> @brief Compare work on a slower coupled map without relaxing the conservative tolerance.
    SUBROUTINE test_slow_inverse()
        REAL(wp), PARAMETER :: reference(3)=[1.3_wp,2.1_wp,1.7_wp],composition(3)=[0.2_wp,0.0_wp,0.8_wp]
        REAL(wp), PARAMETER :: seed(3)=[0.8_wp,1.1_wp,2.5_wp]
        REAL(wp) :: q(6),w(3),x(3)
        TYPE(inversion_stats_type) :: plain,accelerated
        LOGICAL :: ok
        INTEGER :: i

        CALL coupled_map(2,reference,composition,q,ok)
        IF (.NOT.ok) ERROR STOP 'invalid slow manufactured reference'
        CALL solve_inverse(coupled_map,2,q,seed,1.0E-10_wp,200,.FALSE.,w,x,ok,plain)
        IF (.NOT.ok) ERROR STOP 'slow unaccelerated inversion failed'

        DO i=1,3
            CALL require_close(w(i),reference(i),1.0E-8_wp)
            CALL require_close(x(i),composition(i),1.0E-14_wp)
        END DO

        CALL solve_inverse(coupled_map,2,q,seed,1.0E-10_wp,200,.TRUE.,w,x,ok,accelerated)
        IF (.NOT.ok) ERROR STOP 'slow accelerated inversion failed'

        DO i=1,3
            CALL require_close(w(i),reference(i),1.0E-8_wp)
            CALL require_close(x(i),composition(i),1.0E-14_wp)
        END DO

        WRITE(*,*) 'Slow coupled inverse sweeps/evaluations without Aitken:',plain%sweeps,plain%evaluations
        WRITE(*,*) 'Slow coupled inverse sweeps/evaluations with Aitken:',accelerated%sweeps,accelerated%evaluations
        WRITE(*,*) 'Accepted/rejected Aitken:',accelerated%accelerated,accelerated%rejected
        IF (accelerated%accelerated==0) ERROR STOP 'slow test did not accept acceleration'
        IF (accelerated%evaluations>=plain%evaluations) ERROR STOP 'slow test did not reduce map evaluations'
        WRITE(*,*) 'PASS: accelerated work reduction on slow coupled inverse'

    END SUBROUTINE test_slow_inverse

    !> @brief Manufactured maps with all three primitive coordinates coupled.
    !> @param[in] context Integer identifier (1: original map; 2: slower ratio iteration).
    !> @param[in] w Trial primitives.
    !> @param[in] x Integrated mass fractions.
    !> @param[out] q Conservative quantities.
    !> @param[out] accepted True inside the manufactured domain.
    SUBROUTINE coupled_map(context,w,x,q,accepted)
        CLASS(*), INTENT(IN) :: context
        REAL(wp), INTENT(IN) :: w(3),x(:)
        REAL(wp), INTENT(OUT) :: q(:)
        LOGICAL, INTENT(OUT) :: accepted

        accepted=.FALSE.

        IF (ANY(w<0.2_wp) .OR. ANY(w>4.0_wp)) RETURN

        SELECT TYPE (context)
        TYPE IS (INTEGER)
            SELECT CASE (context)
            CASE (1)
                q(1)=w(1)*(1.0_wp+0.12_wp*w(2)+0.08_wp*w(3))
                q(2)=q(1)*w(2)*(1.0_wp+0.1_wp*w(1)+0.04_wp*w(3))
                q(3)=q(1)*w(3)*(1.0_wp+0.06_wp*w(1)+0.03_wp*w(2))
            CASE (2)
                q(1)=w(1)**0.3_wp*(1.0_wp+0.02_wp*w(2)+0.02_wp*w(3))
                q(2)=q(1)*w(2)**0.4_wp*(1.0_wp+0.02_wp*w(1)+0.02_wp*w(3))
                q(3)=q(1)*w(3)**0.5_wp*(1.0_wp+0.02_wp*w(1)+0.02_wp*w(2))
            CASE DEFAULT
                RETURN
            END SELECT
        CLASS DEFAULT
            RETURN
        END SELECT

        q(4:)=q(1)*x
        accepted=.TRUE.

    END SUBROUTINE coupled_map

    !> @brief Round trip an independently selected physical table state.
    !> @param[in] reference Thickness, mean speed and mean temperature.
    !> @param[in] composition Reference integrated mass fractions.
    !> @param[in] rho Reference material densities.
    !> @param[in] cp Constant heat capacities.
    !> @param[in] target Conservative target from full table evaluation.
    !> @param[in] gas_density Optional ideal-gas carrier density variation.
    SUBROUTINE check_inverse(reference,composition,rho,cp,target,gas_density)
        REAL(wp), INTENT(IN) :: reference(3),composition(3),rho(3),cp(3),target(6)
        LOGICAL, INTENT(IN), OPTIONAL :: gas_density
        TYPE(test_material_type) :: material
        TYPE(inversion_stats_type) :: stats
        REAL(wp) :: initial(3),w(3),x(3),trial_rho(3),bulk(4),solid(4,2),q(6),flux(6)
        LOGICAL :: ok
        INTEGER :: i,j

        material%rho=rho
        IF (PRESENT(gas_density)) THEN
            IF (gas_density) material%gas_constant=rho(3)*reference(3)
        END IF

        CALL uniform_seed(material,composition,cp,target,initial)

        DO j=1,2
            CALL invert_profile(table,cp,test_density,material,target,initial,1.0E-10_wp,100,j==2,w,x,ok,stats)

            IF (.NOT.ok) THEN
                WRITE(*,*) 'Inverse reference/seed:',reference,initial
                WRITE(*,*) 'Last iterate/residual:',w,stats%residual
                ERROR STOP 'physical inverse failed'
            END IF

            DO i=1,3
                CALL require_close(w(i),reference(i),1.0E-8_wp)
                CALL require_close(x(i),composition(i),1.0E-14_wp)
            END DO

            CALL test_density(material,w(3),x,trial_rho,ok)
            IF (.NOT.ok) ERROR STOP 'recovered density rejected'
            CALL evaluate_profile(table,w(1),w(2),w(3),x,trial_rho,bulk,solid,ok)
            IF (.NOT.ok) ERROR STOP 'recovered full profile rejected'
            CALL assemble_moments(w(1),w(2),w(3),x,trial_rho,cp,bulk,solid,q,flux)

            DO i=1,6
                CALL require_close(q(i),target(i),1.1E-10_wp)
            END DO
        END DO

    END SUBROUTINE check_inverse

    !> @brief Compute the uniform estimate using the same test material law.
    !> @param[in] material Test material properties.
    !> @param[in] x Integrated mass fractions.
    !> @param[in] cp Constituent heat capacities.
    !> @param[in] target Admissible conservative target.
    !> @param[out] initial Uniform thickness, speed and temperature estimate.
    SUBROUTINE uniform_seed(material,x,cp,target,initial)
        TYPE(test_material_type), INTENT(IN) :: material
        REAL(wp), INTENT(IN) :: x(:),cp(:),target(:)
        REAL(wp), INTENT(OUT) :: initial(3)
        REAL(wp) :: rho(SIZE(x))
        LOGICAL :: ok

        initial(2)=target(2)/target(1)
        initial(3)=target(3)/(target(1)*SUM(x*cp))
        CALL test_density(material,initial(3),x,rho,ok)
        IF (.NOT.ok) ERROR STOP 'invalid uniform inverse seed density'
        initial(1)=target(1)*SUM(x/rho)

    END SUBROUTINE uniform_seed

    !> @brief Run every sampled state before assessing coverage, without hiding failures.
    !> @param[in] table_path Generated reference table.
    !> @param[in] family Profile family name used only to load the test fixture.
    !> @param[in] input_file Numeric samples and expected-invalid target kinds.
    !> @param[in] output_file Per-attempt CSV evidence.
    SUBROUTINE run_inverse_study(table_path,family,input_file,output_file)
        CHARACTER(*), INTENT(IN) :: table_path,family,input_file,output_file
        TYPE(test_material_type) :: material
        REAL(wp) :: reference(3),composition(3),rho(3),cp(3),bulk(4),solid(4,2),target(6),flux(6)
        REAL(wp) :: initial(3),uniform(3),w(3),x(3),trial_rho(3),q(6),scale(6),primitive_scale(3)
        REAL(wp) :: error,primitive_error,reported_residual
        TYPE(inversion_stats_type) :: stats
        INTEGER :: in_unit,out_unit,ios,id,kind,seed_id,method,last_seed
        LOGICAL :: ok,full_ok
        CHARACTER(32) :: status

        CALL load_test_table(table_path,family,2)

        OPEN(NEWUNIT=in_unit,FILE=input_file,STATUS='OLD',ACTION='READ')
        OPEN(NEWUNIT=out_unit,FILE=output_file,STATUS='REPLACE',ACTION='WRITE')
        WRITE(out_unit,'(A)') 'sample,kind,seed,aitken,status,h,u,t,x1,x2,x3,'//                                       &
            'seed_h,seed_u,seed_t,recovered_h,recovered_u,recovered_t,'//                                              &
            'sweeps,evaluations,seed_retries,accelerated,rejected,residual,roundtrip_error,primitive_error'

        DO
            READ(in_unit,*,IOSTAT=ios) id,kind,reference,composition,rho,cp
            IF (ios<0) EXIT
            IF (ios/=0) ERROR STOP 'invalid inverse study input'
            material%rho=rho
            material%gas_constant=0.0_wp
            IF (family/='biagioli') material%gas_constant=rho(3)*reference(3)
            CALL evaluate_profile(table,reference(1),reference(2),reference(3),composition,rho,bulk,solid,ok)

            IF (.NOT.ok) THEN
                ! Preserve independent sample rejection as evidence, not as a skipped test.
                WRITE(out_unit,'(*(G0,:,","))') id,kind,-1,-1,'reference_rejected',reference,composition,              &
                    reference,reference,0,0,0,0,0,-1.0_wp,-1.0_wp,-1.0_wp
                FLUSH(out_unit)
                CYCLE
            END IF

            CALL assemble_moments(reference(1),reference(2),reference(3),composition,rho,cp,bulk,solid,target,flux)
            CALL uniform_seed(material,composition,cp,target,uniform)
            last_seed=3

            IF (kind/=0) THEN
                last_seed=0

                SELECT CASE (kind)
                CASE (1)
                    target(1)=-target(1)
                CASE (2)
                    target(2)=-1.0_wp
                CASE (3)
                    target(3)=0.0_wp
                CASE (4)
                    target(4)=2.0_wp*target(1)
                CASE (5)
                    ! Constant-density lava at h_max: doubling all inventories requires
                    ! h=2*h_max at fixed composition, outside the validated domain.
                    target=2.0_wp*target
                    uniform(1)=2.0_wp*uniform(1)
                CASE DEFAULT
                    ERROR STOP 'unknown inverse study target kind'
                END SELECT
            END IF

            primitive_scale=ABS(reference)
            IF (reference(2)==0.0_wp) primitive_scale(2)=1.0_wp

            DO seed_id=0,last_seed
                SELECT CASE (seed_id)
                CASE (0)
                    initial=uniform
                CASE (1)
                    initial=reference
                CASE (2)
                    initial=0.9_wp*reference
                CASE (3)
                    initial=1.1_wp*reference
                END SELECT

                DO method=0,1
                    CALL invert_profile(table,cp,test_density,material,target,initial,1.0E-10_wp,200,method==1,        &
                        w,x,ok,stats)
                    error=-1.0_wp
                    primitive_error=-1.0_wp
                    reported_residual=-1.0_wp
                    IF (stats%residual<HUGE(1.0_wp)) reported_residual=stats%residual

                    IF (kind/=0) THEN
                        status='invalid_rejected'
                        IF (ok) status='invalid_accepted'
                    ELSE IF (.NOT.ok) THEN
                        status='not_converged'
                        IF (reported_residual<0.0_wp) status='seed_rejected'
                    ELSE
                        CALL test_density(material,w(3),x,trial_rho,full_ok)

                        IF (full_ok) THEN
                            CALL evaluate_profile(table,w(1),w(2),w(3),x,trial_rho,bulk,solid,full_ok)
                        END IF

                        IF (.NOT.full_ok) THEN
                            status='full_map_rejected'
                        ELSE
                            CALL assemble_moments(w(1),w(2),w(3),x,trial_rho,cp,bulk,solid,q,flux)
                            scale=MAX(ABS(target),MAX(TINY(1.0_wp),EPSILON(1.0_wp)*target(1)))
                            error=MAXVAL(ABS((q-target)/scale))
                            primitive_error=MAXVAL(ABS((w-reference)/primitive_scale))
                            status='converged'
                            IF (primitive_error>1.0E-8_wp) status='different_root'
                            IF (error>1.1E-10_wp) status='bad_residual'
                        END IF
                    END IF

                    WRITE(out_unit,'(*(G0,:,","))') id,kind,seed_id,method,TRIM(status),reference,composition,         &
                        initial,w,stats%sweeps,stats%evaluations,stats%seed_retries,stats%accelerated,                 &
                        stats%rejected,reported_residual,error,primitive_error
                    FLUSH(out_unit)
                END DO
            END DO
        END DO

        CLOSE(in_unit)
        CLOSE(out_unit)

    END SUBROUTINE run_inverse_study

    !> @brief Load a benchmark or regression table against the prescribed test particle catalog.
    !> @param[in] table_path Table file produced by the generator.
    !> @param[in] family Family name for test fixture selection.
    !> @param[in] n Number of solids; alternating replicas of the two test classes.
    SUBROUTINE load_test_table(table_path,family,n)
        CHARACTER(*), INTENT(IN) :: table_path,family
        INTEGER, INTENT(IN) :: n
        CHARACTER(32) :: names(11+3*n)
        CHARACTER(16) :: suffix
        REAL(wp) :: values(11+3*n)
        INTEGER :: i,j,k

        SELECT CASE (family)
        CASE ('uniform')
            CALL load_profile_table(table_path,table,'liquid','',n,no_keys,no_values)
        CASE ('biagioli')
            CALL load_profile_table(table_path,table,'lava','stationary thermal interface with ground',                &
                n,no_keys,no_values)
        CASE ('cerminara')
            CALL load_profile_table(table_path,table,'gas_uniform_composition','prescribed no-slip velocity shape',    &
                n,no_keys,no_values)
        CASE ('keim')
            names(:7)=keys(:7)
            values(:7)=expected(:7)

            DO i=1,n
                WRITE(suffix,'(I0)') i
                j=7+3*(i-1)
                k=7+3*MOD(i-1,2)
                names(j+1)='rho_s_'//TRIM(suffix)
                names(j+2)='diam_s_'//TRIM(suffix)
                names(j+3)='cp_s_'//TRIM(suffix)
                values(j+1:j+3)=expected(k+1:k+3)
            END DO

            names(8+3*n:)=keys(14:17)
            values(8+3*n:)=expected(14:17)
            CALL load_profile_table(table_path,table,'air','fixed rough bed',n,names,values)
        CASE DEFAULT
            ERROR STOP 'unknown profile test family'
        END SELECT

    END SUBROUTINE load_test_table

    !> @brief Load validated samples and prepare immutable targets before any timed region.
    !> @param[in] table_path Reference table.
    !> @param[in] family Test family name.
    !> @param[in] input_file Benchmark header and sampled primitives/materials.
    !> @param[in] output_file Timing and reproducibility CSV.
    SUBROUTINE run_benchmark(table_path,family,input_file,output_file)
        CHARACTER(*), INTENT(IN) :: table_path,family,input_file,output_file
        TYPE(test_material_type), ALLOCATABLE :: material(:)
        REAL(wp), ALLOCATABLE :: w(:,:),x(:,:),cp(:,:),q(:,:),rho(:),bulk(:),solid(:,:)
        INTEGER :: n,nsamples,ncalls,repeats,in_unit,out_unit,i
        LOGICAL :: ok

        OPEN(NEWUNIT=in_unit,FILE=input_file,STATUS='OLD',ACTION='READ')
        READ(in_unit,*) n,nsamples,ncalls,repeats
        IF (n<1 .OR. nsamples<1 .OR. ncalls<nsamples .OR. repeats<1) ERROR STOP 'invalid benchmark dimensions'
        CALL load_test_table(table_path,family,n)
        ALLOCATE(material(nsamples),w(3,nsamples),x(n+1,nsamples),cp(n+1,nsamples),q(n+4,nsamples))
        ALLOCATE(rho(n+1),bulk(4),solid(4,n))

        DO i=1,nsamples
            READ(in_unit,*) w(:,i),x(:,i),rho,cp(:,i)
            material(i)%rho=rho
            IF (family=='keim' .OR. family=='cerminara') material(i)%gas_constant=rho(n+1)*w(3,i)
            CALL test_density(material(i),w(3,i),x(:,i),rho,ok)
            IF (.NOT.ok) ERROR STOP 'benchmark material rejected'
            CALL evaluate_profile(table,w(1,i),w(2,i),w(3,i),x(:,i),rho,bulk,solid,ok)
            IF (.NOT.ok) ERROR STOP 'benchmark reference rejected'
            CALL assemble_moments(w(1,i),w(2,i),w(3,i),x(:,i),rho,cp(:,i),bulk,solid,q(:,i))
        END DO

        CLOSE(in_unit)
        OPEN(NEWUNIT=out_unit,FILE=output_file,STATUS='REPLACE',ACTION='WRITE')
        WRITE(out_unit,'(A)') 'operation,classes,samples,calls,repeat,threads,seconds,evaluations,checksum'

        CALL benchmark_loop('conservative',n+4,n,w,x,cp,q,material,ncalls,repeats,out_unit)
        CALL benchmark_loop('inverse_plain',n+4,n,w,x,cp,q,material,ncalls,repeats,out_unit)
        CALL benchmark_loop('inverse_aitken',n+4,n,w,x,cp,q,material,ncalls,repeats,out_unit)
        CALL benchmark_loop('conservative_flux',2*(n+4),n,w,x,cp,q,material,ncalls,repeats,out_unit)
        CALL benchmark_loop('boundary',4+2*n,n,w,x,cp,q,material,ncalls,repeats,out_unit)
        CLOSE(out_unit)

    END SUBROUTINE run_benchmark

    !> @brief Evaluate one cell-local operation with no timing, allocation or I/O infrastructure.
    !> @param[in] operation Requested benchmark operation.
    !> @param[in] w Reference thickness, speed and temperature.
    !> @param[in] x Integrated mass fractions.
    !> @param[in] cp Constituent heat capacities.
    !> @param[in] target Precomputed conservative quantities.
    !> @param[in] material Test material properties.
    !> @param[out] result Requested conservative, inverse, flux or endpoint result.
    !> @param[out] evaluations Number of direct map evaluations.
    !> @param[out] ok True if the operation was admissible.
    SUBROUTINE benchmark_cell(operation,w,x,cp,target,material,result,evaluations,ok)
        CHARACTER(*), INTENT(IN) :: operation
        REAL(wp), INTENT(IN) :: w(3),x(:),cp(:),target(:)
        TYPE(test_material_type), INTENT(IN) :: material
        REAL(wp), INTENT(OUT) :: result(:)
        INTEGER, INTENT(OUT) :: evaluations
        LOGICAL, INTENT(OUT) :: ok
        REAL(wp) :: rho(SIZE(x)),bulk(4),solid(4,SIZE(x)-1),ends(4),factors(2,SIZE(x)-1),initial(3)
        INTEGER :: nq
        TYPE(inversion_stats_type) :: stats

        nq=SIZE(target)
        evaluations=1
        result=0.0_wp

        IF (operation=='inverse_plain' .OR. operation=='inverse_aitken') THEN
            CALL uniform_seed(material,x,cp,target,initial)
            CALL invert_profile(table,cp,test_density,material,target,initial,1.0E-10_wp,200,                          &
                operation=='inverse_aitken',result(:3),result(4:),ok,stats)
            evaluations=stats%evaluations
            RETURN
        END IF

        CALL test_density(material,w(3),x,rho,ok)
        IF (.NOT.ok) RETURN

        SELECT CASE (operation)
        CASE ('conservative')
            CALL evaluate_profile(table,w(1),w(2),w(3),x,rho,bulk,solid,ok,conservative_only=.TRUE.)
            IF (ok) CALL assemble_moments(w(1),w(2),w(3),x,rho,cp,bulk,solid,result)
        CASE ('conservative_flux')
            CALL evaluate_profile(table,w(1),w(2),w(3),x,rho,bulk,solid,ok)
            IF (ok) CALL assemble_moments(w(1),w(2),w(3),x,rho,cp,bulk,solid,result(:nq),result(nq+1:))
        CASE ('boundary')
            CALL evaluate_profile(table,w(1),w(2),w(3),x,rho,bulk,solid,ok,ends,factors,conservative_only=.TRUE.)
            IF (ok) THEN
                result(:4)=ends
                result(5:)=RESHAPE(factors,[SIZE(factors)])
            END IF
        CASE DEFAULT
            ERROR STOP 'unknown benchmark operation'
        END SELECT

    END SUBROUTINE benchmark_cell

    !> @brief Verify each sample across threads, then measure repeated independent cell calls.
    !> @param[in] operation Requested benchmark operation.
    !> @param[in] nresult Number of result components.
    !> @param[in] n Number of solids.
    !> @param[in] w Reference primitives by sample.
    !> @param[in] x Integrated composition by sample.
    !> @param[in] cp Heat capacities by sample.
    !> @param[in] q Conservative targets by sample.
    !> @param[in] material Immutable test material data by sample.
    !> @param[in] ncalls Operations in each timed repetition.
    !> @param[in] repeats Timed repetitions.
    !> @param[in] out_unit Open timing report.
    SUBROUTINE benchmark_loop(operation,nresult,n,w,x,cp,q,material,ncalls,repeats,out_unit)
        CHARACTER(*), INTENT(IN) :: operation
        INTEGER, INTENT(IN) :: nresult,n,ncalls,repeats,out_unit
        REAL(wp), INTENT(IN) :: w(:,:),x(:,:),cp(:,:),q(:,:)
        TYPE(test_material_type), INTENT(IN) :: material(:)
        REAL(wp) :: serial(nresult,SIZE(w,2)),result(nresult),checksum,t0,elapsed,scale(3)
        INTEGER :: work_serial(SIZE(w,2)),nsamples,i,k,j,work,failures,threads
        INTEGER(KIND=8) :: evaluations
        LOGICAL :: ok

        nsamples=SIZE(w,2)

        DO i=1,nsamples
            CALL benchmark_cell(operation,w(:,i),x(:,i),cp(:,i),q(:,i),material(i),serial(:,i),work_serial(i),ok)
            IF (.NOT.ok) THEN
                WRITE(*,*) 'Benchmark operation/sample rejected:',operation,i
                ERROR STOP 'serial benchmark preflight failed'
            END IF

            IF (operation=='inverse_plain' .OR. operation=='inverse_aitken') THEN
                scale=ABS(w(:,i))
                IF (w(2,i)==0.0_wp) scale(2)=1.0_wp
                IF (MAXVAL(ABS((serial(:3,i)-w(:,i))/scale))>1.0E-8_wp) ERROR STOP 'benchmark inverse error'
                IF (MAXVAL(ABS(serial(4:,i)-x(:,i)))>1.0E-12_wp) ERROR STOP 'benchmark composition error'
            END IF
        END DO

        ! Per-sample bitwise-value reproducibility check, outside the timed region.
        failures=0
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,result,work,ok) REDUCTION(+:failures) SCHEDULE(STATIC)
        DO i=1,nsamples
            CALL benchmark_cell(operation,w(:,i),x(:,i),cp(:,i),q(:,i),material(i),result,work,ok)
            IF (.NOT.ok .OR. ANY(result/=serial(:,i)) .OR. work/=work_serial(i)) failures=failures+1
        END DO
        !$OMP END PARALLEL DO

        IF (failures/=0) ERROR STOP 'benchmark OpenMP reproducibility failure'

        DO j=1,repeats
            checksum=0.0_wp
            evaluations=0
            failures=0
            threads=0
            t0=omp_get_wtime()
            !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(i,k,result,work,ok) REDUCTION(+:checksum,evaluations,failures)
            !$OMP SINGLE
            threads=omp_get_num_threads()
            !$OMP END SINGLE
            !$OMP DO SCHEDULE(STATIC)
            DO k=1,ncalls
                i=MOD(k-1,nsamples)+1
                CALL benchmark_cell(operation,w(:,i),x(:,i),cp(:,i),q(:,i),material(i),result,work,ok)
                IF (.NOT.ok) failures=failures+1
                evaluations=evaluations+work
                checksum=checksum+SUM(result)
            END DO
            !$OMP END DO
            !$OMP END PARALLEL
            elapsed=omp_get_wtime()-t0
            IF (failures/=0 .OR. threads/=omp_get_max_threads()) ERROR STOP 'timed benchmark failed'
            WRITE(out_unit,'(*(G0,:,","))') operation,n,nsamples,ncalls,j,threads,elapsed,evaluations,checksum
            FLUSH(out_unit)
        END DO

    END SUBROUTINE benchmark_loop

    !> @brief Verify the complex-step direct and inverse maps on all families.
    SUBROUTINE test_complex_profiles()
        REAL(wp) :: x(3),rho(3),cp(3),t
        REAL(wp), PARAMETER :: nodes(3)=[0.0_wp,0.3_wp,2.0_wp],step=1.0E-30_wp
        REAL(wp) :: data(3,1,1)
        COMPLEX(wp) :: weight(3),value,bulk(4),solid(4,2),xc(3)
        INTEGER :: lo(3)
        LOGICAL :: ok

        ! At a knot the same right interval as REAL defines the one-sided slope.
        data(:,1,1)=[0.0_wp,0.3_wp,3.7_wp]
        lo=1
        weight=0.0_wp
        CALL locate_interval(nodes,CMPLX(nodes(2),step,wp),lo(1),weight(1),ok)
        IF (.NOT.ok .OR. lo(1)/=2) ERROR STOP 'complex knot interval'
        value=interpolate_tensor(data,1,lo,weight)
        CALL require_close(REAL(value,wp),0.3_wp,1.0E-14_wp)
        CALL require_close(AIMAG(value)/step,2.0_wp,1.0E-14_wp)
        CALL locate_interval(nodes,CMPLX(nodes(3),step,wp),lo(1),weight(1),ok)
        IF (.NOT.ok .OR. lo(1)/=2) ERROR STOP 'complex upper endpoint interval'
        value=interpolate_tensor(data,1,lo,weight)
        CALL require_close(AIMAG(value)/step,2.0_wp,1.0E-14_wp)
        CALL locate_interval(nodes,CMPLX(-0.1_wp,step,wp),lo(1),weight(1),ok)
        IF (ok) ERROR STOP 'complex extrapolation accepted'

        CALL load_profile_table('uniform.nc',table,'liquid','',2,no_keys,no_values)
        x=[0.2_wp,0.3_wp,0.5_wp]
        rho=[2800.0_wp,3000.0_wp,2600.0_wp]
        cp=[900.0_wp,800.0_wp,1100.0_wp]
        CALL check_complex_state([1.23_wp,7.12_wp,1234.56_wp],x,rho,cp,.FALSE.)
        CALL load_profile_table('biagioli.nc',table,'lava','stationary thermal interface with ground',                 &
            2,no_keys,no_values)
        CALL check_complex_state([0.0007_wp,7.12_wp,1234.56_wp],x,rho,cp,.FALSE.)
        CALL check_complex_state([0.0014321_wp,7.12_wp,1234.56_wp],x,rho,cp,.FALSE.)
        CALL check_complex_state([1.23_wp,7.12_wp,1234.56_wp],x,rho,cp,.FALSE.)

        CALL load_profile_table('cerminara.nc',table,'gas_uniform_composition','prescribed no-slip velocity shape',    &
            2,no_keys,no_values)
        x=[0.3_wp,0.2_wp,0.5_wp]
        rho(:2)=[1500.0_wp,2500.0_wp]
        rho(3)=(1.0_wp-0.99883_wp)*SUM(x(:2))/SUM(x(:2)/rho(:2))
        t=101325.0_wp/(287.0_wp*rho(3))
        cp=[800.0_wp,900.0_wp,1000.0_wp]
        CALL check_complex_state([1.23_wp,12.12_wp,t],x,rho,cp,.TRUE.)
        x=[0.0_wp,0.0_wp,1.0_wp]
        CALL check_complex_state([1.23_wp,12.12_wp,t],x,rho,cp,.TRUE.)
        xc=CMPLX(x,[step,0.0_wp,-step],wp)
        CALL evaluate_profile(table,CMPLX(1.23_wp,0.0_wp,wp),CMPLX(12.12_wp,0.0_wp,wp),CMPLX(t,0.0_wp,wp),             &
            xc,CMPLX(rho,0.0_wp,wp),bulk,solid,ok)
        IF (ok) ERROR STOP 'undefined reduced solid-free derivative accepted'

        CALL load_profile_table('keim.nc',table,'air','fixed rough bed',2,keys,expected)
        t=455.123_wp
        rho=[1500.0_wp,2500.0_wp,101325.0_wp/(287.0_wp*t)]
        x=[0.01_wp,0.02_wp,0.97_wp]
        CALL check_complex_state([0.64123_wp,17.321_wp,t],x,rho,cp,.TRUE.)
        CALL check_complex_state([0.68731_wp,17.321_wp,t],x,rho,cp,.TRUE.)
        CALL check_complex_state([0.3_wp,0.0_wp,t],x,rho,cp,.TRUE.)
        WRITE(*,*) 'PASS: COMPLEX direct map, endpoint factors and implicit inverse tangents'

    END SUBROUTINE test_complex_profiles

    !> @brief Compare complex-step derivatives with independent centered REAL differences.
    !> @param[in] w Physical primitive state, away from interpolation knots for difference tests.
    !> @param[in] x Integrated mass fractions.
    !> @param[in] rho Reference material densities.
    !> @param[in] cp Constituent heat capacities.
    !> @param[in] gas True to evaluate the ideal-gas test density at every temperature.
    SUBROUTINE check_complex_state(w,x,rho,cp,gas)
        REAL(wp), INTENT(IN) :: w(3),x(3),rho(3),cp(3)
        LOGICAL, INTENT(IN) :: gas
        REAL(wp), PARAMETER :: step=1.0E-30_wp,fd_step=1.0E-6_wp
        TYPE(test_material_type) :: material
        TYPE(inversion_stats_type) :: stats
        REAL(wp) :: dw(3),dx(3),base(20),plus(20),minus(20),fd(20),scale(20),initial(3)
        COMPLEX(wp) :: wc(3),xc(3),rc(3),bulk(4),solid(4,2),ends(4),factors(2,2),result(20),recovered(3),xr(3)
        INTEGER :: j
        LOGICAL :: ok

        material%rho=rho
        IF (gas) material%gas_constant=rho(3)*w(3)
        CALL real_test_map(material,w,x,cp,base)
        CALL uniform_seed(material,x,cp,base(:6),initial)

        ! Zero imaginary part must recover the REAL inverse with no tangent solves.
        CALL invert_profile(table,cp,test_density,test_density_complex,material,CMPLX(base(:6),0.0_wp,wp),             &
            initial,1.0E-10_wp,200,.TRUE.,recovered,xr,ok,stats)
        IF (.NOT.ok .OR. stats%tangent_evaluations/=0) ERROR STOP 'zero complex inverse'
        IF (ANY(AIMAG(recovered)/=0.0_wp) .OR. ANY(AIMAG(xr)/=0.0_wp)) ERROR STOP 'spurious inverse perturbation'

        DO j=1,5
            dw=0.0_wp
            dx=0.0_wp

            IF (j<=3) THEN
                dw(j)=w(j)
                ! Centered speed differences are not valid at exactly zero speed.
                IF (dw(j)==0.0_wp) CYCLE
            ELSE
                IF (x(j-3)==0.0_wp .OR. x(3)==0.0_wp) CYCLE
                dx(j-3)=0.01_wp
                dx(3)=-0.01_wp
            END IF

            CALL real_test_map(material,w+fd_step*dw,x+fd_step*dx,cp,plus)
            CALL real_test_map(material,w-fd_step*dw,x-fd_step*dx,cp,minus)
            fd=(plus-minus)/(2.0_wp*fd_step)
            wc=CMPLX(w,step*dw,wp)
            xc=CMPLX(x,step*dx,wp)
            CALL test_density_complex(material,wc(3),xc,rc,ok)
            IF (.NOT.ok) ERROR STOP 'complex material evaluation'
            CALL evaluate_profile(table,wc(1),wc(2),wc(3),xc,rc,bulk,solid,ok,ends,factors)
            IF (.NOT.ok) ERROR STOP 'complex physical map rejected'
            CALL assemble_moments(wc(1),wc(2),wc(3),xc,rc,cp,bulk,solid,result(:6),result(7:12))
            result(13:16)=ends
            result(17:20)=RESHAPE(factors,[4])
            scale=MAX(1.0_wp,ABS(base),ABS(fd))
            IF (MAXVAL(ABS((REAL(result,wp)-base)/scale))>1.0E-12_wp) ERROR STOP 'complex REAL map mismatch'
            IF (MAXVAL(ABS((AIMAG(result)/step-fd)/scale))>5.0E-7_wp) THEN
                WRITE(*,*) 'Complex derivative reference/direction:',w,x,j
                WRITE(*,*) 'Complex step:',AIMAG(result)/step
                WRITE(*,*) 'REAL difference:',fd
                ERROR STOP 'complex direct derivative mismatch'
            END IF

            CALL invert_profile(table,cp,test_density,test_density_complex,material,result(:6),initial,                &
                1.0E-10_wp,200,.TRUE.,recovered,xr,ok,stats)
            IF (.NOT.ok .OR. stats%tangent_evaluations/=5) THEN
                WRITE(*,*) 'Complex inverse reference/direction:',w,x,j,stats
                ERROR STOP 'complex inverse tangent failed'
            END IF

            IF (MAXVAL(ABS(REAL(recovered,wp)-w)/MAX(1.0_wp,ABS(w)))>1.0E-8_wp) ERROR STOP 'complex inverse base'
            IF (MAXVAL(ABS(AIMAG(recovered)/step-dw)/MAX(1.0_wp,ABS(w)))>1.0E-7_wp)                                    &
                ERROR STOP 'complex inverse primitive derivative'
            IF (MAXVAL(ABS(AIMAG(xr)/step-dx))>1.0E-12_wp) ERROR STOP 'complex inverse composition derivative'
        END DO

    END SUBROUTINE check_complex_state

    !> @brief Evaluate the REAL direct map for centered difference references.
    !> @param[in] material Test material properties.
    !> @param[in] w Trial primitives.
    !> @param[in] x Trial composition.
    !> @param[in] cp Constituent heat capacities.
    !> @param[out] result Conservative, advective and endpoint quantities.
    SUBROUTINE real_test_map(material,w,x,cp,result)
        TYPE(test_material_type), INTENT(IN) :: material
        REAL(wp), INTENT(IN) :: w(3),x(3),cp(3)
        REAL(wp), INTENT(OUT) :: result(20)
        REAL(wp) :: rho(3),bulk(4),solid(4,2),ends(4),factors(2,2)
        LOGICAL :: ok

        CALL test_density(material,w(3),x,rho,ok)
        IF (.NOT.ok) ERROR STOP 'REAL difference material rejected'
        CALL evaluate_profile(table,w(1),w(2),w(3),x,rho,bulk,solid,ok,ends,factors)
        IF (.NOT.ok) ERROR STOP 'REAL difference trial rejected'
        CALL assemble_moments(w(1),w(2),w(3),x,rho,cp,bulk,solid,result(:6),result(7:12))
        result(13:16)=ends
        result(17:20)=RESHAPE(factors,[4])

    END SUBROUTINE real_test_map

    !> @brief Complex continuation of the test-only material density callback.
    !> @param[in] context Reference material data.
    !> @param[in] temperature Complex trial temperature.
    !> @param[in] x Complex integrated mass fractions.
    !> @param[out] rho Complex material densities.
    !> @param[out] accepted True for admissible real material properties.
    SUBROUTINE test_density_complex(context,temperature,x,rho,accepted)
        CLASS(*), INTENT(IN) :: context
        COMPLEX(wp), INTENT(IN) :: temperature,x(:)
        COMPLEX(wp), INTENT(OUT) :: rho(:)
        LOGICAL, INTENT(OUT) :: accepted

        accepted=.FALSE.
        IF (REAL(temperature,wp)<=0.0_wp .OR. SIZE(x)/=SIZE(rho)) RETURN

        SELECT TYPE (context)
        TYPE IS (test_material_type)
            IF (SIZE(context%rho)/=SIZE(rho)) RETURN
            rho=context%rho
            IF (context%gas_constant>0.0_wp) rho(SIZE(rho))=context%gas_constant/temperature
            accepted=.TRUE.
        CLASS DEFAULT
            RETURN
        END SELECT

    END SUBROUTINE test_density_complex

    !> @brief Test-only constant solid and constant or ideal-gas carrier densities.
    !> @param[in] context Reference material data.
    !> @param[in] temperature Trial temperature [K].
    !> @param[in] x Fixed integrated mass fractions.
    !> @param[out] rho Material densities.
    !> @param[out] accepted True for a positive temperature and compatible material layout.
    SUBROUTINE test_density(context,temperature,x,rho,accepted)
        CLASS(*), INTENT(IN) :: context
        REAL(wp), INTENT(IN) :: temperature,x(:)
        REAL(wp), INTENT(OUT) :: rho(:)
        LOGICAL, INTENT(OUT) :: accepted

        accepted=.FALSE.
        IF (temperature<=0.0_wp .OR. SIZE(x)/=SIZE(rho)) RETURN

        SELECT TYPE (context)
        TYPE IS (test_material_type)
            IF (SIZE(context%rho)/=SIZE(rho)) RETURN
            rho=context%rho
            IF (context%gas_constant>0.0_wp) rho(SIZE(rho))=context%gas_constant/temperature
            accepted=.TRUE.
        CLASS DEFAULT
            RETURN
        END SELECT

    END SUBROUTINE test_density

END PROGRAM test_runtime
