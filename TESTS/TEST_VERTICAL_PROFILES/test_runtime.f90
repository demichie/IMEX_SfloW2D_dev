!> @brief Standalone REAL evaluation of generated reference tables.
PROGRAM test_runtime
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE constitutive_parameters_2d, ONLY : grav,pres,sp_gas_const_a,muRef_Suth,Tref_Suth,S_mu
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity,settling_air_kinematic_viscosity
    USE table_interpolation, ONLY : profile_table_type,load_profile_table,evaluate_profile,                            &
        locate_interval,interpolate_tensor
    USE table_moments, ONLY : require_close,assemble_moments,thin_layer_weight,                                        &
        blend_profile_moments,blend_boundary_factor
    USE biagioli_profiles, ONLY : biagioli_moments
    USE cerminara_profiles, ONLY : cerminara_moments
    USE keim_profiles, ONLY : keim_moments
    IMPLICIT NONE
    TYPE(profile_table_type) :: table
    CHARACTER(32), PARAMETER :: keys(*)=[CHARACTER(32) :: 'pressure','air_gas_constant','gravity','sutherland_flag',   &
        'muRef_Suth','Tref_Suth','S_mu','rho_s_1','diam_s_1','cp_s_1','rho_s_2','diam_s_2','cp_s_2',                   &
        'ks','cf','kappa','beta']
    REAL(wp), PARAMETER :: expected(*)=[101325.0_wp,287.0_wp,9.81_wp,1.0_wp,1.716E-5_wp,273.15_wp,110.4_wp,            &
        1500.0_wp,0.0001_wp,800.0_wp,2500.0_wp,0.0004_wp,900.0_wp,0.1_wp,0.01_wp,0.4_wp,1.0_wp]
    CHARACTER(1) :: no_keys(0)
    REAL(wp) :: no_values(0),bad_values(SIZE(expected))
    CHARACTER(64) :: mode
    CHARACTER(1024) :: path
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
        CALL test_uniform()
        CALL test_biagioli()
        CALL test_cerminara()
        CALL test_keim()
        WRITE(*,*) 'PASS: standalone REAL profile runtime regressions'
    CASE DEFAULT
        ERROR STOP 'unknown runtime test mode'
    END SELECT

CONTAINS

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
        WRITE(*,*) 'PASS: exact uniform runtime closure'

    END SUBROUTINE test_uniform

    !> @brief Compare lava results with analytic moments through the thin-layer transition.
    SUBROUTINE test_biagioli()
        REAL(wp), PARAMETER :: x(3)=[0.2_wp,0.3_wp,0.5_wp],rho(3)=[2800.0_wp,3000.0_wp,2600.0_wp]
        REAL(wp), PARAMETER :: cp(3)=[900.0_wp,800.0_wp,1100.0_wp],temperature=1234.0_wp
        REAL(wp) :: bulk(4),solid(4,2),ends(4),factors(2,2),h,omega
        INTEGER :: i
        LOGICAL :: ok

        CALL load_profile_table('biagioli.nc',table,'lava','stationary thermal interface with ground',                 &
            2,no_keys,no_values)

        DO i=0,12
            h=0.001_wp*(0.9_wp+0.1_wp*i)
            CALL biagioli_moments(temperature,300.0_wp,2.0_wp,2.0_wp,2.0_wp,0.83_wp,bulk,ends)
            solid=SPREAD(bulk,2,2)
            factors=1.0_wp
            omega=thin_layer_weight(h,0.001_wp,2.0_wp)
            CALL blend_profile_moments(omega,bulk,solid)
            ends=blend_boundary_factor(omega,ends)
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
        CALL compare_state(1.2_wp,12.0_wp,t,x,rho,cp,bulk,solid,ends,factors,0.002_wp)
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
            ws=settling_velocity(config,diam(i),rho(i),rho(3),1.0_wp/settling_air_kinematic_viscosity(t))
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
        CALL compare_state(h,u,t,x,rho,cp,bulk,solid,ends,factors,0.003_wp)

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
    SUBROUTINE compare_state(h,u,t,x,rho,cp,ref_bulk,ref_solid,ref_ends,ref_factors,tolerance)
        REAL(wp), INTENT(IN) :: h,u,t,x(3),rho(3),cp(3),ref_bulk(4),ref_solid(4,2)
        REAL(wp), INTENT(IN) :: ref_ends(4),ref_factors(2,2),tolerance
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

    END SUBROUTINE compare_state

END PROGRAM test_runtime
