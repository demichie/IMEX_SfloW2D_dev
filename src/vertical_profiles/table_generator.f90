!> @brief Standalone generator of compact vertical-profile reference moment tables.
PROGRAM vertical_profile_generator
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp,n_solid,sutherland_flag
    USE constitutive_parameters_2d, ONLY : grav,pres,sp_gas_const_a,kin_visc_c,muRef_Suth,Tref_Suth,S_mu
    USE solid_transport_parameters_2d, ONLY : rho_s,diam_s,sp_heat_s
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity,settling_air_kinematic_viscosity
    USE table_io, ONLY : create_table,close_table,put_axis,put_moment,put_metadata
    USE table_sampling, ONLY : sample_axis_type,sample_tensor,insert_axis_node
    USE biagioli_profiles, ONLY : biagioli_moments
    USE cerminara_profiles, ONLY : cerminara_moments
    USE keim_profiles, ONLY : keim_moments,keim_transition_depth
    IMPLICIT NONE

    CHARACTER(32) :: family=''
    CHARACTER(1024) :: input_path,output_path
    CHARACTER(32) :: carrier
    INTEGER :: n_h=0,n_u=0,n_t=0,n_x=0,n_b=0,panels=32,unit,nc,ios
    REAL(wp) :: h_min=-1.0_wp,h_max=-1.0_wp,u_min=-1.0_wp,u_max=-1.0_wp
    REAL(wp) :: t_min=-1.0_wp,t_max=-1.0_wp,x_min=0.0_wp,x_max=-1.0_wp,b_min=-1.0_wp,b_max=-1.0_wp
    REAL(wp) :: ks=-1.0_wp,cf=-1.0_wp,kappa=-1.0_wp,beta=-1.0_wp
    REAL(wp) :: shape_a=-1.0_wp,chi=-1.0_wp,phi=-1.0_wp,zeta=-1.0_wp
    REAL(wp) :: soil_temperature=-1.0_wp,thermal_n=-1.0_wp,thermal_m=-1.0_wp,k_fl=-1.0_wp,k_soil=-1.0_wp
    REAL(wp) :: quadrature_tolerance=1.0E-8_wp,interpolation_tolerance=1.0E-3_wp
    REAL(wp) :: max_solid_volume_fraction=-1.0_wp,worst=0.0_wp
    LOGICAL :: adaptive=.TRUE.
    INTEGER :: max_axis_nodes=257,max_table_values=10000000,max_refinement_passes=20,refinement_passes=0
    REAL(wp), ALLOCATABLE :: basal_bounds(:)
    TYPE(mass_exchange_config_type) :: mass_config

    NAMELIST /table/ family,n_h,n_u,n_t,n_x,n_b,panels,h_min,h_max,u_min,u_max,t_min,t_max,                            &
        x_min,x_max,b_min,b_max,ks,cf,kappa,beta,shape_a,chi,phi,zeta,soil_temperature,thermal_n,thermal_m,            &
        k_fl,k_soil,quadrature_tolerance,interpolation_tolerance,max_solid_volume_fraction,                            &
        n_solid,grav,pres,sp_gas_const_a,kin_visc_c,sutherland_flag,muRef_Suth,Tref_Suth,S_mu,                         &
        adaptive,max_axis_nodes,max_table_values,max_refinement_passes
    NAMELIST /particles/ rho_s,diam_s,sp_heat_s

    n_solid=0
    grav=-1.0_wp
    pres=-1.0_wp
    sp_gas_const_a=-1.0_wp
    kin_visc_c=-1.0_wp
    muRef_Suth=-1.0_wp
    Tref_Suth=-1.0_wp
    S_mu=-1.0_wp
    sutherland_flag=.FALSE.
    IF (COMMAND_ARGUMENT_COUNT()/=2) ERROR STOP 'usage: vertical_profile_generator CONFIG.nml OUTPUT.nc'
    CALL GET_COMMAND_ARGUMENT(1,input_path)
    CALL GET_COMMAND_ARGUMENT(2,output_path)
    OPEN(NEWUNIT=unit,FILE=TRIM(input_path),STATUS='OLD',ACTION='READ',IOSTAT=ios)
    IF (ios/=0) ERROR STOP 'cannot open generator configuration'
    READ(unit,NML=table,IOSTAT=ios)
    IF (ios/=0) ERROR STOP 'invalid table namelist'
    IF (ANY(.NOT.ieee_is_finite([h_min,h_max,u_min,u_max,t_min,t_max,x_min,x_max,b_min,b_max,                          &
        ks,cf,kappa,beta,shape_a,chi,phi,zeta,soil_temperature,thermal_n,thermal_m,k_fl,k_soil,                        &
        quadrature_tolerance,interpolation_tolerance,max_solid_volume_fraction,grav,pres,sp_gas_const_a,               &
        kin_visc_c,muRef_Suth,Tref_Suth,S_mu]))) ERROR STOP 'nonfinite generator configuration'
    IF (panels<1 .OR. quadrature_tolerance<=0.0_wp .OR. interpolation_tolerance<=0.0_wp)                               &
        ERROR STOP 'invalid numerical accuracy configuration'

    IF (max_axis_nodes<2 .OR. max_table_values<1 .OR. max_refinement_passes<0)                                         &
        ERROR STOP 'invalid adaptive sampling limits'

    SELECT CASE (TRIM(family))
    CASE ('uniform')
        carrier='any'
    CASE ('biagioli')
        carrier='lava'
    CASE ('cerminara')
        carrier='gas_uniform_composition'
    CASE ('keim')
        carrier='air'
        IF (n_solid<1) ERROR STOP 'Keim requires a particle catalog'
        ALLOCATE(rho_s(n_solid),diam_s(n_solid),sp_heat_s(n_solid))
        rho_s=-1.0_wp
        diam_s=-1.0_wp
        sp_heat_s=-1.0_wp
        READ(unit,NML=particles,IOSTAT=ios)
        IF (ios/=0) ERROR STOP 'invalid particles namelist'
        IF (ANY(.NOT.ieee_is_finite(rho_s)) .OR. ANY(.NOT.ieee_is_finite(diam_s)) .OR.                                 &
            ANY(.NOT.ieee_is_finite(sp_heat_s))) ERROR STOP 'nonfinite particle catalog'
        IF (ANY(rho_s<=0.0_wp) .OR. ANY(diam_s<=0.0_wp) .OR. ANY(sp_heat_s<=0.0_wp))                                   &
            ERROR STOP 'invalid particle catalog'
    CASE DEFAULT
        ERROR STOP 'unsupported profile family'
    END SELECT

    CLOSE(unit)
    CALL create_table(TRIM(output_path),TRIM(family),TRIM(carrier),nc)
    CALL put_metadata(nc,'quadrature_panels',panels)
    CALL put_metadata(nc,'quadrature_tolerance',quadrature_tolerance)
    CALL put_metadata(nc,'interpolation_tolerance',interpolation_tolerance)
    CALL put_metadata(nc,'adaptive_sampling',MERGE(1,0,adaptive))
    CALL put_metadata(nc,'max_axis_nodes',max_axis_nodes)
    CALL put_metadata(nc,'max_table_values',max_table_values)
    CALL put_metadata(nc,'max_refinement_passes',max_refinement_passes)

    SELECT CASE (TRIM(family))
    CASE ('uniform')
        CALL generate_uniform()
    CASE ('biagioli')
        CALL generate_biagioli()
    CASE ('cerminara')
        CALL generate_cerminara()
    CASE ('keim')
        CALL generate_keim()
    END SELECT

    CALL put_metadata(nc,'refinement_passes',refinement_passes)
    CALL put_metadata(nc,'max_scaled_midpoint_error',worst)
    WRITE(*,*) 'Maximum scaled midpoint error:',worst
    IF (worst>interpolation_tolerance) ERROR STOP 'table resolution insufficient: refine axes'
    CALL close_table(nc)
    WRITE(*,*) 'Reference table written: ',TRIM(output_path)

CONTAINS

    !> @brief Construct a linearly spaced independent coordinate.
    !> @param[in] lo Lower coordinate.
    !> @param[in] hi Upper coordinate.
    !> @param[in] count Initial sample count; zero selects three nodes in adaptive mode.
    !> @return Monotone axis of the requested length.
    FUNCTION axis(lo,hi,count) RESULT(values)
        REAL(wp), INTENT(IN) :: lo,hi
        INTEGER, INTENT(IN) :: count
        REAL(wp), ALLOCATABLE :: values(:)
        INTEGER :: i,n

        n=count
        IF (adaptive .AND. count==0) n=3
        IF (n<2 .OR. n>max_axis_nodes .OR. hi<=lo) ERROR STOP 'invalid coordinate range or axis limit'
        ALLOCATE(values(n))

        DO i=1,n
            values(i)=lo+(hi-lo)*REAL(i-1,wp)/REAL(n-1,wp)
        END DO

        values(1)=lo
        values(n)=hi

    END FUNCTION axis

    !> @brief Write the common scalar moments of uniform temperature.
    SUBROUTINE isothermal_data()
        CALL put_moment(nc,'isothermal_unit','bulk_f1 bulk_t bulk_ft solid_t temperature_bottom temperature_top',1.0_wp)
        CALL put_moment(nc,'zero_bottom_speed','f_bottom',0.0_wp)

    END SUBROUTINE isothermal_data

    !> @brief Generate exact constants for the uniform reference.
    SUBROUTINE generate_uniform()
        CALL put_moment(nc,'unit','bulk_f1 bulk_f2 bulk_t bulk_ft solid_f1 solid_f2 solid_t solid_ft',1.0_wp)
        CALL put_moment(nc,'endpoints',                                                                                &
            'f_bottom f_top temperature_bottom temperature_top solid_bottom_factor solid_top_factor',1.0_wp)
        CALL put_metadata(nc,'domain_kind','composition_simplex')
        CALL put_metadata(nc,'solid_layout','shared')

    END SUBROUTINE generate_uniform

    !> @brief Generate lava moments on the requested or refined temperature axis.
    SUBROUTINE generate_biagioli()
        TYPE(sample_axis_type) :: axes(1)
        REAL(wp), ALLOCATABLE :: data(:,:,:,:)
        INTEGER :: dim

        IF (t_min<soil_temperature .OR. soil_temperature<=0.0_wp) ERROR STOP 'invalid hot-lava temperature range'
        axes(1)%nodes=axis(t_min,t_max,n_t)
        CALL sample_tensor(axes,eval_biagioli,3,interpolation_tolerance,adaptive,max_axis_nodes,                       &
            max_table_values,max_refinement_passes,data,worst,refinement_passes)
        CALL put_axis(nc,'temperature','K',axes(1)%nodes,dim)
        CALL put_metadata(nc,'soil_temperature',soil_temperature)
        CALL put_metadata(nc,'thermal_n',thermal_n)
        CALL put_metadata(nc,'thermal_m',thermal_m)
        CALL put_metadata(nc,'k_fl',k_fl)
        CALL put_metadata(nc,'k_soil',k_soil)
        CALL put_metadata(nc,'domain_kind','composition_simplex')
        CALL put_metadata(nc,'solid_layout','shared')
        CALL put_metadata(nc,'basal_condition','stationary thermal interface with ground')
        CALL put_moment(nc,'unit','bulk_f1 bulk_t solid_f1 solid_t solid_bottom_factor solid_top_factor',1.0_wp)
        CALL put_moment(nc,'velocity_second','bulk_f2 solid_f2',1.2_wp)
        CALL put_moment(nc,'velocity_bottom','f_bottom',0.0_wp)
        CALL put_moment(nc,'velocity_top','f_top',1.5_wp)
        CALL put_moment(nc,'thermal_advection','bulk_ft solid_ft',data(1,:,1,1),[dim])
        CALL put_moment(nc,'temperature_bottom','temperature_bottom',data(2,:,1,1),[dim])
        CALL put_moment(nc,'temperature_top','temperature_top',data(3,:,1,1),[dim])

    END SUBROUTINE generate_biagioli

    !> @brief Evaluate nonconstant Biagioli fields at a sampling point.
    !> @param[in] point Temperature and unused coordinates.
    !> @param[out] values Thermal advection and two endpoint temperature factors.
    SUBROUTINE eval_biagioli(point,values)
        REAL(wp), INTENT(IN) :: point(3)
        REAL(wp), INTENT(OUT) :: values(:)
        REAL(wp) :: bulk(4),ends(4)

        CALL biagioli_moments(point(1),soil_temperature,thermal_n,thermal_m,k_fl,k_soil,bulk,ends)
        values=[bulk(4),ends(3:4)]

    END SUBROUTINE eval_biagioli

    !> @brief Generate composition-dependent moments on the reduced Cerminara coordinates.
    SUBROUTINE generate_cerminara()
        TYPE(sample_axis_type) :: axes(2)
        REAL(wp), ALLOCATABLE :: data(:,:,:,:)
        REAL(wp) :: bulk(4),ends(4),solid(4),factors(2),alpha_b
        INTEGER :: dx,db

        IF (max_solid_volume_fraction<=0.0_wp .OR. max_solid_volume_fraction>=1.0_wp)                                  &
            ERROR STOP 'specify the validated dilute volume-fraction limit'
        axes(1)%nodes=axis(x_min,x_max,n_x)
        axes(2)%nodes=axis(b_min,b_max,n_b)

        ! Basal volume fraction increases with Xs and decreases with b.
        CALL cerminara_moments(x_max,b_min,shape_a,chi,phi,zeta,panels,quadrature_tolerance,bulk,ends,solid,factors)
        alpha_b=(1.0_wp-b_min)*x_max/(1.0_wp-b_min*x_max)*factors(1)
        IF (alpha_b>max_solid_volume_fraction) ERROR STOP 'Cerminara domain includes excessive basal concentration'
        CALL sample_tensor(axes,eval_cerminara,4,interpolation_tolerance,adaptive,max_axis_nodes,                      &
            max_table_values,max_refinement_passes,data,worst,refinement_passes)
        CALL put_axis(nc,'total_solid_mass_fraction','1',axes(1)%nodes,dx)
        CALL put_axis(nc,'density_contrast','1',axes(2)%nodes,db)
        CALL put_metadata(nc,'shape_a',shape_a)
        CALL put_metadata(nc,'chi',chi)
        CALL put_metadata(nc,'phi',phi)
        CALL put_metadata(nc,'zeta',zeta)
        CALL put_metadata(nc,'max_solid_volume_fraction',max_solid_volume_fraction)
        CALL put_metadata(nc,'domain_kind','rectangular_reduced')
        CALL put_metadata(nc,'solid_layout','shared')
        CALL put_metadata(nc,'basal_condition','prescribed no-slip velocity shape')
        CALL isothermal_data()
        CALL put_moment(nc,'velocity_second','bulk_f2',bulk(2))
        CALL put_moment(nc,'velocity_top','f_top',ends(2))
        CALL put_moment(nc,'solid_first','solid_f1 solid_ft',data(1,:,:,1),[dx,db])
        CALL put_moment(nc,'solid_second','solid_f2',data(2,:,:,1),[dx,db])
        CALL put_moment(nc,'solid_bottom','solid_bottom_factor',data(3,:,:,1),[dx,db])
        CALL put_moment(nc,'solid_top','solid_top_factor',data(4,:,:,1),[dx,db])

    END SUBROUTINE generate_cerminara

    !> @brief Evaluate composition-dependent Cerminara moments.
    !> @param[in] point Total solid mass fraction, density contrast and unused coordinate.
    !> @param[out] values First and second solid moments and boundary factors.
    SUBROUTINE eval_cerminara(point,values)
        REAL(wp), INTENT(IN) :: point(3)
        REAL(wp), INTENT(OUT) :: values(:)
        REAL(wp) :: bulk(4),ends(4),solid(4),factors(2)

        CALL cerminara_moments(point(1),point(2),shape_a,chi,phi,zeta,panels,quadrature_tolerance,                     &
            bulk,ends,solid,factors)
        values=[solid(1:2),factors]

    END SUBROUTINE eval_cerminara

    !> @brief Generate class-dependent Keim moments with the existing terminal-settling kernel.
    SUBROUTINE generate_keim()
        TYPE(sample_axis_type) :: axes(3)
        REAL(wp), ALLOCATABLE :: data(:,:,:,:)
        REAL(wp) :: ww,rho_c_min,nu_min,transition
        INTEGER :: c,dh,du,dt,idx
        CHARACTER(16) :: suffix

        IF (MIN(h_min,u_min,t_min,ks,cf,kappa,beta,pres,sp_gas_const_a,grav)<=0.0_wp)                                  &
            ERROR STOP 'invalid Keim physical configuration'
        IF (max_solid_volume_fraction<=0.0_wp .OR. max_solid_volume_fraction>=1.0_wp)                                  &
            ERROR STOP 'specify the validated dilute volume-fraction limit'
        IF (MINVAL(rho_s)<=pres/(sp_gas_const_a*t_min)) ERROR STOP 'particles must be denser than carrier'

        IF (sutherland_flag) THEN
            IF (MIN(muRef_Suth,Tref_Suth)<=0.0_wp .OR. S_mu<0.0_wp) ERROR STOP 'invalid Sutherland parameters'
        ELSE
            IF (kin_visc_c<=0.0_wp) ERROR STOP 'invalid carrier viscosity'
        END IF

        mass_config%deposition%collective_settling_flag=.FALSE.
        axes(1)%nodes=axis(h_min,h_max,n_h)
        axes(2)%nodes=axis(u_min,u_max,n_u)
        axes(3)%nodes=axis(t_min,t_max,n_t)
        transition=keim_transition_depth(h_min,h_max,ks,cf,kappa)

        IF (adaptive .AND. transition>0.0_wp) CALL insert_axis_node(axes(1),transition,max_axis_nodes)
        CALL put_metadata(nc,'transition_depth',transition)
        CALL put_metadata(nc,'ks',ks)
        CALL put_metadata(nc,'cf',cf)
        CALL put_metadata(nc,'kappa',kappa)
        CALL put_metadata(nc,'beta',beta)
        CALL put_metadata(nc,'pressure',pres)
        CALL put_metadata(nc,'air_gas_constant',sp_gas_const_a)
        CALL put_metadata(nc,'gravity',grav)
        CALL put_metadata(nc,'sutherland_flag',MERGE(1,0,sutherland_flag))

        IF (sutherland_flag) THEN
            CALL put_metadata(nc,'muRef_Suth',muRef_Suth)
            CALL put_metadata(nc,'Tref_Suth',Tref_Suth)
            CALL put_metadata(nc,'S_mu',S_mu)
        ELSE
            CALL put_metadata(nc,'kin_visc_c',kin_visc_c)
        END IF

        CALL put_metadata(nc,'settling_law','IMEX Schiller-Naumann, no collective correction')
        CALL put_metadata(nc,'n_solid',n_solid)
        CALL put_metadata(nc,'max_solid_volume_fraction',max_solid_volume_fraction)
        CALL put_metadata(nc,'domain_kind','bounded_basal_volume')
        CALL put_metadata(nc,'solid_layout','per_class')
        CALL put_metadata(nc,'basal_condition','fixed rough bed')
        CALL isothermal_data()

        ALLOCATE(basal_bounds(n_solid))
        rho_c_min=pres/(sp_gas_const_a*t_max)
        nu_min=MIN(settling_air_kinematic_viscosity(t_min),settling_air_kinematic_viscosity(t_max))

        DO c=1,n_solid
            WRITE(suffix,'(I0)') c
            CALL put_metadata(nc,'rho_s_'//TRIM(suffix),rho_s(c))
            CALL put_metadata(nc,'diam_s_'//TRIM(suffix),diam_s(c))
            CALL put_metadata(nc,'cp_s_'//TRIM(suffix),sp_heat_s(c))

            ! Bound terminal speed with the lowest carrier density and viscosity.
            ! g_b <= 1+lambda, and the diffusivity is bounded below by the roughness term.
            ww=settling_velocity(mass_config,diam_s(c),rho_s(c),rho_c_min,1.0_wp/nu_min)
            basal_bounds(c)=1.0_wp+ww*h_max/(beta*kappa*u_min*SQRT(cf)*ks/60.0_wp)
            CALL put_metadata(nc,'basal_bound_'//TRIM(suffix),basal_bounds(c))
        END DO

        CALL sample_tensor(axes,eval_keim,2+4*n_solid,interpolation_tolerance,adaptive,max_axis_nodes,                 &
            max_table_values,max_refinement_passes,data,worst,refinement_passes)
        CALL put_axis(nc,'thickness','m',axes(1)%nodes,dh)
        CALL put_axis(nc,'speed','m s-1',axes(2)%nodes,du)
        CALL put_axis(nc,'temperature','K',axes(3)%nodes,dt)
        CALL put_moment(nc,'velocity_second','bulk_f2',data(1,:,1,1),[dh])
        CALL put_moment(nc,'velocity_top','f_top',data(2,:,1,1),[dh])

        DO c=1,n_solid
            idx=2+4*(c-1)
            WRITE(suffix,'(I0)') c
            CALL put_moment(nc,'solid_first_'//TRIM(suffix),'solid_f1_'//TRIM(suffix)//' solid_ft_'//TRIM(suffix),     &
                data(idx+1,:,:,:),[dh,du,dt])
            CALL put_moment(nc,'solid_second_'//TRIM(suffix),'solid_f2_'//TRIM(suffix),                                &
                data(idx+2,:,:,:),[dh,du,dt])
            CALL put_moment(nc,'solid_bottom_'//TRIM(suffix),'solid_bottom_factor_'//TRIM(suffix),                     &
                data(idx+3,:,:,:),[dh,du,dt])
            CALL put_moment(nc,'solid_top_'//TRIM(suffix),'solid_top_factor_'//TRIM(suffix),                           &
                data(idx+4,:,:,:),[dh,du,dt])
        END DO

    END SUBROUTINE generate_keim

    !> @brief Evaluate Keim moments for every solid class on a common coordinate.
    !> @param[in] point Thickness, speed and temperature.
    !> @param[out] values Whole-volume velocity fields and four fields per solid class.
    SUBROUTINE eval_keim(point,values)
        REAL(wp), INTENT(IN) :: point(3)
        REAL(wp), INTENT(OUT) :: values(:)
        REAL(wp) :: bulk(4),ends(4),solid(4),factors(2),rho_c,inv_nu,ws
        INTEGER :: c,idx

        rho_c=pres/(sp_gas_const_a*point(3))
        inv_nu=1.0_wp/settling_air_kinematic_viscosity(point(3))

        DO c=1,n_solid
            ws=settling_velocity(mass_config,diam_s(c),rho_s(c),rho_c,inv_nu)
            CALL keim_moments(point(1),point(2),ks,cf,kappa,beta,ws,panels,quadrature_tolerance,                       &
                bulk,ends,solid,factors)
            IF (factors(1)>basal_bounds(c)) ERROR STOP 'Keim basal bound violated'
            idx=2+4*(c-1)
            values(idx+1:idx+4)=[solid(1:2),factors]
        END DO

        values(1:2)=[bulk(2),ends(2)]

    END SUBROUTINE eval_keim

END PROGRAM vertical_profile_generator
