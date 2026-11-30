!> @brief Offline Keim polydisperse family configuration and table generation.
MODULE keim_generator
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE constitutive_parameters_2d, ONLY : grav,pres,sp_gas_const_a,kin_visc_c,muRef_Suth,Tref_Suth,S_mu
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity,settling_air_kinematic_viscosity
    USE table_io, ONLY : put_axis,put_moment,put_metadata
    USE table_generation, ONLY : table_options_type,begin_reference_table,finish_reference_table,initial_axis,         &
        write_isothermal_no_slip,write_thickness_domain
    USE table_sampling, ONLY : sample_axis_type,sample_tensor,insert_axis_node
    USE keim_profiles, ONLY : keim_moments,keim_transition_depth,keim_basal_upper_bound
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: generate_keim

CONTAINS

    !> @brief Read the Keim family parameters and generate a reference table.
    !> @param[in] unit Open configuration file, positioned after the common table group.
    !> @param[in] path New NetCDF output path.
    !> @param[in] options Validated common numerical settings.
    SUBROUTINE generate_keim(unit,path,options)
        INTEGER, INTENT(IN) :: unit
        CHARACTER(*), INTENT(IN) :: path
        TYPE(table_options_type), INTENT(IN) :: options
        INTEGER :: nc,ios,refinement_passes
        REAL(wp) :: worst
        INTEGER :: n_h,n_u,n_t,n_solid
        REAL(wp) :: h_min,h_max,u_min,u_max,t_min,t_max,ks,cf,kappa,beta,max_solid_volume_fraction,transition_ratio
        REAL(wp), ALLOCATABLE :: rho_s(:),diam_s(:),sp_heat_s(:)
        LOGICAL, ALLOCATABLE :: relative(:)
        LOGICAL :: log_h,log_u
        TYPE(mass_exchange_config_type) :: mass_config
        TYPE(sample_axis_type) :: axes(3)
        REAL(wp), ALLOCATABLE :: data(:,:,:,:)
        REAL(wp) :: transition
        INTEGER :: c,dh,du,dt,idx
        CHARACTER(16) :: suffix

        NAMELIST /keim_parameters/ n_h,n_u,n_t,h_min,h_max,u_min,u_max,t_min,t_max,ks,cf,kappa,beta,                   &
            grav,pres,sp_gas_const_a,kin_visc_c,sutherland_flag,muRef_Suth,Tref_Suth,S_mu,n_solid,                     &
            max_solid_volume_fraction,transition_ratio,log_h,log_u
        NAMELIST /particles/ rho_s,diam_s,sp_heat_s

        n_h=0
        n_u=0
        n_t=0
        n_solid=0
        log_h=.FALSE.
        log_u=.FALSE.
        h_min=-1.0_wp
        h_max=-1.0_wp
        transition_ratio=2.0_wp
        u_min=-1.0_wp
        u_max=-1.0_wp
        t_min=-1.0_wp
        t_max=-1.0_wp
        ks=-1.0_wp
        cf=-1.0_wp
        kappa=-1.0_wp
        beta=-1.0_wp
        max_solid_volume_fraction=-1.0_wp

        ! These properties are owned by the shared terminal-settling and viscosity kernels.
        grav=-1.0_wp
        pres=-1.0_wp
        sp_gas_const_a=-1.0_wp
        kin_visc_c=-1.0_wp
        muRef_Suth=-1.0_wp
        Tref_Suth=-1.0_wp
        S_mu=-1.0_wp
        sutherland_flag=.FALSE.
        READ(unit,NML=keim_parameters,IOSTAT=ios)
        IF (ios/=0) ERROR STOP 'invalid keim_parameters namelist'
        IF (ANY(.NOT.ieee_is_finite([h_min,h_max,u_min,u_max,t_min,t_max,ks,cf,kappa,beta,                             &
            max_solid_volume_fraction,grav,pres,sp_gas_const_a,kin_visc_c,muRef_Suth,Tref_Suth,S_mu])))                &
            ERROR STOP 'nonfinite generator configuration'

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

        CALL begin_reference_table(path,'keim','air',options,nc)
        CALL write_thickness_domain(nc,h_min,h_max,transition_ratio)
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
        axes(1)%nodes=initial_axis(h_min,h_max,n_h,options,log_h)
        axes(2)%nodes=initial_axis(u_min,u_max,n_u,options,log_u)
        axes(3)%nodes=initial_axis(t_min,t_max,n_t,options)
        transition=keim_transition_depth(h_min,h_max,ks,cf,kappa)

        IF (options%adaptive .AND. transition>0.0_wp) CALL insert_axis_node(axes(1),transition,options%max_axis_nodes)
        CALL put_metadata(nc,'transition_depth',transition)
        CALL put_metadata(nc,'log_h',MERGE(1,0,log_h))
        CALL put_metadata(nc,'log_u',MERGE(1,0,log_u))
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
        CALL put_metadata(nc,'domain_kind','local_basal_volume_bound')
        CALL put_metadata(nc,'solid_velocity_error','relative')
        CALL put_metadata(nc,'solid_layout','per_class')
        CALL put_metadata(nc,'basal_condition','fixed rough bed')
        CALL write_isothermal_no_slip(nc)

        ALLOCATE(relative(2+4*n_solid))
        relative=.FALSE.

        DO c=1,n_solid
            WRITE(suffix,'(I0)') c
            CALL put_metadata(nc,'rho_s_'//TRIM(suffix),rho_s(c))
            CALL put_metadata(nc,'diam_s_'//TRIM(suffix),diam_s(c))
            CALL put_metadata(nc,'cp_s_'//TRIM(suffix),sp_heat_s(c))
            ! Tiny positive solid velocity moments still determine constituent fluxes.
            idx=2+4*(c-1)
            relative(idx+1:idx+2)=.TRUE.
        END DO

        CALL sample_tensor(axes,eval_keim,2+4*n_solid,options%interpolation_tolerance,options%adaptive,                &
            options%max_axis_nodes,options%max_table_values,options%max_refinement_passes,data,worst,refinement_passes,&
            relative)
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
            CALL write_local_bounds(c,data(idx+3,:,:,:))
        END DO

        CALL finish_reference_table(nc,options,worst,refinement_passes)

    CONTAINS

        !> @brief Write a nodal envelope of conservative cellwise basal-factor bounds.
        !> @param[in] species One-based particle class.
        !> @param[in] basal Raw sampled basal factors on the final axes.
        SUBROUTINE write_local_bounds(species,basal)
            INTEGER, INTENT(IN) :: species
            REAL(wp), INTENT(IN) :: basal(:,:,:)
            REAL(wp), ALLOCATABLE :: envelope(:,:,:)
            REAL(wp) :: ws_hi,rho_c_min,nu_min,bound
            INTEGER :: i,j,k,nh,nu,nt
            CHARACTER(16) :: key

            nh=SIZE(axes(1)%nodes)
            nu=SIZE(axes(2)%nodes)
            nt=SIZE(axes(3)%nodes)
            ALLOCATE(envelope(nh,nu,nt))
            envelope=1.0_wp

            DO k=1,nt-1
                ! At fixed particle density the terminal speed increases as carrier density
                ! or kinematic viscosity decreases. The supported Sutherland nu increases with T.
                rho_c_min=pres/(sp_gas_const_a*axes(3)%nodes(k+1))
                nu_min=MIN(settling_air_kinematic_viscosity(axes(3)%nodes(k)),                                         &
                    settling_air_kinematic_viscosity(axes(3)%nodes(k+1)))
                ws_hi=settling_velocity(mass_config,diam_s(species),rho_s(species),rho_c_min,1.0_wp/nu_min)
                ws_hi=ws_hi*(1.0_wp+1.0E-9_wp)

                DO j=1,nu-1
                    DO i=1,nh-1
                        bound=keim_basal_upper_bound(axes(1)%nodes(i),axes(1)%nodes(i+1),axes(2)%nodes(j),             &
                            ks,cf,kappa,beta,ws_hi)
                        IF (ANY(basal(i:i+1,j:j+1,k:k+1)>bound)) ERROR STOP 'Keim cell basal bound violated'
                        ! All eight vertices receive at least this cell's bound. Interpolation
                        ! of the resulting envelope therefore cannot undershoot the cell bound.
                        envelope(i:i+1,j:j+1,k:k+1)=MAX(envelope(i:i+1,j:j+1,k:k+1),bound)
                    END DO
                END DO
            END DO

            WRITE(key,'(I0)') species
            CALL put_moment(nc,'basal_bound_'//TRIM(key),'basal_bound_'//TRIM(key),envelope,[dh,du,dt])

        END SUBROUTINE write_local_bounds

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
                CALL keim_moments(point(1),point(2),ks,cf,kappa,beta,ws,options%panels,options%quadrature_tolerance,   &
                    bulk,ends,solid,factors)
                idx=2+4*(c-1)
                values(idx+1:idx+4)=[solid(1:2),factors]
            END DO

            values(1:2)=[bulk(2),ends(2)]

        END SUBROUTINE eval_keim

    END SUBROUTINE generate_keim

END MODULE keim_generator
