!> @brief Offline Keim polydisperse family configuration and table generation.
MODULE keim_generator
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE constitutive_parameters_2d, ONLY : grav,pres,sp_gas_const_a,kin_visc_c,muRef_Suth,Tref_Suth,S_mu
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity
    USE gas_transport_2d, ONLY : carrier_kinematic_viscosity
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
        INTEGER :: n_h,n_ratio,n_t,n_solid
        REAL(wp) :: h_min,h_max,u_min,u_max,t_min,t_max,ks,cf,kappa,beta,max_solid_volume_fraction,transition_ratio
        REAL(wp), ALLOCATABLE :: rho_s(:),diam_s(:),sp_heat_s(:)
        LOGICAL :: log_h,log_ratio,uniform_concentration
        TYPE(mass_exchange_config_type) :: mass_config
        TYPE(sample_axis_type) :: axes(2),temperature_axis(1)
        REAL(wp), ALLOCATABLE :: data(:,:,:,:),settling_data(:,:,:,:),settling_upper(:,:)
        LOGICAL, ALLOCATABLE :: relative_settling(:)
        REAL(wp) :: transition,ratio_min,ratio_max,settling_error,profile_error
        INTEGER :: c,dh,dr,dt,settling_passes,profile_passes
        CHARACTER(16) :: suffix

        NAMELIST /keim_parameters/ n_h,n_ratio,n_t,h_min,h_max,u_min,u_max,t_min,t_max,ks,cf,kappa,beta,               &
            grav,pres,sp_gas_const_a,kin_visc_c,sutherland_flag,muRef_Suth,Tref_Suth,S_mu,n_solid,                     &
            max_solid_volume_fraction,transition_ratio,log_h,log_ratio,uniform_concentration
        NAMELIST /particles/ rho_s,diam_s,sp_heat_s

        n_h=0
        n_ratio=0
        n_t=0
        n_solid=0
        log_h=.FALSE.
        log_ratio=.TRUE.
        uniform_concentration=.FALSE.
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
        IF (u_max<=u_min) ERROR STOP 'invalid Keim speed range'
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
        ! Reserve one quarter of the probe tolerance for the temperature lookup.
        temperature_axis(1)%nodes=initial_axis(t_min,t_max,n_t,options)
        ALLOCATE(relative_settling(n_solid))
        relative_settling=.TRUE.
        CALL sample_tensor(temperature_axis,eval_settling,n_solid,0.25_wp*options%interpolation_tolerance,             &
            options%adaptive,options%max_axis_nodes,options%max_table_values,options%max_refinement_passes,            &
            settling_data,settling_error,settling_passes,relative_settling)
        IF (settling_error>0.25_wp*options%interpolation_tolerance)                                                    &
            ERROR STOP 'table resolution insufficient: refine temperature axis'
        CALL prepare_ratio_domain()
        axes(1)%nodes=initial_axis(h_min,h_max,n_h,options,log_h)
        axes(2)%nodes=initial_axis(ratio_min,ratio_max,n_ratio,options,log_ratio)
        transition=keim_transition_depth(h_min,h_max,ks,cf,kappa)

        IF (options%adaptive .AND. transition>0.0_wp) CALL insert_axis_node(axes(1),transition,options%max_axis_nodes)
        CALL put_metadata(nc,'transition_depth',transition)
        CALL put_metadata(nc,'log_h',MERGE(1,0,log_h))
        CALL put_metadata(nc,'log_ratio',MERGE(1,0,log_ratio))
        CALL put_metadata(nc,'ks',ks)
        CALL put_metadata(nc,'cf',cf)
        CALL put_metadata(nc,'kappa',kappa)
        CALL put_metadata(nc,'beta',beta)
        CALL put_metadata(nc,'sediment_diffusivity','mean_density_stress_gradient')

        IF (uniform_concentration) THEN
            CALL put_metadata(nc,'solid_profile','uniform_control')
        ELSE
            CALL put_metadata(nc,'solid_profile','exponential')
        END IF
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
        CALL put_metadata(nc,'solid_layout','species_coordinate')
        CALL put_metadata(nc,'species_coordinate','settling_ratio')
        CALL put_metadata(nc,'species_coordinate_operation','divide_by_speed')
        CALL put_metadata(nc,'species_coordinate_numerator','settling_speed')
        CALL put_metadata(nc,'species_coordinate_upper_numerator','settling_speed_upper')
        CALL put_metadata(nc,'speed_min',u_min)
        CALL put_metadata(nc,'speed_max',u_max)
        CALL put_metadata(nc,'basal_condition','fixed rough bed')
        CALL write_isothermal_no_slip(nc)

        CALL put_axis(nc,'temperature','K',temperature_axis(1)%nodes,dt)

        DO c=1,n_solid
            WRITE(suffix,'(I0)') c
            CALL put_metadata(nc,'rho_s_'//TRIM(suffix),rho_s(c))
            CALL put_metadata(nc,'diam_s_'//TRIM(suffix),diam_s(c))
            CALL put_metadata(nc,'cp_s_'//TRIM(suffix),sp_heat_s(c))
            CALL put_moment(nc,'settling_speed_'//TRIM(suffix),'settling_speed_'//TRIM(suffix),                        &
                settling_data(c,:,1,1),[dt],'m s-1')
            CALL put_moment(nc,'settling_speed_upper_'//TRIM(suffix),'settling_speed_upper_'//TRIM(suffix),            &
                settling_upper(c,:),[dt],'m s-1')
        END DO

        ! All classes use the same normalized moments at their respective ratio.
        CALL sample_tensor(axes,eval_keim,8,0.75_wp*options%interpolation_tolerance,options%adaptive,                  &
            options%max_axis_nodes,options%max_table_values,options%max_refinement_passes,data,profile_error,          &
            profile_passes,[.FALSE.,.FALSE.,.TRUE.,.TRUE.,.FALSE.,.FALSE.,.FALSE.,.TRUE.])
        IF (profile_error>0.75_wp*options%interpolation_tolerance)                                                     &
            ERROR STOP 'table resolution insufficient: refine profile axes'
        CALL put_axis(nc,'thickness','m',axes(1)%nodes,dh)
        CALL put_axis(nc,'settling_ratio','1',axes(2)%nodes,dr)
        CALL put_moment(nc,'velocity_top','f_top',data(2,:,1,1),[dh])

        IF (uniform_concentration) THEN
            ! Keep the same certified coordinate domain and material catalogue.
            ! Exact aliases avoid storing identical constituent/bulk moments.
            CALL put_moment(nc,'velocity_second','bulk_f2 solid_f2',data(1,:,1,1),[dh])
            CALL put_moment(nc,'velocity_third','bulk_f3 solid_f3',data(7,:,1,1),[dh])
            CALL put_moment(nc,'uniform_solid','solid_f1 solid_ft solid_bottom_factor solid_top_factor',1.0_wp)
            CALL put_moment(nc,'basal_bound','basal_bound',1.0_wp)
        ELSE
            CALL put_moment(nc,'velocity_second','bulk_f2',data(1,:,1,1),[dh])
            CALL put_moment(nc,'velocity_third','bulk_f3',data(7,:,1,1),[dh])
            CALL put_moment(nc,'solid_first','solid_f1 solid_ft',data(3,:,:,1),[dh,dr])
            CALL put_moment(nc,'solid_second','solid_f2',data(4,:,:,1),[dh,dr])
            CALL put_moment(nc,'solid_third','solid_f3',data(8,:,:,1),[dh,dr])
            CALL put_moment(nc,'solid_bottom','solid_bottom_factor',data(5,:,:,1),[dh,dr])
            CALL put_moment(nc,'solid_top','solid_top_factor',data(6,:,:,1),[dh,dr])
            CALL write_local_bounds(data(5,:,:,1))
        END IF
        CALL put_metadata(nc,'settling_midpoint_error',settling_error)
        CALL put_metadata(nc,'profile_midpoint_error',profile_error)
        CALL put_metadata(nc,'settling_refinement_passes',settling_passes)
        CALL put_metadata(nc,'profile_refinement_passes',profile_passes)
        worst=MAX(settling_error,profile_error)
        refinement_passes=settling_passes+profile_passes
        CALL finish_reference_table(nc,options,worst,refinement_passes)

    CONTAINS

        !> @brief Evaluate the shared physical settling law at one temperature.
        !> @param[in] point Temperature in the first coordinate.
        !> @param[out] values Positive terminal speeds for all particle classes [m/s].
        SUBROUTINE eval_settling(point,values)
            REAL(wp), INTENT(IN) :: point(3)
            REAL(wp), INTENT(OUT) :: values(:)
            REAL(wp) :: rho_c,inv_nu
            INTEGER :: species

            rho_c=pres/(sp_gas_const_a*point(1))
            inv_nu=1.0_wp/carrier_kinematic_viscosity(point(1),rho_c,1.0_wp,[REAL(wp) ::])

            DO species=1,n_solid
                values(species)=settling_velocity(mass_config,diam_s(species),rho_s(species),rho_c,inv_nu)
            END DO

            IF (ANY(values<=0.0_wp)) ERROR STOP 'nonpositive Keim terminal speed'

        END SUBROUTINE eval_settling

        !> @brief Enclose exact and interpolated settling speeds on each temperature interval.
        SUBROUTINE prepare_ratio_domain()
            REAL(wp) :: tl,th,rho_lo,rho_hi,nu_lo,nu_hi,lower,upper
            INTEGER :: k,species,nt

            nt=SIZE(temperature_axis(1)%nodes)
            ALLOCATE(settling_upper(n_solid,nt))
            settling_upper=settling_data(:,:,1,1)
            ratio_min=HUGE(1.0_wp)
            ratio_max=0.0_wp

            DO k=1,nt-1
                tl=temperature_axis(1)%nodes(k)
                th=temperature_axis(1)%nodes(k+1)
                rho_lo=pres/(sp_gas_const_a*th)
                rho_hi=pres/(sp_gas_const_a*tl)
                ! Supported kinematic viscosities are constant or increasing with T.
                nu_lo=carrier_kinematic_viscosity(tl,rho_hi,1.0_wp,[REAL(wp) ::])
                nu_hi=carrier_kinematic_viscosity(th,rho_lo,1.0_wp,[REAL(wp) ::])

                DO species=1,n_solid
                    ! Terminal speed decreases with carrier density at fixed nu and with
                    ! nu at fixed carrier density. Independent extrema enclose nonmonotone w(T).
                    lower=settling_velocity(mass_config,diam_s(species),rho_s(species),rho_hi,1.0_wp/nu_hi)
                    upper=settling_velocity(mass_config,diam_s(species),rho_s(species),rho_lo,1.0_wp/nu_lo)
                    lower=MIN(lower,MINVAL(settling_data(species,k:k+1,1,1)))*(1.0_wp-1.0E-9_wp)
                    upper=MAX(upper,MAXVAL(settling_data(species,k:k+1,1,1)))*(1.0_wp+1.0E-9_wp)
                    IF (lower<=0.0_wp) ERROR STOP 'invalid lower terminal speed bound'
                    settling_upper(species,k:k+1)=MAX(settling_upper(species,k:k+1),upper)
                    ratio_min=MIN(ratio_min,lower/u_max)
                    ratio_max=MAX(ratio_max,upper/u_min)
                END DO
            END DO

            ! Round outward also at the ratio endpoints.
            ratio_min=ratio_min*(1.0_wp-1.0E-12_wp)
            ratio_max=ratio_max*(1.0_wp+1.0E-12_wp)

        END SUBROUTINE prepare_ratio_domain

        !> @brief Write a shared nodal envelope of conservative cellwise basal-factor bounds.
        !> @param[in] basal Raw sampled basal factors on the final axes.
        SUBROUTINE write_local_bounds(basal)
            REAL(wp), INTENT(IN) :: basal(:,:)
            REAL(wp), ALLOCATABLE :: envelope(:,:)
            REAL(wp) :: bound
            INTEGER :: i,j,nh,nr

            nh=SIZE(axes(1)%nodes)
            nr=SIZE(axes(2)%nodes)
            ALLOCATE(envelope(nh,nr))
            envelope=1.0_wp

            DO j=1,nr-1
                DO i=1,nh-1
                    bound=keim_basal_upper_bound(axes(1)%nodes(i),axes(1)%nodes(i+1),axes(2)%nodes(j+1),               &
                        ks,cf,kappa,beta)
                    IF (ANY(basal(i:i+1,j:j+1)>bound)) ERROR STOP 'Keim cell basal bound violated'
                    envelope(i:i+1,j:j+1)=MAX(envelope(i:i+1,j:j+1),bound)
                END DO
            END DO

            CALL put_moment(nc,'basal_bound','basal_bound',envelope,[dh,dr])

        END SUBROUTINE write_local_bounds

        !> @brief Evaluate normalized moments on the common thickness/settling-ratio grid.
        !> @param[in] point Thickness and dimensionless terminal-to-flow speed ratio.
        !> @param[out] values Existing six fields followed by bulk and solid third velocity moments.
        SUBROUTINE eval_keim(point,values)
            REAL(wp), INTENT(IN) :: point(3)
            REAL(wp), INTENT(OUT) :: values(:)
            REAL(wp) :: bulk(4),ends(4),solid(4),factors(2),b3,s3

            ! Sample the full closure in both modes so the velocity-only control
            ! uses exactly the same axes and bulk data as the full profile.
            CALL keim_moments(point(1),point(2),ks,cf,kappa,beta,options%panels,options%quadrature_tolerance,          &
                bulk,ends,solid,factors,b3,s3)
            values=[bulk(2),ends(2),solid(1:2),factors,b3,s3]

        END SUBROUTINE eval_keim

    END SUBROUTINE generate_keim

END MODULE keim_generator
