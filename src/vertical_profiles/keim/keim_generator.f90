!> @file keim_generator.f90
!> @brief Offline polydisperse Keim profile and settling-table generation.
!> @details Uses the production carrier transport and terminal-speed laws with a
!> zero-to-two additional-gas simplex. Separates the temperature/composition
!> settling fields from the common thickness/settling-ratio moments.
!> Stores nominal terminal speeds, upper envelopes, basal bounds and
!> compatibility metadata; the uniform-concentration control shares axes.

!> @brief Offline Keim polydisperse family configuration and table generation.
!> @details Uses the production carrier transport and terminal-speed laws with a
!> zero-to-two additional-gas simplex. Separates the temperature/composition
!> settling fields from the common thickness/settling-ratio moments.
!> Stores nominal terminal speeds, upper envelopes, basal bounds and
!> compatibility metadata; the uniform-concentration control shares axes.
MODULE keim_generator
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE constitutive_parameters_2d, ONLY : grav,pres,sp_gas_const_a,kin_visc_c,muRef_Suth,Tref_Suth,S_mu
    USE constitutive_parameters_2d, ONLY : sp_gas_const_g,gas_viscosity_model
    USE composition_mesh, ONLY : simplex_vertex_count,simplex_cell_count,simplex_vertex,simplex_cell,simplex_stencil
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity
    USE gas_transport_2d, ONLY : carrier_kinematic_viscosity,carrier_transport_bounds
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
    !> @details Read physical, particle and gas catalogs and validate their ranges.
    !> Sample terminal speeds at packed composition vertices and refine the
    !> temperature axis, composition resolution and slopes using independent
    !> probes. Enclose the speed ratio domain over all physical cells, insert
    !> any logarithmic-layer transition into the adaptive thickness axis,
    !> and sample the shared profile moments. Write fields at independent
    !> ranks, physical metadata, upper settling and basal envelopes. The
    !> velocity-only control preserves the same sampled axes and bulk moments.
    !> @param[in] unit Open configuration file, positioned after the common table group.
    !> @param[in] path New NetCDF output path.
    !> @param[in] options Validated common numerical settings.
    SUBROUTINE generate_keim(unit,path,options)

        !> Open configuration file, positioned after the common table group.
        INTEGER, INTENT(IN) :: unit

        !> New NetCDF output path.
        CHARACTER(*), INTENT(IN) :: path

        !> Validated common numerical settings.
        TYPE(table_options_type), INTENT(IN) :: options
        INTEGER :: nc,ios,refinement_passes
        REAL(wp) :: worst
        INTEGER :: n_h,n_ratio,n_t,n_solid,n_add_gas,n_composition,nv,nfields
        REAL(wp) :: h_min,h_max,u_min,u_max,t_min,t_max,ks,cf,kappa,beta,max_solid_volume_fraction,transition_ratio
        REAL(wp), ALLOCATABLE :: rho_s(:),diam_s(:),sp_heat_s(:)
        LOGICAL :: log_h,log_ratio,uniform_concentration
        TYPE(mass_exchange_config_type) :: mass_config
        TYPE(sample_axis_type) :: axes(2),temperature_axis(1)
        REAL(wp), ALLOCATABLE :: data(:,:,:,:),settling_data(:,:,:,:),settling_upper(:,:),gas_vertices(:,:)
        LOGICAL, ALLOCATABLE :: split_temperature(:)
        LOGICAL, ALLOCATABLE :: relative_settling(:)
        REAL(wp) :: transition,ratio_min,ratio_max,settling_error,profile_error,settling_slope_tolerance
        REAL(wp) :: temperature_error,composition_error,t_slope_error,y_slope_error,y(2),midpoint
        INTEGER :: pass_count,k,n_temperature,dcomposition
        INTEGER :: c,dh,dr,dt,settling_passes,profile_passes
        CHARACTER(16) :: suffix

        NAMELIST /keim_parameters/ n_h,n_ratio,n_t,h_min,h_max,u_min,u_max,t_min,t_max,ks,cf,kappa,beta,               &
            grav,pres,sp_gas_const_a,kin_visc_c,sutherland_flag,muRef_Suth,Tref_Suth,S_mu,n_solid,                     &
            max_solid_volume_fraction,transition_ratio,log_h,log_ratio,uniform_concentration,                          &
            n_add_gas,n_composition,settling_slope_tolerance
        NAMELIST /particles/ rho_s,diam_s,sp_heat_s
        NAMELIST /gas_species/ sp_gas_const_g,gas_viscosity_model

        n_h=0
        n_ratio=0
        n_t=0
        n_solid=0
        n_add_gas=0
        n_composition=0
        settling_slope_tolerance=0.05_wp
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

        IF (n_add_gas<0 .OR. n_add_gas>2) ERROR STOP 'Keim supports zero to two additional gases'
        IF (.NOT.ieee_is_finite(settling_slope_tolerance) .OR. settling_slope_tolerance<=0.0_wp)                       &
            ERROR STOP 'invalid settling slope tolerance'
        IF (ALLOCATED(sp_gas_const_g)) DEALLOCATE(sp_gas_const_g)
        IF (ALLOCATED(gas_viscosity_model)) DEALLOCATE(gas_viscosity_model)
        ALLOCATE(sp_gas_const_g(n_add_gas),gas_viscosity_model(n_add_gas))
        sp_gas_const_g=-1.0_wp
        gas_viscosity_model=''

        IF (n_add_gas>0) THEN
            READ(unit,NML=gas_species,IOSTAT=ios)
            IF (ios/=0) ERROR STOP 'invalid gas_species namelist'
            IF (ANY(.NOT.ieee_is_finite(sp_gas_const_g)) .OR. ANY(sp_gas_const_g<=0.0_wp))                             &
                ERROR STOP 'invalid additional gas constants'
            IF (sutherland_flag) THEN
                DO c=1,n_add_gas
                    IF (gas_viscosity_model(c)/='H2O' .AND. gas_viscosity_model(c)/='CO2')                             &
                        ERROR STOP 'Keim gas viscosity model must be H2O or CO2'
                END DO
            END IF
            IF (n_composition==0 .AND. options%adaptive) n_composition=10
        END IF

        IF (simplex_vertex_count(n_add_gas,n_composition)==0) ERROR STOP 'invalid Keim composition resolution'
        IF (n_add_gas==0) THEN
            CALL begin_reference_table(path,'keim','air',options,nc)
        ELSE
            CALL begin_reference_table(path,'keim','gas_mixture',options,nc)
        END IF
        CALL write_thickness_domain(nc,h_min,h_max,transition_ratio)
        IF (u_max<=u_min) ERROR STOP 'invalid Keim speed range'
        IF (MIN(h_min,u_min,t_min,ks,cf,kappa,beta,pres,sp_gas_const_a,grav)<=0.0_wp)                                  &
            ERROR STOP 'invalid Keim physical configuration'
        IF (max_solid_volume_fraction<=0.0_wp .OR. max_solid_volume_fraction>=1.0_wp)                                  &
            ERROR STOP 'specify the validated dilute volume-fraction limit'
        IF (MINVAL(rho_s)<=pres/(MINVAL([sp_gas_const_a,sp_gas_const_g])*t_min))                                       &
            ERROR STOP 'particles must be denser than carrier'

        IF (sutherland_flag) THEN
            IF (MIN(muRef_Suth,Tref_Suth)<=0.0_wp .OR. S_mu<0.0_wp) ERROR STOP 'invalid Sutherland parameters'
        ELSE
            IF (kin_visc_c<=0.0_wp) ERROR STOP 'invalid carrier viscosity'
        END IF

        mass_config%deposition%collective_settling_flag=.FALSE.
        ! Sample temperature at all packed vertices; refine the composition cells and
        ! temperature intervals using mixed-coordinate value and slope probes.
        temperature_axis(1)%nodes=initial_axis(t_min,t_max,n_t,options)
        settling_passes=0
        t_slope_error=0.0_wp
        y_slope_error=0.0_wp

        DO
            IF (n_composition>=options%max_axis_nodes) ERROR STOP 'adaptive composition node limit exceeded'
            nv=simplex_vertex_count(n_add_gas,n_composition)
            IF (nv==0 .OR. n_solid>options%max_table_values/MAX(1,nv))                                                 &
                ERROR STOP 'adaptive settling value limit exceeded'
            nfields=n_solid*nv
            IF (ALLOCATED(gas_vertices)) DEALLOCATE(gas_vertices,relative_settling)
            ALLOCATE(gas_vertices(n_add_gas+1,nv),relative_settling(nfields))
            relative_settling=.TRUE.

            ! Populate the packed composition vertices for this refinement pass.
            DO c=1,nv
                CALL simplex_vertex(n_add_gas,n_composition,c,y)
                gas_vertices(1,c)=MAX(0.0_wp,1.0_wp-SUM(y))
                gas_vertices(2:,c)=y(:n_add_gas)
            END DO

            CALL sample_tensor(temperature_axis,eval_settling,nfields,                                                 &
                MERGE(0.25_wp,0.125_wp,n_add_gas==0)*options%interpolation_tolerance,                                  &
                options%adaptive,options%max_axis_nodes,options%max_table_values,                                      &
                options%max_refinement_passes-settling_passes,settling_data,temperature_error,                         &
                pass_count,relative_settling)
            settling_passes=settling_passes+pass_count
            IF (temperature_error>MERGE(0.25_wp,0.125_wp,n_add_gas==0)*options%interpolation_tolerance)                &
                ERROR STOP 'table resolution insufficient: refine temperature axis'
            settling_error=temperature_error
            IF (n_add_gas==0) EXIT

            CALL probe_composition_cells(composition_error,t_slope_error,y_slope_error,split_temperature)
            settling_error=MAX(temperature_error,composition_error)
            IF (settling_error<=0.25_wp*options%interpolation_tolerance .AND.                                          &
                MAX(t_slope_error,y_slope_error)<=settling_slope_tolerance) EXIT
            IF (.NOT.options%adaptive) ERROR STOP 'table resolution insufficient: refine settling composition or slopes'
            IF (settling_passes>=options%max_refinement_passes)                                                        &
                ERROR STOP 'adaptive settling refinement pass limit exceeded'

            IF (composition_error>0.25_wp*options%interpolation_tolerance .OR.                                         &
                y_slope_error>settling_slope_tolerance) THEN
                IF (n_composition>(options%max_axis_nodes-1)/2) ERROR STOP 'adaptive composition node limit exceeded'
                n_composition=2*n_composition
            END IF

            ! Work backwards so insertion does not invalidate the original interval indices.
            n_temperature=SIZE(temperature_axis(1)%nodes)
            DO k=n_temperature-1,1,-1
                IF (.NOT.split_temperature(k)) CYCLE
                midpoint=0.5_wp*(temperature_axis(1)%nodes(k)+temperature_axis(1)%nodes(k+1))
                CALL insert_axis_node(temperature_axis(1),midpoint,options%max_axis_nodes)
            END DO
            settling_passes=settling_passes+1
        END DO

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
        CALL put_metadata(nc,'settling_n_add_gas',n_add_gas)
        CALL put_metadata(nc,'settling_composition_subdivisions',n_composition)
        CALL put_metadata(nc,'settling_slope_tolerance',settling_slope_tolerance)
        CALL put_metadata(nc,'settling_temperature_slope_error',t_slope_error)
        CALL put_metadata(nc,'settling_composition_slope_error',y_slope_error)

        DO c=1,n_add_gas
            WRITE(suffix,'(I0)') c
            CALL put_metadata(nc,'settling_gas_constant_'//TRIM(suffix),sp_gas_const_g(c))
            IF (sutherland_flag) CALL put_metadata(nc,'settling_viscosity_model_'//TRIM(suffix),gas_viscosity_model(c))
        END DO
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
        IF (n_add_gas>0) CALL put_axis(nc,'composition_vertex','1',REAL([(c,c=1,nv)],wp),dcomposition)

        DO c=1,n_solid
            WRITE(suffix,'(I0)') c
            CALL put_metadata(nc,'rho_s_'//TRIM(suffix),rho_s(c))
            CALL put_metadata(nc,'diam_s_'//TRIM(suffix),diam_s(c))
            CALL put_metadata(nc,'cp_s_'//TRIM(suffix),sp_heat_s(c))
            IF (n_add_gas==0) THEN
                CALL put_moment(nc,'settling_speed_'//TRIM(suffix),'settling_speed_'//TRIM(suffix),                    &
                    settling_data(c,:,1,1),[dt],'m s-1')
                CALL put_moment(nc,'settling_speed_upper_'//TRIM(suffix),'settling_speed_upper_'//TRIM(suffix),        &
                    settling_upper(c,:),[dt],'m s-1')
            ELSE
                CALL put_moment(nc,'settling_speed_'//TRIM(suffix),'settling_speed_'//TRIM(suffix),                    &
                    settling_data(c:nfields:n_solid,:,1,1),[dcomposition,dt],'m s-1')
                CALL put_moment(nc,'settling_speed_upper_'//TRIM(suffix),'settling_speed_upper_'//TRIM(suffix),        &
                    settling_upper(c:nfields:n_solid,:),[dcomposition,dt],'m s-1')
            END IF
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

        !> @brief Evaluate all packed composition vertices at one temperature.
        !> @details For each packed composition vertex evaluate the production terminal
        !> speeds at the sampled temperature. Pack solid class first and vertex
        !> second, matching the stored field layout.
        !> @param[in] point Temperature in the first coordinate.
        !> @param[out] values Positive terminal speeds, class first and composition vertex second.
        SUBROUTINE eval_settling(point,values)

            !> Temperature in the first coordinate.
            REAL(wp), INTENT(IN) :: point(3)

            !> Positive terminal speeds, class first and composition vertex second.
            REAL(wp), INTENT(OUT) :: values(:)
            INTEGER :: v,start

            DO v=1,nv
                start=(v-1)*n_solid+1
                CALL eval_settling_state(point(1),gas_vertices(2:,v),values(start:start+n_solid-1))
            END DO
        END SUBROUTINE eval_settling

        !> @brief Evaluate the production transport and settling laws for one gas composition.
        !> @details Form gas-only specific gas constant from the additional fractions
        !> and residual air. Compute ideal-gas density and shared carrier viscosity,
        !> then evaluate each particle class with collective drag disabled.
        !> Require positive terminal speeds throughout the configured domain.
        !> @param[in] temperature Absolute temperature [K].
        !> @param[in] y Additional gas-phase mass fractions in catalog order.
        !> @param[out] values Terminal speed of each solid class [m/s].
        SUBROUTINE eval_settling_state(temperature,y,values)

            !> Absolute temperature [K].
            REAL(wp), INTENT(IN) :: temperature

            !> Additional gas-phase mass fractions in catalog order.
            REAL(wp), INTENT(IN) :: y(:)

            !> Terminal speed of each solid class [m/s].
            REAL(wp), INTENT(OUT) :: values(:)
            REAL(wp) :: rho_c,inv_nu,r
            INTEGER :: species

            r=(1.0_wp-SUM(y))*sp_gas_const_a+SUM(sp_gas_const_g*y)
            rho_c=pres/(r*temperature)
            inv_nu=1.0_wp/carrier_kinematic_viscosity(temperature,rho_c,1.0_wp,y)

            DO species=1,n_solid
                values(species)=settling_velocity(mass_config,diam_s(species),rho_s(species),rho_c,inv_nu)
            END DO

            IF (ANY(values<=0.0_wp)) ERROR STOP 'nonpositive Keim terminal speed'
        END SUBROUTINE eval_settling_state

        !> @brief Probe mixed-coordinate values and local slopes without certifying a uniform error.
        !> @details Check cell centroids and edge midpoints at temperature nodes and interval midpoints.
        !>          At interior centroids compare slopes with centered direct-kernel differences.
        !> @param[out] error Maximum relative terminal-speed discrepancy.
        !> @param[out] t_error Maximum temperature derivative error scaled by T/w_s.
        !> @param[out] y_error Maximum composition derivative error scaled by 1/w_s.
        !> @param[out] split Flags for temperature intervals whose slope requires refinement.
        SUBROUTINE probe_composition_cells(error,t_error,y_error,split)

            !> Maximum relative terminal-speed discrepancy.
            REAL(wp), INTENT(OUT) :: error

            !> Maximum temperature derivative error scaled by T/w_s.
            REAL(wp), INTENT(OUT) :: t_error

            !> Maximum composition derivative error scaled by 1/w_s.
            REAL(wp), INTENT(OUT) :: y_error

            !> Flags for temperature intervals whose slope requires refinement.
            LOGICAL, ALLOCATABLE, INTENT(OUT) :: split(:)
            REAL(wp) :: w(3),y(n_add_gas),yp(n_add_gas),ym(n_add_gas),t,tl,th,dt_probe,local
            REAL(wp) :: ref(n_solid),low(n_solid),high(n_solid),estimate(n_solid),plus(n_solid),minus(n_solid)
            COMPLEX(wp) :: cw(3),cy(n_add_gas),derivative(n_solid)
            REAL(wp), PARAMETER :: dy_probe=1.0E-6_wp
            INTEGER :: cell,vertices(3),selected(3),probe,nprobe,it,kl,kh,nt,j,d,first
            LOGICAL :: ok

            nt=SIZE(temperature_axis(1)%nodes)
            ALLOCATE(split(nt-1))
            split=.FALSE.
            error=0.0_wp
            t_error=0.0_wp
            y_error=0.0_wp
            nprobe=MERGE(1,4,n_add_gas==1)

            ! Probe each composition cell independently of the stored samples.
            DO cell=1,simplex_cell_count(n_add_gas,n_composition)
                CALL simplex_cell(n_add_gas,n_composition,cell,vertices)

                DO probe=1,nprobe
                    w=0.0_wp
                    IF (probe==1) THEN
                        w(:n_add_gas+1)=1.0_wp/REAL(n_add_gas+1,wp)
                    ELSE
                        w=0.5_wp
                        w(probe-1)=0.0_wp
                    END IF
                    y=MATMUL(gas_vertices(2:,vertices(:n_add_gas+1)),w(:n_add_gas+1))

                    DO it=1,2*nt-1
                        kl=(it+1)/2
                        kh=kl+MERGE(1,0,MOD(it,2)==0)
                        tl=temperature_axis(1)%nodes(kl)
                        th=temperature_axis(1)%nodes(kh)
                        t=0.5_wp*(tl+th)
                        low=0.0_wp
                        high=0.0_wp
                        DO j=1,n_add_gas+1
                            first=(vertices(j)-1)*n_solid+1
                            low=low+w(j)*settling_data(first:first+n_solid-1,kl,1,1)
                            high=high+w(j)*settling_data(first:first+n_solid-1,kh,1,1)
                        END DO
                        estimate=0.5_wp*(low+high)
                        CALL eval_settling_state(t,y,ref)
                        error=MAX(error,MAXVAL(ABS(estimate/ref-1.0_wp)))

                        IF (probe/=1 .OR. kh==kl) CYCLE
                        dt_probe=MIN(1.0E-3_wp,0.1_wp*(th-tl))
                        CALL eval_settling_state(t+dt_probe,y,plus)
                        CALL eval_settling_state(t-dt_probe,y,minus)
                        local=MAXVAL(ABS((high-low)/(th-tl)-(plus-minus)/(2.0_wp*dt_probe))/ref)*t
                        t_error=MAX(t_error,local)
                        IF (local>settling_slope_tolerance) split(kl)=.TRUE.

                        DO d=1,n_add_gas
                            yp=y
                            ym=y
                            yp(d)=yp(d)+dy_probe
                            ym(d)=ym(d)-dy_probe
                            CALL eval_settling_state(t,yp,plus)
                            CALL eval_settling_state(t,ym,minus)
                            cy=CMPLX(y,0.0_wp,wp)
                            cy(d)=CMPLX(y(d),1.0_wp,wp)
                            CALL simplex_stencil(n_composition,cy,selected,cw,ok)
                            IF (.NOT.ok) ERROR STOP 'invalid centroid stencil'
                            derivative=0.0_wp
                            DO j=1,n_add_gas+1
                                first=(selected(j)-1)*n_solid+1
                                derivative=derivative+0.5_wp*cw(j)*(settling_data(first:first+n_solid-1,kl,1,1)+       &
                                    settling_data(first:first+n_solid-1,kh,1,1))
                            END DO
                            local=MAXVAL(ABS(AIMAG(derivative)-(plus-minus)/(2.0_wp*dy_probe))/ref)
                            y_error=MAX(y_error,local)
                        END DO
                    END DO
                END DO
            END DO
        END SUBROUTINE probe_composition_cells

        !> @brief Enclose exact and interpolated settling speeds on each temperature/composition cell.
        !> @details For each temperature interval and composition cell use the shared
        !> carrier density/viscosity bounds and monotone settling response to
        !> bound each class's speed. Include sampled extrema and round outward.
        !> Propagate the cell upper bound to all incident nodes; divide lower
        !> and upper speeds by opposite velocity extrema to enclose the ratio axis.
        SUBROUTINE prepare_ratio_domain()
            REAL(wp) :: tl,th,rho_lo,rho_hi,nu_lo,nu_hi,lower,upper
            INTEGER :: k,species,nt,cell,vertices(3),j,fields(3)

            nt=SIZE(temperature_axis(1)%nodes)
            ALLOCATE(settling_upper(nfields,nt))
            settling_upper=settling_data(:,:,1,1)
            ratio_min=HUGE(1.0_wp)
            ratio_max=0.0_wp

            ! Enclose transport over every temperature interval and composition cell.
            DO k=1,nt-1
                tl=temperature_axis(1)%nodes(k)
                th=temperature_axis(1)%nodes(k+1)

                DO cell=1,simplex_cell_count(n_add_gas,n_composition)
                    CALL simplex_cell(n_add_gas,n_composition,cell,vertices)
                    CALL carrier_transport_bounds(tl,th,sp_gas_const_g,gas_viscosity_model,rho_lo,rho_hi,nu_lo,nu_hi,  &
                        gas_vertices(:,vertices(:n_add_gas+1)))

                    DO species=1,n_solid
                        fields=species+(vertices-1)*n_solid
                        lower=settling_velocity(mass_config,diam_s(species),rho_s(species),rho_hi,1.0_wp/nu_hi)
                        upper=settling_velocity(mass_config,diam_s(species),rho_s(species),rho_lo,1.0_wp/nu_lo)
                        lower=MIN(lower,MINVAL(settling_data(fields(:n_add_gas+1),k:k+1,1,1)))*(1.0_wp-1.0E-9_wp)
                        upper=MAX(upper,MAXVAL(settling_data(fields(:n_add_gas+1),k:k+1,1,1)))*(1.0_wp+1.0E-9_wp)
                        IF (lower<=0.0_wp) ERROR STOP 'invalid lower terminal speed bound'

                        DO j=1,n_add_gas+1
                            settling_upper(fields(j),k:k+1)=MAX(settling_upper(fields(j),k:k+1),upper)
                        END DO
                        ratio_min=MIN(ratio_min,lower/u_max)
                        ratio_max=MAX(ratio_max,upper/u_min)
                    END DO
                END DO
            END DO

            ! Round outward also at the ratio endpoints.
            ratio_min=ratio_min*(1.0_wp-1.0E-12_wp)
            ratio_max=ratio_max*(1.0_wp+1.0E-12_wp)
        END SUBROUTINE prepare_ratio_domain

        !> @brief Write a shared nodal envelope of conservative cellwise basal-factor bounds.
        !> @details For every thickness/ratio cell evaluate the analytic conservative
        !> basal-factor bound at its upper ratio. Check all sampled corners,
        !> then assign the maximum adjacent-cell bound to each node. A bilinear
        !> interpolation of this envelope bounds every cell's basal factor.
        !> @param[in] basal Raw sampled basal factors on the final axes.
        SUBROUTINE write_local_bounds(basal)

            !> Raw sampled basal factors on the final axes.
            REAL(wp), INTENT(IN) :: basal(:,:)
            REAL(wp), ALLOCATABLE :: envelope(:,:)
            REAL(wp) :: bound
            INTEGER :: i,j,nh,nr

            nh=SIZE(axes(1)%nodes)
            nr=SIZE(axes(2)%nodes)
            ALLOCATE(envelope(nh,nr))
            envelope=1.0_wp

            ! Raise every corner to at least the maximum incident cell bound.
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
        !> @details Evaluate the complete Keim closure at the supplied thickness and
        !> settling ratio with configured quadrature controls. Pack bulk second
        !> moment, top speed, solid first/second moments, solid endpoints and
        !> bulk/solid third moments, including for the velocity-only control.
        !> @param[in] point Thickness and dimensionless terminal-to-flow speed ratio.
        !> @param[out] values Existing six fields followed by bulk and solid third velocity moments.
        SUBROUTINE eval_keim(point,values)

            !> Thickness and dimensionless terminal-to-flow speed ratio.
            REAL(wp), INTENT(IN) :: point(3)

            !> Existing six fields followed by bulk and solid third velocity moments.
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
