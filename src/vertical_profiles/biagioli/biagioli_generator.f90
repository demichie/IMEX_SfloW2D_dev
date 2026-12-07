!> @file biagioli_generator.f90
!> @brief Offline reference sampling of the Biagioli lava closure.
!> @details Builds a stationary ground-contact reference table using the shared
!> analytic Biagioli equations. Only the thermal fields depend on the
!> sampled temperature; velocity moments and unit aliases are scalars.
!> Runtime analytic lava evaluates its actual deposit contact directly.

!> @brief Offline Biagioli lava family configuration and table generation.
!> @details Builds a stationary ground-contact reference table using the shared
!> analytic Biagioli equations. Only the thermal fields depend on the
!> sampled temperature; velocity moments and unit aliases are scalars.
!> Runtime analytic lava evaluates its actual deposit contact directly.
MODULE biagioli_generator
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp
    USE table_io, ONLY : put_axis,put_moment,put_metadata
    USE table_generation, ONLY : table_options_type,begin_reference_table,finish_reference_table,initial_axis,         &
        write_thickness_domain
    USE table_sampling, ONLY : sample_axis_type,sample_tensor
    USE biagioli_profiles, ONLY : biagioli_moments
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: generate_biagioli

CONTAINS

    !> @brief Read the Biagioli family parameters and generate a reference table.
    !> @details Read the family namelist, check finite thermal inputs and write the
    !> thickness domain. Validate the reference at unit thickness and the
    !> minimum temperature with no deposit. Adapt the temperature axis via
    !> sample_tensor for the three nonconstant fields, write independent-rank
    !> moments and family metadata, then finalize sampling evidence.
    !> @param[in] unit Open configuration file, positioned after the common table group.
    !> @param[in] path New NetCDF output path.
    !> @param[in] options Validated common numerical settings.
    SUBROUTINE generate_biagioli(unit,path,options)

        !> Open configuration file, positioned after the common table group.
        INTEGER, INTENT(IN) :: unit

        !> New NetCDF output path.
        CHARACTER(*), INTENT(IN) :: path

        !> Validated common numerical settings.
        TYPE(table_options_type), INTENT(IN) :: options
        INTEGER :: nc,ios,refinement_passes
        REAL(wp) :: worst,bulk(4),ends(4),basal_flux
        LOGICAL :: accepted
        INTEGER :: n_t
        REAL(wp) :: t_min,t_max,soil_temperature,thermal_n,thermal_m,k_fl,k_soil
        REAL(wp) :: h_min,h_max,transition_ratio
        TYPE(sample_axis_type) :: axes(1)
        REAL(wp), ALLOCATABLE :: data(:,:,:,:)
        INTEGER :: dim

        NAMELIST /biagioli_parameters/ n_t,t_min,t_max,soil_temperature,thermal_n,thermal_m,k_fl,k_soil,               &
            h_min,h_max,transition_ratio

        h_min=-1.0_wp
        h_max=-1.0_wp
        transition_ratio=2.0_wp
        n_t=0
        t_min=-1.0_wp
        t_max=-1.0_wp
        soil_temperature=-1.0_wp
        thermal_n=-1.0_wp
        thermal_m=-1.0_wp
        k_fl=-1.0_wp
        k_soil=-1.0_wp
        READ(unit,NML=biagioli_parameters,IOSTAT=ios)
        IF (ios/=0) ERROR STOP 'invalid biagioli_parameters namelist'
        IF (ANY(.NOT.ieee_is_finite([t_min,t_max,soil_temperature,thermal_n,thermal_m,k_fl,k_soil])))                  &
            ERROR STOP 'nonfinite generator configuration'

        CALL begin_reference_table(path,'biagioli','lava',options,nc)
        CALL write_thickness_domain(nc,h_min,h_max,transition_ratio)
        IF (t_min<soil_temperature .OR. soil_temperature<=0.0_wp) ERROR STOP 'invalid hot-lava temperature range'
        CALL biagioli_moments(1.0_wp,t_min,0.0_wp,0.0_wp,soil_temperature,thermal_n,thermal_m,k_fl,k_soil,             &
            1.0_wp,bulk,ends,basal_flux,accepted)
        IF (.NOT.accepted) ERROR STOP 'invalid Biagioli reference profile'
        axes(1)%nodes=initial_axis(t_min,t_max,n_t,options)
        CALL sample_tensor(axes,eval_biagioli,3,options%interpolation_tolerance,options%adaptive,                      &
            options%max_axis_nodes,options%max_table_values,options%max_refinement_passes,data,worst,refinement_passes)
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
        CALL put_moment(nc,'velocity_second','bulk_f2 solid_f2',bulk(2))
        CALL put_moment(nc,'velocity_bottom','f_bottom',ends(1))
        CALL put_moment(nc,'velocity_top','f_top',ends(2))
        CALL put_moment(nc,'thermal_advection','bulk_ft solid_ft',data(1,:,1,1),[dim])
        CALL put_moment(nc,'temperature_bottom','temperature_bottom',data(2,:,1,1),[dim])
        CALL put_moment(nc,'temperature_top','temperature_top',data(3,:,1,1),[dim])

        CALL finish_reference_table(nc,options,worst,refinement_passes)

    CONTAINS

        !> @brief Evaluate nonconstant Biagioli fields at a sampling point.
        !> @details At the sampled temperature evaluate the fully active shared closure
        !> at unit depth, without a deposit. Return the velocity-temperature
        !> moment and normalized bottom/top temperatures. Reject invalid contact.
        !> @param[in] point Temperature and unused coordinates.
        !> @param[out] values Thermal advection and two endpoint temperature factors.
        SUBROUTINE eval_biagioli(point,values)

            !> Temperature and unused coordinates.
            REAL(wp), INTENT(IN) :: point(3)

            !> Thermal advection and two endpoint temperature factors.
            REAL(wp), INTENT(OUT) :: values(:)
            REAL(wp) :: local_bulk(4),local_ends(4),flux
            LOGICAL :: ok

            ! Fixed-ground reference moments are independent of depth; use one metre.
            CALL biagioli_moments(1.0_wp,point(1),0.0_wp,0.0_wp,soil_temperature,thermal_n,thermal_m,k_fl,k_soil,      &
                1.0_wp,local_bulk,local_ends,flux,ok)
            IF (.NOT.ok) ERROR STOP 'invalid Biagioli reference profile'
            values=[local_bulk(4),local_ends(3:4)]

        END SUBROUTINE eval_biagioli

    END SUBROUTINE generate_biagioli

END MODULE biagioli_generator
