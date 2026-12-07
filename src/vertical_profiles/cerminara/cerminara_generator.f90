!> @file cerminara_generator.f90
!> @brief Internal Cerminara reference-generation prototype.
!> @details Under development; cannot be activated by users. Retained only for
!> internal numerical development and tests. Samples the prescribed
!> shape closure on total solid mass fraction and density contrast; the
!> public command-line generator explicitly rejects this family.

!> @brief Offline Cerminara dilute-current family configuration and table generation.
!> @details Under development; cannot be activated by users. Retained only for
!> internal numerical development and tests. Samples the prescribed
!> shape closure on total solid mass fraction and density contrast; the
!> public command-line generator explicitly rejects this family.
!> @note This implementation is under development and cannot be activated by users.
!>       It is retained exclusively for internal numerical development and tests.
MODULE cerminara_generator
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp
    USE table_io, ONLY : put_axis,put_moment,put_metadata
    USE table_generation, ONLY : table_options_type,begin_reference_table,finish_reference_table,initial_axis,         &
        write_isothermal_no_slip,write_thickness_domain
    USE table_sampling, ONLY : sample_axis_type,sample_tensor
    USE cerminara_profiles, ONLY : cerminara_moments
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: generate_cerminara

CONTAINS

    !> @brief Read the Cerminara family parameters and generate a reference table.
    !> @details Read the internal family parameters, validate the thickness domain and
    !> specified dilute limit, and sample the reduced composition rectangle.
    !> Check the selected basal reference state before tensor sampling.
    !> Write shared isothermal fields, class-independent solid moments and
    !> endpoint factors with prototype metadata. Sampling success does not
    !> establish admissibility or activation of the full solver.
    !> @param[in] unit Open configuration file, positioned after the common table group.
    !> @param[in] path New NetCDF output path.
    !> @param[in] options Validated common numerical settings.
    SUBROUTINE generate_cerminara(unit,path,options)

        !> Open configuration file, positioned after the common table group.
        INTEGER, INTENT(IN) :: unit

        !> New NetCDF output path.
        CHARACTER(*), INTENT(IN) :: path

        !> Validated common numerical settings.
        TYPE(table_options_type), INTENT(IN) :: options
        INTEGER :: nc,ios,refinement_passes
        REAL(wp) :: worst
        INTEGER :: n_x,n_b
        REAL(wp) :: x_min,x_max,b_min,b_max,shape_a,chi,phi,zeta,max_solid_volume_fraction
        REAL(wp) :: h_min,h_max,transition_ratio
        TYPE(sample_axis_type) :: axes(2)
        REAL(wp), ALLOCATABLE :: data(:,:,:,:)
        REAL(wp) :: bulk(4),ends(4),solid(4),factors(2),alpha_b
        INTEGER :: dx,db

        NAMELIST /cerminara_parameters/ n_x,n_b,x_min,x_max,b_min,b_max,shape_a,chi,phi,zeta,                          &
            max_solid_volume_fraction,h_min,h_max,transition_ratio

        h_min=-1.0_wp
        h_max=-1.0_wp
        transition_ratio=2.0_wp
        n_x=0
        n_b=0
        x_min=0.0_wp
        x_max=-1.0_wp
        b_min=-1.0_wp
        b_max=-1.0_wp
        shape_a=-1.0_wp
        chi=-1.0_wp
        phi=-1.0_wp
        zeta=-1.0_wp
        max_solid_volume_fraction=-1.0_wp
        READ(unit,NML=cerminara_parameters,IOSTAT=ios)
        IF (ios/=0) ERROR STOP 'invalid cerminara_parameters namelist'
        IF (ANY(.NOT.ieee_is_finite([x_min,x_max,b_min,b_max,shape_a,chi,phi,zeta,max_solid_volume_fraction])))        &
            ERROR STOP 'nonfinite generator configuration'

        CALL begin_reference_table(path,'cerminara','gas_uniform_composition',options,nc)
        CALL write_thickness_domain(nc,h_min,h_max,transition_ratio)
        IF (max_solid_volume_fraction<=0.0_wp .OR. max_solid_volume_fraction>=1.0_wp)                                  &
            ERROR STOP 'specify the validated dilute volume-fraction limit'
        axes(1)%nodes=initial_axis(x_min,x_max,n_x,options)
        axes(2)%nodes=initial_axis(b_min,b_max,n_b,options)

        ! Basal volume fraction increases with Xs and decreases with b.
        CALL cerminara_moments(x_max,b_min,shape_a,chi,phi,zeta,options%panels,options%quadrature_tolerance,bulk,      &
            ends,solid,factors)
        alpha_b=(1.0_wp-b_min)*x_max/(1.0_wp-b_min*x_max)*factors(1)
        IF (alpha_b>max_solid_volume_fraction) ERROR STOP 'Cerminara domain includes excessive basal concentration'
        CALL sample_tensor(axes,eval_cerminara,4,options%interpolation_tolerance,options%adaptive,                     &
            options%max_axis_nodes,options%max_table_values,options%max_refinement_passes,data,worst,refinement_passes)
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
        CALL write_isothermal_no_slip(nc)
        CALL put_moment(nc,'velocity_second','bulk_f2',bulk(2))
        CALL put_moment(nc,'velocity_top','f_top',ends(2))
        CALL put_moment(nc,'solid_first','solid_f1 solid_ft',data(1,:,:,1),[dx,db])
        CALL put_moment(nc,'solid_second','solid_f2',data(2,:,:,1),[dx,db])
        CALL put_moment(nc,'solid_bottom','solid_bottom_factor',data(3,:,:,1),[dx,db])
        CALL put_moment(nc,'solid_top','solid_top_factor',data(4,:,:,1),[dx,db])

        CALL finish_reference_table(nc,options,worst,refinement_passes)

    CONTAINS

        !> @brief Evaluate composition-dependent Cerminara moments.
        !> @details Evaluate the internal closure at the requested solid mass fraction
        !> and density contrast. Return the two solid velocity moments and
        !> bottom/top factors for the tensor sampler.
        !> @param[in] point Total solid mass fraction, density contrast and unused coordinate.
        !> @param[out] values First and second solid moments and boundary factors.
        SUBROUTINE eval_cerminara(point,values)

            !> Total solid mass fraction, density contrast and unused coordinate.
            REAL(wp), INTENT(IN) :: point(3)

            !> First and second solid moments and boundary factors.
            REAL(wp), INTENT(OUT) :: values(:)
            REAL(wp) :: bulk(4),ends(4),solid(4),factors(2)

            CALL cerminara_moments(point(1),point(2),shape_a,chi,phi,zeta,options%panels,options%quadrature_tolerance, &
                bulk,ends,solid,factors)
            values=[solid(1:2),factors]

        END SUBROUTINE eval_cerminara

    END SUBROUTINE generate_cerminara

END MODULE cerminara_generator
