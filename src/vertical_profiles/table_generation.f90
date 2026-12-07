!> @file table_generation.f90
!> @brief Lifecycle and numerical settings of profile reference files.
!> @details Validates family-independent namelist controls, builds initial axes,
!> and records sampling evidence. A table is marked reference_sampled only
!> after the requested interpolation tolerance is met. The family generator
!> owns its physical parameters and supplies the actual moment evaluations.

!> @brief Common numerical configuration and lifecycle of offline reference tables.
!> @details Validates family-independent namelist controls, builds initial axes,
!> and records sampling evidence. A table is marked reference_sampled only
!> after the requested interpolation tolerance is met. The family generator
!> owns its physical parameters and supplies the actual moment evaluations.
MODULE table_generation
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp
    USE table_io, ONLY : create_table,close_table,put_metadata,put_moment
    USE table_moments, ONLY : valid_thickness_domain
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: table_options_type,read_table_options,begin_reference_table,finish_reference_table
    PUBLIC :: initial_axis,write_isothermal_no_slip,generate_uniform,write_thickness_domain

    !> @brief Validated family-independent numerical settings for one generator invocation.
    TYPE :: table_options_type
        !> Coarse quadrature panels per vertical segment.
        INTEGER :: panels
        !> Scaled tolerance for agreement between quadrature resolutions.
        REAL(wp) :: quadrature_tolerance
        !> Scaled tolerance for interpolation probes.
        REAL(wp) :: interpolation_tolerance
        !> Enable adaptive tensor-axis refinement.
        LOGICAL :: adaptive
        !> Maximum number of nodes on any independent axis.
        INTEGER :: max_axis_nodes
        !> Maximum number of real values in the sampling tensor.
        INTEGER :: max_table_values
        !> Maximum number of midpoint-insertion passes.
        INTEGER :: max_refinement_passes
    END TYPE table_options_type

CONTAINS

    !> @brief Read the common namelist and return its validated numerical settings.
    !> @details Read TABLE using defaults of 32 quadrature panels, 1e-8 quadrature
    !> and 1e-3 interpolation tolerance, with adaptive refinement enabled.
    !> Validate positive finite tolerances and panel count, and enforce positive
    !> node/value budgets and a nonnegative pass budget.
    !> @param[in] unit Open configuration file, positioned before the table group.
    !> @param[out] family Selected offline profile family.
    !> @param[out] options Numerical settings, immutable during generation.
    SUBROUTINE read_table_options(unit,family,options)

        !> Open configuration file, positioned before the table group.
        INTEGER, INTENT(IN) :: unit

        !> Selected offline profile family.
        CHARACTER(*), INTENT(OUT) :: family

        !> Numerical settings, immutable during generation.
        TYPE(table_options_type), INTENT(OUT) :: options
        INTEGER :: panels,max_axis_nodes,max_table_values,max_refinement_passes,ios
        REAL(wp) :: quadrature_tolerance,interpolation_tolerance
        LOGICAL :: adaptive

        NAMELIST /table/ family,panels,quadrature_tolerance,interpolation_tolerance,                                   &
            adaptive,max_axis_nodes,max_table_values,max_refinement_passes

        family=''
        panels=32
        quadrature_tolerance=1.0E-8_wp
        interpolation_tolerance=1.0E-3_wp
        adaptive=.TRUE.
        max_axis_nodes=257
        max_table_values=10000000
        max_refinement_passes=20
        READ(unit,NML=table,IOSTAT=ios)
        IF (ios/=0) ERROR STOP 'invalid table namelist'
        IF (ANY(.NOT.ieee_is_finite([quadrature_tolerance,interpolation_tolerance])))                                  &
            ERROR STOP 'nonfinite generator configuration'
        IF (panels<1 .OR. quadrature_tolerance<=0.0_wp .OR. interpolation_tolerance<=0.0_wp)                           &
            ERROR STOP 'invalid numerical accuracy configuration'
        IF (max_axis_nodes<2 .OR. max_table_values<1 .OR. max_refinement_passes<0)                                     &
            ERROR STOP 'invalid adaptive sampling limits'

        options=table_options_type(panels,quadrature_tolerance,interpolation_tolerance,adaptive,                       &
            max_axis_nodes,max_table_values,max_refinement_passes)

    END SUBROUTINE read_table_options

    !> @brief Create an incomplete reference file and write the common numerical metadata.
    !> @details Create an incomplete reference file and record quadrature, interpolation
    !> and refinement controls as global attributes. The family writer adds its
    !> own physical metadata, coordinates and fields.
    !> @param[in] path New NetCDF output path.
    !> @param[in] family Offline provenance identifier.
    !> @param[in] carrier Required carrier configuration.
    !> @param[in] options Validated numerical settings.
    !> @param[out] nc Open NetCDF file identifier.
    SUBROUTINE begin_reference_table(path,family,carrier,options,nc)

        !> New NetCDF output path.
        CHARACTER(*), INTENT(IN) :: path

        !> Offline provenance identifier.
        CHARACTER(*), INTENT(IN) :: family

        !> Required carrier configuration.
        CHARACTER(*), INTENT(IN) :: carrier

        !> Validated numerical settings.
        TYPE(table_options_type), INTENT(IN) :: options

        !> Open NetCDF file identifier.
        INTEGER, INTENT(OUT) :: nc

        CALL create_table(path,family,carrier,nc)
        CALL put_metadata(nc,'quadrature_panels',options%panels)
        CALL put_metadata(nc,'quadrature_tolerance',options%quadrature_tolerance)
        CALL put_metadata(nc,'interpolation_tolerance',options%interpolation_tolerance)
        CALL put_metadata(nc,'adaptive_sampling',MERGE(1,0,options%adaptive))
        CALL put_metadata(nc,'max_axis_nodes',options%max_axis_nodes)
        CALL put_metadata(nc,'max_table_values',options%max_table_values)
        CALL put_metadata(nc,'max_refinement_passes',options%max_refinement_passes)

    END SUBROUTINE begin_reference_table

    !> @brief Validate and record the common thin-layer regularization metadata.
    !> @details Require a valid positive thickness interval and representable smooth
    !> transition ending at or below h_max. Record h_min, h_max and the
    !> transition ratio using the common runtime domain contract.
    !> @param[in] nc Open NetCDF file identifier.
    !> @param[in] h_min Uniform-profile threshold and lower thickness axis endpoint [m].
    !> @param[in] h_max Maximum validated thickness [m].
    !> @param[in] transition_ratio Full-profile thickness divided by h_min.
    SUBROUTINE write_thickness_domain(nc,h_min,h_max,transition_ratio)

        !> Open NetCDF file identifier.
        INTEGER, INTENT(IN) :: nc

        !> Uniform-profile threshold and lower thickness axis endpoint [m].
        REAL(wp), INTENT(IN) :: h_min

        !> Maximum validated thickness [m].
        REAL(wp), INTENT(IN) :: h_max

        !> Full-profile thickness divided by h_min.
        REAL(wp), INTENT(IN) :: transition_ratio

        IF (.NOT.valid_thickness_domain(h_min,h_max,transition_ratio)) ERROR STOP 'invalid profile thickness domain'
        CALL put_metadata(nc,'h_min',h_min)
        CALL put_metadata(nc,'h_max',h_max)
        CALL put_metadata(nc,'transition_ratio',transition_ratio)

    END SUBROUTINE write_thickness_domain

    !> @brief Enforce the sampling tolerance before marking a reference table complete.
    !> @details Write the final midpoint discrepancy and refinement pass count; reject
    !> insufficient resolution before setting the reference_sampled status.
    !> Close the file only on success.
    !> @param[in] nc Open NetCDF file identifier.
    !> @param[in] options Validated numerical settings.
    !> @param[in] worst Maximum scaled interpolation probe error.
    !> @param[in] refinement_passes Completed midpoint-insertion passes.
    SUBROUTINE finish_reference_table(nc,options,worst,refinement_passes)

        !> Open NetCDF file identifier.
        INTEGER, INTENT(IN) :: nc

        !> Completed midpoint-insertion passes.
        INTEGER, INTENT(IN) :: refinement_passes

        !> Validated numerical settings.
        TYPE(table_options_type), INTENT(IN) :: options

        !> Maximum scaled interpolation probe error.
        REAL(wp), INTENT(IN) :: worst

        CALL put_metadata(nc,'refinement_passes',refinement_passes)
        CALL put_metadata(nc,'max_scaled_midpoint_error',worst)
        WRITE(*,*) 'Maximum scaled midpoint error:',worst
        IF (worst>options%interpolation_tolerance) ERROR STOP 'table resolution insufficient: refine axes'
        CALL close_table(nc)

    END SUBROUTINE finish_reference_table

    !> @brief Construct a linearly or logarithmically spaced initial independent coordinate.
    !> @details Use three initial nodes if adaptive sampling is enabled and count is
    !> zero. Validate finite endpoints, node budget and positive logarithmic
    !> lower limit when needed. Generate linear or logarithmic spacing and
    !> restore the exact input endpoints after arithmetic.
    !> @param[in] lo Lower coordinate.
    !> @param[in] hi Upper coordinate.
    !> @param[in] count Initial sample count; zero selects three nodes in adaptive mode.
    !> @param[in] options Validated numerical settings.
    !> @param[in] logarithmic Optional positive-coordinate logarithmic spacing.
    !> @return Monotone axis of the requested length.
    FUNCTION initial_axis(lo,hi,count,options,logarithmic) RESULT(values)

        !> Lower coordinate.
        REAL(wp), INTENT(IN) :: lo

        !> Upper coordinate.
        REAL(wp), INTENT(IN) :: hi

        !> Initial sample count; zero selects three nodes in adaptive mode.
        INTEGER, INTENT(IN) :: count

        !> Validated numerical settings.
        TYPE(table_options_type), INTENT(IN) :: options

        !> Optional positive-coordinate logarithmic spacing.
        LOGICAL, INTENT(IN), OPTIONAL :: logarithmic
        REAL(wp), ALLOCATABLE :: values(:)
        REAL(wp) :: fraction
        INTEGER :: i,n
        LOGICAL :: log_axis

        log_axis=.FALSE.
        IF (PRESENT(logarithmic)) log_axis=logarithmic
        n=count
        IF (options%adaptive .AND. count==0) n=3
        IF (ANY(.NOT.ieee_is_finite([lo,hi]))) ERROR STOP 'nonfinite coordinate range'
        IF (n<2 .OR. n>options%max_axis_nodes .OR. hi<=lo) ERROR STOP 'invalid coordinate range or axis limit'
        IF (log_axis .AND. lo<=0.0_wp) ERROR STOP 'logarithmic axis requires positive endpoints'
        ALLOCATE(values(n))

        ! Generate monotone initial nodes with exact physical endpoints.
        DO i=1,n
            fraction=REAL(i-1,wp)/REAL(n-1,wp)

            IF (log_axis) THEN
                values(i)=EXP(LOG(lo)+(LOG(hi)-LOG(lo))*fraction)
            ELSE
                values(i)=lo+(hi-lo)*REAL(i-1,wp)/REAL(n-1,wp)
            END IF
        END DO

        values(1)=lo
        values(n)=hi

    END FUNCTION initial_axis

    !> @brief Write scalar moments common to an isothermal column with zero basal speed.
    !> @details Store exact unit normalized temperature fields and bulk mean velocity,
    !> and zero basal velocity. Canonical aliases share one scalar dataset;
    !> family-specific second and solid-weighted velocity moments are separate.
    !> @param[in] nc Open NetCDF file identifier.
    SUBROUTINE write_isothermal_no_slip(nc)

        !> Open NetCDF file identifier.
        INTEGER, INTENT(IN) :: nc

        CALL put_moment(nc,'isothermal_unit','bulk_f1 bulk_t bulk_ft solid_t temperature_bottom temperature_top',1.0_wp)
        CALL put_moment(nc,'zero_bottom_speed','f_bottom',0.0_wp)

    END SUBROUTINE write_isothermal_no_slip

    !> @brief Generate exact constants for the uniform reference.
    !> @details Create an exact uniform reference with carrier any, shared solid
    !> layout and composition-simplex domain. All moments and endpoint
    !> factors are one, stored as two scalar alias groups. No sampled axes
    !> or refinement are necessary.
    !> @param[in] path New NetCDF output path.
    !> @param[in] options Validated numerical settings.
    SUBROUTINE generate_uniform(path,options)

        !> New NetCDF output path.
        CHARACTER(*), INTENT(IN) :: path

        !> Validated numerical settings.
        TYPE(table_options_type), INTENT(IN) :: options
        INTEGER :: nc

        CALL begin_reference_table(path,'uniform','any',options,nc)
        CALL put_moment(nc,'unit','bulk_f1 bulk_f2 bulk_t bulk_ft solid_f1 solid_f2 solid_t solid_ft',1.0_wp)
        CALL put_moment(nc,'endpoints',                                                                                &
            'f_bottom f_top temperature_bottom temperature_top solid_bottom_factor solid_top_factor',1.0_wp)
        CALL put_metadata(nc,'domain_kind','composition_simplex')
        CALL put_metadata(nc,'solid_layout','shared')
        CALL finish_reference_table(nc,options,0.0_wp,0)

    END SUBROUTINE generate_uniform

END MODULE table_generation
