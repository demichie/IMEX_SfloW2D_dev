!> @file table_interpolation.f90
!> @brief Validated reference table loading and local profile interpolation.
!> @details Owns read-only independent-rank NetCDF fields, canonical axis identities
!> and resolved aliases. Validates sampling evidence and physical metadata
!> before runtime use. Evaluates local admissible moments through shared
!> REAL/COMPLEX multilinear and gas-simplex interpolation, with a thin-layer
!> uniform branch. No profile-family equations are solved in the cell loop.

!> @brief Read-only NetCDF reference data and generic REAL/COMPLEX multilinear evaluation.
!> @details Owns read-only independent-rank NetCDF fields, canonical axis identities
!> and resolved aliases. Validates sampling evidence and physical metadata
!> before runtime use. Evaluates local admissible moments through shared
!> REAL/COMPLEX multilinear and gas-simplex interpolation, with a thin-layer
!> uniform branch. No profile-family equations are solved in the cell loop.
MODULE table_interpolation
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp
    USE composition_mesh, ONLY : simplex_vertex_count,simplex_stencil
    USE netcdf
    USE table_io, ONLY : check_nc
    USE table_moments, ONLY : valid_thickness_domain,thin_layer_weight,blend_profile_moments,blend_boundary_factor,    &
        mean_volume_fractions,profile_is_finite
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: profile_table_type,load_profile_table,evaluate_profile,locate_interval,interpolate_tensor
    PUBLIC :: limit_profile_seed,profile_table_is_uniform,profile_uniform_at_thickness,profile_solid_count
    PUBLIC :: profile_speed_dependent
    !> Identity of the flow-thickness coordinate.
    INTEGER, PARAMETER :: AX_H=1

    !> Identity of the temperature coordinate.
    INTEGER, PARAMETER :: AX_T=2

    !> Identity of the total solid mass-fraction coordinate.
    INTEGER, PARAMETER :: AX_X=3

    !> Identity of the density-contrast coordinate.
    INTEGER, PARAMETER :: AX_B=4

    !> Identity of the nominal settling-to-flow speed ratio coordinate.
    INTEGER, PARAMETER :: AX_RATIO=5

    !> Identity of the packed gas-composition vertex coordinate.
    INTEGER, PARAMETER :: AX_COMP=6

    !> Number of supported canonical coordinate identities.
    INTEGER, PARAMETER :: MAX_AXES=6
    !> Composition-simplex admissibility domain.
    INTEGER, PARAMETER :: DOMAIN_SIMPLEX=1

    !> Reduced rectangular admissibility domain.
    INTEGER, PARAMETER :: DOMAIN_RECTANGLE=2

    !> Local basal solid-volume admissibility domain.
    INTEGER, PARAMETER :: DOMAIN_BASAL=3

    !> Canonical dataset names of the four bulk moment factors.
    CHARACTER(24), PARAMETER :: bulk_keys(4)=[CHARACTER(24) :: 'bulk_f1','bulk_f2','bulk_t','bulk_ft']

    !> Canonical dataset names of the four class-specific solid moment factors.
    CHARACTER(24), PARAMETER :: solid_keys(4)=[CHARACTER(24) :: 'solid_f1','solid_f2','solid_t','solid_ft']

    !> Canonical dataset names of the velocity and temperature boundary factors.
    CHARACTER(24), PARAMETER :: end_keys(4)=[CHARACTER(24) :: 'f_bottom','f_top','temperature_bottom','temperature_top']

    !> Canonical dataset names of the solid boundary factors.
    CHARACTER(24), PARAMETER :: factor_keys(2)=[CHARACTER(24) :: 'solid_bottom_factor','solid_top_factor']

    !> @brief One physical or derived coordinate, owned once by a table.
    TYPE :: profile_axis_type
        !> Canonical coordinate identity.
        INTEGER :: kind
        !> Strictly increasing physical-coordinate nodes.
        REAL(wp), ALLOCATABLE :: nodes(:)
    END TYPE profile_axis_type

    !> @brief One dataset shared by all canonical aliases referring to it.
    TYPE :: profile_field_type
        !> Active rank, zero for a scalar.
        INTEGER :: rank=0
        !> Dimension identifiers in Fortran storage order.
        INTEGER :: dims(3)=0
        !> Data with singleton dimensions beyond the active rank.
        REAL(wp), ALLOCATABLE :: values(:,:,:)
        !> Space-separated aliases, used during initialization.
        CHARACTER(:), ALLOCATABLE :: aliases
        !> Dataset units.
        CHARACTER(16) :: units=''
    END TYPE profile_field_type

    !> @brief Canonical table storage, read-only after initialization.
    TYPE :: profile_table_type
        PRIVATE
        !> Shared independent axes.
        TYPE(profile_axis_type), ALLOCATABLE :: axes(:)
        !> Unique data storage indexed by the NetCDF variable identifier.
        TYPE(profile_field_type), ALLOCATABLE :: fields(:)
        !> Resolved field indices for the four integrated bulk moments.
        INTEGER :: bulk(4)

        !> Resolved field indices for the four velocity and temperature boundary factors.
        INTEGER :: ends(4)
        !> Resolved integrated solid-moment field indices by moment and class.
        INTEGER, ALLOCATABLE :: solid(:,:)

        !> Resolved solid boundary-factor field indices by endpoint and class.
        INTEGER, ALLOCATABLE :: factors(:,:)
        !> Class-indexed nominal terminal-speed lookup field identifiers.
        INTEGER, ALLOCATABLE :: numerator(:)

        !> Class-indexed upper terminal-speed envelope field identifiers.
        INTEGER, ALLOCATABLE :: upper(:)
        !> Shared basal packing-envelope field identifier; zero when absent.
        INTEGER :: bound=0

        !> Derived settling-ratio axis identifier; zero when absent.
        INTEGER :: ratio_axis=0
        !> Packed composition lookup axis identifier; zero for pure air.
        INTEGER :: composition_axis=0

        !> Temperature lookup axis identifier; zero when absent.
        INTEGER :: temperature_axis=0
        !> Number of additional gas species in the table metadata.
        INTEGER :: n_add_gas=0

        !> Number of regular subdivisions per composition-simplex edge.
        INTEGER :: composition_subdivisions=0
        !> Identifier of the validated table domain geometry.
        INTEGER :: domain

        !> Number of solid classes in the table.
        INTEGER :: n_solid
        !> Whether this is an exactly uniform table.
        LOGICAL :: uniform
        !> Thickness threshold for uniform profiles [m].
        REAL(wp) :: h_min

        !> Maximum validated flow thickness [m].
        REAL(wp) :: h_max

        !> Dimensionless thickness ratio defining the smooth uniform-to-table transition.
        REAL(wp) :: transition_ratio
        !> Minimum validated speed for a derived-coordinate layout [m/s].
        REAL(wp) :: speed_min

        !> Maximum validated speed for a derived-coordinate layout [m/s].
        REAL(wp) :: speed_max
        !> Maximum validated local total solid volume fraction.
        REAL(wp) :: solid_limit
        !> True only after successful initialization.
        LOGICAL :: initialized=.FALSE.
    END TYPE profile_table_type

    !> @brief Select the REAL or COMPLEX locate interval kernel.
    INTERFACE locate_interval
        MODULE PROCEDURE locate_interval_real,locate_interval_complex
    END INTERFACE locate_interval

    !> @brief Select the REAL or COMPLEX interpolate tensor kernel.
    INTERFACE interpolate_tensor
        MODULE PROCEDURE interpolate_tensor_real,interpolate_tensor_complex
    END INTERFACE interpolate_tensor

    !> @brief Select the REAL or COMPLEX field value kernel.
    INTERFACE field_value
        MODULE PROCEDURE field_value_real,field_value_complex
    END INTERFACE field_value

    !> @brief Select the REAL or COMPLEX evaluate profile kernel.
    INTERFACE evaluate_profile
        MODULE PROCEDURE evaluate_profile_real,evaluate_profile_complex
    END INTERFACE evaluate_profile

    !> @brief Select shared REAL/COMPLEX terminal-speed interpolation.
    INTERFACE settling_lookup_value
        MODULE PROCEDURE settling_lookup_real,settling_lookup_complex
    END INTERFACE settling_lookup_value

CONTAINS

    !> @brief Identify a validated uniform reference table without exposing its storage.
    !> @details Require initialized storage, then return the uniform flag determined by
    !> the validated table metadata. The uniform table has exact unit fields.
    !> @param[in] table Initialized profile table.
    !> @return True for an exactly uniform table.
    LOGICAL FUNCTION profile_table_is_uniform(table) RESULT(uniform)

        !> Initialized profile table.
        TYPE(profile_table_type), INTENT(IN) :: table

        IF (.NOT.table%initialized) ERROR STOP 'profile table not initialized'
        uniform=table%uniform

    END FUNCTION profile_table_is_uniform

    !> @brief Identify the exact uniform branch of a compatible table.
    !> @details Require initialized storage. Return true for a uniform table or a depth
    !> at or below the table's h_min, where the profile activation is exactly zero.
    !> @param[in] table Initialized profile table.
    !> @param[in] h Real geometrical thickness [m].
    !> @return True for an exactly uniform table or a thickness at or below its threshold.
    LOGICAL FUNCTION profile_uniform_at_thickness(table,h) RESULT(uniform)

        !> Initialized profile table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Real geometrical thickness [m].
        REAL(wp), INTENT(IN) :: h

        IF (.NOT.table%initialized) ERROR STOP 'profile table not initialized'
        uniform=table%uniform .OR. h<=table%h_min

    END FUNCTION profile_uniform_at_thickness

    !> @brief Check whether the validated table uses the derived speed coordinate.
    !> @details Require initialized storage and test the presence of the derived
    !> settling-ratio axis. This determines whether the map depends on speed.
    !> @param[in] table Initialized profile table.
    !> @return True when moment evaluation depends on the horizontal speed.
    LOGICAL FUNCTION profile_speed_dependent(table) RESULT(dependent)

        !> Initialized profile table.
        TYPE(profile_table_type), INTENT(IN) :: table

        IF (.NOT.table%initialized) ERROR STOP 'profile table not initialized'
        dependent=table%ratio_axis>0

    END FUNCTION profile_speed_dependent

    !> @brief Obtain the number of particle classes represented by the table.
    !> @details Return the validated particle-class count stored in the table; multiple
    !> carrier species do not create additional solid moment columns.
    !> @param[in] table Initialized profile table.
    !> @return Number of solid moment columns, independent of the number of carrier species.
    PURE INTEGER FUNCTION profile_solid_count(table) RESULT(n)

        !> Initialized profile table.
        TYPE(profile_table_type), INTENT(IN) :: table
        n=table%n_solid
    END FUNCTION profile_solid_count

    !> @brief Load a reference file and check the supplied physical requirements.
    !> @details Require the versioned schema, reference_sampled status and finite
    !> sampling error within tolerance. Check canonical physical attributes,
    !> carrier, basal condition and thickness metadata. Read validated axes
    !> and fields at their natural ranks and resolve unique aliases with units.
    !> For species coordinates require corrected Keim diffusivity, matching
    !> particle/gas catalogs, slope evidence for mixed gases and positive
    !> nominal/upper settling fields covering the speed interval. Check bulk
    !> normalization, admissible layout and endpoint enclosure. Discard alias
    !> strings after resolution and mark initialized only on successful close.
    !> @param[in] path NetCDF reference file.
    !> @param[out] table Loaded table owning axes and datasets.
    !> @param[in] carrier Expected carrier requirement.
    !> @param[in] basal_condition Expected nonuniform-profile basal condition.
    !> @param[in] n_solid Number of non-residual constituents.
    !> @param[in] names Canonical external physical attribute names.
    !> @param[in] values Corresponding expected numeric attributes in SI units.
    !> @param[in] additional_constants Optional canonical additional-gas constants for Keim mixtures.
    !> @param[in] models Optional canonical pure-species viscosity names for Keim mixtures.
    SUBROUTINE load_profile_table(path,table,carrier,basal_condition,n_solid,names,values,additional_constants,models)

        !> NetCDF reference file.
        CHARACTER(*), INTENT(IN) :: path

        !> Expected carrier requirement.
        CHARACTER(*), INTENT(IN) :: carrier

        !> Expected nonuniform-profile basal condition.
        CHARACTER(*), INTENT(IN) :: basal_condition

        !> Canonical external physical attribute names.
        CHARACTER(*), INTENT(IN) :: names(:)

        !> Loaded table owning axes and datasets.
        TYPE(profile_table_type), INTENT(OUT) :: table

        !> Number of non-residual constituents.
        INTEGER, INTENT(IN) :: n_solid

        !> Corresponding expected numeric attributes in SI units.
        REAL(wp), INTENT(IN) :: values(:)

        !> Optional canonical additional-gas constants for Keim mixtures.
        REAL(wp), INTENT(IN), OPTIONAL :: additional_constants(:)

        !> Optional canonical pure-species viscosity names for Keim mixtures.
        CHARACTER(*), INTENT(IN), OPTIONAL :: models(:)
        CHARACTER(128) :: tag,layout,axis_name,prefix,upper_prefix
        CHARACTER(16) :: units,suffix
        INTEGER :: nc,version,nd,nv,i,j,k,n,var,rank,xtype,dims(nf90_max_var_dims),counts(3),length,stored_n,suth
        REAL(wp) :: tolerance,error,actual,slope_tolerance,t_slope_error,y_slope_error
        INTEGER :: nv_expected
        INTEGER, ALLOCATABLE :: axis_vars(:)

        IF (n_solid<0 .OR. SIZE(names)/=SIZE(values)) ERROR STOP 'invalid profile configuration'
        CALL check_nc(nf90_open(path,nf90_nowrite,nc))
        CALL check_nc(nf90_get_att(nc,nf90_global,'schema',tag))
        IF (TRIM(tag)/='imex_vertical_volume_moments') ERROR STOP 'unsupported profile schema'
        CALL check_nc(nf90_get_att(nc,nf90_global,'schema_version',version))
        IF (version/=1) ERROR STOP 'unsupported profile schema version'
        CALL check_nc(nf90_get_att(nc,nf90_global,'validation_status',tag))
        IF (TRIM(tag)/='reference_sampled') ERROR STOP 'incomplete profile table'
        CALL check_nc(nf90_get_att(nc,nf90_global,'material_density',tag))
        IF (TRIM(tag)/='vertically_constant') ERROR STOP 'unsupported material density'
        CALL check_nc(nf90_get_att(nc,nf90_global,'interpolation_tolerance',tolerance))
        CALL check_nc(nf90_get_att(nc,nf90_global,'max_scaled_midpoint_error',error))
        IF (.NOT.ieee_is_finite(tolerance) .OR. .NOT.ieee_is_finite(error)) ERROR STOP 'nonfinite table accuracy'
        IF (tolerance<=0.0_wp .OR. error<0.0_wp .OR. error>tolerance) ERROR STOP 'invalid table accuracy'
        CALL check_nc(nf90_get_att(nc,nf90_global,'carrier',tag))
        table%uniform=TRIM(tag)=='any'
        IF (.NOT.table%uniform .AND. TRIM(tag)/=carrier) ERROR STOP 'incompatible profile carrier'
        table%n_solid=n_solid

        IF (.NOT.table%uniform) THEN
            CALL check_nc(nf90_get_att(nc,nf90_global,'basal_condition',tag))
            IF (TRIM(tag)/=basal_condition) ERROR STOP 'incompatible profile basal condition'
            CALL check_nc(nf90_get_att(nc,nf90_global,'h_min',table%h_min))
            CALL check_nc(nf90_get_att(nc,nf90_global,'h_max',table%h_max))
            CALL check_nc(nf90_get_att(nc,nf90_global,'transition_ratio',table%transition_ratio))
            IF (.NOT.valid_thickness_domain(table%h_min,table%h_max,table%transition_ratio))                           &
                ERROR STOP 'invalid profile thickness metadata'
        ELSE
            table%h_min=0.0_wp
            table%h_max=HUGE(1.0_wp)
            table%transition_ratio=1.0_wp
        END IF

        ! Compare external properties without retaining another configuration.
        ! Compare supplied solver attributes with the reference metadata.
        DO i=1,SIZE(names)
            CALL check_nc(nf90_get_att(nc,nf90_global,TRIM(names(i)),actual))
            IF (.NOT.ieee_is_finite(actual) .OR. .NOT.ieee_is_finite(values(i)))                                       &
                ERROR STOP 'nonfinite physical compatibility attribute'
            IF (ABS(actual-values(i))>64.0_wp*EPSILON(actual)*MAX(TINY(actual),ABS(actual),ABS(values(i)))) THEN
                WRITE(*,*) 'Incompatible profile attribute: ',TRIM(names(i)),actual,values(i)
                ERROR STOP 'incompatible profile physical parameter'
            END IF
        END DO

        CALL check_nc(nf90_get_att(nc,nf90_global,'domain_kind',tag))

        SELECT CASE (TRIM(tag))
        CASE ('composition_simplex')
            table%domain=DOMAIN_SIMPLEX
        CASE ('rectangular_reduced')
            table%domain=DOMAIN_RECTANGLE
        CASE ('local_basal_volume_bound')
            table%domain=DOMAIN_BASAL
        CASE DEFAULT
            ERROR STOP 'unsupported profile domain'
        END SELECT

        table%solid_limit=1.0_wp
        IF (table%domain/=DOMAIN_SIMPLEX) THEN
            CALL check_nc(nf90_get_att(nc,nf90_global,'max_solid_volume_fraction',table%solid_limit))
            IF (.NOT.ieee_is_finite(table%solid_limit)) ERROR STOP 'nonfinite solid limit'
            IF (table%solid_limit<=0.0_wp .OR. table%solid_limit>=1.0_wp) ERROR STOP 'invalid solid limit'
        END IF

        CALL check_nc(nf90_inquire(nc,nDimensions=nd,nVariables=nv))
        IF (nd>MAX_AXES .OR. nv<1) ERROR STOP 'unsupported profile table dimensions'
        ALLOCATE(table%axes(nd),table%fields(nv),axis_vars(nd))

        ! Load each physical coordinate once, validating units and domain.
        DO i=1,nd
            CALL check_nc(nf90_inquire_dimension(nc,i,name=axis_name,len=n))
            CALL check_nc(nf90_inq_varid(nc,TRIM(axis_name),var))
            CALL check_nc(nf90_inquire_variable(nc,var,xtype=xtype,ndims=rank,dimids=dims))
            IF (rank/=1 .OR. xtype/=nf90_double) ERROR STOP 'invalid profile coordinate variable'
            IF (dims(1)/=i .OR. n<2) ERROR STOP 'invalid profile coordinate dimension'
            CALL check_nc(nf90_get_att(nc,var,'units',units))

            SELECT CASE (TRIM(axis_name))
            CASE ('thickness')
                table%axes(i)%kind=AX_H
                IF (units/='m') ERROR STOP 'invalid thickness units'
            CASE ('temperature')
                table%axes(i)%kind=AX_T
                table%temperature_axis=i
                IF (units/='K') ERROR STOP 'invalid temperature units'
            CASE ('total_solid_mass_fraction')
                table%axes(i)%kind=AX_X
                IF (units/='1') ERROR STOP 'invalid composition units'
            CASE ('density_contrast')
                table%axes(i)%kind=AX_B
                IF (units/='1') ERROR STOP 'invalid contrast units'
            CASE ('composition_vertex')
                table%axes(i)%kind=AX_COMP
                table%composition_axis=i
                IF (units/='1') ERROR STOP 'invalid composition vertex units'
            CASE ('settling_ratio')
                table%axes(i)%kind=AX_RATIO
                IF (units/='1') ERROR STOP 'invalid ratio units'
                table%ratio_axis=i
            CASE DEFAULT
                ERROR STOP 'unsupported profile coordinate'
            END SELECT

            axis_vars(i)=var
            ALLOCATE(table%axes(i)%nodes(n))
            CALL check_nc(nf90_get_var(nc,var,table%axes(i)%nodes))
            IF (ANY(.NOT.ieee_is_finite(table%axes(i)%nodes))) ERROR STOP 'nonfinite profile coordinate'
            IF (ANY(table%axes(i)%nodes(2:)<=table%axes(i)%nodes(:n-1))) ERROR STOP 'nonmonotone profile axis'

            SELECT CASE (table%axes(i)%kind)
            CASE (AX_COMP)
                IF (ANY(table%axes(i)%nodes/=REAL([(j,j=1,n)],wp))) ERROR STOP 'invalid packed composition vertex axis'
            CASE (AX_H)
                IF (table%axes(i)%nodes(1)/=table%h_min .OR. table%axes(i)%nodes(n)/=table%h_max)                      &
                    ERROR STOP 'thickness axis differs from metadata'
            CASE (AX_T,AX_RATIO)
                IF (table%axes(i)%nodes(1)<=0.0_wp) ERROR STOP 'nonpositive profile axis'
            CASE (AX_X,AX_B)
                IF (table%axes(i)%nodes(1)<0.0_wp .OR. table%axes(i)%nodes(n)>1.0_wp)                                  &
                    ERROR STOP 'invalid reduced composition axis'
            END SELECT
        END DO

        ! Load data fields at their own ranks; coordinate variables are not fields.
        DO var=1,nv
            IF (ANY(axis_vars==var)) CYCLE
            CALL check_nc(nf90_inquire_variable(nc,var,xtype=xtype,ndims=rank,dimids=dims))
            IF (xtype/=nf90_double .OR. rank>3) ERROR STOP 'unsupported profile field'
            table%fields(var)%rank=rank
            counts=1

            DO j=1,rank
                IF (dims(j)<1 .OR. dims(j)>nd) ERROR STOP 'invalid profile field dimension'
                table%fields(var)%dims(j)=dims(j)
                counts(j)=SIZE(table%axes(dims(j))%nodes)
            END DO

            ALLOCATE(table%fields(var)%values(counts(1),counts(2),counts(3)))

            SELECT CASE (rank)
            CASE (0)
                CALL check_nc(nf90_get_var(nc,var,table%fields(var)%values(1,1,1)))
            CASE (1)
                CALL check_nc(nf90_get_var(nc,var,table%fields(var)%values(:,1,1)))
            CASE (2)
                CALL check_nc(nf90_get_var(nc,var,table%fields(var)%values(:,:,1)))
            CASE (3)
                CALL check_nc(nf90_get_var(nc,var,table%fields(var)%values))
            END SELECT

            IF (ANY(.NOT.ieee_is_finite(table%fields(var)%values))) ERROR STOP 'nonfinite profile field'
            CALL check_nc(nf90_inquire_attribute(nc,var,'provides',len=length))
            IF (length<1) ERROR STOP 'empty profile field aliases'
            ALLOCATE(CHARACTER(length) :: table%fields(var)%aliases)
            CALL check_nc(nf90_get_att(nc,var,'provides',table%fields(var)%aliases))
            CALL check_nc(nf90_get_att(nc,var,'units',table%fields(var)%units))
        END DO

        ! Resolve shared bulk and endpoint identities before class-specific fields.
        DO i=1,4
            table%bulk(i)=find_field(table,TRIM(bulk_keys(i)),'1')
            table%ends(i)=find_field(table,TRIM(end_keys(i)),'1')
            IF (uses_axis(table,table%bulk(i),AX_COMP) .OR. uses_axis(table,table%ends(i),AX_COMP))                    &
                ERROR STOP 'bulk field depends on composition vertex'
            IF (uses_axis(table,table%bulk(i),AX_RATIO) .OR. uses_axis(table,table%ends(i),AX_RATIO))                  &
                ERROR STOP 'bulk field depends on species coordinate'
            IF (uses_axis(table,table%bulk(i),AX_X) .OR. uses_axis(table,table%bulk(i),AX_B) .OR.                      &
                uses_axis(table,table%ends(i),AX_X) .OR. uses_axis(table,table%ends(i),AX_B))                          &
                ERROR STOP 'bulk fields on reduced composition axes require a solid-free limit'
        END DO

        ALLOCATE(table%solid(4,n_solid),table%factors(2,n_solid))
        CALL check_nc(nf90_get_att(nc,nf90_global,'solid_layout',layout))

        SELECT CASE (TRIM(layout))
        CASE ('shared','per_class','species_coordinate')
            CONTINUE
        CASE DEFAULT
            ERROR STOP 'unsupported solid layout'
        END SELECT

        IF (table%domain==DOMAIN_RECTANGLE .AND. layout/='shared') ERROR STOP 'invalid reduced rectangular layout'
        IF (table%uniform) THEN
            IF (nd/=0 .OR. table%domain/=DOMAIN_SIMPLEX .OR. layout/='shared') ERROR STOP 'invalid uniform table'
        END IF

        IF (layout=='species_coordinate') THEN
            CALL check_nc(nf90_get_att(nc,nf90_global,'species_coordinate',tag))
            IF (tag/='settling_ratio' .OR. table%ratio_axis==0) ERROR STOP 'unsupported derived axis'
            CALL check_nc(nf90_get_att(nc,nf90_global,'species_coordinate_operation',tag))
            IF (tag/='divide_by_speed') ERROR STOP 'unsupported derived operation'
            CALL check_nc(nf90_get_att(nc,nf90_global,'species_coordinate_numerator',prefix))
            CALL check_nc(nf90_get_att(nc,nf90_global,'species_coordinate_upper_numerator',upper_prefix))
            CALL check_nc(nf90_get_att(nc,nf90_global,'speed_min',table%speed_min))
            CALL check_nc(nf90_get_att(nc,nf90_global,'speed_max',table%speed_max))
            IF (.NOT.ieee_is_finite(table%speed_min) .OR. .NOT.ieee_is_finite(table%speed_max))                        &
                ERROR STOP 'nonfinite speed range'
            IF (table%speed_min<=0.0_wp .OR. table%speed_max<=table%speed_min) ERROR STOP 'invalid speed range'
            CALL check_nc(nf90_get_att(nc,nf90_global,'n_solid',stored_n))
            IF (stored_n/=n_solid .OR. n_solid<1) ERROR STOP 'incompatible profile particle count'
            CALL check_nc(nf90_get_att(nc,nf90_global,'settling_law',tag))
            IF (tag/='IMEX Schiller-Naumann, no collective correction') ERROR STOP 'unsupported settling law'
            IF (nf90_get_att(nc,nf90_global,'sediment_diffusivity',tag)/=nf90_noerr)                                   &
                ERROR STOP 'Keim table requires corrected sediment diffusivity; regenerate table'
            IF (tag/='mean_density_stress_gradient')                                                                   &
                ERROR STOP 'Keim table requires corrected sediment diffusivity; regenerate table'
            CALL require_attribute(names,'pressure')
            CALL require_attribute(names,'air_gas_constant')
            CALL require_attribute(names,'gravity')
            CALL require_attribute(names,'sutherland_flag')
            CALL check_nc(nf90_get_att(nc,nf90_global,'sutherland_flag',suth))

            IF (suth==1) THEN
                CALL require_attribute(names,'muRef_Suth')
                CALL require_attribute(names,'Tref_Suth')
                CALL require_attribute(names,'S_mu')
            ELSE IF (suth==0) THEN
                CALL require_attribute(names,'kin_visc_c')
            ELSE
                ERROR STOP 'invalid viscosity metadata'
            END IF

            IF (nf90_get_att(nc,nf90_global,'settling_n_add_gas',table%n_add_gas)/=nf90_noerr)                         &
                ERROR STOP 'Keim table requires composition metadata; regenerate table'
            CALL check_nc(nf90_get_att(nc,nf90_global,'settling_composition_subdivisions',                             &
                table%composition_subdivisions))
            nv_expected=simplex_vertex_count(table%n_add_gas,table%composition_subdivisions)
            IF (nv_expected==0 .OR. table%temperature_axis==0) ERROR STOP 'invalid settling coordinate metadata'

            IF (table%n_add_gas==0) THEN
                IF (table%composition_axis/=0 .OR. carrier/='air') ERROR STOP 'invalid pure-air settling layout'
                IF (PRESENT(additional_constants)) THEN
                    IF (SIZE(additional_constants)/=0) ERROR STOP 'incompatible settling gas count'
                END IF
            ELSE
                IF (table%composition_axis==0 .OR. carrier/='gas_mixture')                                             &
                    ERROR STOP 'invalid mixed-gas settling layout'
                IF (SIZE(table%axes(table%composition_axis)%nodes)/=nv_expected)                                       &
                    ERROR STOP 'invalid composition mesh size'
                IF (.NOT.PRESENT(additional_constants)) ERROR STOP 'missing additional-gas compatibility data'
                IF (SIZE(additional_constants)/=table%n_add_gas) ERROR STOP 'incompatible settling gas count'

                IF (suth==1) THEN
                    IF (.NOT.PRESENT(models)) ERROR STOP 'missing gas viscosity compatibility data'
                    IF (SIZE(models)/=table%n_add_gas) ERROR STOP 'incompatible gas viscosity count'
                END IF

                DO i=1,table%n_add_gas
                    WRITE(suffix,'(I0)') i
                    CALL check_nc(nf90_get_att(nc,nf90_global,'settling_gas_constant_'//TRIM(suffix),actual))
                    IF (.NOT.ieee_is_finite(actual) .OR. .NOT.ieee_is_finite(additional_constants(i)))                 &
                        ERROR STOP 'nonfinite settling gas constant'
                    IF (actual<=0.0_wp .OR. additional_constants(i)<=0.0_wp) ERROR STOP 'invalid settling gas constant'
                    IF (ABS(actual-additional_constants(i))>                                                           &
                        64.0_wp*EPSILON(actual)*MAX(actual,additional_constants(i)))                                   &
                        ERROR STOP 'incompatible settling gas constant'
                    IF (suth==1) THEN
                        CALL check_nc(nf90_get_att(nc,nf90_global,'settling_viscosity_model_'//TRIM(suffix),tag))
                        IF (tag/='H2O' .AND. tag/='CO2') ERROR STOP 'invalid settling viscosity model'
                        IF (tag/=models(i)) ERROR STOP 'incompatible settling viscosity model'
                    END IF
                END DO

                CALL check_nc(nf90_get_att(nc,nf90_global,'settling_slope_tolerance',slope_tolerance))
                CALL check_nc(nf90_get_att(nc,nf90_global,'settling_temperature_slope_error',t_slope_error))
                CALL check_nc(nf90_get_att(nc,nf90_global,'settling_composition_slope_error',y_slope_error))
                IF (ANY(.NOT.ieee_is_finite([slope_tolerance,t_slope_error,y_slope_error])))                           &
                    ERROR STOP 'nonfinite settling slope accuracy'
                IF (slope_tolerance<=0.0_wp .OR. MIN(t_slope_error,y_slope_error)<0.0_wp .OR.                          &
                    MAX(t_slope_error,y_slope_error)>slope_tolerance) ERROR STOP 'invalid settling slope accuracy'
            END IF

            ALLOCATE(table%numerator(n_solid),table%upper(n_solid))
            IF (table%domain/=DOMAIN_BASAL) ERROR STOP 'missing derived-coordinate basal domain'
            table%bound=find_field(table,'basal_bound','1')

            ! Check nominal/upper settling pairs and the full ratio-axis coverage.
            DO i=1,n_solid
                WRITE(suffix,'(I0)') i
                CALL require_attribute(names,'rho_s_'//TRIM(suffix))
                CALL require_attribute(names,'diam_s_'//TRIM(suffix))
                CALL require_attribute(names,'cp_s_'//TRIM(suffix))
                table%numerator(i)=find_field(table,TRIM(prefix)//'_'//TRIM(suffix),'m s-1')
                table%upper(i)=find_field(table,TRIM(upper_prefix)//'_'//TRIM(suffix),'m s-1')
                j=table%numerator(i)
                k=table%upper(i)
                IF (table%n_add_gas==0) THEN
                    IF (table%fields(j)%rank/=1 .OR. table%fields(k)%rank/=1) ERROR STOP 'invalid settling field rank'
                    IF (table%fields(j)%dims(1)/=table%temperature_axis) ERROR STOP 'invalid settling axis'
                ELSE
                    IF (table%fields(j)%rank/=2 .OR. table%fields(k)%rank/=2) ERROR STOP 'invalid settling field rank'
                    IF (ANY(table%fields(j)%dims(:2)/=[table%composition_axis,table%temperature_axis]))                &
                        ERROR STOP 'invalid mixed-gas settling axes'
                END IF
                IF (ANY(table%fields(j)%dims/=table%fields(k)%dims)) ERROR STOP 'settling envelope axes differ'
                IF (MINVAL(table%fields(j)%values)<=0.0_wp) ERROR STOP 'nonpositive settling speed'
                IF (ANY(table%fields(k)%values<table%fields(j)%values)) ERROR STOP 'invalid upper settling envelope'
                n=SIZE(table%axes(table%ratio_axis)%nodes)
                IF (MINVAL(table%fields(j)%values)/table%speed_max<table%axes(table%ratio_axis)%nodes(1) .OR.          &
                    MAXVAL(table%fields(k)%values)/table%speed_min>table%axes(table%ratio_axis)%nodes(n))              &
                    ERROR STOP 'settling ratio outside axis'
            END DO
        ELSE IF (table%ratio_axis/=0 .OR. table%domain==DOMAIN_BASAL .OR. table%composition_axis/=0) THEN
            ERROR STOP 'inconsistent derived coordinate layout'
        END IF

        DO i=1,n_solid
            suffix=''
            IF (layout=='per_class') WRITE(suffix,'(A,I0)') '_',i

            DO j=1,4
                table%solid(j,i)=find_field(table,TRIM(solid_keys(j))//TRIM(suffix),'1')
                IF (uses_axis(table,table%solid(j,i),AX_COMP)) ERROR STOP 'solid moment on composition vertex axis'
                IF (MINVAL(table%fields(table%solid(j,i))%values)<0.0_wp) ERROR STOP 'invalid solid moment'
            END DO

            DO j=1,2
                table%factors(j,i)=find_field(table,TRIM(factor_keys(j))//TRIM(suffix),'1')
                IF (uses_axis(table,table%factors(j,i),AX_COMP)) ERROR STOP 'solid factor on composition vertex axis'
                IF (MINVAL(table%fields(table%factors(j,i))%values)<0.0_wp) ERROR STOP 'invalid solid factor'
            END DO
        END DO

        DO i=1,4
            IF (MINVAL(table%fields(table%bulk(i))%values)<=0.0_wp) ERROR STOP 'invalid bulk moment'
            IF (MINVAL(table%fields(table%ends(i))%values)<0.0_wp) ERROR STOP 'invalid boundary factor'
        END DO

        IF (ANY(table%fields(table%bulk(1))%values/=1.0_wp) .OR.                                                       &
            ANY(table%fields(table%bulk(3))%values/=1.0_wp)) ERROR STOP 'invalid normalized bulk means'
        IF (table%bound>0) THEN
            IF (uses_axis(table,table%bound,AX_COMP)) ERROR STOP 'basal envelope on composition vertex axis'
            IF (MINVAL(table%fields(table%bound)%values)<1.0_wp) ERROR STOP 'invalid local basal envelope'

            DO i=1,n_solid
                j=table%factors(1,i)
                IF (ANY(table%fields(j)%dims/=table%fields(table%bound)%dims)) ERROR STOP 'basal envelope axes differ'
                IF (ANY(table%fields(j)%values>table%fields(table%bound)%values)) ERROR STOP 'invalid basal envelope'
            END DO
        END IF
        IF (table%domain==DOMAIN_RECTANGLE) CALL validate_rectangular_domain(table)
        IF (table%uniform) THEN
            DO i=1,nv
                IF (.NOT.ALLOCATED(table%fields(i)%values)) CYCLE
                IF (ANY(table%fields(i)%values/=1.0_wp)) ERROR STOP 'invalid uniform profile values'
            END DO
        END IF

        DO i=1,nv
            IF (ALLOCATED(table%fields(i)%aliases)) DEALLOCATE(table%fields(i)%aliases)
        END DO

        CALL check_nc(nf90_close(nc))
        table%initialized=.TRUE.

    END SUBROUTINE load_profile_table

    !> @brief Require an external physical attribute to have been checked.
    !> @details Require that the caller supplied a physical compatibility key in names.
    !> A missing key is fatal even if the table itself stores the attribute.
    !> @param[in] names Supplied physical attribute names.
    !> @param[in] key Required attribute.
    SUBROUTINE require_attribute(names,key)

        !> Supplied physical attribute names.
        CHARACTER(*), INTENT(IN) :: names(:)

        !> Required attribute.
        CHARACTER(*), INTENT(IN) :: key

        IF (.NOT.ANY(names==key)) THEN
            WRITE(*,*) 'Missing compatibility attribute: ',key
            ERROR STOP 'incomplete profile compatibility check'
        END IF

    END SUBROUTINE require_attribute

    !> @brief Resolve one canonical alias and reject ambiguous or missing fields.
    !> @details Match whole space-delimited aliases among allocated fields. Require one
    !> and only one match and the expected units; report a missing key or reject
    !> ambiguous matches before returning the dataset index.
    !> @param[in] table Loaded datasets.
    !> @param[in] key Canonical field name.
    !> @param[in] units Expected units.
    !> @return Unique dataset identifier.
    INTEGER FUNCTION find_field(table,key,units) RESULT(field)

        !> Loaded datasets.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Canonical field name.
        CHARACTER(*), INTENT(IN) :: key

        !> Expected units.
        CHARACTER(*), INTENT(IN) :: units
        INTEGER :: i

        field=0
        DO i=1,SIZE(table%fields)
            IF (.NOT.ALLOCATED(table%fields(i)%aliases)) CYCLE
            IF (INDEX(' '//TRIM(table%fields(i)%aliases)//' ',' '//key//' ')==0) CYCLE
            IF (field/=0) ERROR STOP 'duplicate profile alias'
            IF (table%fields(i)%units/=units) ERROR STOP 'invalid profile field units'
            field=i
        END DO

        IF (field==0) THEN
            WRITE(*,*) 'Missing profile field: ',key
            ERROR STOP 'missing profile alias'
        END IF

    END FUNCTION find_field

    !> @brief Check whether a field depends on a canonical coordinate.
    !> @details Walk the field's own dimension identifiers and compare their canonical
    !> axis kinds. A scalar uses no axes regardless of table dimensions.
    !> @param[in] table Loaded datasets.
    !> @param[in] field Dataset identifier.
    !> @param[in] kind Canonical coordinate identity.
    !> @return True when the field uses the coordinate.
    LOGICAL FUNCTION uses_axis(table,field,kind) RESULT(uses)

        !> Loaded datasets.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Dataset identifier.
        INTEGER, INTENT(IN) :: field

        !> Canonical coordinate identity.
        INTEGER, INTENT(IN) :: kind
        INTEGER :: i

        uses=.FALSE.
        DO i=1,table%fields(field)%rank
            IF (table%axes(table%fields(field)%dims(i))%kind==kind) uses=.TRUE.
        END DO

    END FUNCTION uses_axis

    !> @brief Verify a conservative endpoint enclosure on a reduced rectangle.
    !> @details Maxima of mean volume and normalized endpoint factors bound their product.
    !>          This avoids endpoint queries during wet-state domain checks.
    !> @param[in] table Loaded shared-moment rectangular domain.
    SUBROUTINE validate_rectangular_domain(table)

        !> Loaded shared-moment rectangular domain.
        TYPE(profile_table_type), INTENT(IN) :: table
        INTEGER :: dx,db,d,i,j,a,b,k,lo(MAX_AXES)
        REAL(wp) :: xs,contrast,alpha_max,factor_max,weight(MAX_AXES)

        dx=0
        db=0

        DO d=1,SIZE(table%axes)
            IF (table%axes(d)%kind==AX_X) dx=d
            IF (table%axes(d)%kind==AX_B) db=d
        END DO

        IF (SIZE(table%axes)/=2 .OR. dx==0 .OR. db==0) ERROR STOP 'invalid rectangular composition coordinates'
        IF (MAXVAL(table%axes(dx)%nodes)>=1.0_wp .OR. MAXVAL(table%axes(db)%nodes)>=1.0_wp)                            &
            ERROR STOP 'invalid rectangular composition limits'
        IF (table%n_solid==0) RETURN
        lo=1
        weight=0.0_wp

        DO j=1,SIZE(table%axes(db)%nodes)-1
            contrast=table%axes(db)%nodes(j)
            lo(db)=j

            DO i=1,SIZE(table%axes(dx)%nodes)-1
                xs=table%axes(dx)%nodes(i+1)
                lo(dx)=i
                alpha_max=(1.0_wp-contrast)*xs/(1.0_wp-contrast*xs)
                factor_max=0.0_wp

                DO b=0,1
                    weight(db)=REAL(b,wp)

                    DO a=0,1
                        weight(dx)=REAL(a,wp)

                        DO k=1,2
                            factor_max=MAX(factor_max,field_value(table,table%factors(k,1),lo,weight))
                        END DO
                    END DO
                END DO

                IF (alpha_max*factor_max>table%solid_limit) ERROR STOP 'rectangular endpoint enclosure exceeds limit'
            END DO
        END DO

    END SUBROUTINE validate_rectangular_domain

    !> @brief Locate a coordinate in a validated nonuniform axis without extrapolation.
    !> @details Reject nonfinite or out-of-range queries. Binary-search the inclusive
    !> axis domain; an interior knot selects the interval on its right and
    !> the final endpoint selects the last interval. Return a fractional weight
    !> without extrapolation.
    !> @param[in] nodes Strictly increasing nodes.
    !> @param[in] coordinate Query coordinate.
    !> @param[out] lo Lower interval index.
    !> @param[out] weight Fractional position in the interval.
    !> @param[out] accepted True for a finite coordinate in the inclusive range.
    PURE SUBROUTINE locate_interval_real(nodes,coordinate,lo,weight,accepted)

        !> Strictly increasing nodes.
        REAL(wp), INTENT(IN) :: nodes(:)

        !> Query coordinate.
        REAL(wp), INTENT(IN) :: coordinate

        !> Lower interval index.
        INTEGER, INTENT(OUT) :: lo

        !> Fractional position in the interval.
        REAL(wp), INTENT(OUT) :: weight

        !> True for a finite coordinate in the inclusive range.
        LOGICAL, INTENT(OUT) :: accepted
        INTEGER :: hi,mid

        lo=1
        weight=0.0_wp
        accepted=.FALSE.
        IF (.NOT.ieee_is_finite(coordinate)) RETURN
        hi=SIZE(nodes)
        IF (hi<2) RETURN
        IF (coordinate<nodes(1) .OR. coordinate>nodes(hi)) RETURN

        ! Binary search for the one-sided interval containing the real query.
        DO WHILE (hi-lo>1)
            mid=lo+(hi-lo)/2
            IF (coordinate<nodes(mid)) THEN
                hi=mid
            ELSE
                lo=mid
            END IF
        END DO

        weight=(coordinate-nodes(lo))/(nodes(hi)-nodes(lo))
        accepted=.TRUE.

    END SUBROUTINE locate_interval_real

    !> @brief Locate the REAL interval and retain the complex fractional coordinate.
    !> @details Validate both parts of the query. Use the REAL search to select the
    !> interval, then divide the imaginary perturbation by that interval width.
    !> The derivative follows the selected one-sided interval at knots.
    !> @param[in] nodes Strictly increasing real nodes.
    !> @param[in] coordinate Complex-step query coordinate.
    !> @param[out] lo Lower interval index selected on the real part.
    !> @param[out] weight Complex fractional position in the interval.
    !> @param[out] accepted True for a finite coordinate in the inclusive real range.
    PURE SUBROUTINE locate_interval_complex(nodes,coordinate,lo,weight,accepted)

        !> Strictly increasing real nodes.
        REAL(wp), INTENT(IN) :: nodes(:)

        !> Complex-step query coordinate.
        COMPLEX(wp), INTENT(IN) :: coordinate

        !> Lower interval index selected on the real part.
        INTEGER, INTENT(OUT) :: lo

        !> Complex fractional position in the interval.
        COMPLEX(wp), INTENT(OUT) :: weight

        !> True for a finite coordinate in the inclusive real range.
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: real_weight

        lo=1
        weight=0.0_wp
        accepted=.FALSE.
        IF (.NOT.profile_is_finite(coordinate)) RETURN
        CALL locate_interval_real(nodes,REAL(coordinate,wp),lo,real_weight,accepted)
        IF (.NOT.accepted) RETURN
        weight=CMPLX(real_weight,AIMAG(coordinate)/(nodes(lo+1)-nodes(lo)),wp)

    END SUBROUTINE locate_interval_complex

    !> @brief Interpolate a scalar or tensor of up to three dimensions.
    !> @details Form product weights from the located fractional coordinates and sum
    !> only the corners of the active rank (zero through three). Inactive
    !> axes have unit lower weight; rank zero returns the stored scalar.
    !> @param[in] data Tensor with singleton dimensions beyond its active rank.
    !> @param[in] rank Number of active dimensions.
    !> @param[in] lo Lower index for each dimension.
    !> @param[in] weight Fractional position in each dimension.
    !> @return Multilinearly interpolated value.
    PURE REAL(wp) FUNCTION interpolate_tensor_real(data,rank,lo,weight) RESULT(value)

        !> Tensor with singleton dimensions beyond its active rank.
        REAL(wp), INTENT(IN) :: data(:,:,:)

        !> Fractional position in each dimension.
        REAL(wp), INTENT(IN) :: weight(3)

        !> Number of active dimensions.
        INTEGER, INTENT(IN) :: rank

        !> Lower index for each dimension.
        INTEGER, INTENT(IN) :: lo(3)
        REAL(wp) :: a(0:1,3)
        INTEGER :: i,j,k,hi(3)

        INCLUDE 'inc/interpolate_tensor.inc'

    END FUNCTION interpolate_tensor_real

    !> @brief Interpolate a scalar or tensor of up to three dimensions.
    !> @details Use the same real tensor values and corner order with complex weights.
    !> Retain the local multilinear derivative without perturbing cell indices.
    !> @param[in] data Tensor with singleton dimensions beyond its active rank.
    !> @param[in] rank Number of active dimensions.
    !> @param[in] lo Lower index for each dimension.
    !> @param[in] weight Fractional position in each dimension.
    !> @return Multilinearly interpolated value.
    PURE COMPLEX(wp) FUNCTION interpolate_tensor_complex(data,rank,lo,weight) RESULT(value)

        !> Tensor with singleton dimensions beyond its active rank.
        REAL(wp), INTENT(IN) :: data(:,:,:)

        !> Fractional position in each dimension.
        COMPLEX(wp), INTENT(IN) :: weight(3)

        !> Number of active dimensions.
        INTEGER, INTENT(IN) :: rank

        !> Lower index for each dimension.
        INTEGER, INTENT(IN) :: lo(3)
        COMPLEX(wp) :: a(0:1,3)
        INTEGER :: i,j,k,hi(3)

        INCLUDE 'inc/interpolate_tensor.inc'

    END FUNCTION interpolate_tensor_complex

    !> @brief Evaluate a field using prelocated table coordinates.
    !> @details Gather lower indices and weights for the selected field's own dimensions
    !> from the prelocated table-wide arrays. Evaluate its natural-rank tensor.
    !> @param[in] table Initialized table.
    !> @param[in] field Resolved field index.
    !> @param[in] lo Lower interval indices on all independent axes.
    !> @param[in] weight Fractional positions on all independent axes.
    !> @return Interpolated field.
    PURE REAL(wp) FUNCTION field_value_real(table,field,lo,weight) RESULT(value)

        !> Initialized table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Resolved field index.
        INTEGER, INTENT(IN) :: field

        !> Lower interval indices on all independent axes.
        INTEGER, INTENT(IN) :: lo(MAX_AXES)

        !> Fractional positions on all independent axes.
        REAL(wp), INTENT(IN) :: weight(MAX_AXES)
        INTEGER :: i,rank,local_lo(3),d
        REAL(wp) :: local_weight(3)

        INCLUDE 'inc/field_value.inc'

    END FUNCTION field_value_real

    !> @brief Evaluate a field using prelocated table coordinates.
    !> @details Gather the field-local indices and complex weights in the same order as
    !> REAL, preserving tangents of the active coordinates.
    !> @param[in] table Initialized table.
    !> @param[in] field Resolved field index.
    !> @param[in] lo Lower interval indices on all independent axes.
    !> @param[in] weight Fractional positions on all independent axes.
    !> @return Interpolated field.
    PURE COMPLEX(wp) FUNCTION field_value_complex(table,field,lo,weight) RESULT(value)

        !> Initialized table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Resolved field index.
        INTEGER, INTENT(IN) :: field

        !> Lower interval indices on all independent axes.
        INTEGER, INTENT(IN) :: lo(MAX_AXES)

        !> Fractional positions on all independent axes.
        COMPLEX(wp), INTENT(IN) :: weight(MAX_AXES)
        INTEGER :: i,rank,local_lo(3),d
        COMPLEX(wp) :: local_weight(3)

        INCLUDE 'inc/field_value.inc'

    END FUNCTION field_value_complex

    !> @brief Interpolate a terminal-speed field on the local temperature/composition cell.
    !> @details For a pure carrier use the ordinary temperature field interpolation.
    !> For a gas mixture form the barycentric weighted value at each of the two
    !> temperature endpoints, then interpolate in temperature.
    !> @param[in] table Initialized profile table.
    !> @param[in] field Nominal or upper terminal-speed field index.
    !> @param[in] lo Lower interval indices on continuous axes.
    !> @param[in] weight Continuous-coordinate interpolation weights.
    !> @param[in] vertices Packed composition vertex indices.
    !> @param[in] composition_weight Local barycentric weights.
    !> @return Terminal speed [m/s].
    PURE REAL(wp) FUNCTION settling_lookup_real(table,field,lo,weight,vertices,composition_weight) RESULT(value)

        !> Initialized profile table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Nominal or upper terminal-speed field index.
        INTEGER, INTENT(IN) :: field

        !> Lower interval indices on continuous axes.
        INTEGER, INTENT(IN) :: lo(MAX_AXES)

        !> Packed composition vertex indices.
        INTEGER, INTENT(IN) :: vertices(3)

        !> Continuous-coordinate interpolation weights.
        REAL(wp), INTENT(IN) :: weight(MAX_AXES)

        !> Local barycentric weights.
        REAL(wp), INTENT(IN) :: composition_weight(3)
        REAL(wp) :: lower,upper,wt
        INTEGER :: t,j

        INCLUDE 'inc/settling_lookup_value.inc'
    END FUNCTION settling_lookup_real

    !> @brief Interpolate a terminal-speed field with complex temperature/composition perturbations.
    !> @details Use the real-selected composition vertices and temperature cell but
    !> retain complex barycentric and temperature weights. Apply the same
    !> lookup to nominal and upper terminal-speed fields.
    !> @param[in] table Initialized profile table.
    !> @param[in] field Nominal or upper terminal-speed field index.
    !> @param[in] lo Lower interval indices on continuous axes.
    !> @param[in] weight Complex continuous-coordinate interpolation weights.
    !> @param[in] vertices Packed composition vertex indices from the real composition.
    !> @param[in] composition_weight Complex barycentric weights.
    !> @return Complex terminal speed [m/s] with the local interpolation tangent.
    PURE COMPLEX(wp) FUNCTION settling_lookup_complex(table,field,lo,weight,vertices,composition_weight) RESULT(value)

        !> Initialized profile table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Nominal or upper terminal-speed field index.
        INTEGER, INTENT(IN) :: field

        !> Lower interval indices on continuous axes.
        INTEGER, INTENT(IN) :: lo(MAX_AXES)

        !> Packed composition vertex indices from the real composition.
        INTEGER, INTENT(IN) :: vertices(3)

        !> Complex continuous-coordinate interpolation weights.
        COMPLEX(wp), INTENT(IN) :: weight(MAX_AXES)

        !> Complex barycentric weights.
        COMPLEX(wp), INTENT(IN) :: composition_weight(3)
        COMPLEX(wp) :: lower,upper,wt
        INTEGER :: t,j

        INCLUDE 'inc/settling_lookup_value.inc'
    END FUNCTION settling_lookup_complex

    !> @brief Restrict an initial inversion trial to explicit coordinate limits.
    !> @details This modifies only the seed, never a recovered or accepted solution.
    !>          Coupled mixture admissibility is still checked by the direct map.
    !> @param[in] table Initialized profile table.
    !> @param[in,out] w Trial thickness, speed and temperature.
    !> @param[out] speed_ceiling Upper trial speed for a derived-coordinate layout, zero otherwise.
    SUBROUTINE limit_profile_seed(table,w,speed_ceiling)

        !> Initialized profile table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Trial thickness, speed and temperature.
        REAL(wp), INTENT(INOUT) :: w(3)

        !> Upper trial speed for a derived-coordinate layout, zero otherwise.
        REAL(wp), INTENT(OUT) :: speed_ceiling
        INTEGER :: d,n

        speed_ceiling=0.0_wp

        IF (.NOT.table%initialized) ERROR STOP 'profile table not initialized'
        IF (ANY(.NOT.ieee_is_finite(w))) RETURN
        IF (table%uniform .OR. w(1)<=table%h_min) RETURN
        w(1)=MIN(w(1),table%h_max)

        IF (table%ratio_axis>0 .AND. w(2)>0.0_wp) THEN
            w(2)=MIN(table%speed_max,MAX(table%speed_min,w(2)))
            speed_ceiling=table%speed_max
        END IF

        DO d=1,SIZE(table%axes)
            IF (table%axes(d)%kind/=AX_T) CYCLE
            n=SIZE(table%axes(d)%nodes)
            w(3)=MIN(table%axes(d)%nodes(n),MAX(table%axes(d)%nodes(1),w(3)))
        END DO

    END SUBROUTINE limit_profile_seed

    !> @brief Evaluate domain-checked, smoothly blended REAL moments and optional endpoints.
    !> @param[in] table Initialized compatible table.
    !> @param[in] h Layer thickness [m].
    !> @param[in] speed Geometrical mean speed magnitude [m/s].
    !> @param[in] temperature Geometrical mean temperature [K].
    !> @param[in] x Integrated mass fractions: solid classes followed by all carrier constituents.
    !> @param[in] rho Vertically constant material densities at this state.
    !> @param[out] bulk Four normalized bulk moments.
    !> @param[out] solid Four normalized moments per solid class.
    !> @param[out] accepted False for a physically or tabularly inadmissible state.
    !> @param[out] ends Optional bottom/top velocity and temperature factors.
    !> @param[out] factors Optional bottom/top solid volume factors, columns by class.
    !> @param[in] conservative_only Optional; skip advective moments and their consistency checks.
    !> @details Rows 2 and 4 are zero in conservative-only mode. The full evaluator must
    !>          validate all requested advective moments before their use.
    SUBROUTINE evaluate_profile_real(table,h,speed,temperature,x,rho,bulk,solid,accepted,ends,factors,conservative_only)

        !> Initialized compatible table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Layer thickness [m].
        REAL(wp), INTENT(IN) :: h

        !> Geometrical mean speed magnitude [m/s].
        REAL(wp), INTENT(IN) :: speed

        !> Geometrical mean temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Integrated mass fractions: solid classes followed by all carrier constituents.
        REAL(wp), INTENT(IN) :: x(:)

        !> Vertically constant material densities at this state.
        REAL(wp), INTENT(IN) :: rho(:)

        !> Four normalized bulk moments.
        REAL(wp), INTENT(OUT) :: bulk(4)

        !> Four normalized moments per solid class.
        REAL(wp), INTENT(OUT) :: solid(:,:)

        !> False for a physically or tabularly inadmissible state.
        LOGICAL, INTENT(OUT) :: accepted

        !> Optional bottom/top velocity and temperature factors.
        REAL(wp), INTENT(OUT), OPTIONAL :: ends(4)

        !> Optional bottom/top solid volume factors, columns by class.
        REAL(wp), INTENT(OUT), OPTIONAL :: factors(:,:)

        !> Optional; skip advective moments and their consistency checks.
        LOGICAL, INTENT(IN), OPTIONAL :: conservative_only

        !> Mean volume fractions of solid and carrier constituents [-].
        REAL(wp) :: alpha(SIZE(x))

        !> Bulk mixture density [kg/m3].
        REAL(wp) :: rho_m

        !> Total integrated solid mass fraction [-].
        REAL(wp) :: x_s_tot

        !> Coordinates in the tabulated axis-kind order.
        REAL(wp) :: coord(MAX_AXES)

        !> Interpolation weights for the selected axis intervals [-].
        REAL(wp) :: weight(MAX_AXES)

        !> Smooth activation weight blending uniform and tabulated moments [-].
        REAL(wp) :: profile_weight

        !> Nominal terminal settling speed divided by geometrical mean flow speed [-].
        REAL(wp) :: settling_ratio

        !> Upper-envelope settling-to-flow speed ratio [-].
        REAL(wp) :: settling_ratio_upper

        !> Accumulated real basal solid-volume fraction upper bound [-].
        REAL(wp) :: limit

        !> Maximum of nominal and upper-envelope basal profile factors [-].
        REAL(wp) :: bound

        !> Basal profile factor at the upper-envelope settling ratio [-].
        REAL(wp) :: upper_bound

        !> Residual carrier-weighted moments after subtracting the solid contributions [-].
        REAL(wp) :: carrier_moments(4)

        !> Total integrated carrier mass fraction, including all carrier species [-].
        REAL(wp) :: x_c

        !> Effective carrier density at the current composition [kg/m3].
        REAL(wp) :: rho_c

        !> Barycentric weights of the carrier-composition simplex stencil [-].
        REAL(wp) :: composition_weight(3)

        !> Lower node indices of the selected interpolation intervals.
        INTEGER :: lo(MAX_AXES)

        !> Current axis kind or solid-class index.
        INTEGER :: i

        !> Current profile moment or endpoint index.
        INTEGER :: j

        !> Number of solid classes in the table.
        INTEGER :: n

        !> Current table axis position.
        INTEGER :: d

        !> Moment index increment: two for conservative-only evaluation, one otherwise.
        INTEGER :: stride

        !> Composition-simplex vertex indices.
        INTEGER :: vertices(3)

        !> True when the coordinate or composition stencil is admissible.
        LOGICAL :: ok

        !> True when advective moments are not requested.
        LOGICAL :: conservative_only_active

        INCLUDE 'inc/evaluate_profile.inc'

    END SUBROUTINE evaluate_profile_real

    !> @brief Evaluate domain-checked, smoothly blended COMPLEX moments and optional endpoints.
    !> @param[in] table Initialized compatible table.
    !> @param[in] h Layer thickness [m].
    !> @param[in] speed Geometrical mean speed magnitude [m/s].
    !> @param[in] temperature Geometrical mean temperature [K].
    !> @param[in] x Integrated mass fractions: solid classes followed by all carrier constituents.
    !> @param[in] rho Vertically constant material densities at this state.
    !> @param[out] bulk Four normalized bulk moments.
    !> @param[out] solid Four normalized moments per solid class.
    !> @param[out] accepted False for a physically or tabularly inadmissible state.
    !> @param[out] ends Optional bottom/top velocity and temperature factors.
    !> @param[out] factors Optional bottom/top solid volume factors, columns by class.
    !> @param[in] conservative_only Optional; skip advective moments and their consistency checks.
    !> @details Rows 2 and 4 are zero in conservative-only mode. The full evaluator must
    !>          validate all requested advective moments before their use.
    SUBROUTINE evaluate_profile_complex(table,h,speed,temperature,x,rho,bulk,solid,accepted,ends,factors,              &
        conservative_only)

        !> Initialized compatible table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Layer thickness [m].
        COMPLEX(wp), INTENT(IN) :: h

        !> Geometrical mean speed magnitude [m/s].
        COMPLEX(wp), INTENT(IN) :: speed

        !> Geometrical mean temperature [K].
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Integrated mass fractions: solid classes followed by all carrier constituents.
        COMPLEX(wp), INTENT(IN) :: x(:)

        !> Vertically constant material densities at this state.
        COMPLEX(wp), INTENT(IN) :: rho(:)

        !> Four normalized bulk moments.
        COMPLEX(wp), INTENT(OUT) :: bulk(4)

        !> Four normalized moments per solid class.
        COMPLEX(wp), INTENT(OUT) :: solid(:,:)

        !> False for a physically or tabularly inadmissible state.
        LOGICAL, INTENT(OUT) :: accepted

        !> Optional bottom/top velocity and temperature factors.
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: ends(4)

        !> Optional bottom/top solid volume factors, columns by class.
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: factors(:,:)

        !> Optional; skip advective moments and their consistency checks.
        LOGICAL, INTENT(IN), OPTIONAL :: conservative_only

        !> Mean volume fractions of solid and carrier constituents [-].
        COMPLEX(wp) :: alpha(SIZE(x))

        !> Bulk mixture density [kg/m3].
        COMPLEX(wp) :: rho_m

        !> Total integrated solid mass fraction [-].
        COMPLEX(wp) :: x_s_tot

        !> Coordinates in the tabulated axis-kind order.
        COMPLEX(wp) :: coord(MAX_AXES)

        !> Interpolation weights for the selected axis intervals [-].
        COMPLEX(wp) :: weight(MAX_AXES)

        !> Smooth activation weight blending uniform and tabulated moments [-].
        COMPLEX(wp) :: profile_weight

        !> Nominal terminal settling speed divided by geometrical mean flow speed [-].
        COMPLEX(wp) :: settling_ratio

        !> Upper-envelope settling-to-flow speed ratio [-].
        COMPLEX(wp) :: settling_ratio_upper

        !> Accumulated real basal solid-volume fraction upper bound [-].
        REAL(wp) :: limit

        !> Maximum of nominal and upper-envelope basal profile factors [-].
        REAL(wp) :: bound

        !> Basal profile factor at the upper-envelope settling ratio [-].
        REAL(wp) :: upper_bound

        !> Residual carrier-weighted moments after subtracting the solid contributions [-].
        COMPLEX(wp) :: carrier_moments(4)

        !> Total integrated carrier mass fraction, including all carrier species [-].
        COMPLEX(wp) :: x_c

        !> Effective carrier density at the current composition [kg/m3].
        COMPLEX(wp) :: rho_c

        !> Barycentric weights of the carrier-composition simplex stencil [-].
        COMPLEX(wp) :: composition_weight(3)

        !> Lower node indices of the selected interpolation intervals.
        INTEGER :: lo(MAX_AXES)

        !> Current axis kind or solid-class index.
        INTEGER :: i

        !> Current profile moment or endpoint index.
        INTEGER :: j

        !> Number of solid classes in the table.
        INTEGER :: n

        !> Current table axis position.
        INTEGER :: d

        !> Moment index increment: two for conservative-only evaluation, one otherwise.
        INTEGER :: stride

        !> Composition-simplex vertex indices.
        INTEGER :: vertices(3)

        !> True when the coordinate or composition stencil is admissible.
        LOGICAL :: ok

        !> True when advective moments are not requested.
        LOGICAL :: conservative_only_active

        INCLUDE 'inc/evaluate_profile.inc'

    END SUBROUTINE evaluate_profile_complex

END MODULE table_interpolation
