!> @brief Read-only NetCDF reference data and generic REAL multilinear evaluation.
MODULE table_interpolation
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp
    USE netcdf
    USE table_io, ONLY : check_nc
    USE table_moments, ONLY : valid_thickness_domain,thin_layer_weight,blend_profile_moments,blend_boundary_factor,    &
        mean_volume_fractions
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: profile_table_type,load_profile_table,evaluate_profile,locate_interval,interpolate_tensor
    PUBLIC :: limit_profile_seed
    INTEGER, PARAMETER :: AX_H=1,AX_T=2,AX_X=3,AX_B=4,AX_RATIO=5,MAX_AXES=5
    INTEGER, PARAMETER :: DOMAIN_SIMPLEX=1,DOMAIN_RECTANGLE=2,DOMAIN_BASAL=3
    CHARACTER(24), PARAMETER :: bulk_keys(4)=[CHARACTER(24) :: 'bulk_f1','bulk_f2','bulk_t','bulk_ft']
    CHARACTER(24), PARAMETER :: solid_keys(4)=[CHARACTER(24) :: 'solid_f1','solid_f2','solid_t','solid_ft']
    CHARACTER(24), PARAMETER :: end_keys(4)=[CHARACTER(24) :: 'f_bottom','f_top','temperature_bottom','temperature_top']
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
        !> Resolved bulk and boundary field indices.
        INTEGER :: bulk(4),ends(4)
        !> Resolved constituent moment and boundary field indices.
        INTEGER, ALLOCATABLE :: solid(:,:),factors(:,:)
        !> Class-indexed nominal and upper temperature lookup fields.
        INTEGER, ALLOCATABLE :: numerator(:),upper(:)
        !> Shared basal envelope field and derived axis identifier.
        INTEGER :: bound=0,ratio_axis=0
        !> Domain kind and number of non-residual constituents.
        INTEGER :: domain,n_solid
        !> Whether this is an exactly uniform table.
        LOGICAL :: uniform
        !> Thickness threshold, maximum and smooth transition ratio.
        REAL(wp) :: h_min,h_max,transition_ratio
        !> Inclusive speed range for a derived-coordinate layout.
        REAL(wp) :: speed_min,speed_max
        !> Maximum validated local total solid volume fraction.
        REAL(wp) :: solid_limit
        !> True only after successful initialization.
        LOGICAL :: initialized=.FALSE.
    END TYPE profile_table_type

CONTAINS

    !> @brief Load a reference file and check the supplied physical requirements.
    !> @param[in] path NetCDF reference file.
    !> @param[out] table Loaded table owning axes and datasets.
    !> @param[in] carrier Expected carrier requirement.
    !> @param[in] basal_condition Expected nonuniform-profile basal condition.
    !> @param[in] n_solid Number of non-residual constituents.
    !> @param[in] names Canonical external physical attribute names.
    !> @param[in] values Corresponding expected numeric attributes in SI units.
    SUBROUTINE load_profile_table(path,table,carrier,basal_condition,n_solid,names,values)
        CHARACTER(*), INTENT(IN) :: path,carrier,basal_condition,names(:)
        TYPE(profile_table_type), INTENT(OUT) :: table
        INTEGER, INTENT(IN) :: n_solid
        REAL(wp), INTENT(IN) :: values(:)
        CHARACTER(128) :: tag,layout,axis_name,prefix,upper_prefix
        CHARACTER(16) :: units,suffix
        INTEGER :: nc,version,nd,nv,i,j,k,n,var,rank,xtype,dims(nf90_max_var_dims),counts(3),length,stored_n,suth
        REAL(wp) :: tolerance,error,actual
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
                IF (units/='K') ERROR STOP 'invalid temperature units'
            CASE ('total_solid_mass_fraction')
                table%axes(i)%kind=AX_X
                IF (units/='1') ERROR STOP 'invalid composition units'
            CASE ('density_contrast')
                table%axes(i)%kind=AX_B
                IF (units/='1') ERROR STOP 'invalid contrast units'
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

        DO i=1,4
            table%bulk(i)=find_field(table,TRIM(bulk_keys(i)),'1')
            table%ends(i)=find_field(table,TRIM(end_keys(i)),'1')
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

            ALLOCATE(table%numerator(n_solid),table%upper(n_solid))
            IF (table%domain/=DOMAIN_BASAL) ERROR STOP 'missing derived-coordinate basal domain'
            table%bound=find_field(table,'basal_bound','1')

            DO i=1,n_solid
                WRITE(suffix,'(I0)') i
                CALL require_attribute(names,'rho_s_'//TRIM(suffix))
                CALL require_attribute(names,'diam_s_'//TRIM(suffix))
                CALL require_attribute(names,'cp_s_'//TRIM(suffix))
                table%numerator(i)=find_field(table,TRIM(prefix)//'_'//TRIM(suffix),'m s-1')
                table%upper(i)=find_field(table,TRIM(upper_prefix)//'_'//TRIM(suffix),'m s-1')
                j=table%numerator(i)
                k=table%upper(i)
                IF (table%fields(j)%rank/=1 .OR. table%fields(k)%rank/=1) ERROR STOP 'invalid settling field rank'
                IF (.NOT.uses_axis(table,j,AX_T) .OR. .NOT.uses_axis(table,k,AX_T)) ERROR STOP 'invalid settling axis'
                IF (MINVAL(table%fields(j)%values)<=0.0_wp) ERROR STOP 'nonpositive settling speed'
                IF (ANY(table%fields(k)%values<table%fields(j)%values)) ERROR STOP 'invalid upper settling envelope'
                n=SIZE(table%axes(table%ratio_axis)%nodes)
                IF (MINVAL(table%fields(j)%values)/table%speed_max<table%axes(table%ratio_axis)%nodes(1) .OR.          &
                    MAXVAL(table%fields(k)%values)/table%speed_min>table%axes(table%ratio_axis)%nodes(n))              &
                    ERROR STOP 'settling ratio outside axis'
            END DO
        ELSE IF (table%ratio_axis/=0 .OR. table%domain==DOMAIN_BASAL) THEN
            ERROR STOP 'inconsistent derived coordinate layout'
        END IF

        DO i=1,n_solid
            suffix=''
            IF (layout=='per_class') WRITE(suffix,'(A,I0)') '_',i

            DO j=1,4
                table%solid(j,i)=find_field(table,TRIM(solid_keys(j))//TRIM(suffix),'1')
                IF (MINVAL(table%fields(table%solid(j,i))%values)<0.0_wp) ERROR STOP 'invalid solid moment'
            END DO

            DO j=1,2
                table%factors(j,i)=find_field(table,TRIM(factor_keys(j))//TRIM(suffix),'1')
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
    !> @param[in] names Supplied physical attribute names.
    !> @param[in] key Required attribute.
    SUBROUTINE require_attribute(names,key)
        CHARACTER(*), INTENT(IN) :: names(:),key

        IF (.NOT.ANY(names==key)) THEN
            WRITE(*,*) 'Missing compatibility attribute: ',key
            ERROR STOP 'incomplete profile compatibility check'
        END IF

    END SUBROUTINE require_attribute

    !> @brief Resolve one canonical alias and reject ambiguous or missing fields.
    !> @param[in] table Loaded datasets.
    !> @param[in] key Canonical field name.
    !> @param[in] units Expected units.
    !> @return Unique dataset identifier.
    INTEGER FUNCTION find_field(table,key,units) RESULT(field)
        TYPE(profile_table_type), INTENT(IN) :: table
        CHARACTER(*), INTENT(IN) :: key,units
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
    !> @param[in] table Loaded datasets.
    !> @param[in] field Dataset identifier.
    !> @param[in] kind Canonical coordinate identity.
    !> @return True when the field uses the coordinate.
    LOGICAL FUNCTION uses_axis(table,field,kind) RESULT(uses)
        TYPE(profile_table_type), INTENT(IN) :: table
        INTEGER, INTENT(IN) :: field,kind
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
    !> @param[in] nodes Strictly increasing nodes.
    !> @param[in] coordinate Query coordinate.
    !> @param[out] lo Lower interval index.
    !> @param[out] weight Fractional position in the interval.
    !> @param[out] accepted True for a finite coordinate in the inclusive range.
    PURE SUBROUTINE locate_interval(nodes,coordinate,lo,weight,accepted)
        REAL(wp), INTENT(IN) :: nodes(:),coordinate
        INTEGER, INTENT(OUT) :: lo
        REAL(wp), INTENT(OUT) :: weight
        LOGICAL, INTENT(OUT) :: accepted
        INTEGER :: hi,mid

        lo=1
        weight=0.0_wp
        accepted=.FALSE.
        IF (.NOT.ieee_is_finite(coordinate)) RETURN
        hi=SIZE(nodes)
        IF (hi<2) RETURN
        IF (coordinate<nodes(1) .OR. coordinate>nodes(hi)) RETURN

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

    END SUBROUTINE locate_interval

    !> @brief Interpolate a scalar or tensor of up to three dimensions.
    !> @param[in] data Tensor with singleton dimensions beyond its active rank.
    !> @param[in] rank Number of active dimensions.
    !> @param[in] lo Lower index for each dimension.
    !> @param[in] weight Fractional position in each dimension.
    !> @return Multilinearly interpolated value.
    PURE REAL(wp) FUNCTION interpolate_tensor(data,rank,lo,weight) RESULT(value)
        REAL(wp), INTENT(IN) :: data(:,:,:),weight(3)
        INTEGER, INTENT(IN) :: rank,lo(3)
        REAL(wp) :: a(0:1,3)
        INTEGER :: i,j,k,hi(3)

        hi=0
        a(0,:)=1.0_wp
        a(1,:)=0.0_wp
        hi(:rank)=1
        a(0,:rank)=1.0_wp-weight(:rank)
        a(1,:rank)=weight(:rank)
        value=0.0_wp

        DO k=0,hi(3)
            DO j=0,hi(2)
                DO i=0,hi(1)
                    value=value+a(i,1)*a(j,2)*a(k,3)*data(lo(1)+i,lo(2)+j,lo(3)+k)
                END DO
            END DO
        END DO

    END FUNCTION interpolate_tensor

    !> @brief Evaluate a field using prelocated table coordinates.
    !> @param[in] table Initialized table.
    !> @param[in] field Resolved field index.
    !> @param[in] lo Lower interval indices on all independent axes.
    !> @param[in] weight Fractional positions on all independent axes.
    !> @return Interpolated field.
    PURE REAL(wp) FUNCTION field_value(table,field,lo,weight) RESULT(value)
        TYPE(profile_table_type), INTENT(IN) :: table
        INTEGER, INTENT(IN) :: field,lo(MAX_AXES)
        REAL(wp), INTENT(IN) :: weight(MAX_AXES)
        INTEGER :: i,rank,local_lo(3),d
        REAL(wp) :: local_weight(3)

        rank=table%fields(field)%rank
        local_lo=1
        local_weight=0.0_wp

        DO i=1,rank
            d=table%fields(field)%dims(i)
            local_lo(i)=lo(d)
            local_weight(i)=weight(d)
        END DO

        value=interpolate_tensor(table%fields(field)%values,rank,local_lo,local_weight)

    END FUNCTION field_value

    !> @brief Restrict an initial inversion trial to explicit coordinate limits.
    !> @details This modifies only the seed, never a recovered or accepted solution.
    !>          Coupled mixture admissibility is still checked by the direct map.
    !> @param[in] table Initialized profile table.
    !> @param[in,out] w Trial thickness, speed and temperature.
    !> @param[out] speed_ceiling Upper trial speed for a derived-coordinate layout, zero otherwise.
    SUBROUTINE limit_profile_seed(table,w,speed_ceiling)
        TYPE(profile_table_type), INTENT(IN) :: table
        REAL(wp), INTENT(INOUT) :: w(3)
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
    !> @param[in] x Integrated mass fractions, last component residual carrier.
    !> @param[in] rho Vertically constant material densities at this state.
    !> @param[out] bulk Four normalized bulk moments.
    !> @param[out] solid Four normalized moments per non-residual constituent.
    !> @param[out] accepted False for a physically or tabularly inadmissible state.
    !> @param[out] ends Optional bottom/top velocity and temperature factors.
    !> @param[out] factors Optional bottom/top solid volume factors, columns by class.
    !> @param[in] conservative_only Optional; skip advective moments and their consistency checks.
    !> @details Rows 2 and 4 are zero in conservative-only mode. The full evaluator must
    !>          validate all requested advective moments before their use.
    SUBROUTINE evaluate_profile(table,h,speed,temperature,x,rho,bulk,solid,accepted,ends,factors,conservative_only)
        TYPE(profile_table_type), INTENT(IN) :: table
        REAL(wp), INTENT(IN) :: h,speed,temperature,x(:),rho(:)
        REAL(wp), INTENT(OUT) :: bulk(4),solid(:,:)
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp), INTENT(OUT), OPTIONAL :: ends(4),factors(:,:)
        LOGICAL, INTENT(IN), OPTIONAL :: conservative_only
        REAL(wp) :: alpha(SIZE(x)),rho_m,xs,coord(MAX_AXES),weight(MAX_AXES),omega,ratio,upper_ratio
        REAL(wp) :: limit,bound,upper_bound,carrier_moments(4)
        INTEGER :: lo(MAX_AXES),i,j,n,d,stride
        LOGICAL :: ok,only_q

        accepted=.FALSE.
        only_q=.FALSE.
        IF (PRESENT(conservative_only)) only_q=conservative_only
        stride=MERGE(2,1,only_q)
        bulk=1.0_wp
        solid=1.0_wp
        IF (only_q) THEN
            bulk(2:4:2)=0.0_wp
            solid(2:4:2,:)=0.0_wp
        END IF
        IF (PRESENT(ends)) ends=1.0_wp
        IF (PRESENT(factors)) factors=1.0_wp
        IF (.NOT.table%initialized) ERROR STOP 'profile table not initialized'
        n=table%n_solid
        IF (SIZE(x)/=n+1 .OR. SIZE(rho)/=n+1) ERROR STOP 'profile material dimensions'
        IF (SIZE(solid,1)/=4 .OR. SIZE(solid,2)/=n) ERROR STOP 'profile moment dimensions'
        IF (PRESENT(factors)) THEN
            IF (SIZE(factors,1)/=2 .OR. SIZE(factors,2)/=n) ERROR STOP 'profile boundary dimensions'
        END IF

        IF (ANY(.NOT.ieee_is_finite([h,speed,temperature]))) RETURN
        IF (ANY(.NOT.ieee_is_finite(x)) .OR. ANY(.NOT.ieee_is_finite(rho))) RETURN
        IF (h<0.0_wp .OR. speed<0.0_wp .OR. temperature<=0.0_wp) RETURN
        IF (ANY(x<0.0_wp) .OR. ANY(rho<=0.0_wp) .OR. ABS(SUM(x)-1.0_wp)>1.0E-12_wp) RETURN
        IF (table%uniform .OR. h<=table%h_min) THEN
            accepted=.TRUE.
            RETURN
        END IF

        IF (h>table%h_max) RETURN
        IF (table%ratio_axis>0) THEN
            IF (speed<table%speed_min .OR. speed>table%speed_max) RETURN
        END IF

        CALL mean_volume_fractions(x,rho,rho_m,alpha)
        xs=SUM(x(:n))
        coord=0.0_wp
        coord(AX_H)=h
        coord(AX_T)=temperature
        coord(AX_X)=xs
        IF (xs>0.0_wp) coord(AX_B)=1.0_wp-rho(n+1)*SUM(x(:n)/rho(:n))/xs
        lo=1
        weight=0.0_wp

        DO d=1,SIZE(table%axes)
            i=table%axes(d)%kind
            IF (i==AX_RATIO) CYCLE
            IF (xs==0.0_wp .AND. (i==AX_X .OR. i==AX_B)) CYCLE
            CALL locate_interval(table%axes(d)%nodes,coord(i),lo(d),weight(d),ok)
            IF (.NOT.ok) RETURN
        END DO

        IF (.NOT.only_q) THEN
            bulk(2)=field_value(table,table%bulk(2),lo,weight)
            bulk(4)=field_value(table,table%bulk(4),lo,weight)
        END IF
        IF (PRESENT(ends)) THEN
            DO i=1,4
                ends(i)=field_value(table,table%ends(i),lo,weight)
            END DO
        END IF

        limit=0.0_wp
        DO i=1,n
            IF (x(i)==0.0_wp) CYCLE
            IF (table%ratio_axis>0) THEN
                d=table%ratio_axis
                ratio=field_value(table,table%numerator(i),lo,weight)/speed
                upper_ratio=field_value(table,table%upper(i),lo,weight)/speed
                CALL locate_interval(table%axes(d)%nodes,upper_ratio,lo(d),weight(d),ok)
                IF (.NOT.ok) RETURN
                upper_bound=field_value(table,table%bound,lo,weight)
                CALL locate_interval(table%axes(d)%nodes,ratio,lo(d),weight(d),ok)
                IF (.NOT.ok) RETURN
                bound=MAX(upper_bound,field_value(table,table%bound,lo,weight))
                limit=limit+alpha(i)*bound
            END IF

            DO j=1,4,stride
                solid(j,i)=field_value(table,table%solid(j,i),lo,weight)
            END DO

            IF (PRESENT(factors)) THEN
                DO j=1,2
                    factors(j,i)=field_value(table,table%factors(j,i),lo,weight)
                END DO
            END IF
        END DO

        IF (table%domain==DOMAIN_BASAL .AND. limit>table%solid_limit) RETURN
        carrier_moments=bulk-MATMUL(solid,alpha(:n))
        IF (ANY(carrier_moments<-1.0E-12_wp)) RETURN
        IF (x(n+1)==0.0_wp .AND. MAXVAL(ABS(carrier_moments))>1.0E-12_wp) RETURN

        IF (PRESENT(factors)) THEN
            IF (ANY(MATMUL(factors,alpha(:n))>1.0_wp+1.0E-12_wp)) RETURN
        END IF

        omega=thin_layer_weight(h,table%h_min,table%transition_ratio)
        CALL blend_profile_moments(omega,bulk,solid,only_q)
        IF (PRESENT(ends)) ends=blend_boundary_factor(omega,ends)
        IF (PRESENT(factors)) factors=blend_boundary_factor(omega,factors)
        accepted=.TRUE.

    END SUBROUTINE evaluate_profile

END MODULE table_interpolation
