!> @file table_io.f90
!> @brief NetCDF writer for independent-rank reference profile fields.
!> @details Writes the versioned volume-moment schema with canonical field aliases.
!> Creates files without overwriting existing output, marks them incomplete
!> until successful sampling, and preserves each field's natural rank and
!> units. Every NetCDF error is fatal.

!> @brief NetCDF writer for independent-rank, shared-moment profile datasets.
!> @details Writes the versioned volume-moment schema with canonical field aliases.
!> Creates files without overwriting existing output, marks them incomplete
!> until successful sampling, and preserves each field's natural rank and
!> units. Every NetCDF error is fatal.
MODULE table_io
    USE parameters_2d, ONLY : wp
    USE netcdf
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: create_table,close_table,put_axis,put_moment,put_metadata,check_nc

    !> @brief Write a moment of arbitrary supported rank or an auxiliary rank-one physical field.
    INTERFACE put_moment
        MODULE PROCEDURE put_scalar,put_rank1,put_rank2,put_rank3
    END INTERFACE

    !> @brief Write a global configuration attribute.
    INTERFACE put_metadata
        MODULE PROCEDURE put_text,put_real,put_integer
    END INTERFACE

CONTAINS

    !> @brief Stop with the NetCDF diagnostic when an operation fails.
    !> @details Accept nf90_noerr; otherwise print the library error string and stop.
    !> All writer operations use this helper rather than ignoring status.
    !> @param[in] status NetCDF return code.
    SUBROUTINE check_nc(status)

        !> NetCDF return code.
        INTEGER, INTENT(IN) :: status

        IF (status/=nf90_noerr) THEN
            WRITE(*,*) TRIM(nf90_strerror(status))
            ERROR STOP 'profile table NetCDF operation failed'
        END IF

    END SUBROUTINE check_nc

    !> @brief Create a new table; incomplete output is never declared validated.
    !> @details Create a new file with nf90_noclobber. Write schema version, family,
    !> carrier, vertically constant material-density assumption and incomplete
    !> status. Exit define mode before returning the open file identifier.
    !> @param[in] path Output file name, which must not already exist.
    !> @param[in] family Offline provenance identifier.
    !> @param[in] carrier Required carrier configuration.
    !> @param[out] nc NetCDF file identifier in data mode.
    SUBROUTINE create_table(path,family,carrier,nc)

        !> Output file name, which must not already exist.
        CHARACTER(*), INTENT(IN) :: path

        !> Offline provenance identifier.
        CHARACTER(*), INTENT(IN) :: family

        !> Required carrier configuration.
        CHARACTER(*), INTENT(IN) :: carrier

        !> NetCDF file identifier in data mode.
        INTEGER, INTENT(OUT) :: nc

        CALL check_nc(nf90_create(path,nf90_noclobber,nc))
        CALL check_nc(nf90_put_att(nc,nf90_global,'schema','imex_vertical_volume_moments'))
        CALL check_nc(nf90_put_att(nc,nf90_global,'schema_version',1))
        CALL check_nc(nf90_put_att(nc,nf90_global,'family',family))
        CALL check_nc(nf90_put_att(nc,nf90_global,'carrier',carrier))
        CALL check_nc(nf90_put_att(nc,nf90_global,'material_density','vertically_constant'))
        CALL check_nc(nf90_put_att(nc,nf90_global,'validation_status','incomplete'))
        CALL check_nc(nf90_enddef(nc))

    END SUBROUTINE create_table

    !> @brief Close a successfully sampled reference table.
    !> @details Set validation_status to reference_sampled and close the handle.
    !> Sampling success is not a proof of full solver validation.
    !> @param[in] nc NetCDF identifier.
    SUBROUTINE close_table(nc)

        !> NetCDF identifier.
        INTEGER, INTENT(IN) :: nc

        CALL put_metadata(nc,'validation_status','reference_sampled')
        CALL check_nc(nf90_close(nc))

    END SUBROUTINE close_table

    !> @brief Write a strictly increasing coordinate and return its dimension identifier.
    !> @details Require at least two finite strictly increasing values. Define the named
    !> dimension and double-precision coordinate variable, attach its units,
    !> exit define mode and store the axis values.
    !> @param[in] nc NetCDF identifier in data mode.
    !> @param[in] name Canonical coordinate name.
    !> @param[in] units Coordinate units.
    !> @param[in] values Coordinate samples.
    !> @param[out] dim NetCDF dimension identifier.
    SUBROUTINE put_axis(nc,name,units,values,dim)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> NetCDF identifier in data mode.
        INTEGER, INTENT(IN) :: nc

        !> Canonical coordinate name.
        CHARACTER(*), INTENT(IN) :: name

        !> Coordinate units.
        CHARACTER(*), INTENT(IN) :: units

        !> Coordinate samples.
        REAL(wp), INTENT(IN) :: values(:)

        !> NetCDF dimension identifier.
        INTEGER, INTENT(OUT) :: dim
        INTEGER :: var,n

        n=SIZE(values)
        IF (n<2 .OR. ANY(.NOT.ieee_is_finite(values))) ERROR STOP 'invalid table axis'
        IF (ANY(values(2:)<=values(:n-1))) ERROR STOP 'nonmonotone table axis'
        CALL check_nc(nf90_redef(nc))
        CALL check_nc(nf90_def_dim(nc,name,n,dim))
        CALL check_nc(nf90_def_var(nc,name,nf90_double,[dim],var))
        CALL check_nc(nf90_put_att(nc,var,'units',units))
        CALL check_nc(nf90_enddef(nc))
        CALL check_nc(nf90_put_var(nc,var,values))

    END SUBROUTINE put_axis

    !> @brief Store one text configuration attribute.
    !> @details Enter define mode, write the named global string attribute and return
    !> to data mode. The supplied NetCDF handle remains open.
    !> @param[in] nc NetCDF identifier in data mode.
    !> @param[in] name Attribute name.
    !> @param[in] value Attribute value.
    SUBROUTINE put_text(nc,name,value)

        !> NetCDF identifier in data mode.
        INTEGER, INTENT(IN) :: nc

        !> Attribute name.
        CHARACTER(*), INTENT(IN) :: name

        !> Attribute value.
        CHARACTER(*), INTENT(IN) :: value

        CALL check_nc(nf90_redef(nc))
        CALL check_nc(nf90_put_att(nc,nf90_global,name,value))
        CALL check_nc(nf90_enddef(nc))

    END SUBROUTINE put_text

    !> @brief Store one real configuration attribute.
    !> @details Write the supplied working-precision real global attribute in define
    !> mode; return to data mode and retain the open handle.
    !> @param[in] nc NetCDF identifier in data mode.
    !> @param[in] name Attribute name.
    !> @param[in] value Attribute value.
    SUBROUTINE put_real(nc,name,value)

        !> NetCDF identifier in data mode.
        INTEGER, INTENT(IN) :: nc

        !> Attribute name.
        CHARACTER(*), INTENT(IN) :: name

        !> Attribute value.
        REAL(wp), INTENT(IN) :: value

        CALL check_nc(nf90_redef(nc))
        CALL check_nc(nf90_put_att(nc,nf90_global,name,value))
        CALL check_nc(nf90_enddef(nc))

    END SUBROUTINE put_real

    !> @brief Store one integer configuration attribute.
    !> @details Write the supplied integer global attribute in define mode; return to
    !> data mode and retain the open handle.
    !> @param[in] nc NetCDF identifier in data mode.
    !> @param[in] name Attribute name.
    !> @param[in] value Attribute value.
    SUBROUTINE put_integer(nc,name,value)

        !> NetCDF identifier in data mode.
        INTEGER, INTENT(IN) :: nc

        !> Attribute name.
        CHARACTER(*), INTENT(IN) :: name

        !> Attribute value.
        INTEGER, INTENT(IN) :: value

        CALL check_nc(nf90_redef(nc))
        CALL check_nc(nf90_put_att(nc,nf90_global,name,value))
        CALL check_nc(nf90_enddef(nc))

    END SUBROUTINE put_integer

    !> @brief Write a rank-0 moment dataset with explicit field aliases.
    !> @details Require finite data and write a double-precision scalar with provides
    !> aliases and dimensionless units. No coordinate dimension is needed.
    !> @param[in] nc NetCDF identifier in data mode.
    !> @param[in] name Unique variable name.
    !> @param[in] provides Space-separated canonical moment keys sharing this dataset.
    !> @param[in] values Dimensionless moment values.
    SUBROUTINE put_scalar(nc,name,provides,values)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> NetCDF identifier in data mode.
        INTEGER, INTENT(IN) :: nc

        !> Unique variable name.
        CHARACTER(*), INTENT(IN) :: name

        !> Space-separated canonical moment keys sharing this dataset.
        CHARACTER(*), INTENT(IN) :: provides

        !> Dimensionless moment values.
        REAL(wp), INTENT(IN) :: values
        INTEGER :: var

        IF (.NOT.ieee_is_finite(values)) ERROR STOP 'nonfinite table data'
        CALL check_nc(nf90_redef(nc))
        CALL check_nc(nf90_def_var(nc,name,nf90_double,varid=var))
        CALL check_nc(nf90_put_att(nc,var,'provides',provides))
        CALL check_nc(nf90_put_att(nc,var,'units','1'))
        CALL check_nc(nf90_enddef(nc))
        CALL check_nc(nf90_put_var(nc,var,values))

    END SUBROUTINE put_scalar

    !> @brief Write a rank-1 field dataset with explicit field aliases.
    !> @details Validate all samples and define a double-precision field on the supplied
    !> axis. Attach the canonical provides aliases and optional units (default
    !> 1), then write the vector in data mode.
    !> @param[in] nc NetCDF identifier in data mode.
    !> @param[in] name Unique variable name.
    !> @param[in] provides Space-separated canonical moment keys sharing this dataset.
    !> @param[in] values Field values (dimensionless by default).
    !> @param[in] dims Ordered coordinate dimension identifiers.
    !> @param[in] units Optional physical units for an auxiliary field.
    SUBROUTINE put_rank1(nc,name,provides,values,dims,units)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> NetCDF identifier in data mode.
        INTEGER, INTENT(IN) :: nc

        !> Unique variable name.
        CHARACTER(*), INTENT(IN) :: name

        !> Space-separated canonical moment keys sharing this dataset.
        CHARACTER(*), INTENT(IN) :: provides

        !> Field values (dimensionless by default).
        REAL(wp), INTENT(IN) :: values(:)

        !> Ordered coordinate dimension identifiers.
        INTEGER, INTENT(IN) :: dims(1)

        !> Optional physical units for an auxiliary field.
        CHARACTER(*), INTENT(IN), OPTIONAL :: units
        INTEGER :: var

        IF (ANY(.NOT.ieee_is_finite(values))) ERROR STOP 'nonfinite table data'
        CALL check_nc(nf90_redef(nc))
        CALL check_nc(nf90_def_var(nc,name,nf90_double,dims,var))
        CALL check_nc(nf90_put_att(nc,var,'provides',provides))
        IF (PRESENT(units)) THEN
            CALL check_nc(nf90_put_att(nc,var,'units',units))
        ELSE
            CALL check_nc(nf90_put_att(nc,var,'units','1'))
        END IF

        CALL check_nc(nf90_enddef(nc))
        CALL check_nc(nf90_put_var(nc,var,values))

    END SUBROUTINE put_rank1

    !> @brief Write a rank-2 dataset with explicit field aliases.
    !> @details Validate finite samples and write the double-precision field on the two
    !> supplied dimensions in Fortran array order. Attach aliases and optional
    !> units, defaulting to dimensionless.
    !> @param[in] nc NetCDF identifier in data mode.
    !> @param[in] name Unique variable name.
    !> @param[in] provides Space-separated canonical moment keys sharing this dataset.
    !> @param[in] values Dimensionless moment values.
    !> @param[in] dims Ordered coordinate dimension identifiers.
    !> @param[in] units Optional physical units (default dimensionless).
    SUBROUTINE put_rank2(nc,name,provides,values,dims,units)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> NetCDF identifier in data mode.
        INTEGER, INTENT(IN) :: nc

        !> Unique variable name.
        CHARACTER(*), INTENT(IN) :: name

        !> Space-separated canonical moment keys sharing this dataset.
        CHARACTER(*), INTENT(IN) :: provides

        !> Dimensionless moment values.
        REAL(wp), INTENT(IN) :: values(:,:)

        !> Ordered coordinate dimension identifiers.
        INTEGER, INTENT(IN) :: dims(2)

        !> Optional physical units (default dimensionless).
        CHARACTER(*), INTENT(IN), OPTIONAL :: units
        INTEGER :: var

        IF (ANY(.NOT.ieee_is_finite(values))) ERROR STOP 'nonfinite table data'
        CALL check_nc(nf90_redef(nc))
        CALL check_nc(nf90_def_var(nc,name,nf90_double,dims,var))
        CALL check_nc(nf90_put_att(nc,var,'provides',provides))
        IF (PRESENT(units)) THEN
            CALL check_nc(nf90_put_att(nc,var,'units',units))
        ELSE
            CALL check_nc(nf90_put_att(nc,var,'units','1'))
        END IF
        CALL check_nc(nf90_enddef(nc))
        CALL check_nc(nf90_put_var(nc,var,values))

    END SUBROUTINE put_rank2

    !> @brief Write a rank-3 moment dataset with explicit field aliases.
    !> @details Validate finite samples, define the double-precision field on the three
    !> supplied dimensions and attach provides aliases and dimensionless units.
    !> Write the tensor without expanding any other field to this rank.
    !> @param[in] nc NetCDF identifier in data mode.
    !> @param[in] name Unique variable name.
    !> @param[in] provides Space-separated canonical moment keys sharing this dataset.
    !> @param[in] values Dimensionless moment values.
    !> @param[in] dims Ordered coordinate dimension identifiers.
    SUBROUTINE put_rank3(nc,name,provides,values,dims)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> NetCDF identifier in data mode.
        INTEGER, INTENT(IN) :: nc

        !> Unique variable name.
        CHARACTER(*), INTENT(IN) :: name

        !> Space-separated canonical moment keys sharing this dataset.
        CHARACTER(*), INTENT(IN) :: provides

        !> Dimensionless moment values.
        REAL(wp), INTENT(IN) :: values(:,:,:)

        !> Ordered coordinate dimension identifiers.
        INTEGER, INTENT(IN) :: dims(3)
        INTEGER :: var

        IF (ANY(.NOT.ieee_is_finite(values))) ERROR STOP 'nonfinite table data'
        CALL check_nc(nf90_redef(nc))
        CALL check_nc(nf90_def_var(nc,name,nf90_double,dims,var))
        CALL check_nc(nf90_put_att(nc,var,'provides',provides))
        CALL check_nc(nf90_put_att(nc,var,'units','1'))
        CALL check_nc(nf90_enddef(nc))
        CALL check_nc(nf90_put_var(nc,var,values))

    END SUBROUTINE put_rank3

END MODULE table_io
