!> @brief Read generated NetCDF reference tables and check ranks, aliases and values.
PROGRAM test_netcdf
    USE parameters_2d, ONLY : wp
    USE netcdf
    USE table_io, ONLY : check_nc
    USE table_moments, ONLY : require_close,valid_thickness_domain
    IMPLICIT NONE
    INTEGER :: nc,var,rank,dim,n
    REAL(wp) :: scalar,error
    REAL(wp), ALLOCATABLE :: v(:),m(:,:),cube(:,:,:),bounds(:,:,:)
    CHARACTER(128) :: status,provides

    CALL check_nc(nf90_open('uniform.nc',nf90_nowrite,nc))
    CALL check_nc(nf90_inq_varid(nc,'unit',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=0) ERROR STOP 'uniform data must be scalar'
    CALL check_nc(nf90_get_var(nc,var,scalar))
    CALL require_close(scalar,1.0_wp,1.0E-15_wp)
    CALL check_nc(nf90_get_att(nc,var,'provides',provides))
    IF (INDEX(provides,'solid_ft')==0) ERROR STOP 'missing shared moment alias'
    CALL check_status(nc)
    CALL check_nc(nf90_close(nc))

    CALL check_nc(nf90_open('biagioli.nc',nf90_nowrite,nc))
    CALL check_thickness(nc,0.001_wp,500.0_wp,2.0_wp)
    CALL check_nc(nf90_inq_dimid(nc,'temperature',dim))
    CALL check_nc(nf90_inquire_dimension(nc,dim,len=n))
    ALLOCATE(v(n))
    CALL check_nc(nf90_inq_varid(nc,'thermal_advection',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=1) ERROR STOP 'lava thermal moment must have rank one'
    CALL check_nc(nf90_get_var(nc,var,v))
    IF (MINVAL(v)<=1.0_wp) ERROR STOP 'lava thermal advection correction'
    CALL check_nc(nf90_inq_varid(nc,'velocity_second',var))
    CALL check_nc(nf90_get_var(nc,var,scalar))
    CALL require_close(scalar,1.2_wp,1.0E-15_wp)
    CALL check_status(nc)
    CALL check_nc(nf90_close(nc))
    DEALLOCATE(v)

    CALL check_nc(nf90_open('cerminara.nc',nf90_nowrite,nc))
    CALL check_thickness(nc,0.001_wp,500.0_wp,2.0_wp)
    CALL check_nc(nf90_inq_varid(nc,'solid_first',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=2) ERROR STOP 'Cerminara moment must have rank two'
    ALLOCATE(m(33,5))
    CALL check_nc(nf90_get_var(nc,var,m))
    IF (MINVAL(m)<=0.0_wp) ERROR STOP 'invalid Cerminara moment'
    CALL check_status(nc)
    CALL check_nc(nf90_close(nc))

    CALL check_nc(nf90_open('keim.nc',nf90_nowrite,nc))
    CALL check_thickness(nc,0.6_wp,0.7_wp,1.1_wp)
    CALL check_nc(nf90_inq_varid(nc,'solid_bottom_2',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=3) ERROR STOP 'Keim species moment must have rank three'
    ALLOCATE(cube(5,5,5))
    CALL check_nc(nf90_get_var(nc,var,cube))
    IF (MINVAL(cube)<1.0_wp) ERROR STOP 'invalid Keim basal factors'
    CALL check_nc(nf90_inq_varid(nc,'basal_bound_2',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=3) ERROR STOP 'Keim basal envelope must have rank three'
    ALLOCATE(bounds(5,5,5))
    CALL check_nc(nf90_get_var(nc,var,bounds))
    IF (ANY(cube>bounds) .OR. MINVAL(bounds)<1.0_wp) ERROR STOP 'Keim stored basal envelope'
    CALL check_nc(nf90_get_att(nc,nf90_global,'domain_kind',status))
    IF (TRIM(status)/='local_basal_volume_bound') ERROR STOP 'unexpected Keim domain kind'
    CALL check_nc(nf90_get_att(nc,nf90_global,'max_scaled_midpoint_error',error))
    IF (error>0.01_wp) ERROR STOP 'unexpected Keim midpoint error'
    CALL check_status(nc)
    CALL check_nc(nf90_close(nc))
    WRITE(*,*) 'PASS: NetCDF rank-zero to rank-three data round trips'

CONTAINS

    !> @brief Check common thickness limits and transition metadata.
    !> @param[in] file_id Open NetCDF file.
    !> @param[in] expected_min Expected threshold [m].
    !> @param[in] expected_max Expected maximum thickness [m].
    !> @param[in] expected_ratio Expected full-profile thickness ratio.
    SUBROUTINE check_thickness(file_id,expected_min,expected_max,expected_ratio)
        INTEGER, INTENT(IN) :: file_id
        REAL(wp), INTENT(IN) :: expected_min,expected_max,expected_ratio
        REAL(wp) :: h_min,h_max,ratio

        CALL check_nc(nf90_get_att(file_id,nf90_global,'h_min',h_min))
        CALL check_nc(nf90_get_att(file_id,nf90_global,'h_max',h_max))
        CALL check_nc(nf90_get_att(file_id,nf90_global,'transition_ratio',ratio))
        IF (.NOT.valid_thickness_domain(h_min,h_max,ratio)) ERROR STOP 'invalid thickness metadata'
        CALL require_close(h_min,expected_min,1.0E-14_wp)
        CALL require_close(h_max,expected_max,1.0E-14_wp)
        CALL require_close(ratio,expected_ratio,1.0E-14_wp)

    END SUBROUTINE check_thickness

    !> @brief Check that sampling completed without claiming production certification.
    !> @param[in] file_id Open NetCDF file.
    SUBROUTINE check_status(file_id)
        INTEGER, INTENT(IN) :: file_id

        CALL check_nc(nf90_get_att(file_id,nf90_global,'validation_status',status))
        IF (TRIM(status)/='reference_sampled') ERROR STOP 'unexpected table status'

    END SUBROUTINE check_status

END PROGRAM test_netcdf
