!> @brief Read generated NetCDF reference tables and check ranks, aliases and values.
PROGRAM test_netcdf
    USE parameters_2d, ONLY : wp
    USE netcdf
    USE table_io, ONLY : check_nc,create_table,close_table,put_axis,put_moment
    USE table_moments, ONLY : require_close,valid_thickness_domain
    USE table_generation, ONLY : table_options_type,read_table_options
    USE cerminara_generator, ONLY : generate_cerminara
    IMPLICIT NONE
    INTEGER :: nc,var,rank,dim,n,nh,nr,nt,dims(3),i
    REAL(wp) :: scalar,error
    REAL(wp), ALLOCATABLE :: v(:),m(:,:),basal(:,:),bounds(:,:),ws(:),upper(:),ratios(:)
    REAL(wp) :: cube(2,2,2),expected(2,2,2),speed_min,speed_max
    CHARACTER(128) :: status,provides
    CHARACTER(1024) :: fixture
    CHARACTER(32) :: family
    TYPE(table_options_type) :: options
    INTEGER :: unit

    ! Generate the retained development fixture only inside this test program.
    IF (COMMAND_ARGUMENT_COUNT()/=1) ERROR STOP 'missing internal Cerminara fixture'
    CALL GET_COMMAND_ARGUMENT(1,fixture)
    OPEN(NEWUNIT=unit,FILE=TRIM(fixture),STATUS='OLD',ACTION='READ')
    CALL read_table_options(unit,family,options)
    IF (TRIM(family)/='cerminara') ERROR STOP 'wrong internal profile fixture'
    CALL generate_cerminara(unit,'cerminara.nc',options)
    CLOSE(unit)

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
    CALL check_nc(nf90_get_att(nc,nf90_global,'solid_profile',status))
    IF (TRIM(status)/='exponential') ERROR STOP 'incorrect default Keim solid profile'
    CALL check_nc(nf90_get_att(nc,nf90_global,'sediment_diffusivity',status))
    IF (TRIM(status)/='mean_density_stress_gradient') ERROR STOP 'incorrect Keim sediment diffusivity'
    CALL check_nc(nf90_get_att(nc,nf90_global,'solid_layout',status))
    IF (TRIM(status)/='species_coordinate') ERROR STOP 'unexpected Keim solid layout'
    CALL check_nc(nf90_get_att(nc,nf90_global,'species_coordinate',status))
    IF (TRIM(status)/='settling_ratio') ERROR STOP 'unexpected derived coordinate'
    CALL check_nc(nf90_get_att(nc,nf90_global,'species_coordinate_operation',status))
    IF (TRIM(status)/='divide_by_speed') ERROR STOP 'unexpected coordinate operation'
    CALL check_nc(nf90_get_att(nc,nf90_global,'species_coordinate_numerator',status))
    IF (TRIM(status)/='settling_speed') ERROR STOP 'unexpected coordinate numerator'
    CALL check_nc(nf90_get_att(nc,nf90_global,'species_coordinate_upper_numerator',status))
    IF (TRIM(status)/='settling_speed_upper') ERROR STOP 'unexpected upper numerator'
    CALL check_nc(nf90_inq_dimid(nc,'thickness',dims(1)))
    CALL check_nc(nf90_inq_dimid(nc,'settling_ratio',dims(2)))
    CALL check_nc(nf90_inq_dimid(nc,'temperature',dims(3)))
    CALL check_nc(nf90_inquire_dimension(nc,dims(1),len=nh))
    CALL check_nc(nf90_inquire_dimension(nc,dims(2),len=nr))
    CALL check_nc(nf90_inquire_dimension(nc,dims(3),len=nt))
    ALLOCATE(basal(nh,nr),bounds(nh,nr),ws(nt),upper(nt),ratios(nr))
    ALLOCATE(v(nh))
    CALL check_nc(nf90_inq_varid(nc,'velocity_third',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=1) ERROR STOP 'Keim bulk third moment rank'
    CALL check_nc(nf90_get_var(nc,var,v))
    IF (MINVAL(v)<1.0_wp) ERROR STOP 'invalid Keim bulk third moment'
    DEALLOCATE(v)
    CALL check_nc(nf90_inq_varid(nc,'solid_third',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=2) ERROR STOP 'Keim solid third moment rank'
    CALL check_nc(nf90_get_var(nc,var,basal))
    IF (MINVAL(basal)<=0.0_wp) ERROR STOP 'invalid Keim solid third moment'
    CALL check_nc(nf90_inq_varid(nc,'settling_ratio',var))
    CALL check_nc(nf90_get_var(nc,var,ratios))
    CALL check_nc(nf90_get_att(nc,nf90_global,'speed_min',speed_min))
    CALL check_nc(nf90_get_att(nc,nf90_global,'speed_max',speed_max))
    CALL check_nc(nf90_inq_varid(nc,'solid_bottom',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=2) ERROR STOP 'Keim shared solid moment must have rank two'
    CALL check_nc(nf90_get_var(nc,var,basal))
    IF (MINVAL(basal)<1.0_wp) ERROR STOP 'invalid Keim basal factors'
    CALL check_nc(nf90_inq_varid(nc,'basal_bound',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=2) ERROR STOP 'Keim shared basal envelope must have rank two'
    CALL check_nc(nf90_get_var(nc,var,bounds))
    IF (ANY(basal>bounds) .OR. MINVAL(bounds)<1.0_wp) ERROR STOP 'Keim stored basal envelope'
    CALL check_nc(nf90_inq_varid(nc,'settling_speed_1',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=1) ERROR STOP 'settling speed must have rank one'
    CALL check_nc(nf90_get_att(nc,var,'units',status))
    IF (TRIM(status)/='m s-1') ERROR STOP 'incorrect settling speed units'
    CALL check_nc(nf90_get_var(nc,var,ws))
    CALL check_nc(nf90_inq_varid(nc,'settling_speed_upper_1',var))
    CALL check_nc(nf90_get_var(nc,var,upper))
    IF (ANY(ws<=0.0_wp) .OR. ANY(upper<ws)) ERROR STOP 'invalid settling envelope'
    IF (MINVAL(ws)/speed_max<ratios(1) .OR. MAXVAL(upper)/speed_min>ratios(nr))                                        &
        ERROR STOP 'derived coordinate outside table'
    IF (nf90_inq_varid(nc,'solid_bottom_2',var)/=nf90_enotvar) ERROR STOP 'duplicated species moments'
    CALL check_nc(nf90_get_att(nc,nf90_global,'domain_kind',status))
    IF (TRIM(status)/='local_basal_volume_bound') ERROR STOP 'unexpected Keim domain kind'
    CALL check_nc(nf90_get_att(nc,nf90_global,'max_scaled_midpoint_error',error))
    IF (error>0.002_wp) ERROR STOP 'unexpected Keim midpoint error'
    CALL check_status(nc)
    CALL check_nc(nf90_close(nc))

    ! Preserve independent rank-three writer coverage without a redundant physical tensor.
    CALL create_table('rank3_writer.nc','writer_test','any',nc)
    CALL put_axis(nc,'axis1','1',[0.0_wp,1.0_wp],dims(1))
    CALL put_axis(nc,'axis2','1',[0.0_wp,1.0_wp],dims(2))
    CALL put_axis(nc,'axis3','1',[0.0_wp,1.0_wp],dims(3))
    expected=RESHAPE([(REAL(i,wp),i=1,8)],[2,2,2])
    CALL put_moment(nc,'tensor','test_tensor',expected,dims)
    CALL close_table(nc)
    CALL check_nc(nf90_open('rank3_writer.nc',nf90_nowrite,nc))
    CALL check_nc(nf90_inq_varid(nc,'tensor',var))
    CALL check_nc(nf90_inquire_variable(nc,var,ndims=rank))
    IF (rank/=3) ERROR STOP 'incorrect rank-three writer'
    CALL check_nc(nf90_get_var(nc,var,cube))
    IF (ANY(cube/=expected)) ERROR STOP 'incorrect rank-three data'
    CALL check_nc(nf90_close(nc))
    WRITE(*,*) 'PASS: NetCDF rank-zero to rank-three data round trips and derived coordinates'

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
