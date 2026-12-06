!> @file table_generator.f90
!> @brief Command-line vertical profile reference generator.
!> @details Reads a configuration namelist and writes a new NetCDF reference table.
!> Dispatches supported uniform, Keim and Biagioli families. Cerminara
!> is retained for internal development only and explicitly rejected
!> by the command-line dispatcher. The generator does not run the solver.

!> @brief Standalone dispatcher for vertical-profile reference table generation.
!> @details Reads a configuration namelist and writes a new NetCDF reference table.
!> Dispatches supported uniform, Keim and Biagioli families. Cerminara
!> is retained for internal development only and explicitly rejected
!> by the command-line dispatcher. The generator does not run the solver.
PROGRAM vertical_profile_generator
    USE table_generation, ONLY : table_options_type,read_table_options,generate_uniform
    USE biagioli_generator, ONLY : generate_biagioli
    USE keim_generator, ONLY : generate_keim
    IMPLICIT NONE

    CHARACTER(32) :: family
    CHARACTER(1024) :: input_path,output_path
    TYPE(table_options_type) :: options
    INTEGER :: unit,ios

    IF (COMMAND_ARGUMENT_COUNT()/=2) ERROR STOP 'usage: vertical_profile_generator CONFIG.nml OUTPUT.nc'
    CALL GET_COMMAND_ARGUMENT(1,input_path)
    CALL GET_COMMAND_ARGUMENT(2,output_path)
    OPEN(NEWUNIT=unit,FILE=TRIM(input_path),STATUS='OLD',ACTION='READ',IOSTAT=ios)
    IF (ios/=0) ERROR STOP 'cannot open generator configuration'
    CALL read_table_options(unit,family,options)

    ! Dispatch only the publicly supported generator families.
    SELECT CASE (TRIM(family))
    CASE ('uniform')
        CALL generate_uniform(TRIM(output_path),options)
    CASE ('biagioli')
        CALL generate_biagioli(unit,TRIM(output_path),options)
    CASE ('cerminara')
        ERROR STOP 'Cerminara profiles are under development and cannot be activated'
    CASE ('keim')
        CALL generate_keim(unit,TRIM(output_path),options)
    CASE DEFAULT
        ERROR STOP 'unsupported profile family'
    END SELECT

    CLOSE(unit)
    WRITE(*,*) 'Reference table written: ',TRIM(output_path)

END PROGRAM vertical_profile_generator
