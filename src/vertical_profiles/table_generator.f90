!> @brief Standalone dispatcher for vertical-profile reference table generation.
PROGRAM vertical_profile_generator
    USE table_generation, ONLY : table_options_type,read_table_options,generate_uniform
    USE biagioli_generator, ONLY : generate_biagioli
    USE cerminara_generator, ONLY : generate_cerminara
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

    SELECT CASE (TRIM(family))
    CASE ('uniform')
        CALL generate_uniform(TRIM(output_path),options)
    CASE ('biagioli')
        CALL generate_biagioli(unit,TRIM(output_path),options)
    CASE ('cerminara')
        CALL generate_cerminara(unit,TRIM(output_path),options)
    CASE ('keim')
        CALL generate_keim(unit,TRIM(output_path),options)
    CASE DEFAULT
        ERROR STOP 'unsupported profile family'
    END SELECT

    CLOSE(unit)
    WRITE(*,*) 'Reference table written: ',TRIM(output_path)

END PROGRAM vertical_profile_generator
