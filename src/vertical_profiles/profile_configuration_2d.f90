!> @file profile_configuration_2d.f90
!> @brief Canonical layer profile configuration and compatibility gates.
!> @details Reads optional layer profile namelists, owns immutable reference tables,
!> and checks carrier, particle catalog, rheology and thermal compatibility.
!> An absent selection is uniform. Analytic Biagioli uses single-layer
!> pure lava and canonical ground/thermal parameters without a table.
!> Cerminara is under development and cannot be activated.

!> @brief Canonical per-layer profile selection and setup-time physical compatibility.
!> @details Tables are owned once by the configured layer, never copied into cell workspaces.
!>          An empty selection uses the uniform solver; analytic lava owns no reference table.
MODULE profile_configuration_2d
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE parameters_2d, ONLY : wp,n_layers,n_solid,n_add_gas,gas_flag,liquid_flag,lava_flag,sutherland_flag
    USE constitutive_parameters_2d, ONLY : pres,sp_gas_const_a,grav,muRef_Suth,Tref_Suth,S_mu,kin_visc_c,rho_l,sp_heat_l
    USE constitutive_parameters_2d, ONLY : sp_gas_const_g,gas_viscosity_model
    USE solid_transport_parameters_2d, ONLY : rho_s,diam_s,sp_heat_s,maximum_solid_packing
    USE substrate_parameters_2d, ONLY : substrate
    USE thermal_parameters_2d, ONLY : thermal_l1
    USE table_moments, ONLY : valid_thickness_domain
    USE table_interpolation, ONLY : profile_table_type,load_profile_table,profile_table_is_uniform,                    &
        profile_uniform_at_thickness
    USE table_io, ONLY : check_nc
    USE netcdf
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: layer_profiles,read_layer_profiles,write_layer_profiles,has_nonuniform_profiles
    PUBLIC :: profile_configuration_type,validate_layer_profile_rheology

    !> @brief One authoritative profile selection and its owned immutable reference data.
    TYPE :: profile_configuration_type
        !> Input path for tabulated profiles; mutually exclusive with analytic lava.
        CHARACTER(1024) :: file=''
        !> Select the shared analytic Biagioli closure.
        LOGICAL :: analytic_lava=.FALSE.
        !> Uniform threshold for analytic lava [m]; table path owns its own metadata.
        REAL(wp) :: h_min=-1.0_wp
        !> Maximum supported analytic lava depth [m].
        REAL(wp) :: h_max=-1.0_wp
        !> Full activation depth divided by h_min.
        REAL(wp) :: transition_ratio=2.0_wp
        !> Validated table; allocated only for a nonempty file path.
        TYPE(profile_table_type), ALLOCATABLE :: table
    END TYPE profile_configuration_type

    !> Canonical selections for the supported layer slots, read-only outside setup.
    TYPE(profile_configuration_type), PROTECTED, SAVE :: layer_profiles(2)

CONTAINS

    !> @brief Read optional profile groups and validate each selection against canonical physics.
    !> @param[in] unit Open, seekable IMEX formatted input unit.
    !> @details The shared physical flags, material catalog and coefficients must already be validated.
    !>          Rewinds the input unit; malformed, duplicate or incompatible groups are fatal.
    SUBROUTINE read_layer_profiles(unit)

        !> Open, seekable IMEX formatted input unit.
        INTEGER, INTENT(IN) :: unit
        CHARACTER(1024) :: profile_table_file,line
        CHARACTER(16) :: profile_model
        REAL(wp) :: profile_h_min,profile_h_max,profile_transition_ratio
        INTEGER :: counts(3),ios,i,k,last,code,layer
        NAMELIST /vertical_profiles_parameters/ profile_table_file,profile_model,profile_h_min,profile_h_max,          &
            profile_transition_ratio
        NAMELIST /vertical_profiles_parameters_l1/ profile_table_file,profile_model,profile_h_min,profile_h_max,       &
            profile_transition_ratio
        NAMELIST /vertical_profiles_parameters_l2/ profile_table_file,profile_model,profile_h_min,profile_h_max,       &
            profile_transition_ratio

        IF (n_layers<1 .OR. n_layers>SIZE(layer_profiles)) ERROR STOP 'invalid profile layer count'

        DO layer=1,SIZE(layer_profiles)
            layer_profiles(layer)=profile_configuration_type()
        END DO

        ! Distinguish an absent optional group from a malformed or repeated group.
        ! Scan group names before reading to detect duplicates and ambiguous layer scope.
        counts=0
        REWIND(unit)

        DO
            READ(unit,'(A)',IOSTAT=ios) line
            IF (ios<0) EXIT
            IF (ios/=0) ERROR STOP 'unable to scan vertical profile namelists'

            DO i=1,LEN_TRIM(line)
                code=IACHAR(line(i:i))
                IF (code>=IACHAR('a') .AND. code<=IACHAR('z')) line(i:i)=ACHAR(code-32)
                IF (line(i:i)==ACHAR(9)) line(i:i)=' '
            END DO

            line=ADJUSTL(line)
            IF (line(1:1)/='&' .AND. line(1:1)/='$') CYCLE
            last=SCAN(line,' /!,')
            IF (last<=2) CYCLE

            SELECT CASE (line(2:last-1))
            CASE ('VERTICAL_PROFILES_PARAMETERS')
                k=1
            CASE ('VERTICAL_PROFILES_PARAMETERS_L1')
                k=2
            CASE ('VERTICAL_PROFILES_PARAMETERS_L2')
                k=3
            CASE DEFAULT
                CYCLE
            END SELECT

            counts(k)=counts(k)+1
        END DO

        REWIND(unit)
        IF (ANY(counts>1)) ERROR STOP 'duplicate vertical profile namelist'
        IF (n_layers==1 .AND. ANY(counts(2:)/=0)) ERROR STOP 'layer-qualified profiles require N_LAYERS=2'
        IF (n_layers==2 .AND. counts(1)/=0) ERROR STOP 'two layers require layer-qualified profile namelists'

        ! Reset namelist defaults independently for each layer before validation.
        DO layer=1,n_layers
            profile_table_file=''
            profile_model=''
            profile_h_min=-1.0_wp
            profile_h_max=-1.0_wp
            profile_transition_ratio=2.0_wp
            ios=0

            IF (n_layers==1) THEN
                IF (counts(1)==1) READ(unit,NML=vertical_profiles_parameters,IOSTAT=ios)
            ELSE IF (layer==1) THEN
                IF (counts(2)==1) READ(unit,NML=vertical_profiles_parameters_l1,IOSTAT=ios)
            ELSE
                IF (counts(3)==1) READ(unit,NML=vertical_profiles_parameters_l2,IOSTAT=ios)
            END IF

            IF (ios/=0) ERROR STOP 'invalid vertical profile namelist'
            REWIND(unit)
            SELECT CASE (TRIM(profile_model))
            CASE ('')
                IF (profile_h_min/=-1.0_wp .OR. profile_h_max/=-1.0_wp .OR. profile_transition_ratio/=2.0_wp)          &
                    ERROR STOP 'analytic profile limits require profile_model=biagioli'
                layer_profiles(layer)%file=TRIM(profile_table_file)
                IF (LEN_TRIM(profile_table_file)==0) CYCLE
                WRITE(*,*) 'Checking vertical profile table for layer ',layer,': ',TRIM(profile_table_file)
                ALLOCATE(layer_profiles(layer)%table)
                CALL load_configured_profile(TRIM(profile_table_file),layer_profiles(layer)%table)
            CASE ('cerminara')
                ERROR STOP 'Cerminara profiles are under development and cannot be activated'
            CASE ('biagioli')
                IF (LEN_TRIM(profile_table_file)>0) ERROR STOP 'analytic Biagioli cannot select a table file'
                CALL validate_analytic_lava_configuration(profile_h_min,profile_h_max,profile_transition_ratio)
                layer_profiles(layer)%analytic_lava=.TRUE.
                layer_profiles(layer)%h_min=profile_h_min
                layer_profiles(layer)%h_max=profile_h_max
                layer_profiles(layer)%transition_ratio=profile_transition_ratio
            CASE DEFAULT
                ERROR STOP 'unsupported analytic vertical profile model'
            END SELECT
        END DO

    END SUBROUTINE read_layer_profiles

    !> @brief Write table paths or analytic lava parameters in the canonical input spelling.
    !> @details Serialize only nonempty layer selections. Use the unqualified namelist
    !> for one layer and the appropriate L1 or L2 name for two. Analytic lava
    !> writes its model name and depth controls; tables write their path.
    !> @param[in] unit Open formatted configuration output unit.
    SUBROUTINE write_layer_profiles(unit)

        !> Open formatted configuration output unit.
        INTEGER, INTENT(IN) :: unit
        CHARACTER(1024) :: profile_table_file
        CHARACTER(16) :: profile_model
        REAL(wp) :: profile_h_min,profile_h_max,profile_transition_ratio
        INTEGER :: layer
        NAMELIST /vertical_profiles_parameters/ profile_table_file,profile_model,profile_h_min,profile_h_max,          &
            profile_transition_ratio
        NAMELIST /vertical_profiles_parameters_l1/ profile_table_file,profile_model,profile_h_min,profile_h_max,       &
            profile_transition_ratio
        NAMELIST /vertical_profiles_parameters_l2/ profile_table_file,profile_model,profile_h_min,profile_h_max,       &
            profile_transition_ratio

        DO layer=1,n_layers
            profile_table_file=layer_profiles(layer)%file
            profile_model=''
            profile_h_min=layer_profiles(layer)%h_min
            profile_h_max=layer_profiles(layer)%h_max
            profile_transition_ratio=layer_profiles(layer)%transition_ratio
            IF (layer_profiles(layer)%analytic_lava) profile_model='biagioli'
            IF (LEN_TRIM(profile_table_file)==0 .AND. LEN_TRIM(profile_model)==0) CYCLE

            IF (n_layers==1) THEN
                WRITE(unit,NML=vertical_profiles_parameters)
            ELSE IF (layer==1) THEN
                WRITE(unit,NML=vertical_profiles_parameters_l1)
            ELSE
                WRITE(unit,NML=vertical_profiles_parameters_l2)
            END IF
        END DO

    END SUBROUTINE write_layer_profiles

    !> @brief Check whether the validated selection represents nonuniform vertical profiles.
    !> @details An empty profile selection uses the uniform solver without an allocated table.
    !>          Analytic lava remains a distinct closure, even when the local depth is supplied.
    !> @param[in] layer Canonical layer slot.
    !> @param[in] h Optional local thickness for the exact uniform branch of a tabulated profile [m].
    !> @return True for analytic lava or a nonuniform tabulated branch.
    LOGICAL FUNCTION has_nonuniform_profiles(layer,h) RESULT(active)

        !> Canonical layer slot.
        INTEGER, INTENT(IN) :: layer

        !> Optional local thickness for the exact uniform branch of a tabulated profile [m].
        REAL(wp), INTENT(IN), OPTIONAL :: h

        IF (layer<1 .OR. layer>SIZE(layer_profiles)) ERROR STOP 'invalid profile layer index'
        active=layer_profiles(layer)%analytic_lava

        IF (ALLOCATED(layer_profiles(layer)%table)) THEN
            IF (PRESENT(h)) THEN
                active=.NOT.profile_uniform_at_thickness(layer_profiles(layer)%table,h)
            ELSE
                active=.NOT.profile_table_is_uniform(layer_profiles(layer)%table)
            END IF
        END IF

    END FUNCTION has_nonuniform_profiles

    !> @brief Enforce the physical profile and resistance pairing before a simulation starts.
    !> @param[in] layer Canonical layer slot with a configured profile selection.
    !> @param[in] rheology_enabled Whether the configured rheology is enabled.
    !> @param[in] config Canonical rheology configuration for this layer.
    !> @details This setup check does not enable sources or relax their separate validation gates.
    SUBROUTINE validate_layer_profile_rheology(layer,rheology_enabled,config)

        !> Canonical layer slot with a configured profile selection.
        INTEGER, INTENT(IN) :: layer

        !> Whether the configured rheology is enabled.
        LOGICAL, INTENT(IN) :: rheology_enabled

        !> Canonical rheology configuration for this layer.
        TYPE(rheology_config_type), INTENT(IN) :: config
        CHARACTER(128) :: carrier
        REAL(wp) :: cf
        INTEGER :: nc

        IF (.NOT.has_nonuniform_profiles(layer)) RETURN

        ! The material reader already validated the carrier and basal metadata.
        ! Analytic lava has no table; the tabulated path retains its metadata checks.
        IF (layer_profiles(layer)%analytic_lava) THEN
            carrier='lava'
        ELSE
            CALL check_nc(nf90_open(TRIM(layer_profiles(layer)%file),nf90_nowrite,nc))
            CALL check_nc(nf90_get_att(nc,nf90_global,'carrier',carrier))
        END IF

        SELECT CASE (TRIM(carrier))
        CASE ('air','gas_mixture')
            CALL check_nc(nf90_get_att(nc,nf90_global,'cf',cf))
            IF (.NOT.rheology_enabled .OR. config%rheology_model/='quadratic')                                         &
                ERROR STOP 'Keim profiles require active quadratic basal resistance'
            IF (config%stochastic_rheology_flag) ERROR STOP 'Keim profiles require a fixed friction coefficient'
            IF (.NOT.ieee_is_finite(cf) .OR. .NOT.ieee_is_finite(config%friction_factor))                              &
                ERROR STOP 'nonfinite Keim friction coefficient'
            IF (MIN(cf,config%friction_factor)<=0.0_wp) ERROR STOP 'nonpositive Keim friction coefficient'
            IF (ABS(cf-config%friction_factor)>64.0_wp*EPSILON(cf)*MAX(cf,config%friction_factor))                     &
                ERROR STOP 'Keim friction coefficient differs from layer rheology'
        CASE ('gas_uniform_composition')
            ERROR STOP 'Cerminara profiles are under development and cannot be activated'
        CASE ('lava')
            IF (.NOT.rheology_enabled .OR. config%rheology_model/='lava' .OR. config%tau0/=0.0_wp)                     &
                ERROR STOP 'Biagioli profiles require active viscous lava rheology with zero yield stress'
            IF (.NOT.ieee_is_finite(config%nu_ref) .OR. config%nu_ref<=0.0_wp)                                         &
                ERROR STOP 'Biagioli profiles require positive reference viscosity'
        CASE DEFAULT
            ERROR STOP 'unsupported profile rheology pairing'
        END SELECT

        IF (.NOT.layer_profiles(layer)%analytic_lava) CALL check_nc(nf90_close(nc))

    END SUBROUTINE validate_layer_profile_rheology

    !> @brief Check analytic lava setup without copying canonical thermal properties.
    !> @details Require single-layer pure lava, no solids/additional gases and a valid
    !> thin-layer transition domain. Check positive finite density, heat capacity,
    !> conductivities and ground temperature, with both thermal ratios at least
    !> one. Reuse the canonical thermal and substrate configuration.
    !> @param[in] h_min Uniform activation threshold [m].
    !> @param[in] h_max Maximum validated lava depth [m].
    !> @param[in] transition_ratio Full activation depth divided by h_min.
    SUBROUTINE validate_analytic_lava_configuration(h_min,h_max,transition_ratio)

        !> Uniform activation threshold [m].
        REAL(wp), INTENT(IN) :: h_min

        !> Maximum validated lava depth [m].
        REAL(wp), INTENT(IN) :: h_max

        !> Full activation depth divided by h_min.
        REAL(wp), INTENT(IN) :: transition_ratio

        IF (n_layers/=1 .OR. .NOT.lava_flag .OR. gas_flag .OR. liquid_flag .OR. n_solid/=0 .OR. n_add_gas/=0)          &
            ERROR STOP 'analytic Biagioli requires single-layer pure lava'
        IF (.NOT.valid_thickness_domain(h_min,h_max,transition_ratio)) ERROR STOP 'invalid analytic profile domain'
        IF (ANY(.NOT.ieee_is_finite([rho_l,sp_heat_l,thermal_l1%thermal_conductivity,thermal_l1%enne,                  &
            thermal_l1%emme,substrate%T_ground,substrate%thermal_conductivity])))                                      &
            ERROR STOP 'nonfinite analytic lava thermal properties'
        IF (MIN(rho_l,sp_heat_l,thermal_l1%thermal_conductivity,substrate%T_ground,                                    &
            substrate%thermal_conductivity)<=0.0_wp) ERROR STOP 'invalid analytic lava thermal properties'
        IF (MIN(thermal_l1%enne,thermal_l1%emme)<1.0_wp) ERROR STOP 'invalid analytic lava thermal thickness ratios'

    END SUBROUTINE validate_analytic_lava_configuration

    !> @brief Map existing physical settings to the supported table metadata contract.
    !> @param[in] path Reference file selected by the user.
    !> @param[out] table Loaded, validated table owning the immutable moment data.
    !> @details No family equations are evaluated here. Closure-specific parameters remain in the table;
    !>          only properties already owned by the solver are compared against it.
    SUBROUTINE load_configured_profile(path,table)

        !> Reference file selected by the user.
        CHARACTER(*), INTENT(IN) :: path

        !> Loaded, validated table owning the immutable moment data.
        TYPE(profile_table_type), INTENT(OUT) :: table
        CHARACTER(128) :: family,carrier,basal,domain
        CHARACTER(32) :: names(7+3*n_solid)
        CHARACTER(16) :: suffix
        REAL(wp) :: values(7+3*n_solid),solid_limit
        INTEGER :: nc,k,i

        IF (COUNT([gas_flag,liquid_flag,lava_flag])/=1) ERROR STOP 'invalid carrier phase for vertical profiles'
        IF (n_solid<0) ERROR STOP 'invalid profile particle count'

        ! Inspect the compatibility metadata before loading the moment datasets.
        CALL check_nc(nf90_open(path,nf90_nowrite,nc))
        CALL check_nc(nf90_get_att(nc,nf90_global,'family',family))
        CALL check_nc(nf90_get_att(nc,nf90_global,'carrier',carrier))

        IF (TRIM(family)=='cerminara') THEN
            CALL check_nc(nf90_close(nc))
            ERROR STOP 'Cerminara profiles are under development and cannot be activated'
        END IF

        CALL check_nc(nf90_get_att(nc,nf90_global,'domain_kind',domain))
        k=0
        basal=''

        SELECT CASE (TRIM(carrier))
        CASE ('any')
            IF (domain/='composition_simplex') ERROR STOP 'invalid uniform profile domain'
        CASE ('air','gas_mixture')
            IF (.NOT.gas_flag) ERROR STOP 'air profile requires GAS_FLAG'
            IF (carrier=='air' .AND. n_add_gas/=0) ERROR STOP 'air profile does not support additional gases'
            IF (carrier=='gas_mixture' .AND. (n_add_gas<1 .OR. n_add_gas>2))                                           &
                ERROR STOP 'incompatible settling gas count'
            IF (domain/='local_basal_volume_bound') ERROR STOP 'invalid air profile domain'
            IF (n_solid<1) ERROR STOP 'air profile requires a particle catalog'
            basal='fixed rough bed'
            names(:4)=[CHARACTER(32) :: 'pressure','air_gas_constant','gravity','sutherland_flag']
            values(:4)=[pres,sp_gas_const_a,grav,REAL(MERGE(1,0,sutherland_flag),wp)]
            k=4

            IF (sutherland_flag) THEN
                names(5:7)=[CHARACTER(32) :: 'muRef_Suth','Tref_Suth','S_mu']
                values(5:7)=[muRef_Suth,Tref_Suth,S_mu]
                k=7
            ELSE
                names(5)='kin_visc_c'
                values(5)=kin_visc_c
                k=5
            END IF

            IF (.NOT.ALLOCATED(rho_s) .OR. .NOT.ALLOCATED(diam_s) .OR. .NOT.ALLOCATED(sp_heat_s))                      &
                ERROR STOP 'missing canonical particle catalog'
            IF (SIZE(rho_s)/=n_solid .OR. SIZE(diam_s)/=n_solid .OR. SIZE(sp_heat_s)/=n_solid)                         &
                ERROR STOP 'invalid canonical particle catalog'

            ! Match each particle class against the canonical solver catalog.
            DO i=1,n_solid
                WRITE(suffix,'(I0)') i
                names(k+1:k+3)=[CHARACTER(32) :: 'rho_s_'//TRIM(suffix),'diam_s_'//TRIM(suffix),                       &
                    'cp_s_'//TRIM(suffix)]
                values(k+1:k+3)=[rho_s(i),diam_s(i),sp_heat_s(i)]
                k=k+3
            END DO

        CASE ('gas_uniform_composition')
            IF (.NOT.gas_flag) ERROR STOP 'gas profile requires GAS_FLAG'
            IF (domain/='rectangular_reduced') ERROR STOP 'invalid gas profile domain'
            IF (n_solid<1) ERROR STOP 'gas profile requires a particle catalog'
            basal='prescribed no-slip velocity shape'
        CASE ('lava')
            IF (.NOT.lava_flag) ERROR STOP 'lava profile requires LAVA_FLAG'
            IF (domain/='composition_simplex') ERROR STOP 'invalid lava profile domain'
            basal='stationary thermal interface with ground'

            IF (substrate%T_ground>0.0_wp) THEN
                k=1
                names(1)='soil_temperature'
                values(1)=substrate%T_ground
            END IF

        CASE DEFAULT
            ERROR STOP 'unsupported profile carrier requirement'
        END SELECT

        IF (carrier=='air' .OR. carrier=='gas_mixture' .OR. carrier=='gas_uniform_composition') THEN
            CALL check_nc(nf90_get_att(nc,nf90_global,'max_solid_volume_fraction',solid_limit))
            IF (solid_limit>maximum_solid_packing) ERROR STOP 'profile solid limit exceeds canonical packing limit'
        END IF

        CALL check_nc(nf90_close(nc))
        IF (carrier=='gas_mixture') THEN
            IF (.NOT.ALLOCATED(sp_gas_const_g)) ERROR STOP 'missing canonical gas catalog'
            IF (SIZE(sp_gas_const_g)/=n_add_gas) ERROR STOP 'invalid canonical gas catalog'
            IF (sutherland_flag) THEN
                IF (.NOT.ALLOCATED(gas_viscosity_model)) ERROR STOP 'missing gas viscosity catalog'
                CALL load_profile_table(path,table,TRIM(carrier),TRIM(basal),n_solid,names(:k),values(:k),             &
                    sp_gas_const_g,gas_viscosity_model)
            ELSE
                CALL load_profile_table(path,table,TRIM(carrier),TRIM(basal),n_solid,names(:k),values(:k),             &
                    sp_gas_const_g)
            END IF
        ELSE
            CALL load_profile_table(path,table,TRIM(carrier),TRIM(basal),n_solid,names(:k),values(:k))
        END IF

    END SUBROUTINE load_configured_profile

END MODULE profile_configuration_2d
