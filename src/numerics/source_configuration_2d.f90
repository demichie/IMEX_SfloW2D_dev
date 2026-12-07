!> @file source_configuration_2d.f90
!> @brief Construction of the configured Lie source schedule.
!> @details Maps enabled physical laws to catalogue identities, methods, group IDs and
!> scope before handing the ordered descriptors to the validating registry.

!********************************************************************************
!> \brief Translate physical model settings into ordered Lie source groups.
!> \details After source_input_2d has read input options, this module determines
!>          which physical processes are enabled for each configured layer. It maps
!>          rheology, cooling, pore-pressure, injection, curvature and environmental
!>          mass-exchange settings to canonical source_catalog_2d names. For two-layer
!>          runs it also collects pair-wide settling, elutriation and interlayer drag.
!>
!>          Each active source is assigned the configured GROUP and METHOD, or the
!>          catalogue default method. Newton groups obtain the union of their structural
!>          equation footprints. The resulting ordered candidates are passed to
!>          source_registry_2d for validation and ownership, then used by the Lie
!>          executor during timestepping. This module only prepares metadata: physical
!>          rates, wet/dry eligibility, donor inventories and packing limiters are
!>          evaluated later in the cell-local source kernels.
!********************************************************************************
MODULE source_configuration_2d
    USE source_catalog_2d
    USE source_registry_2d, ONLY : source_registry_type, source_group_type, SOURCE_SCOPE_L1, SOURCE_SCOPE_L2,      &
        SOURCE_SCOPE_INTERLAYER
    USE source_input_2d
    USE parameters_2d, ONLY : wp, n_eqns, rheology_flag,                                                               &
            curvature_term_flag, bottom_radial_source_flag,                                        &
            bottom_fissural_source_flag, radial_source_flag,                                                           &
            liquid_flag, gas_flag, lava_flag,                                                &
            idx_pore
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE thermal_parameters_2d, ONLY : thermal_config_type
    USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE interlayer_mass_exchange_parameters_2d, ONLY : interlayer_mass_exchange
    USE interlayer_momentum_exchange_2d, ONLY : interlayer_momentum_exchange
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: initialize_configured_sources
CONTAINS
    !> Identify active physical sources exactly once for both input syntaxes.
    !> Thermal activation is determined by the physical cooling flag.
    !> @brief Collect enabled physical source identities for one configured layer.
    !> @details Converts activation flags and selected constitutive models into a list
    !>          of catalogue names. This is a setup-time selection, not a test of the
    !>          local wetness or instantaneous rate. It also validates the global carrier
    !>          phase combination and the availability of lava deposition.
    !>          The caller subsequently assigns methods and groups to these names.
    !> @param[in] rheology Layer rheology configuration.
    !> @param[in] mass_config Layer mass exchange configuration.
    !> @param[in] include_thermal Include thermal sources.
    !> @param[in] include_pore Include pore pressure sources.
    !> @param[out] active_names Active source names.
    !> @param[out] error Validation or error message.
    SUBROUTINE collect_active_source_names(rheology,mass_config,include_thermal,include_pore,active_names,error)

        !> Layer rheology configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Layer mass exchange configuration.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

        !> Include thermal sources.
        LOGICAL, INTENT(IN) :: include_thermal

        !> Include pore pressure sources.
        LOGICAL, INTENT(IN) :: include_pore

        !> Active source names.
        CHARACTER(LEN=64), ALLOCATABLE, INTENT(OUT) :: active_names(:)

        !> Validation or error message.
        CHARACTER(*), INTENT(OUT) :: error

        !> Canonical source name for the configured rheology.
        CHARACTER(LEN=64) :: rheology_name
        ALLOCATE(active_names(0))
        error=''
        ! Exactly one continuous carrier may be active in the source registry.
        IF (gas_flag .AND. liquid_flag) THEN
        error='GAS_FLAG and LIQUID_FLAG are mutually exclusive'; RETURN

        END IF

        IF (lava_flag .AND. (gas_flag .OR. liquid_flag)) THEN
        error='LAVA_FLAG requires GAS_FLAG=F and LIQUID_FLAG=F'; RETURN

        END IF

        IF (.NOT.(lava_flag .OR. gas_flag .OR. liquid_flag)) THEN
        error='At least one physical phase flag must be true'; RETURN

        END IF

        IF (rheology_flag) THEN
            rheology_name=canonical_rheology_source_name(rheology%rheology_model)
            IF (LEN_TRIM(rheology_name)>0) &
                active_names=[CHARACTER(LEN=64) :: active_names,rheology_name]
            IF (LEN_TRIM(rheology_name)==0 .AND. TRIM(rheology%rheology_model)/='none') THEN
                error='unsupported configured rheology'
                RETURN
            END IF
        END IF

        IF (include_thermal) active_names=[CHARACTER(LEN=64) :: active_names,                                          &
            'thermal_cooling']
        IF (include_pore) active_names=[CHARACTER(LEN=64) :: active_names,'pore_pressure_dissipation']
        IF (curvature_term_flag) active_names=[CHARACTER(LEN=64) :: active_names,'geometry_curvature']
        IF (bottom_radial_source_flag) active_names=[CHARACTER(LEN=64) :: active_names,'bottom_circular_injection']
        IF (bottom_fissural_source_flag) active_names=[CHARACTER(LEN=64) :: active_names,'bottom_fissural_injection']
        IF (radial_source_flag) active_names=[CHARACTER(LEN=64) :: active_names,'radial_injection']
        ! Lateral boundary injection is a spatial boundary condition, not a Lie cell source.
        IF (mass_config%erosion%coefficient>0.0_wp) THEN
                active_names=[CHARACTER(LEN=64) :: active_names,'mass_exchange_erosion']

        END IF

        IF (mass_config%lava_deposition%flag) THEN

        IF (.NOT.lava_flag) THEN
            error='Lava deposition requires LAVA_FLAG=T'; RETURN

        END IF

        active_names=[CHARACTER(LEN=64) :: active_names,'mass_exchange_lava_deposition']

        END IF

        IF (mass_config%deposition%settling_flag) THEN
        active_names=[CHARACTER(LEN=64) :: active_names,'mass_exchange_deposition']

        END IF

        IF (liquid_flag) active_names=[CHARACTER(LEN=64) :: active_names,'mass_exchange_carrier_liquid_loss']
        IF (mass_config%entrainment%flag) &
            active_names=[CHARACTER(LEN=64) :: active_names,'mass_exchange_entrainment']
        IF (gas_flag .AND. mass_config%vaporization%liquid_vaporization_flag) &
            active_names=[CHARACTER(LEN=64) :: active_names,'mass_exchange_vaporization']
        error=''
    END SUBROUTINE collect_active_source_names

    !> @brief Create one ordered Lie registry from layer-specific physical configuration.
    !> @details Reads the already selected layer configurations and prepares a group-zero
    !>          explicit entry plus the enabled, numbered source groups. Configured methods
    !>          are checked against each catalogue descriptor, and explicit groups cover
    !>          all conservative equations while Newton groups collect their structural
    !>          equation sets. Analytic sources remain exclusive in their group.
    !>          Optional L2 arguments must be provided together; paired mass transfer and
    !>          interlayer drag receive separate INTERLAYER-scope groups when enabled.
    !>          Groups are ordered by ID and scope before registry%initialize validates
    !>          and owns the resulting schedule. No physical rates are evaluated here.
    !> @param[in,out] registry Destination for validated source groups.
    !> @param[out] error Empty on success, otherwise configuration diagnostic.
    !> @param[in] rheology Selected L1 rheology.
    !> @param[in] thermal Selected L1 thermal configuration.
    !> @param[in] pore_pressure Selected L1 Darcy configuration.
    !> @param[in] mass_config Selected L1 mass-exchange configuration.
    !> @param[in] rheology_l2 Optional L2 rheology.
    !> @param[in] thermal_l2 Optional L2 thermal configuration.
    !> @param[in] pore_pressure_l2 Optional L2 Darcy configuration.
    !> @param[in] mass_config_l2 Optional L2 mass-exchange configuration.
    SUBROUTINE initialize_configured_sources(registry,error,rheology,thermal,pore_pressure,mass_config, &
        rheology_l2,thermal_l2,pore_pressure_l2,mass_config_l2)

        !> Destination for validated source groups.
        TYPE(source_registry_type), INTENT(INOUT) :: registry

        !> Empty on success, otherwise configuration diagnostic.
        CHARACTER(*), INTENT(OUT) :: error

        !> Selected L1 rheology.
        TYPE(rheology_config_type), INTENT(IN), TARGET :: rheology

        !> Selected L1 thermal configuration.
        TYPE(thermal_config_type), INTENT(IN), TARGET :: thermal

        !> Selected L1 Darcy configuration.
        TYPE(pore_pressure_config_type), INTENT(IN), TARGET :: pore_pressure

        !> Selected L1 mass-exchange configuration.
        TYPE(mass_exchange_config_type), INTENT(IN), TARGET :: mass_config

        !> Optional L2 rheology.
        TYPE(rheology_config_type), INTENT(IN), OPTIONAL, TARGET :: rheology_l2

        !> Optional L2 thermal configuration.
        TYPE(thermal_config_type), INTENT(IN), OPTIONAL, TARGET :: thermal_l2

        !> Optional L2 Darcy configuration.
        TYPE(pore_pressure_config_type), INTENT(IN), OPTIONAL, TARGET :: pore_pressure_l2

        !> Optional L2 mass-exchange configuration.
        TYPE(mass_exchange_config_type), INTENT(IN), OPTIONAL, TARGET :: mass_config_l2

        !> Pointer to the immutable rheology configuration for the current layer.
        TYPE(rheology_config_type), POINTER :: selected_rheology

        !> Pointer to the immutable thermal configuration for the current layer.
        TYPE(thermal_config_type), POINTER :: selected_thermal

        !> Pointer to the immutable pore-pressure configuration for the current layer.
        TYPE(pore_pressure_config_type), POINTER :: selected_pore

        !> Pointer to the immutable mass-exchange configuration for the current layer.
        TYPE(mass_exchange_config_type), POINTER :: selected_mass

        !> Source groups assembled before registry validation.
        TYPE(source_group_type), ALLOCATABLE :: groups(:)

        !> Source group record used to append a newly configured group.
        TYPE(source_group_type) :: g

        !> Temporary group record used to reorder the schedule.
        TYPE(source_group_type) :: tmp

        !> Catalog descriptor of the current physical source.
        TYPE(source_term_type) :: term

        !> Active source names for the current layer.
        CHARACTER(LEN=64), ALLOCATABLE :: names(:)

        !> Requested method text prior to resolving the supported treatment.
        CHARACTER(LEN=16) :: requested_method

        !> Source or group traversal index.
        INTEGER :: i

        !> Group search, equation traversal or sorting index.
        INTEGER :: j

        !> Index of the source group matched or appended in the schedule.
        INTEGER :: k

        !> Public group identifier requested for the current source.
        INTEGER :: id

        !> Resolved numerical treatment identifier.
        INTEGER :: method

        !> Conservative pore-pressure equation index, or zero when disabled.
        INTEGER :: pore

        !> Implied-DO index used to construct the explicit equation footprint.
        INTEGER :: n

        !> One conservative equation affected by the current Newton source.
        INTEGER :: affected_idx

        !> Mobile layer index.
        INTEGER :: layer

        !> Last mobile layer included in the configured schedule.
        INTEGER :: last_layer

        !> Structural Newton equation footprint of the current source.
        INTEGER, ALLOCATABLE :: affected(:)
        ! A failed reconfiguration must never leave a previous registry active.
        CALL registry%finalize()
        last_layer=1
        IF (PRESENT(rheology_l2) .OR. PRESENT(thermal_l2) .OR. &
            PRESENT(pore_pressure_l2) .OR. PRESENT(mass_config_l2)) THEN
            IF (.NOT.(PRESENT(rheology_l2) .AND. PRESENT(thermal_l2) .AND. &
                PRESENT(pore_pressure_l2) .AND. PRESENT(mass_config_l2))) THEN
                error='incomplete L2 source configuration'
                RETURN
            END IF
            last_layer=2
            ! Excess pore pressure belongs only to the dense basal layer.
            IF (pore_pressure_l2%pore_pressure_flag) THEN
                error='dilute L2 cannot enable excess pore pressure'
                RETURN
            END IF
        END IF
        ALLOCATE(groups(0))
        ! Collect each layer's active laws from its canonical configuration.
        DO layer=SOURCE_SCOPE_L1,last_layer
            IF (layer==SOURCE_SCOPE_L1) THEN
                selected_rheology=>rheology
                selected_thermal=>thermal
                selected_pore=>pore_pressure
                selected_mass=>mass_config
            ELSE
                selected_rheology=>rheology_l2
                selected_thermal=>thermal_l2
                selected_pore=>pore_pressure_l2
                selected_mass=>mass_config_l2
            END IF
            CALL collect_active_source_names(selected_rheology,selected_mass, &
                selected_thermal%thermal_cooling_flag,selected_pore%pore_pressure_flag,names,error)
            IF (LEN_TRIM(error)>0) RETURN
            IF (selected_thermal%basal_conduction_flag)                                                                &
                names=[CHARACTER(LEN=64) :: names,'thermal_basal_conduction']

            g%id=0
            g%scope=layer
            g%method=SOURCE_METHOD_EXPLICIT
            g%source_names=[CHARACTER(LEN=64)::]
            g%equation_ids=[(n,n=1,n_eqns)]
            groups=[groups,g]

            ! Resolve requested or default methods and group membership for each law.
            DO i=1,SIZE(names)
                term=source_term_descriptor_by_name(names(i))
                method=term%default_method
                id=0
                requested_method=''
                IF (rheology_source_id(names(i))>RHEOLOGY_ID_NONE) THEN
                    requested_method=selected_rheology%rheology_method
                    id=selected_rheology%rheology_group
                ELSE
                    SELECT CASE(TRIM(names(i)))
                    CASE('thermal_cooling')
                        requested_method=selected_thermal%thermal_method
                        id=selected_thermal%thermal_group
                    CASE('thermal_basal_conduction')
                        requested_method=selected_thermal%basal_conduction_method
                        id=selected_thermal%basal_conduction_group
                    CASE('pore_pressure_dissipation')
                        requested_method=selected_pore%pore_pressure_method
                        id=selected_pore%pore_pressure_group
                    CASE('bottom_circular_injection')
                        requested_method=bottom_circular_method
                        id=bottom_circular_group
                    CASE('bottom_fissural_injection')
                        requested_method=bottom_fissural_method
                        id=bottom_fissural_group
                    CASE('radial_injection')
                        requested_method=radial_injection_method
                        id=radial_injection_group
                    CASE('geometry_curvature')
                        requested_method=geometry_curvature_method
                        id=geometry_curvature_group
                    CASE('mass_exchange_lava_deposition','mass_exchange_erosion',                                 &
                            'mass_exchange_deposition','mass_exchange_carrier_liquid_loss',                       &
                            'mass_exchange_entrainment','mass_exchange_vaporization')
                        requested_method=selected_mass%method
                        id=selected_mass%group
                    END SELECT
                END IF

        SELECT CASE(TRIM(requested_method))
        CASE('')
            CONTINUE
        CASE('EXPLICIT')
            method=SOURCE_METHOD_EXPLICIT
        CASE('NEWTON')
            method=SOURCE_METHOD_NEWTON
        CASE('ANALYTIC')
            method=SOURCE_METHOD_ANALYTIC
        CASE DEFAULT
            error='invalid METHOD'; RETURN

        END SELECT

        IF ((lava_flag .AND. .NOT.term%allows_lava) .OR.                                                               &
                (gas_flag .AND. .NOT.term%allows_gas) .OR.                                                             &
                (liquid_flag .AND. .NOT.term%allows_liquid)) THEN
            error=TRIM(term%name)//': source incompatible with phase configuration'; RETURN

        END IF

        IF (id<0 .OR. (id==0 .AND. method/=SOURCE_METHOD_EXPLICIT)) THEN
            error='GROUP 0 requires EXPLICIT'; RETURN

        END IF

        SELECT CASE(method)
        CASE(SOURCE_METHOD_EXPLICIT)
            IF (.NOT.term%has_explicit) THEN
                error='unsupported EXPLICIT method'; RETURN

            END IF
        CASE(SOURCE_METHOD_NEWTON)
            IF (.NOT.term%has_newton) THEN
                error='unsupported NEWTON method'; RETURN

            END IF
        CASE(SOURCE_METHOD_ANALYTIC)
            IF (.NOT.term%has_analytic) THEN
                error='unsupported ANALYTIC method'; RETURN

            END IF

        END SELECT

        k=0

        ! Locate an existing group by its ID and scope before extending it.
        DO j=1,SIZE(groups)
            IF (groups(j)%id==id .AND. groups(j)%scope==layer) k=j

        END DO

        IF (k==0) THEN
            g%id=id
            g%scope=layer
            g%method=method
            g%source_names=[CHARACTER(LEN=64)::]
            g%equation_ids=[INTEGER::]
            IF (method==SOURCE_METHOD_EXPLICIT) g%equation_ids=[(n,n=1,n_eqns)]
            groups=[groups,g]
            k=SIZE(groups)

        END IF

        IF (groups(k)%method/=method) THEN
            error='GROUP cannot mix METHOD'; RETURN

        END IF

        IF (method==SOURCE_METHOD_ANALYTIC .AND. SIZE(groups(k)%source_names)>0) THEN
            error='ANALYTIC group must be exclusive'; RETURN

        END IF

        groups(k)%source_names=[CHARACTER(LEN=64)::groups(k)%source_names,names(i)]

        IF (method==SOURCE_METHOD_NEWTON) THEN
            affected=source_newton_affected_equations(names(i))

            IF (SIZE(affected)==0) THEN
                error='Newton source has no structurally affected equations'; RETURN

            END IF

            ! Build the unique union of structurally coupled Newton equations.
            DO j=1,SIZE(affected)
                affected_idx=affected(j)
                IF (.NOT.ANY(groups(k)%equation_ids==affected_idx))                                                    &
                    groups(k)%equation_ids=[groups(k)%equation_ids,affected_idx]

            END DO

        END IF

            END DO
            ! Each layer must provide the local deposition source for vaporization.
            IF (ANY(names=='mass_exchange_vaporization') .AND. &
                .NOT.ANY(names=='mass_exchange_deposition')) THEN
                error='vaporization requires deposition in the same mass-exchange group'
                RETURN
            END IF
        END DO
        ! One shared mass-transfer group owns both directions and their carrier
        ! budget; distinct physical laws never become separate Lie transactions.
        IF (last_layer==2 .AND. (interlayer_mass_exchange%settling_flag .OR. &
            interlayer_mass_exchange%elutriation_flag)) THEN
            IF (interlayer_mass_exchange%method/='EXPLICIT' .OR. interlayer_mass_exchange%group<0) THEN
                error='interlayer mass exchange requires an EXPLICIT Lie group'
                RETURN
            END IF
            g%id=interlayer_mass_exchange%group
            g%scope=SOURCE_SCOPE_INTERLAYER
            g%method=SOURCE_METHOD_EXPLICIT
            g%source_names=[CHARACTER(LEN=64)::'interlayer_mass_exchange']
            g%equation_ids=[(n,n=1,n_eqns)]
            groups=[groups,g]
        END IF

        ! Drag is an independent, exclusive analytic Lie group. Distinct
        ! source-group IDs preserve the configured ordering of mass and drag.
        IF (last_layer==2 .AND. interlayer_momentum_exchange%chezy_drag_coeff>0.0_wp) THEN
            IF (interlayer_momentum_exchange%model/='CHEZY' .OR. &
                interlayer_momentum_exchange%method/='ANALYTIC' .OR. &
                interlayer_momentum_exchange%group<=0) THEN
                error='interlayer Chezy drag requires a positive ANALYTIC group'
                RETURN
            END IF
            IF ((interlayer_mass_exchange%settling_flag .OR. interlayer_mass_exchange%elutriation_flag) .AND. &
                interlayer_momentum_exchange%group==interlayer_mass_exchange%group) THEN
                error='mass exchange and drag require distinct Lie groups'
                RETURN
            END IF
            g%id=interlayer_momentum_exchange%group
            g%scope=SOURCE_SCOPE_INTERLAYER
            g%method=SOURCE_METHOD_ANALYTIC
            g%source_names=[CHARACTER(LEN=64)::'interlayer_drag']
            g%equation_ids=[INTEGER::]
            groups=[groups,g]
        END IF

        ! Sort the setup-only descriptors by Lie ID, then scope for equal IDs.
        DO i=1,SIZE(groups)

        DO j=i+1,SIZE(groups)

            IF (groups(j)%id<groups(i)%id .OR. &
                (groups(j)%id==groups(i)%id .AND. groups(j)%scope<groups(i)%scope)) THEN
                tmp=groups(j); groups(j)=groups(i); groups(i)=tmp

            END IF

        END DO

        END DO

        pore=0
        IF (pore_pressure%pore_pressure_flag) pore=idx_pore
        CALL registry%initialize(n_eqns,pore,groups,error)
    END SUBROUTINE initialize_configured_sources

END MODULE source_configuration_2d
