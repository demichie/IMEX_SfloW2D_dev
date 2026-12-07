!> @file interlayer_settling_2d.f90
!> @brief Downward solid transfer using the shared terminal settling law.
!> @details Evaluates per-class L2-to-L1 volume fluxes with upper-layer constitutive
!> properties. The paired coordinator handles carrier demand and inventories.

!> @brief Per-species L2 to L1 settling rate from the shared deposition law.
!> @details The same settling velocity, rheology fluid properties and hindrance
!>          are used for basal deposition and interlayer settling. No bed
!>          deposition or carrier creation occurs in this kernel.
MODULE interlayer_settling_2d
    USE parameters_2d, ONLY : wp,n_solid
    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real,physical_state_complex
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE interlayer_mass_exchange_parameters_2d, ONLY : interlayer_mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : eval_deposition_volume_kernel
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_interlayer_settling_explicit
    ! Four physical treatment entry points; unsupported methods fail explicitly.
    PUBLIC :: eval_interlayer_settling_semi_implicit
    PUBLIC :: eval_interlayer_settling_implicit
    PUBLIC :: solve_interlayer_settling_analytic

CONTAINS
    !> @brief Evaluate per-class positive solid volume fluxes from L2 to L1.
    !> @details Gravitational settling removes suspended solid particles from L2 and
    !> supplies them to L1. The terminal speed and concentration-dependent hindrance
    !> follow the same constitutive law as basal deposition, evaluated using the donor
    !> rheology, carrier density, temperature and composition. The proposed flux is
    !> positive downward and has units of solid volume per unit area and time [m/s].
    !> Carrier transfer and joint inventory constraints belong to the paired coordinator.
    !> @param[in] config Pair-wide interlayer activation and options.
    !> @param[in] rheology_l2 Donor L2 rheology for the existing settling law.
    !> @param[in] mass_l2 Donor L2 carrier/drag properties, not its activation.
    !> @param[in] state_l2 Local primitive-derived L2 physical state.
    !> @param[in] dt Common physical timestep [s].
    !> @param[out] settling Per-class downward solid volume flux [m/s].
    SUBROUTINE eval_interlayer_settling_explicit(config,rheology_l2,mass_l2,state_l2,dt,settling)

        !> Pair-wide interlayer activation and options.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> Donor L2 rheology for the existing settling law.
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2

        !> Donor L2 carrier/drag properties, not its activation.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2

        !> Local primitive-derived L2 physical state.
        TYPE(physical_state_real), INTENT(IN) :: state_l2

        !> Common physical timestep [s].
        REAL(wp), INTENT(IN) :: dt

        !> Per-class downward solid volume flux [m/s].
        REAL(wp), INTENT(OUT) :: settling(n_solid)

        ! Inactive settling must return a zero flux for every grain class.
        settling=0.0_wp

        ! Interlayer settling is activated independently of basal deposition.
        IF (.NOT.config%settling_flag) RETURN

        ! A positive duration and a wet donor are required to transfer solids.
        IF (dt<=0.0_wp .OR. state_l2%h<=0.0_wp) RETURN

        ! Reuse the basal settling kernel with L2 material properties. The carrier
        ! mass fraction is one minus the total solid mass fraction. Override only
        ! the basal activation flag because this flux enters L1, not the substrate.
        CALL eval_deposition_volume_kernel(rheology_l2,mass_l2,state_l2%h,state_l2%T,                                  &
            state_l2%alpha_s,SUM(state_l2%alpha_s),state_l2%rho_m,state_l2%rho_c,                                      &
            1.0_wp-SUM(state_l2%x_s),state_l2%x_g,dt,settling,enable_settling=.TRUE.)
    END SUBROUTINE eval_interlayer_settling_explicit

    !> @brief Reject unsupported semi-implicit treatment for interlayer settling.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide settling activation and transfer configuration.
    !> @param[in] rheology_l2 Upper-layer rheology for the shared particle-settling law.
    !> @param[in] mass_l2 Upper-layer particle drag and carrier configuration.
    !> @param[in] state_l2 Local upper-layer physical donor state.
    !> @param[in] dt Proposed Lie source duration [s].
    !> @param[out] settling Zeroed per-class downward solid volume rates before failure.
    SUBROUTINE eval_interlayer_settling_semi_implicit(config,rheology_l2,mass_l2,state_l2,dt,settling)

        !> Pair-wide settling activation and transfer configuration.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> Upper-layer rheology for the shared particle-settling law.
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2

        !> Upper-layer particle drag and carrier configuration.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2

        !> Local upper-layer physical donor state.
        TYPE(physical_state_real), INTENT(IN) :: state_l2

        !> Proposed Lie source duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Zeroed per-class downward solid volume rates before failure.
        REAL(wp), INTENT(OUT) :: settling(n_solid)

        ! This treatment has no implemented physical law; reject it rather than
        ! silently substituting another integration method.
        settling=0.0_wp
        CALL fatal_error('interlayer_settling: unsupported semi-implicit physical treatment')
    END SUBROUTINE eval_interlayer_settling_semi_implicit

    !> @brief Reject unsupported implicit treatment for interlayer settling.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide settling activation and transfer configuration.
    !> @param[in] rheology_l2 Upper-layer rheology for the shared particle-settling law.
    !> @param[in] mass_l2 Upper-layer particle drag and carrier configuration.
    !> @param[in] state_l2 Local upper-layer physical donor state.
    !> @param[in] dt Proposed Lie source duration [s].
    !> @param[out] settling Zeroed per-class downward solid volume rates before failure.
    SUBROUTINE eval_interlayer_settling_implicit(config,rheology_l2,mass_l2,state_l2,dt,settling)

        !> Pair-wide settling activation and transfer configuration.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> Upper-layer rheology for the shared particle-settling law.
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2

        !> Upper-layer particle drag and carrier configuration.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2

        !> Local upper-layer physical donor state.
        TYPE(physical_state_complex), INTENT(IN) :: state_l2

        !> Proposed Lie source duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Zeroed per-class downward solid volume rates before failure.
        REAL(wp), INTENT(OUT) :: settling(n_solid)

        ! This treatment has no implemented physical law; reject it rather than
        ! silently substituting another integration method.
        settling=0.0_wp
        CALL fatal_error('interlayer_settling: unsupported implicit physical treatment')
    END SUBROUTINE eval_interlayer_settling_implicit

    !> @brief Reject unsupported analytic treatment for interlayer settling.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide settling activation and transfer configuration.
    !> @param[in] rheology_l2 Upper-layer rheology for the shared particle-settling law.
    !> @param[in] mass_l2 Upper-layer particle drag and carrier configuration.
    !> @param[in] state_l2 Local upper-layer physical donor state.
    !> @param[in] dt Proposed Lie source duration [s].
    !> @param[out] settling Zeroed per-class downward solid volume rates before failure.
    SUBROUTINE solve_interlayer_settling_analytic(config,rheology_l2,mass_l2,state_l2,dt,settling)

        !> Pair-wide settling activation and transfer configuration.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> Upper-layer rheology for the shared particle-settling law.
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2

        !> Upper-layer particle drag and carrier configuration.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2

        !> Local upper-layer physical donor state.
        TYPE(physical_state_real), INTENT(IN) :: state_l2

        !> Proposed Lie source duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Zeroed per-class downward solid volume rates before failure.
        REAL(wp), INTENT(OUT) :: settling(n_solid)

        ! This treatment has no implemented physical law; reject it rather than
        ! silently substituting another integration method.
        settling=0.0_wp
        CALL fatal_error('interlayer_settling: unsupported analytic physical treatment')
    END SUBROUTINE solve_interlayer_settling_analytic

END MODULE interlayer_settling_2d
