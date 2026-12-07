!> @file interlayer_elutriation_2d.f90
!> @brief Shear-driven upward solid transfer from L1 to L2.
!> @details Uses the LINEAR_USTAR and SHEAR_POWER closures, class-specific settling
!> speeds and a Rouse filter. Carrier and packing constraints are imposed
!> by the paired coordinator, not by this rate evaluator.

!> @brief Shear-driven and Rouse-filtered L1 to L2 solid elutriation.
!> @details Implements the LINEAR_USTAR and SHEAR_POWER families of IMEX_v3,
!> Eqs. (54)-(60). The explicit law evaluates donor-limited solid fluxes;
!> joint carrier and packing bounds belong to the paired interlayer coordinator.
MODULE interlayer_elutriation_2d
    USE parameters_2d, ONLY : wp,n_solid,gas_flag,sutherland_flag
    USE constitutive_parameters_2d, ONLY : grav,kin_visc_c,rho_a_amb,vonK
    USE solid_transport_parameters_2d, ONLY : rho_s,diam_s,maximum_solid_packing
    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real,physical_state_complex
    USE interlayer_mass_exchange_parameters_2d, ONLY : interlayer_mass_exchange_config_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity
    USE gas_transport_2d, ONLY : carrier_kinematic_viscosity
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_interlayer_elutriation_explicit
    ! Four physical treatment entry points; unsupported methods fail explicitly.
    PUBLIC :: eval_interlayer_elutriation_semi_implicit
    PUBLIC :: eval_interlayer_elutriation_implicit
    PUBLIC :: solve_interlayer_elutriation_analytic

CONTAINS
    !> @brief Return per-class solid volume fluxes upward, without carrier or state updates.
    !> @details Elutriation represents shear-driven upward entrainment of solid grains from the
    !> lower layer into the upper layer. LINEAR_USTAR scales the donor class volume fraction
    !> by an effective friction velocity. SHEAR_POWER relates available shear power to the
    !> submerged gravitational work required to lift a unit volume of particles, with a
    !> Shields-number mobilization threshold.
    !> Both closures reduce entrainment when settling dominates turbulent mixing (Rouse
    !> filter) and as the lower-layer concentration approaches maximum packing. The Rouse
    !> number uses the class-specific terminal speed corrected for hindered settling in L2.
    !> For dry L2 the shear reference is ambient air, allowing initiation of a receiving
    !> layer. The output is a nonnegative solid volume flux per unit basal area limited by
    !> donor inventory over the source timestep. Carrier co-lift, joint packing constraints
    !> and conservative exchange belong to the paired interlayer mass-exchange coordinator.
    !> @param[in] config Pair-wide elutriation closure and its input coefficients.
    !> @param[in] mass_l2 Donor-independent particle-drag parameters used in L2.
    !> @param[in] state_l1 Local lower-layer physical state (donor).
    !> @param[in] state_l2 Local upper-layer physical state (may be dry).
    !> @param[in] dt Common source timestep [s].
    !> @param[out] elutriation Per-class upward solid volume rates [m/s].
    SUBROUTINE eval_interlayer_elutriation_explicit(config,mass_l2,state_l1,state_l2,dt,elutriation)
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2
        TYPE(physical_state_real), INTENT(IN) :: state_l1,state_l2
        REAL(wp), INTENT(IN) :: dt
        REAL(wp), INTENT(OUT) :: elutriation(n_solid)

        !> Exponent of the upper-layer hindered-settling correction [-].
        REAL(wp), PARAMETER :: hindered_settling_exponent=4.65_wp

        !> Numerical lower cutoff for friction velocity in the Rouse filter [m/s].
        REAL(wp), PARAMETER :: min_shear_velocity=1.0E-6_wp

        !> Depth-dependent weight of the upper-layer velocity in the slip speed [-].
        REAL(wp) :: upper_velocity_weight

        !> Magnitude of the depth-weighted interlayer velocity difference [m/s].
        REAL(wp) :: interfacial_slip_speed

        !> Magnitude of the lower-layer horizontal velocity [m/s].
        REAL(wp) :: lower_layer_speed

        !> Interfacial shear stress magnitude [Pa].
        REAL(wp) :: interfacial_shear_stress

        !> Lower-layer surface shear stress magnitude [Pa].
        REAL(wp) :: surface_shear_stress

        !> Sum of interfacial and surface shear stress magnitudes [Pa].
        REAL(wp) :: effective_shear_stress

        !> Wet L2 mixture density or ambient air density for dry L2 [kg/m3].
        REAL(wp) :: upper_reference_density

        !> Carrier density for particle drag and submerged grain weight [kg/m3].
        REAL(wp) :: carrier_density

        !> Effective friction velocity based on the upper reference density [m/s].
        REAL(wp) :: shear_velocity

        !> Total solid volume fraction in the lower layer [-].
        REAL(wp) :: lower_solid_fraction

        !> Total solid volume fraction in the upper layer, zero when dry [-].
        REAL(wp) :: upper_solid_fraction

        !> Reduction of lifting efficiency as the donor approaches maximum packing [-].
        REAL(wp) :: bed_availability

        !> Unhindered terminal settling speed of the current grain class [m/s].
        REAL(wp) :: terminal_settling_velocity

        !> Ratio of hindered settling speed to turbulent mixing velocity scale [-].
        REAL(wp) :: rouse_number

        !> Reduction of lifting efficiency due to the Rouse threshold [-].
        REAL(wp) :: rouse_factor

        !> Ratio of effective shear stress to submerged grain weight scale [-].
        REAL(wp) :: shields_number

        !> Reduction of lifting efficiency due to the Shields threshold [-].
        REAL(wp) :: shields_factor

        !> Submerged gravitational work per unit solid volume over the lift distance [J/m3].
        REAL(wp) :: lifting_work_per_volume

        !> Submerged grain weight scale per unit area [Pa].
        REAL(wp) :: grain_weight_per_area

        !> Grain density minus carrier density for the current class [kg/m3].
        REAL(wp) :: grain_density_contrast

        !> Upward solid volume flux before donor-inventory limiting [m/s].
        REAL(wp) :: proposed_volume_rate

        !> Carrier kinematic viscosity used in the terminal-speed law [m2/s].
        REAL(wp) :: local_carrier_viscosity

        !> Index of the current solid grain class in the material arrays.
        INTEGER :: i_solid

        ! Initialize all class fluxes to zero so inactive or inadmissible states
        ! leave a well-defined output.
        elutriation=0.0_wp

        ! The pair configuration can disable upward transfer independently of settling.
        IF (.NOT.config%elutriation_flag) RETURN

        ! A nonpositive source duration cannot define an inventory-limited rate.
        ! A dry lower layer cannot supply solids to the interface.
        IF (dt<=0.0_wp .OR. state_l1%h<=0.0_wp) RETURN

        ! A wet donor without solids has no material available for elutriation.
        lower_solid_fraction=SUM(state_l1%alphas)
        IF (lower_solid_fraction<=0.0_wp) RETURN

        ! A dry receiving layer has no suspended solids to hinder particle settling.
        upper_solid_fraction=0.0_wp
        IF (state_l2%h>0.0_wp) upper_solid_fraction=SUM(state_l2%alphas)

        ! Suppress the upper velocity continuously as L2 approaches zero depth.
        ! The slip then tends to the lower-layer speed, allowing dry-L2 initiation.
        upper_velocity_weight=MAX(0.0_wp,state_l2%h)/(MAX(0.0_wp,state_l2%h)+config%upper_depth_gate)
        lower_layer_speed=SQRT(state_l1%u**2+state_l1%v**2)
        interfacial_slip_speed=SQRT((state_l1%u-upper_velocity_weight*state_l2%u)**2+                                  &
            (state_l1%v-upper_velocity_weight*state_l2%v)**2)

        ! Use ambient air as the shear reference for dry L2; otherwise use
        ! its mixture density. A positive reference is required for friction velocity.
        upper_reference_density=rho_a_amb
        IF (state_l2%h>0.0_wp) upper_reference_density=state_l2%rho_m
        IF (upper_reference_density<=0.0_wp) RETURN

        ! Particle drag uses carrier rather than mixture density. In dry L2,
        ! use the donor carrier properties; a nonpositive density is inadmissible.
        carrier_density=state_l1%rho_c
        IF (state_l2%h>0.0_wp) carrier_density=state_l2%rho_c
        IF (carrier_density<=0.0_wp) RETURN

        ! Use the configured constant viscosity unless gas Sutherland transport
        ! is enabled. Select temperature and composition from the same wet/dry
        ! carrier state as the density above.
        local_carrier_viscosity=kin_visc_c

        IF (gas_flag .AND. sutherland_flag) THEN
            IF (state_l2%h>0.0_wp) THEN
                local_carrier_viscosity=carrier_kinematic_viscosity(state_l2%T,carrier_density,                        &
                    1.0_wp-SUM(state_l2%xs),state_l2%xg)
            ELSE
                local_carrier_viscosity=carrier_kinematic_viscosity(state_l1%T,carrier_density,                        &
                    1.0_wp-SUM(state_l1%xs),state_l1%xg)
            END IF
        END IF

        ! The settling-velocity law requires a positive viscosity and its reciprocal.
        IF (local_carrier_viscosity<=0.0_wp) RETURN

        ! Combine the interfacial stress driven by slip and the surface stress
        ! scaled by the lower-layer speed. Convert their sum to a friction velocity.
        interfacial_shear_stress=config%shear_interlayer*upper_reference_density*interfacial_slip_speed**2
        surface_shear_stress=config%shear_surface*state_l1%rho_m*lower_layer_speed**2
        effective_shear_stress=interfacial_shear_stress+surface_shear_stress
        shear_velocity=SQRT(MAX(0.0_wp,effective_shear_stress/upper_reference_density))

        ! The Rouse filter divides by the friction velocity; suppress lifting below
        ! the numerical cutoff to avoid evaluating it at vanishing shear.
        IF (shear_velocity<=min_shear_velocity) RETURN

        ! Reduce lifting efficiency as the donor approaches maximum solid packing;
        ! the bounded availability factor vanishes at and above that limit.
        bed_availability=MAX(0.0_wp,1.0_wp-MIN(1.0_wp,lower_solid_fraction/maximum_solid_packing)                      &
            **config%bed_availability_exponent)

        ! Evaluate each grain class separately because its density and diameter
        ! control the settling speed and the threshold for lifting.
        DO i_solid=1,n_solid
            ! A class absent from the donor has no solid inventory to transfer.
            IF (state_l1%alphas(i_solid)<=0.0_wp) CYCLE

            ! The drag and lifting closures assume grains denser than the carrier
            ! and a positive diameter. Other classes retain their initialized zero rate.
            grain_density_contrast=rho_s(i_solid)-carrier_density
            IF (grain_density_contrast<=0.0_wp .OR. diam_s(i_solid)<=0.0_wp) CYCLE

            ! Evaluate the unhindered terminal speed with the selected carrier state,
            ! then use the upper-layer hindered-settling correction in the Rouse number.
            terminal_settling_velocity=settling_velocity(mass_l2,diam_s(i_solid),rho_s(i_solid),carrier_density,       &
                1.0_wp/local_carrier_viscosity)
            rouse_number=terminal_settling_velocity*MAX(0.0_wp,                                                        &
                1.0_wp-upper_solid_fraction)**hindered_settling_exponent/                                              &
                (vonK*config%sediment_diffusivity_ratio*shear_velocity)

            ! Suppress upward transport when settling dominates turbulent mixing;
            ! the Rouse response vanishes at and above the configured critical value.
            rouse_factor=MAX(0.0_wp,1.0_wp-                                                                            &
                (rouse_number/config%rouse_critical)**config%rouse_exponent)

            ! Choose the configured lifting closure; both laws include the local
            ! class fraction, the Rouse filter and the donor availability factor.
            SELECT CASE(TRIM(config%elutriation_law))
            CASE('LINEAR_USTAR')
                ! The linear closure uses friction velocity as the lifting velocity scale.
                proposed_volume_rate=config%elutriation_efficiency*state_l1%alphas(i_solid)*shear_velocity*            &
                    rouse_factor*bed_availability
            CASE('SHEAR_POWER')
                ! Normalize effective stress by the submerged grain weight scale
                ! to evaluate the Shields threshold for mobilizing particles.
                grain_weight_per_area=grain_density_contrast*grav*diam_s(i_solid)
                shields_number=effective_shear_stress/grain_weight_per_area

                ! Keep the threshold factor zero for nonpositive Shields number;
                ! only evaluate the inverse Shields ratio for positive stress.
                shields_factor=0.0_wp
                IF (shields_number>0.0_wp) shields_factor=                                                             &
                    MAX(0.0_wp,1.0_wp-config%shields_critical/shields_number)**config%shields_exponent

                ! Divide interfacial plus surface shear power per area by the submerged
                ! gravitational work per solid volume over the prescribed lift distance.
                ! This yields the upward volume flux scale per unit area.
                lifting_work_per_volume=grain_density_contrast*grav*config%lift_length_diameters*diam_s(i_solid)
                proposed_volume_rate=config%elutriation_efficiency*state_l1%alphas(i_solid)*                           &
                    (interfacial_shear_stress*interfacial_slip_speed+surface_shear_stress*lower_layer_speed)/          &
                        lifting_work_per_volume*rouse_factor*shields_factor*bed_availability
            CASE DEFAULT
                ! An unrecognized closure produces no flux for this class.
                CYCLE
            END SELECT

            ! Enforce a nonnegative flux and cap withdrawal to the configured fraction
            ! of the donor class inventory over this timestep. The paired coordinator
            ! subsequently enforces joint carrier and packing constraints.
            elutriation(i_solid)=MIN(MAX(0.0_wp,proposed_volume_rate),                                                 &
                config%elutriation_donor_cap*state_l1%h*state_l1%alphas(i_solid)/dt)
        END DO
    END SUBROUTINE eval_interlayer_elutriation_explicit

    !> @brief Reject unsupported semi-implicit treatment for interlayer elutriation.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide activation, shear and Rouse elutriation coefficients.
    !> @param[in] mass_l2 L2 particle-drag settings for the settling-velocity estimate.
    !> @param[in] state_l1 Lower-layer physical donor state for proposed solid flux.
    !> @param[in] state_l2 Upper-layer physical state used by the interfacial shear law.
    !> @param[in] dt Proposed Lie source duration [s].
    !> @param[out] elutriation Zeroed per-class upward solid volume rates before failure.
    SUBROUTINE eval_interlayer_elutriation_semi_implicit(config,mass_l2,state_l1,state_l2,dt,elutriation)
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2
        TYPE(physical_state_real), INTENT(IN) :: state_l1,state_l2
        REAL(wp), INTENT(IN) :: dt
        REAL(wp), INTENT(OUT) :: elutriation(n_solid)

        ! No semi-implicit elutriation law is implemented. Keep the output zero
        ! and reject the unsupported treatment instead of silently using an explicit law.
        elutriation=0.0_wp
        CALL fatal_error('interlayer_elutriation: unsupported semi-implicit physical treatment')
    END SUBROUTINE eval_interlayer_elutriation_semi_implicit

    !> @brief Reject unsupported implicit treatment for interlayer elutriation.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide activation, shear and Rouse elutriation coefficients.
    !> @param[in] mass_l2 L2 particle-drag settings for the settling-velocity estimate.
    !> @param[in] state_l1 Lower-layer physical donor state for proposed solid flux.
    !> @param[in] state_l2 Upper-layer physical state used by the interfacial shear law.
    !> @param[in] dt Proposed Lie source duration [s].
    !> @param[out] elutriation Zeroed per-class upward solid volume rates before failure.
    SUBROUTINE eval_interlayer_elutriation_implicit(config,mass_l2,state_l1,state_l2,dt,elutriation)
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2
        TYPE(physical_state_complex), INTENT(IN) :: state_l1,state_l2
        REAL(wp), INTENT(IN) :: dt
        REAL(wp), INTENT(OUT) :: elutriation(n_solid)

        ! No implicit elutriation law is implemented. Keep the output zero
        ! and reject the unsupported treatment instead of silently using an explicit law.
        elutriation=0.0_wp
        CALL fatal_error('interlayer_elutriation: unsupported implicit physical treatment')
    END SUBROUTINE eval_interlayer_elutriation_implicit

    !> @brief Reject unsupported analytic treatment for interlayer elutriation.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide activation, shear and Rouse elutriation coefficients.
    !> @param[in] mass_l2 L2 particle-drag settings for the settling-velocity estimate.
    !> @param[in] state_l1 Lower-layer physical donor state for proposed solid flux.
    !> @param[in] state_l2 Upper-layer physical state used by the interfacial shear law.
    !> @param[in] dt Proposed Lie source duration [s].
    !> @param[out] elutriation Zeroed per-class upward solid volume rates before failure.
    SUBROUTINE solve_interlayer_elutriation_analytic(config,mass_l2,state_l1,state_l2,dt,elutriation)
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2
        TYPE(physical_state_real), INTENT(IN) :: state_l1,state_l2
        REAL(wp), INTENT(IN) :: dt
        REAL(wp), INTENT(OUT) :: elutriation(n_solid)

        ! No analytic elutriation law is implemented. Keep the output zero
        ! and reject the unsupported treatment instead of silently using an explicit law.
        elutriation=0.0_wp
        CALL fatal_error('interlayer_elutriation: unsupported analytic physical treatment')
    END SUBROUTINE solve_interlayer_elutriation_analytic

END MODULE interlayer_elutriation_2d
