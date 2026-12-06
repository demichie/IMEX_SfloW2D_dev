!> @file interlayer_elutriation_2d.f90
!> @brief Shear-driven upward solid transfer from L1 to L2.
!> @details Uses the LINEAR_USTAR and SHEAR_POWER closures, class-specific settling
!> speeds and a Rouse filter. Carrier and packing constraints are imposed
!> by the paired coordinator, not by this rate evaluator.

!> @brief Shear-driven and Rouse-filtered L1 to L2 solid elutriation.
!> @details Implements the LINEAR_USTAR and SHEAR_POWER families of IMEX_v3,
!>          Eqs. (54)-(60). Carrier co-lift and inventory/packing bounds belong
!>          to the shared interlayer coordinator, not to this physical law.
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
    !> @details Return zero for disabled transfer, dry L1 or absent solids. Gate the
    !> upper-layer velocity by its depth when computing slip. Use the wet L2
    !> carrier state or L1 carrier fallback, with ambient density for dry L2
    !> shear. Combine interfacial and surface stresses to obtain shear velocity.
    !> For each buoyant-density-contrast grain class, evaluate terminal speed,
    !> upper-layer hindered Rouse number and bed availability. LINEAR_USTAR
    !> scales the solid fraction by shear velocity; SHEAR_POWER uses available
    !> shear work divided by lifting work and a Shields threshold. Cap each
    !> nonnegative rate by the configured fraction of L1 donor inventory per dt.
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
        REAL(wp), PARAMETER :: hind_exp=4.65_wp, ustar_min=1.0E-6_wp
        REAL(wp) :: gate,slip,speed1,tau12,tausurf,taueff,rho_top,rho_carrier
        REAL(wp) :: ustar,alpha1,alpha2,availability,ws,rouse,phi,shields,phi_shields
        REAL(wp) :: work,shields_denominator,grain_buoyancy,rate,kinematic_viscosity
        INTEGER :: i

        elutriation=0.0_wp
        IF (.NOT.config%elutriation_flag) RETURN
        IF (dt<=0.0_wp .OR. state_l1%h<=0.0_wp) RETURN
        alpha1=SUM(state_l1%alphas)
        IF (alpha1<=0.0_wp) RETURN
        alpha2=0.0_wp
        IF (state_l2%h>0.0_wp) alpha2=SUM(state_l2%alphas)
        gate=MAX(0.0_wp,state_l2%h)/(MAX(0.0_wp,state_l2%h)+config%upper_depth_gate)
        speed1=SQRT(state_l1%u**2+state_l1%v**2)
        slip=SQRT((state_l1%u-gate*state_l2%u)**2+ &
            (state_l1%v-gate*state_l2%v)**2)
        rho_top=rho_a_amb
        IF (state_l2%h>0.0_wp) rho_top=state_l2%rho_m
        IF (rho_top<=0.0_wp) RETURN
        rho_carrier=state_l1%rho_c
        IF (state_l2%h>0.0_wp) rho_carrier=state_l2%rho_c
        IF (rho_carrier<=0.0_wp) RETURN

        ! Keep the carrier state consistent with the existing wet/dry density selection.
        kinematic_viscosity=kin_visc_c
        IF (gas_flag .AND. sutherland_flag) THEN
            IF (state_l2%h>0.0_wp) THEN
                kinematic_viscosity=carrier_kinematic_viscosity(state_l2%T,rho_carrier,                                &
                    1.0_wp-SUM(state_l2%xs),state_l2%xg)
            ELSE
                kinematic_viscosity=carrier_kinematic_viscosity(state_l1%T,rho_carrier,                                &
                    1.0_wp-SUM(state_l1%xs),state_l1%xg)
            END IF
        END IF

        IF (kinematic_viscosity<=0.0_wp) RETURN
        tau12=config%shear_interlayer*rho_top*slip**2
        tausurf=config%shear_surface*state_l1%rho_m*speed1**2
        taueff=tau12+tausurf
        ustar=SQRT(MAX(0.0_wp,taueff/rho_top))
        IF (ustar<=ustar_min) RETURN
        availability=MAX(0.0_wp,1.0_wp-MIN(1.0_wp,alpha1/maximum_solid_packing) &
            **config%bed_availability_exponent)

        ! Filter each present class using its terminal speed and lifting threshold.
        DO i=1,n_solid
            IF (state_l1%alphas(i)<=0.0_wp) CYCLE
            grain_buoyancy=rho_s(i)-rho_carrier
            IF (grain_buoyancy<=0.0_wp .OR. diam_s(i)<=0.0_wp) CYCLE
            ws=settling_velocity(mass_l2,diam_s(i),rho_s(i),rho_carrier,1.0_wp/kinematic_viscosity)
            rouse=ws*MAX(0.0_wp,1.0_wp-alpha2)**hind_exp/ &
                (vonK*config%sediment_diffusivity_ratio*ustar)
            phi=MAX(0.0_wp,1.0_wp- &
                (rouse/config%rouse_critical)**config%rouse_exponent)
            SELECT CASE(TRIM(config%elutriation_law))
            CASE('LINEAR_USTAR')
                rate=config%elutriation_efficiency*state_l1%alphas(i)*ustar*phi*availability
            CASE('SHEAR_POWER')
                shields_denominator=grain_buoyancy*grav*diam_s(i)
                shields=taueff/shields_denominator
                phi_shields=0.0_wp
                IF (shields>0.0_wp) phi_shields= &
                    MAX(0.0_wp,1.0_wp-config%shields_critical/shields)**config%shields_exponent
                work=grain_buoyancy*grav*config%lift_length_diameters*diam_s(i)
                rate=config%elutriation_efficiency*state_l1%alphas(i)* &
                    (tau12*slip+tausurf*speed1)/work*phi*phi_shields*availability
            CASE DEFAULT
                CYCLE
            END SELECT
            elutriation(i)=MIN(MAX(0.0_wp,rate), &
                config%elutriation_donor_cap*state_l1%h*state_l1%alphas(i)/dt)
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

        elutriation=0.0_wp
        CALL fatal_error('interlayer_elutriation: unsupported analytic physical treatment')
    END SUBROUTINE solve_interlayer_elutriation_analytic

END MODULE interlayer_elutriation_2d
