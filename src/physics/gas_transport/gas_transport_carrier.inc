!> @file gas_transport_carrier.inc
!> @brief Shared gas carrier selection and kinematic viscosity.
!> @details Included by both carrier viscosity functions. Constant kinematic viscosity
!> bypasses species data. Otherwise use air for an empty additional catalog
!> or vanishing gas fraction; for mixtures form the gas-only weights from
!> residual air and additional gas masses. Divide Wilke dynamic viscosity
!> by actual carrier density.
        ! Return the prescribed kinematic viscosity without inspecting gas composition.
        IF (.NOT.sutherland_flag) THEN
            nu=kin_visc_c
            RETURN
        END IF

        ! Evaluate air dynamic viscosity with the configured reference coefficients.
        mu_dyn_species(1)=sutherland_viscosity(T,muRef_Suth,Tref_Suth,S_mu)

        ! Match the state EOS continuation for vanishing gas mass. The offline
        ! air generator supplies an empty additional-species array.
        IF (SIZE(x_g)==0 .OR. REAL(x_gas_phase,wp)<=EPSILON(1.0_wp)) THEN
            nu=mu_dyn_species(1)/rho_c
            RETURN
        END IF

        ! Recover residual air by subtracting additional gases from total carrier mass.
        ! These are bulk-mixture mass fractions; Wilke normalization cancels their scale.
        x_gas_species(1)=x_gas_phase-SUM(x_g)
        x_gas_species(2:)=x_g
        ! Evaluate each configured pure gas, even if its current fraction is zero,
        ! to retain the corresponding complex-step composition derivative.
        DO i=1,SIZE(x_g)
            mu_dyn_species(i+1)=additional_viscosity(T,gas_viscosity_model(i))
        END DO

        ! The dilute-gas mixing law requires positive pure-species viscosity.
        IF (ANY(REAL(mu_dyn_species,wp)<=0.0_wp)) ERROR STOP 'Nonpositive species viscosity'
        ! Divide mixture dynamic viscosity by actual gas-phase density, not bulk density.
        nu=wilke_viscosity(x_gas_species,[sp_gas_const_a,sp_gas_const_g],mu_dyn_species)/rho_c
