!> @file gas_transport_carrier.inc
!> @brief Shared gas carrier selection and kinematic viscosity.
!> @details Included by both carrier viscosity functions. Constant kinematic viscosity
!> bypasses species data. Otherwise use air for an empty additional catalog
!> or vanishing gas fraction; for mixtures form the gas-only weights from
!> residual air and additional gas masses. Divide Wilke dynamic viscosity
!> by actual carrier density.
        IF (.NOT.sutherland_flag) THEN
            nu=kin_visc_c
            RETURN
        END IF

        mu_species(1)=sutherland_viscosity(temperature,muRef_Suth,Tref_Suth,S_mu)

        ! Match the state EOS continuation for vanishing gas mass. The offline
        ! air generator supplies an empty additional-species array.
        IF (SIZE(additional_mass_fraction)==0 .OR. REAL(gas_mass_fraction,wp)<=EPSILON(1.0_wp)) THEN
            nu=mu_species(1)/carrier_density
            RETURN
        END IF

        fractions(1)=gas_mass_fraction-SUM(additional_mass_fraction)
        fractions(2:)=additional_mass_fraction
        DO i=1,SIZE(additional_mass_fraction)
            mu_species(i+1)=additional_viscosity(temperature,gas_viscosity_model(i))
        END DO

        IF (ANY(REAL(mu_species,wp)<=0.0_wp)) ERROR STOP 'Nonpositive species viscosity'
        nu=wilke_viscosity(fractions,[sp_gas_const_a,sp_gas_const_g],mu_species)/carrier_density
