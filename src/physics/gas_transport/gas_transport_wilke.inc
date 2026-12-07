!> @file gas_transport_wilke.inc
!> @brief Shared REAL/COMPLEX Wilke dilute-gas viscosity formula.
!> @details Included by both Wilke functions. Return the pure viscosity for one gas.
!> Mass fractions times gas constants are proportional to mole fractions;
!> normalization cancels in each denominator. Sum all species including zero
!> fractions to retain composition derivatives.
        ! A single gas has no binary interaction; return its pure viscosity exactly.
        IF (SIZE(mass_fraction)==1) THEN
            mu_dyn=mu_dyn_species(1)
            RETURN
        END IF

        ! The mole-fraction normalization cancels in each quotient.
        mole_weights=mass_fraction*gas_constant
        mu_dyn=0.0_wp
        ! Accumulate each species contribution without dropping zero fractions,
        ! which would suppress trace-species composition derivatives.
        DO i=1,SIZE(mole_weights)
            ! The self-interaction factor Phi_ii equals one.
            wilke_denominator=mole_weights(i)
            DO j=1,SIZE(mole_weights)
                ! The self term is already included; only distinct species need the binary law.
                IF (i==j) CYCLE
                ! Use R_i/R_j=M_j/M_i to avoid storing a separate molar-mass catalog.
                gas_constant_ratio=gas_constant(i)/gas_constant(j)
                interaction_factor=wilke_interaction(mu_dyn_species(i),mu_dyn_species(j),gas_constant_ratio)
                wilke_denominator=wilke_denominator+mole_weights(j)*interaction_factor
            END DO

            ! Add the current species contribution to the mixture dynamic viscosity.
            mu_dyn=mu_dyn+mole_weights(i)*mu_dyn_species(i)/wilke_denominator
        END DO
