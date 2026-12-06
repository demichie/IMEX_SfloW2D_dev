!> @file gas_transport_wilke.inc
!> @brief Shared REAL/COMPLEX Wilke dilute-gas viscosity formula.
!> @details Included by both Wilke functions. Return the pure viscosity for one gas.
!> Mass fractions times gas constants are proportional to mole fractions;
!> normalization cancels in each denominator. Sum all species including zero
!> fractions to retain composition derivatives.
        IF (SIZE(mass_fraction)==1) THEN
            mu=mu_species(1)
            RETURN
        END IF

        ! The mole-fraction normalization cancels in each quotient.
        weights=mass_fraction*gas_constant
        mu=0.0_wp
        DO i=1,SIZE(weights)
            denom=weights(i)
            DO j=1,SIZE(weights)
                IF (i==j) CYCLE
                ratio=gas_constant(i)/gas_constant(j)
                phi=wilke_interaction(mu_species(i),mu_species(j),ratio)
                denom=denom+weights(j)*phi
            END DO

            mu=mu+weights(i)*mu_species(i)/denom
        END DO
