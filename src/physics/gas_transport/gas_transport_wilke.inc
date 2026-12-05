!> @file gas_transport_wilke.inc
!> @brief Shared REAL/COMPLEX Wilke dilute-gas viscosity formula.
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
                phi=(1.0_wp+SQRT(mu_species(i)/mu_species(j))*ratio**0.25_wp)**2/SQRT(8.0_wp*(1.0_wp+1.0_wp/ratio))
                denom=denom+weights(j)*phi
            END DO

            mu=mu+weights(i)*mu_species(i)/denom
        END DO
