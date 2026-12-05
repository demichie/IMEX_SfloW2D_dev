!> @brief Pure gas transport laws shared by the solver and offline profile generator.
MODULE gas_transport_2d
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE constitutive_parameters_2d, ONLY : kin_visc_c,sp_gas_const_a,sp_gas_const_g,gas_viscosity_model,               &
        muRef_Suth,Tref_Suth,S_mu
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: sutherland_viscosity, wilke_viscosity, water_vapour_viscosity, carrier_kinematic_viscosity

    INTERFACE sutherland_viscosity
        MODULE PROCEDURE sutherland_real, sutherland_complex
    END INTERFACE sutherland_viscosity

    INTERFACE wilke_viscosity
        MODULE PROCEDURE wilke_real, wilke_complex
    END INTERFACE wilke_viscosity

    INTERFACE water_vapour_viscosity
        MODULE PROCEDURE water_vapour_real, water_vapour_complex
    END INTERFACE water_vapour_viscosity

    INTERFACE carrier_kinematic_viscosity
        MODULE PROCEDURE carrier_viscosity_real, carrier_viscosity_complex
    END INTERFACE carrier_kinematic_viscosity

CONTAINS

    !> @brief Dynamic viscosity of one gas using Sutherland's correlation.
    !> @param[in] temperature Positive absolute temperature [K].
    !> @param[in] mu_ref Positive reference dynamic viscosity [Pa s].
    !> @param[in] t_ref Positive reference temperature [K].
    !> @param[in] s Sutherland constant [K]; both temperature sums must be positive.
    !> @return Dynamic viscosity [Pa s], within the correlation's validated domain.
    PURE ELEMENTAL FUNCTION sutherland_real(temperature,mu_ref,t_ref,s) RESULT(mu)
        REAL(wp), INTENT(IN) :: temperature,mu_ref,t_ref,s
        REAL(wp) :: mu

        INCLUDE 'gas_transport_sutherland.inc'
    END FUNCTION sutherland_real

    !> @brief Complex continuation of the single-gas Sutherland correlation.
    !> @param[in] temperature Absolute temperature [K], with positive real part.
    !> @param[in] mu_ref Positive reference dynamic viscosity [Pa s].
    !> @param[in] t_ref Positive reference temperature [K].
    !> @param[in] s Sutherland constant [K]; both temperature sums must have positive real part.
    !> @return Complex dynamic viscosity [Pa s] retaining temperature perturbations.
    PURE ELEMENTAL FUNCTION sutherland_complex(temperature,mu_ref,t_ref,s) RESULT(mu)
        COMPLEX(wp), INTENT(IN) :: temperature
        REAL(wp), INTENT(IN) :: mu_ref,t_ref,s
        COMPLEX(wp) :: mu

        INCLUDE 'gas_transport_sutherland.inc'
    END FUNCTION sutherland_complex

    !> @brief Wilke dynamic viscosity of a dilute gas mixture.
    !> @details All arrays describe the same nonempty species catalog. Fractions are nonnegative,
    !>          with positive sum; solid mass is excluded. Zero fractions are allowed.
    !> @param[in] mass_fraction Gas mass fractions on a common scale (not necessarily normalized).
    !> @param[in] gas_constant Positive species-specific gas constants [J/(kg K)].
    !> @param[in] mu_species Positive pure-component dynamic viscosities [Pa s].
    !> @return Mixture dynamic viscosity [Pa s]; no density or composition is stored.
    PURE FUNCTION wilke_real(mass_fraction,gas_constant,mu_species) RESULT(mu)
        REAL(wp), INTENT(IN) :: mass_fraction(:),gas_constant(:),mu_species(:)
        REAL(wp) :: mu,weights(SIZE(mass_fraction)),denom,phi
        REAL(wp) :: ratio
        INTEGER :: i,j

        INCLUDE 'gas_transport_wilke.inc'
    END FUNCTION wilke_real

    !> @brief Complex continuation of Wilke's gas-mixture dynamic viscosity.
    !> @details The real state obeys the same preconditions as wilke_real. Absent species are not
    !>          skipped, so composition derivatives at pure-component limits are retained.
    !> @param[in] mass_fraction Complex gas mass fractions on a common scale.
    !> @param[in] gas_constant Positive species-specific gas constants [J/(kg K)].
    !> @param[in] mu_species Complex pure-component dynamic viscosities with positive real parts.
    !> @return Complex mixture dynamic viscosity [Pa s] retaining all perturbations.
    PURE FUNCTION wilke_complex(mass_fraction,gas_constant,mu_species) RESULT(mu)
        COMPLEX(wp), INTENT(IN) :: mass_fraction(:),mu_species(:)
        REAL(wp), INTENT(IN) :: gas_constant(:)
        COMPLEX(wp) :: mu,weights(SIZE(mass_fraction)),denom,phi
        REAL(wp) :: ratio
        INTEGER :: i,j

        INCLUDE 'gas_transport_wilke.inc'
    END FUNCTION wilke_complex

    !> @brief IAPWS 2008 dilute-gas dynamic viscosity of water vapour (Eq. 11).
    !> @param[in] temperature Positive absolute temperature [K].
    !> @return Dynamic viscosity [Pa s]; no finite-density or critical enhancement.
    PURE ELEMENTAL FUNCTION water_vapour_real(temperature) RESULT(mu)
        REAL(wp), INTENT(IN) :: temperature
        REAL(wp) :: mu,inv_tr

        INCLUDE 'gas_transport_water.inc'
    END FUNCTION water_vapour_real

    !> @brief Complex continuation of the IAPWS dilute-gas viscosity of water vapour.
    !> @param[in] temperature Absolute temperature [K] with positive real part.
    !> @return Dynamic viscosity [Pa s] retaining the temperature perturbation.
    PURE ELEMENTAL FUNCTION water_vapour_complex(temperature) RESULT(mu)
        COMPLEX(wp), INTENT(IN) :: temperature
        COMPLEX(wp) :: mu,inv_tr

        INCLUDE 'gas_transport_water.inc'
    END FUNCTION water_vapour_complex

    !> @brief Kinematic viscosity for gas-particle settling at the actual carrier density.
    !> @details The constant-viscosity mode does not read the composition or species laws.
    !>          In variable mode, use the air continuation for the same vanishing carrier
    !>          mass fraction as the equation of state. Otherwise mix the species by Wilke.
    !>          The additional-gas law catalog is validated once during input setup.
    !> @param[in] temperature Positive absolute temperature [K].
    !> @param[in] carrier_density Positive gas-phase density from the equation of state [kg/m3].
    !> @param[in] gas_mass_fraction Total gas mass fraction of the bulk mixture.
    !> @param[in] additional_mass_fraction Additional-gas mass fractions of the bulk mixture.
    !> @return Kinematic viscosity [m2/s], using the configured gas transport policy.
    PURE FUNCTION carrier_viscosity_real(temperature,carrier_density,gas_mass_fraction,additional_mass_fraction)       &
            RESULT(nu)
        REAL(wp), INTENT(IN) :: temperature,carrier_density,gas_mass_fraction,additional_mass_fraction(:)
        REAL(wp) :: nu,mu_species(1+SIZE(additional_mass_fraction))
        REAL(wp) :: fractions(1+SIZE(additional_mass_fraction))
        INTEGER :: i

        INCLUDE 'gas_transport_carrier.inc'
    END FUNCTION carrier_viscosity_real

    !> @brief Complex continuation of the configured gas carrier viscosity.
    !> @details Preserve the temperature, density and composition perturbations.
    !>          Branches for constant viscosity and vanishing carrier follow the REAL policy.
    !> @param[in] temperature Absolute temperature [K] with positive real part.
    !> @param[in] carrier_density Gas-phase density [kg/m3] with positive real part.
    !> @param[in] gas_mass_fraction Total gas mass fraction of the bulk mixture.
    !> @param[in] additional_mass_fraction Additional-gas mass fractions of the bulk mixture.
    !> @return Complex kinematic viscosity [m2/s].
    PURE FUNCTION carrier_viscosity_complex(temperature,carrier_density,gas_mass_fraction,additional_mass_fraction)    &
            RESULT(nu)
        COMPLEX(wp), INTENT(IN) :: temperature,carrier_density,gas_mass_fraction,additional_mass_fraction(:)
        COMPLEX(wp) :: nu,mu_species(1+SIZE(additional_mass_fraction))
        COMPLEX(wp) :: fractions(1+SIZE(additional_mass_fraction))
        INTEGER :: i

        INCLUDE 'gas_transport_carrier.inc'
    END FUNCTION carrier_viscosity_complex
END MODULE gas_transport_2d
