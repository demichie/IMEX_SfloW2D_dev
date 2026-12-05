!> @brief Pure gas transport laws shared by the solver and offline profile generator.
MODULE gas_transport_2d
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: sutherland_viscosity, wilke_viscosity

    INTERFACE sutherland_viscosity
        MODULE PROCEDURE sutherland_real, sutherland_complex
    END INTERFACE sutherland_viscosity

    INTERFACE wilke_viscosity
        MODULE PROCEDURE wilke_real, wilke_complex
    END INTERFACE wilke_viscosity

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
END MODULE gas_transport_2d
