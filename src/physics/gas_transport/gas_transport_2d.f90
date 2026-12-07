!> @file gas_transport_2d.f90
!> @brief Gas viscosity correlations and transport-bound construction.
!> @details Implements species viscosity, gas-only mixture transport and
!> composition-cell bounds for shared settling and vertical-profile closures.

!> @brief Pure gas transport laws shared by the solver and offline profile generator.
!> @details Shared by offline profile generation and runtime settling. Dynamic viscosity
!> uses the configured air Sutherland law, dilute IAPWS water vapour and CO2
!> Sutherland laws; Wilke mixing excludes solids. Kinematic viscosity uses
!> actual carrier density. Darcy retains a separate air closure.
MODULE gas_transport_2d
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE constitutive_parameters_2d, ONLY : kin_visc_c,sp_gas_const_a,sp_gas_const_g,gas_viscosity_model,               &
        muRef_Suth,Tref_Suth,S_mu,pres
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: sutherland_viscosity, wilke_viscosity, water_vapour_viscosity, carrier_kinematic_viscosity
    PUBLIC :: carrier_transport_bounds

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

    !> @brief Single additional-species transport correlation.
    INTERFACE additional_viscosity
        MODULE PROCEDURE additional_viscosity_real,additional_viscosity_complex
    END INTERFACE additional_viscosity

    !> @brief Shared Wilke binary interaction factor.
    INTERFACE wilke_interaction
        MODULE PROCEDURE wilke_interaction_real,wilke_interaction_complex
    END INTERFACE wilke_interaction

CONTAINS

    !> @brief Dynamic viscosity of one gas using Sutherland's correlation.
    !> @details Evaluate mu_ref*(T/T_ref)**1.5*(T_ref+S)/(T+S) for positive absolute
    !> temperature and validated reference parameters.
    !> @param[in] temperature Positive absolute temperature [K].
    !> @param[in] mu_ref Positive reference dynamic viscosity [Pa s].
    !> @param[in] t_ref Positive reference temperature [K].
    !> @param[in] s Sutherland constant [K]; both temperature sums must be positive.
    !> @return Dynamic viscosity [Pa s], within the correlation's validated domain.
    PURE ELEMENTAL FUNCTION sutherland_real(temperature,mu_ref,t_ref,s) RESULT(mu)

        !> Positive absolute temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Positive reference dynamic viscosity [Pa s].
        REAL(wp), INTENT(IN) :: mu_ref

        !> Positive reference temperature [K].
        REAL(wp), INTENT(IN) :: t_ref

        !> Sutherland constant [K]; both temperature sums must be positive.
        REAL(wp), INTENT(IN) :: s

        !> Dynamic viscosity returned by the correlation [Pa s].
        REAL(wp) :: mu

        INCLUDE 'gas_transport_sutherland.inc'
    END FUNCTION sutherland_real

    !> @brief Complex continuation of the single-gas Sutherland correlation.
    !> @details Evaluate the same expression with complex temperature and fixed reference
    !> coefficients, preserving the branch-local temperature derivative.
    !> @param[in] temperature Absolute temperature [K], with positive real part.
    !> @param[in] mu_ref Positive reference dynamic viscosity [Pa s].
    !> @param[in] t_ref Positive reference temperature [K].
    !> @param[in] s Sutherland constant [K]; both temperature sums must have positive real part.
    !> @return Complex dynamic viscosity [Pa s] retaining temperature perturbations.
    PURE ELEMENTAL FUNCTION sutherland_complex(temperature,mu_ref,t_ref,s) RESULT(mu)

        !> Absolute temperature [K], with positive real part.
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Positive reference dynamic viscosity [Pa s].
        REAL(wp), INTENT(IN) :: mu_ref

        !> Positive reference temperature [K].
        REAL(wp), INTENT(IN) :: t_ref

        !> Sutherland constant [K]; both temperature sums must have positive real part.
        REAL(wp), INTENT(IN) :: s

        !> Dynamic viscosity returned by the correlation [Pa s].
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

        !> Gas mass fractions on a common scale (not necessarily normalized).
        REAL(wp), INTENT(IN) :: mass_fraction(:)

        !> Positive species-specific gas constants [J/(kg K)].
        REAL(wp), INTENT(IN) :: gas_constant(:)

        !> Positive pure-component dynamic viscosities [Pa s].
        REAL(wp), INTENT(IN) :: mu_species(:)

        !> Dynamic viscosity returned by the correlation [Pa s].
        REAL(wp) :: mu

        !> Unnormalized mole weights, proportional to gas mass fraction times gas constant.
        REAL(wp) :: mole_weights(SIZE(mass_fraction))

        !> Wilke denominator for the current species on the same mole-weight scale.
        REAL(wp) :: wilke_denominator

        !> Dimensionless binary Wilke interaction factor [-].
        REAL(wp) :: interaction_factor

        !> Ratio of specific gas constants of species i and j, equal to M_j/M_i [-].
        REAL(wp) :: gas_constant_ratio

        !> Index of a gas species in the current array.
        INTEGER :: i

        !> Index of the interacting gas species or composition vertex.
        INTEGER :: j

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

        !> Complex gas mass fractions on a common scale.
        COMPLEX(wp), INTENT(IN) :: mass_fraction(:)

        !> Complex pure-component dynamic viscosities with positive real parts.
        COMPLEX(wp), INTENT(IN) :: mu_species(:)

        !> Positive species-specific gas constants [J/(kg K)].
        REAL(wp), INTENT(IN) :: gas_constant(:)

        !> Dynamic viscosity returned by the correlation [Pa s].
        COMPLEX(wp) :: mu

        !> Unnormalized mole weights, proportional to gas mass fraction times gas constant.
        COMPLEX(wp) :: mole_weights(SIZE(mass_fraction))

        !> Wilke denominator for the current species on the same mole-weight scale.
        COMPLEX(wp) :: wilke_denominator

        !> Dimensionless binary Wilke interaction factor [-].
        COMPLEX(wp) :: interaction_factor

        !> Ratio of specific gas constants of species i and j, equal to M_j/M_i [-].
        REAL(wp) :: gas_constant_ratio

        !> Index of a gas species in the current array.
        INTEGER :: i

        !> Index of the interacting gas species or composition vertex.
        INTEGER :: j

        INCLUDE 'gas_transport_wilke.inc'
    END FUNCTION wilke_complex

    !> @brief IAPWS 2008 dilute-gas dynamic viscosity of water vapour (Eq. 11).
    !> @details Evaluate the zero-density term of IAPWS 2008, Eq. 11, using the inverse
    !> reduced temperature 647.096/T. Requires positive absolute temperature.
    !> @param[in] temperature Positive absolute temperature [K].
    !> @return Dynamic viscosity [Pa s]; no finite-density or critical enhancement.
    PURE ELEMENTAL FUNCTION water_vapour_real(temperature) RESULT(mu)

        !> Positive absolute temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Dynamic viscosity returned by the correlation [Pa s].
        REAL(wp) :: mu

        !> Inverse reduced water temperature, 647.096 K divided by absolute temperature [-].
        REAL(wp) :: inverse_reduced_temperature

        INCLUDE 'gas_transport_water.inc'
    END FUNCTION water_vapour_real

    !> @brief Complex continuation of the IAPWS dilute-gas viscosity of water vapour.
    !> @details Use the same dilute-gas correlation with complex temperature; the
    !> finite-density and critical enhancement terms are not included.
    !> @param[in] temperature Absolute temperature [K] with positive real part.
    !> @return Dynamic viscosity [Pa s] retaining the temperature perturbation.
    PURE ELEMENTAL FUNCTION water_vapour_complex(temperature) RESULT(mu)

        !> Absolute temperature [K] with positive real part.
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Dynamic viscosity returned by the correlation [Pa s].
        COMPLEX(wp) :: mu

        !> Inverse reduced water temperature, 647.096 K divided by absolute temperature [-].
        COMPLEX(wp) :: inverse_reduced_temperature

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

        !> Positive absolute temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Positive gas-phase density from the equation of state [kg/m3].
        REAL(wp), INTENT(IN) :: carrier_density

        !> Total gas mass fraction of the bulk mixture.
        REAL(wp), INTENT(IN) :: gas_mass_fraction

        !> Additional-gas mass fractions of the bulk mixture.
        REAL(wp), INTENT(IN) :: additional_mass_fraction(:)

        !> Kinematic viscosity of the gas carrier [m2/s].
        REAL(wp) :: nu

        !> Pure-species dynamic viscosities, air first and additional gases next [Pa s].
        REAL(wp) :: mu_species(1+SIZE(additional_mass_fraction))

        !> Bulk-mixture mass fractions of gas species only, air first [-].
        REAL(wp) :: carrier_species_fractions(1+SIZE(additional_mass_fraction))

        !> Index of an additional gas in the configured species catalog.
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

        !> Absolute temperature [K] with positive real part.
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Gas-phase density [kg/m3] with positive real part.
        COMPLEX(wp), INTENT(IN) :: carrier_density

        !> Total gas mass fraction of the bulk mixture.
        COMPLEX(wp), INTENT(IN) :: gas_mass_fraction

        !> Additional-gas mass fractions of the bulk mixture.
        COMPLEX(wp), INTENT(IN) :: additional_mass_fraction(:)

        !> Kinematic viscosity of the gas carrier [m2/s].
        COMPLEX(wp) :: nu

        !> Pure-species dynamic viscosities, air first and additional gases next [Pa s].
        COMPLEX(wp) :: mu_species(1+SIZE(additional_mass_fraction))

        !> Bulk-mixture mass fractions of gas species only, air first [-].
        COMPLEX(wp) :: carrier_species_fractions(1+SIZE(additional_mass_fraction))

        !> Index of an additional gas in the configured species catalog.
        INTEGER :: i

        INCLUDE 'gas_transport_carrier.inc'
    END FUNCTION carrier_viscosity_complex

    !> @brief Evaluate a supported additional pure-gas viscosity.
    !> @details Select H2O dilute IAPWS or CO2 Sutherland (reference 1.370e-5 Pa s at
    !> 273 K, S=222 K). An unsupported catalog entry terminates execution.
    !> @param[in] temperature Positive absolute temperature [K].
    !> @param[in] model Validated species law name, H2O or CO2.
    !> @return Dynamic viscosity [Pa s].
    PURE FUNCTION additional_viscosity_real(temperature,model) RESULT(mu)

        !> Positive absolute temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Validated species law name, H2O or CO2.
        CHARACTER(*), INTENT(IN) :: model

        !> Dynamic viscosity returned by the correlation [Pa s].
        REAL(wp) :: mu

        INCLUDE 'gas_transport_additional.inc'
    END FUNCTION additional_viscosity_real

    !> @brief Complex continuation of an additional pure-gas viscosity.
    !> @details Select the same pure-gas law as the REAL evaluator, retaining the
    !> complex temperature perturbation. Unknown law names are fatal.
    !> @param[in] temperature Absolute temperature [K] with positive real part.
    !> @param[in] model Validated species law name, H2O or CO2.
    !> @return Dynamic viscosity [Pa s] with the temperature perturbation.
    PURE FUNCTION additional_viscosity_complex(temperature,model) RESULT(mu)

        !> Absolute temperature [K] with positive real part.
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Validated species law name, H2O or CO2.
        CHARACTER(*), INTENT(IN) :: model

        !> Dynamic viscosity returned by the correlation [Pa s].
        COMPLEX(wp) :: mu

        INCLUDE 'gas_transport_additional.inc'
    END FUNCTION additional_viscosity_complex

    !> @brief Wilke binary interaction factor for distinct gas species.
    !> @details Evaluate the binary Wilke factor with ratio R_i/R_j=M_j/M_i and
    !> positive dynamic viscosities. This factor is not symmetric in i and j.
    !> @param[in] mu_i Positive dynamic viscosity of species i [Pa s].
    !> @param[in] mu_j Positive dynamic viscosity of species j [Pa s].
    !> @param[in] ratio Positive ratio of specific gas constants R_i/R_j.
    !> @return Dimensionless interaction factor.
    PURE FUNCTION wilke_interaction_real(mu_i,mu_j,ratio) RESULT(interaction_factor)

        !> Positive dynamic viscosity of species i [Pa s].
        REAL(wp), INTENT(IN) :: mu_i

        !> Positive dynamic viscosity of species j [Pa s].
        REAL(wp), INTENT(IN) :: mu_j

        !> Positive ratio of specific gas constants R_i/R_j.
        REAL(wp), INTENT(IN) :: ratio

        !> Dimensionless binary Wilke interaction factor [-].
        REAL(wp) :: interaction_factor

        INCLUDE 'gas_transport_interaction.inc'
    END FUNCTION wilke_interaction_real

    !> @brief Complex continuation of the Wilke interaction factor.
    !> @details Evaluate the same binary factor with perturbed species viscosities;
    !> the gas-constant ratio remains fixed.
    !> @param[in] mu_i Complex dynamic viscosity of species i [Pa s].
    !> @param[in] mu_j Complex dynamic viscosity of species j [Pa s].
    !> @param[in] ratio Positive ratio of specific gas constants R_i/R_j.
    !> @return Complex dimensionless interaction factor.
    PURE FUNCTION wilke_interaction_complex(mu_i,mu_j,ratio) RESULT(interaction_factor)

        !> Complex dynamic viscosity of species i [Pa s].
        COMPLEX(wp), INTENT(IN) :: mu_i

        !> Complex dynamic viscosity of species j [Pa s].
        COMPLEX(wp), INTENT(IN) :: mu_j

        !> Positive ratio of specific gas constants R_i/R_j.
        REAL(wp), INTENT(IN) :: ratio

        !> Dimensionless binary Wilke interaction factor [-].
        COMPLEX(wp) :: interaction_factor

        INCLUDE 'gas_transport_interaction.inc'
    END FUNCTION wilke_interaction_complex

    !> @brief Enclose carrier density and viscosity over a temperature interval and gas simplex.
    !> @details All gas-phase compositions are included, even supersaturated mathematical states.
    !>          Bounds are analytical in exact arithmetic; this is not directed-rounding interval
    !>          arithmetic. The caller must allow for numerical error when enclosing a solved root.
    !>          For variable viscosity, H2O requires T >= 250 K for the monotonicity proof.
    !>          Ideal-gas density and dilute-gas Wilke viscosity are enclosed independently.
    !>          Wilke mixing is a mole-weighted sum of harmonic means of mu_i/Phi_ij;
    !>          each pair quotient increases with both pure viscosities. The composition
    !>          domain is the convex hull of the transformed mole-fraction vertices.
    !> @param[in] t_lo Lower absolute temperature [K].
    !> @param[in] t_hi Upper absolute temperature [K], not less than t_lo.
    !> @param[in] additional_constants Positive additional-gas constants [J/(kg K)].
    !> @param[in] models Additional-species viscosity laws, unused in constant mode.
    !> @param[out] rho_lo Lower density bound [kg/m3].
    !> @param[out] rho_hi Upper density bound [kg/m3].
    !> @param[out] nu_lo Lower kinematic viscosity bound [m2/s].
    !> @param[out] nu_hi Upper kinematic viscosity bound [m2/s].
    !> @param[in] vertices Optional gas-phase mass-fraction vertices (air first, then additional gases).
    !>          Their convex hull defines a local composition cell; absent means the full simplex.
    SUBROUTINE carrier_transport_bounds(t_lo,t_hi,additional_constants,models,rho_lo,rho_hi,nu_lo,nu_hi,vertices)

        !> Lower absolute temperature [K].
        REAL(wp), INTENT(IN) :: t_lo

        !> Upper absolute temperature [K], not less than t_lo.
        REAL(wp), INTENT(IN) :: t_hi

        !> Positive additional-gas constants [J/(kg K)].
        REAL(wp), INTENT(IN) :: additional_constants(:)

        !> Additional-species viscosity laws, unused in constant mode.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Lower density bound [kg/m3].
        REAL(wp), INTENT(OUT) :: rho_lo

        !> Upper density bound [kg/m3].
        REAL(wp), INTENT(OUT) :: rho_hi

        !> Lower kinematic viscosity bound [m2/s].
        REAL(wp), INTENT(OUT) :: nu_lo

        !> Upper kinematic viscosity bound [m2/s].
        REAL(wp), INTENT(OUT) :: nu_hi

        !> Optional gas-phase mass-fraction vertices (air first, then additional gases). Their
        !> convex hull defines a local composition cell; absent means the full simplex.
        REAL(wp), INTENT(IN), OPTIONAL :: vertices(:,:)

        !> Specific gas constants of air and additional gases [J/(kg K)].
        REAL(wp) :: species_gas_constants(1+SIZE(additional_constants))

        !> Pure-species dynamic viscosities at the lower temperature [Pa s].
        REAL(wp) :: mu_lo(SIZE(species_gas_constants))

        !> Pure-species dynamic viscosities at the upper temperature [Pa s].
        REAL(wp) :: mu_hi(SIZE(species_gas_constants))

        !> Lower bounds of the pair quotients mu_i/Phi_ij [Pa s].
        REAL(wp) :: pair_viscosity_lo(SIZE(species_gas_constants),SIZE(species_gas_constants))

        !> Upper bounds of the pair quotients mu_i/Phi_ij [Pa s].
        REAL(wp) :: pair_viscosity_hi(SIZE(species_gas_constants),SIZE(species_gas_constants))

        !> Lower bound of each inner Wilke harmonic mean [Pa s].
        REAL(wp) :: harmonic_viscosity_lo(SIZE(species_gas_constants))

        !> Upper bound of each inner Wilke harmonic mean [Pa s].
        REAL(wp) :: harmonic_viscosity_hi(SIZE(species_gas_constants))

        !> Mole-fraction vertices of the gas composition hull, species by vertex [-].
        REAL(wp), ALLOCATABLE :: mole_vertices(:,:)

        !> Mixture-specific gas constant at each composition vertex [J/(kg K)].
        REAL(wp), ALLOCATABLE :: vertex_gas_constants(:)

        !> Lower dynamic-viscosity bound for the gas mixture [Pa s].
        REAL(wp) :: mixture_viscosity_lo

        !> Upper dynamic-viscosity bound for the gas mixture [Pa s].
        REAL(wp) :: mixture_viscosity_hi

        !> Ratio of specific gas constants of species i and j, equal to M_j/M_i [-].
        REAL(wp) :: gas_constant_ratio

        !> Index of a gas species in the current array.
        INTEGER :: i

        !> Index of a composition vertex or interacting gas species.
        INTEGER :: j

        !> Number of composition vertices used in the enclosure.
        INTEGER :: n_vertices

        ! Construct the gas catalog in the same order as the composition vertices.
        ! Require finite positive pressure, gas constants and absolute temperatures.
        species_gas_constants=[sp_gas_const_a,additional_constants]
        IF (ANY(.NOT.ieee_is_finite([t_lo,t_hi,pres,                                                                   &
            species_gas_constants]))) ERROR STOP 'nonfinite carrier bound inputs'
        IF (MIN(t_lo,pres,MINVAL(species_gas_constants))<=                                                             &
            0.0_wp .OR. t_hi<t_lo) ERROR STOP 'invalid carrier bound inputs'

        ! Use the full gas simplex by default. Supplied vertices restrict the bound
        ! to a local composition cell and must be finite normalized mass fractions.
        n_vertices=SIZE(species_gas_constants)
        IF (PRESENT(vertices)) THEN
            n_vertices=SIZE(vertices,2)
            IF (SIZE(vertices,1)/=                                                                                     &
                SIZE(species_gas_constants) .OR. n_vertices<1) ERROR STOP 'invalid gas-cell dimensions'
            IF (ANY(.NOT.ieee_is_finite(vertices))) ERROR STOP 'nonfinite gas-cell composition'
            IF (ANY(vertices<0.0_wp) .OR. ANY(ABS(SUM(vertices,DIM=1)-1.0_wp)>64.0_wp*EPSILON(1.0_wp)))                &
                ERROR STOP 'invalid gas-cell composition'
        END IF

        ! Allocate one column per composition vertex. The mass-to-mole transformation
        ! reweights convex combinations by positive mixture gas constants.
        ALLOCATE(mole_vertices(SIZE(species_gas_constants),n_vertices),vertex_gas_constants(n_vertices))
        IF (PRESENT(vertices)) THEN
            ! Transform mass-fraction vertices to mole fractions for Wilke bounds.
            DO j=1,n_vertices
                mole_vertices(:,j)=vertices(:,j)*species_gas_constants
                vertex_gas_constants(j)=SUM(mole_vertices(:,j))
                mole_vertices(:,j)=mole_vertices(:,j)/vertex_gas_constants(j)
            END DO
        ELSE
            ! Without an explicit cell, use the pure-species vertices of the full simplex.
            mole_vertices=0.0_wp
            DO j=1,n_vertices
                mole_vertices(j,j)=1.0_wp
            END DO
            vertex_gas_constants=species_gas_constants
        END IF

        ! Ideal-gas density decreases with temperature and mixture gas constant.
        ! The extreme vertex constants therefore give the opposite density corners.
        rho_lo=pres/(MAXVAL(vertex_gas_constants)*t_hi)
        rho_hi=pres/(MINVAL(vertex_gas_constants)*t_lo)

        ! Constant kinematic viscosity is independent of temperature and composition;
        ! no pure-species transport correlation is needed in this mode.
        IF (.NOT.sutherland_flag) THEN
            IF (.NOT.ieee_is_finite(kin_visc_c) .OR. kin_visc_c<=0.0_wp) ERROR STOP 'invalid constant viscosity'
            nu_lo=kin_visc_c
            nu_hi=kin_visc_c
            RETURN
        END IF

        ! Variable viscosity requires one validated law per additional gas and
        ! positive Sutherland reference parameters for the monotonicity bound.
        IF (SIZE(models)/=SIZE(additional_constants)) ERROR STOP 'carrier bound species dimensions'
        IF (ANY(.NOT.ieee_is_finite([muRef_Suth,Tref_Suth,S_mu]))) ERROR STOP 'nonfinite Sutherland coefficients'
        IF (MIN(muRef_Suth,Tref_Suth)<=0.0_wp .OR. S_mu<0.0_wp) ERROR STOP 'invalid Sutherland coefficients'

        ! Sutherland viscosity is increasing for positive temperature and nonnegative S.
        mu_lo(1)=sutherland_viscosity(t_lo,muRef_Suth,Tref_Suth,S_mu)
        mu_hi(1)=sutherland_viscosity(t_hi,muRef_Suth,Tref_Suth,S_mu)

        ! Bound additional-species viscosities at the temperature endpoints.
        ! The water correlation has the required monotonicity proof only for T >= 250 K.
        DO i=1,SIZE(models)
            IF (TRIM(models(i))=='H2O' .AND. t_lo<250.0_wp) ERROR STOP 'H2O viscosity bound requires T >= 250 K'
            mu_lo(i+1)=additional_viscosity(t_lo,models(i))
            mu_hi(i+1)=additional_viscosity(t_hi,models(i))
        END DO

        ! Reject nonfinite, nonpositive or reversed species bounds.
        IF (ANY(.NOT.ieee_is_finite(mu_lo)) .OR. ANY(.NOT.ieee_is_finite(mu_hi))) ERROR STOP 'nonfinite viscosity bound'
        IF (ANY(mu_lo<=0.0_wp) .OR. ANY(mu_hi<mu_lo)) ERROR STOP 'invalid species viscosity bound'

        ! For one gas Wilke mixing reduces exactly to the pure viscosity.
        ! Combine independent viscosity and density bounds without a mixture solve.
        IF (SIZE(species_gas_constants)==1) THEN
            nu_lo=mu_lo(1)/rho_hi
            nu_hi=mu_hi(1)/rho_lo
            RETURN
        END IF

        ! The mass-to-mole projective map sends the convex gas cell to the convex hull
        ! of its mole-fraction vertices. Each pair quotient mu_i/Phi_ij increases
        ! with both pure viscosities, so its endpoint values bound the temperature interval.
        ! Bound reciprocal denominators over the composition hull.
        DO i=1,SIZE(species_gas_constants)
            DO j=1,SIZE(species_gas_constants)
                ! The self-interaction factor is one; off-diagonal terms use Wilke's binary factor.
                IF (i==j) THEN
                    pair_viscosity_lo(i,j)=mu_lo(i)
                    pair_viscosity_hi(i,j)=mu_hi(i)
                ELSE
                    gas_constant_ratio=species_gas_constants(i)/species_gas_constants(j)
                    pair_viscosity_lo(i,j)=mu_lo(i)/wilke_interaction(mu_lo(i),mu_lo(j),gas_constant_ratio)
                    pair_viscosity_hi(i,j)=mu_hi(i)/wilke_interaction(mu_hi(i),mu_hi(j),gas_constant_ratio)
                END IF
            END DO

            ! For fixed i, bound the reciprocal weighted sum over the mole vertices.
            harmonic_viscosity_lo(i)=1.0_wp/MAXVAL(MATMUL(1.0_wp/pair_viscosity_lo(i,:),mole_vertices))
            harmonic_viscosity_hi(i)=1.0_wp/MINVAL(MATMUL(1.0_wp/pair_viscosity_hi(i,:),mole_vertices))
        END DO

        ! The outer Wilke sum is linear in mole fractions for these fixed bounds.
        mixture_viscosity_lo=MINVAL(MATMUL(harmonic_viscosity_lo,mole_vertices))
        mixture_viscosity_hi=MAXVAL(MATMUL(harmonic_viscosity_hi,mole_vertices))
        ! Convert dynamic to kinematic bounds using the opposite density extrema.
        nu_lo=mixture_viscosity_lo/rho_hi
        nu_hi=mixture_viscosity_hi/rho_lo
    END SUBROUTINE carrier_transport_bounds

END MODULE gas_transport_2d
