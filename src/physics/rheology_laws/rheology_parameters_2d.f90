!> @file rheology_parameters_2d.f90
!> @brief Canonical layer-specific rheology parameters.
!> @details Defines the coefficients and scheduling metadata read during input setup.
!> The constitutive laws borrow these configurations without duplicating storage.

!********************************************************************************
!> @brief Canonical layer-specific rheology parameters.
!> @details Every rheology law receives an explicit read-only configuration argument.
!> The type contains the sole coefficient storage; no per-law global copies exist.
!> The parser validates the selected law before building the source schedule.
!********************************************************************************

MODULE rheology_parameters_2d

    USE parameters_2d, ONLY : wp

    IMPLICIT NONE

    PRIVATE

    ! One coefficient representation per layer, independent of input naming.
    PUBLIC :: rheology_config_type
    PUBLIC :: rheology_l1, rheology_l2
    !> @brief Canonical coefficients and scheduling for one material layer's rheology.
    !> @details Holds parameters for the selected law and its Lie integration method.
    !> Unselected coefficients may retain the negative input sentinel.
    TYPE :: rheology_config_type
        LOGICAL :: stochastic_rheology_flag=.FALSE. !< Stochastic rheology activation for this layer.
        !> Selected basal resistance law, or 'none' when disabled.
        CHARACTER(LEN=32) :: rheology_model='none'
        !> Configured explicit, Newton or analytic source treatment.
        CHARACTER(LEN=16) :: rheology_method=''
        !> Ordered Lie group containing this layer's rheological source.
        INTEGER :: rheology_group=1
        !> Coulomb coefficient mu [-], Voellmy xi [m/s2] and plastic strength tau [m2/s2].
        REAL(wp) :: mu=-1.0_wp, xi=-1.0_wp, tau=-1.0_wp
        !> Lava reference kinematic viscosity [m2/s] and temperature coefficient [1/K].
        REAL(wp) :: nu_ref=-1.0_wp, visc_par=-1.0_wp
        !> Lava reference temperature [K] and basal yield stress tau0 [Pa].
        REAL(wp) :: T_ref=-1.0_wp, tau0=-1.0_wp
        !> Lahar yield-stress scale alpha2 [Pa] and concentration exponent beta2 [-].
        REAL(wp) :: alpha2=-1.0_wp, beta2=-1.0_wp
        !> First-branch reference/coefficient and exponent for empirical drag.
        REAL(wp) :: alpha1_ref=-1.0_wp, alpha1_coeff=-1.0_wp, beta1=-1.0_wp
        !> Lahar viscous-resistance factor Kappa [-] and Manning-type n_td [s/m**(1/3)].
        REAL(wp) :: Kappa=-1.0_wp, n_td=-1.0_wp
        !> Dimensionless coefficient of quadratic resistance.
        REAL(wp) :: friction_factor=-1.0_wp
        !> Low- and high-speed friction coefficients of the Froude and Lucas laws [-].
        REAL(wp) :: mu_0=-1.0_wp, mu_inf=-1.0_wp
        !> Froude transition parameter and reference velocity [m/s] of the law.
        REAL(wp) :: Fr_0=-1.0_wp, U_w=-1.0_wp
        !> Low-inertial-number coefficient mu_s and rational-law coefficient mu_2 [-].
        REAL(wp) :: mu_s=-1.0_wp, mu_2=-1.0_wp
        !> Inertial-number transition I_0 and high-I linear growth coefficient muI_inf [-].
        REAL(wp) :: I_0=-1.0_wp, muI_inf=-1.0_wp
    END TYPE rheology_config_type

    ! Canonical layer configurations shared between input initialization and
    ! the simulation context. The parser owns their initialization and validation.
    !> Canonical configuration of the lower (or sole) material layer.
    TYPE(rheology_config_type), TARGET :: rheology_l1
    !> Canonical configuration of the optional upper material layer.
    TYPE(rheology_config_type), TARGET :: rheology_l2

END MODULE rheology_parameters_2d
