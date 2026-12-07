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
        !> Enable the selected law's stochastic perturbation.
        LOGICAL :: stochastic_rheology_flag=.FALSE.

        !> Selected basal resistance law, or 'none' when disabled.
        CHARACTER(LEN=32) :: rheology_model='none'

        !> Configured explicit, Newton or analytic source treatment.
        CHARACTER(LEN=16) :: rheology_method=''

        !> Ordered Lie group containing this layer's rheological source.
        INTEGER :: rheology_group=1

        !> Coulomb friction coefficient [-].
        REAL(wp) :: mu=-1.0_wp

        !> Voellmy turbulent resistance parameter [m/s2].
        REAL(wp) :: xi=-1.0_wp

        !> Density-specific plastic resistance strength [m2/s2].
        REAL(wp) :: tau=-1.0_wp

        !> Lava reference kinematic viscosity [m2/s].
        REAL(wp) :: nu_ref=-1.0_wp

        !> Exponential lava viscosity temperature coefficient [1/K].
        REAL(wp) :: visc_par=-1.0_wp

        !> Lava viscosity reference temperature [K].
        REAL(wp) :: T_ref=-1.0_wp

        !> Lava basal yield stress [Pa].
        REAL(wp) :: tau0=-1.0_wp

        !> Lahar yield stress scale [Pa].
        REAL(wp) :: alpha2=-1.0_wp

        !> Lahar yield stress concentration exponent [-].
        REAL(wp) :: beta2=-1.0_wp

        !> Reference lahar dynamic viscosity input [Pa s].
        REAL(wp) :: alpha1_ref=-1.0_wp

        !> Multiplier of the water viscosity correlation [-].
        REAL(wp) :: alpha1_coeff=-1.0_wp

        !> Lahar viscosity concentration exponent [-].
        REAL(wp) :: beta1=-1.0_wp

        !> Lahar viscous resistance factor [-].
        REAL(wp) :: Kappa=-1.0_wp

        !> Manning-type turbulent resistance coefficient [s/m**(1/3)].
        REAL(wp) :: n_td=-1.0_wp

        !> Quadratic resistance coefficient [-].
        REAL(wp) :: friction_factor=-1.0_wp

        !> Low-speed friction coefficient for Froude and Lucas laws [-].
        REAL(wp) :: mu_0=-1.0_wp

        !> High-speed limiting friction coefficient for Froude and Lucas laws [-].
        REAL(wp) :: mu_inf=-1.0_wp

        !> Transition Froude number of the exponential friction law [-].
        REAL(wp) :: Fr_0=-1.0_wp

        !> Transition speed of the Lucas weakening law [m/s].
        REAL(wp) :: U_w=-1.0_wp

        !> Low-inertial-number friction coefficient [-].
        REAL(wp) :: mu_s=-1.0_wp

        !> Linear numerator coefficient of the rational inertial-number law [-].
        REAL(wp) :: mu_2=-1.0_wp

        !> Transition inertial number [-].
        REAL(wp) :: I_0=-1.0_wp

        !> High-inertial-number linear friction growth coefficient [-].
        REAL(wp) :: muI_inf=-1.0_wp
    END TYPE rheology_config_type

    ! Canonical layer configurations shared between input initialization and
    ! the simulation context. The parser owns their initialization and validation.
    !> Canonical configuration of the lower (or sole) material layer.
    TYPE(rheology_config_type), TARGET :: rheology_l1
    !> Canonical configuration of the optional upper material layer.
    TYPE(rheology_config_type), TARGET :: rheology_l2

END MODULE rheology_parameters_2d
