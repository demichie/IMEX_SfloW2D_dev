!> @file mass_exchange_parameters_2d.f90
!> @brief Layer-local configuration of explicit mass exchange.
!> @details Collects erosion, settling, entrainment, carrier loss, vaporization and
!> lava immobilization settings under one integration method and Lie group.
!> Material constants and evolving substrate inventories remain external.

!> @brief Canonical layer-local configurations for the combined mass-exchange source.
!> @details Each layer owns closure coefficients and a single Lie METHOD/GROUP.
!>          Shared material, terrain and atmospheric properties are not stored here.
MODULE mass_exchange_parameters_2d
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: mass_exchange_config_type, mass_exchange_l1, mass_exchange_l2

    !> @brief Empirical bed erosion closure for one layer.
    TYPE :: mass_erosion_config_type
        !> Erosion coefficient [m-1].
        REAL(wp) :: coefficient=-1.0_wp
    END TYPE mass_erosion_config_type

    !> @brief Sediment deposition and optional collective-drag closure.
    TYPE :: mass_deposition_config_type
        !> Enable particulate deposition.
        LOGICAL :: settling_flag=.FALSE.

        !> Enable collective drag correction.
        LOGICAL :: collective_settling_flag=.FALSE.

        !> Coefficient of the collective particle-drag correction.
        REAL(wp) :: A_drag=-1.0_wp

        !> Logarithmic offset of the collective particle-drag correction.
        REAL(wp) :: B_drag=-1.0_wp
    END TYPE mass_deposition_config_type

    !> @brief Ambient-air entrainment activation for one layer.
    TYPE :: mass_entrainment_config_type
        !> Enable atmospheric entrainment.
        LOGICAL :: flag=.FALSE.
    END TYPE mass_entrainment_config_type

    !> @brief Prescribed carrier-liquid withdrawal for one layer.
    TYPE :: mass_carrier_loss_config_type
        !> Carrier withdrawal speed [m s-1].
        REAL(wp) :: loss_rate=-1.0_wp
    END TYPE mass_carrier_loss_config_type

    !> @brief Steam production from deposited hot particles.
    TYPE :: mass_vaporization_config_type
        !> Enable steam generation.
        LOGICAL :: liquid_vaporization_flag=.FALSE.

        !> Fraction of deposited solid sensible heat above boiling used to produce steam [-].
        REAL(wp) :: gamma_steam=-1.0_wp
    END TYPE mass_vaporization_config_type

    !> @brief Temperature/viscosity-dependent immobilization of mobile lava.
    TYPE :: mass_lava_deposition_config_type
        !> Enable lava immobilization.
        LOGICAL :: flag=.FALSE.

        !> CONSTANT, TEMPERATURE or VISCOSITY.
        CHARACTER(LEN=16) :: model='CONSTANT'

        !> Prescribed immobilization speed [m s-1].
        REAL(wp) :: rate=0.0_wp

        !> Reference viscosity [m2 s-1].
        REAL(wp) :: visc_ref=1.0E-2_wp

        !> Exponent of the viscosity-dependent immobilization factor [-].
        REAL(wp) :: exponent=1.0_wp

        !> Reference lava temperature [K].
        REAL(wp) :: temp_ref=900.0_wp

        !> Transition temperature width [K].
        REAL(wp) :: temp_width=100.0_wp
    END TYPE mass_lava_deposition_config_type

    !> @brief All active external mass-exchange laws share one Lie scheduling choice.
    TYPE :: mass_exchange_config_type
        !> Combined source integration method.
        CHARACTER(LEN=16) :: method='EXPLICIT'

        !> Combined source Lie group.
        INTEGER :: group=4

        !> Substrate erosion.
        TYPE(mass_erosion_config_type) :: erosion

        !> Solid settling and drag.
        TYPE(mass_deposition_config_type) :: deposition

        !> Atmospheric entrainment.
        TYPE(mass_entrainment_config_type) :: entrainment

        !> Liquid withdrawal.
        TYPE(mass_carrier_loss_config_type) :: carrier_liquid_loss

        !> Steam formation.
        TYPE(mass_vaporization_config_type) :: vaporization

        !> Lava immobilization.
        TYPE(mass_lava_deposition_config_type) :: lava_deposition
    END TYPE mass_exchange_config_type

    !> Authoritative external mass-exchange configuration of the lower layer.
    TYPE(mass_exchange_config_type), TARGET :: mass_exchange_l1

    !> Authoritative external mass-exchange configuration of the upper layer.
    !> Process eligibility depends on layer exposure and the source catalog.
    TYPE(mass_exchange_config_type), TARGET :: mass_exchange_l2
END MODULE mass_exchange_parameters_2d
