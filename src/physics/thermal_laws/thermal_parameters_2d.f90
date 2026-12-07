!> @file thermal_parameters_2d.f90
!> @brief Layer-specific thermal coefficients and scheduling.
!> @details Stores atmospheric and basal thermal settings for each material layer.
!> Ground properties belong to the shared substrate; derived cooling
!> coefficients are computed on request from the canonical configuration.

!> \brief Canonical per-layer thermal configuration and derived cooling coefficients.
!> \details Ground temperature belongs to the single shared substrate; atmosphere stays shared.
MODULE thermal_parameters_2d
    USE parameters_2d, ONLY : wp
    USE constitutive_parameters_2d, ONLY : SBconst
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: thermal_config_type, thermal_l1, thermal_l2
    PUBLIC :: thermal_radiative_coefficient, thermal_convective_coefficient

    !> @brief Layer-local thermal cooling law and source scheduling parameters.
    TYPE :: thermal_config_type
        !> Enable atmospheric radiation/convection for a lava carrier.
        LOGICAL :: thermal_cooling_flag=.FALSE.
        !> Configured source treatment for the thermal cooling term.
        CHARACTER(LEN=16) :: thermal_method=''
        !> Ordered Lie group identifier for thermal cooling.
        INTEGER :: thermal_group=2
        !> Enable the separate basal conductive source for analytic lava.
        LOGICAL :: basal_conduction_flag=.FALSE.
        !> Integration method of the basal source; empty selects the catalog default.
        CHARACTER(LEN=16) :: basal_conduction_method=''
        !> Ordered Lie group of the basal source.
        INTEGER :: basal_conduction_group=3
        !> Surface emissivity for Stefan-Boltzmann radiation (dimensionless).
        REAL(wp) :: emissivity=-1.0_wp
        !> Atmosphere-to-surface convective heat-transfer coefficient [W/(m2 K)].
        REAL(wp) :: atm_heat_transf_coeff=-1.0_wp
        !> Fraction of layer surface effectively exposed to cooling.
        REAL(wp) :: exp_area_fract=-1.0_wp
        !> Lava thermal conductivity [W/(m K)] for the analytic thermal closure.
        REAL(wp) :: thermal_conductivity=-1.0_wp
        !> Configured heat capacity of the thermal model [J/(kg K)].
        REAL(wp) :: c_p=-1.0_wp
        !> Lava depth divided by the basal thermal boundary-layer thickness (Biagioli n).
        REAL(wp) :: enne=-1.0_wp
        !> Ground penetration depth divided by total mobile plus deposited lava depth (Biagioli m).
        REAL(wp) :: emme=-1.0_wp
    END TYPE thermal_config_type

    !> Authoritative thermal configuration of the lower or sole material layer.
    TYPE(thermal_config_type), TARGET :: thermal_l1

    !> Authoritative thermal configuration of the optional upper material layer.
    TYPE(thermal_config_type), TARGET :: thermal_l2
CONTAINS
    !> \brief Reproduce the radiative coefficient without a cached global copy.
    !> @details Multiply the Stefan-Boltzmann constant by emissivity and exposed area
    !> fraction. No cached coefficient or state-dependent quantity is used.
    !> @param[in] config Canonical thermal settings containing emissivity and exposure.
    !> @return Stefan-Boltzmann coefficient scaled by emissivity and exposure [W/(m2 K4)].
    PURE REAL(wp) FUNCTION thermal_radiative_coefficient(config) RESULT(coefficient)

        !> Canonical thermal settings containing emissivity and exposure.
        TYPE(thermal_config_type), INTENT(IN) :: config

        coefficient=SBconst*config%emissivity*config%exp_area_fract
    END FUNCTION thermal_radiative_coefficient

    !> \brief Reproduce the convective coefficient without a cached global copy.
    !> @details Multiply the atmospheric heat transfer coefficient by the exposed area
    !> fraction to obtain linear exchange per horizontal area.
    !> @param[in] config Canonical thermal settings containing emissivity and exposure.
    !> @return Convective heat transfer coefficient per horizontal area [W/(m2 K)].
    PURE REAL(wp) FUNCTION thermal_convective_coefficient(config) RESULT(coefficient)

        !> Canonical thermal settings containing emissivity and exposure.
        TYPE(thermal_config_type), INTENT(IN) :: config

        coefficient=config%atm_heat_transf_coeff*config%exp_area_fract
    END FUNCTION thermal_convective_coefficient
END MODULE thermal_parameters_2d
