!> @file interlayer_mass_exchange_parameters_2d.f90
!> @brief Canonical paired-layer mass-exchange configuration.
!> @details Stores the pair-wide settling, elutriation and carrier co-transfer options.
!> The source schedule and both layer states consume this one configuration.

!> @brief Canonical physical options for paired L1/L2 mass transfers.
!> @details The interlayer exchange belongs to the layer pair, never to either layer.
MODULE interlayer_mass_exchange_parameters_2d
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: interlayer_mass_exchange_config_type, interlayer_mass_exchange

    !> @brief Shared configuration for paired L1/L2 settling and elutriation.
    !> @details Shared activation, empirical closure coefficients and numerical transfer bounds.
    TYPE :: interlayer_mass_exchange_config_type
        !> Enable downward solid transfer from L2 to L1.
        LOGICAL :: settling_flag=.FALSE.

        !> Enable upward solid transfer from L1 to L2.
        LOGICAL :: elutriation_flag=.FALSE.

        !> Solid volume fraction of lifted mixture [-]; -1 selects the local L1 fraction.
        REAL(wp) :: elutriation_solid_volume_fraction=-1.0_wp

        !> Policy for co-transferring carrier with lifted solids.
        CHARACTER(LEN=24) :: elutriation_carrier_mode='LIMIT_SOLIDS'

        !> Selected empirical law for upward solids transfer.
        CHARACTER(LEN=24) :: elutriation_law='LINEAR_USTAR'

        !> Dimensionless efficiency factor for elutriation.
        REAL(wp) :: elutriation_efficiency=1.0E-2_wp

        !> Configured interlayer shear parameter used by elutriation laws.
        REAL(wp) :: shear_interlayer=1.0E-3_wp

        !> Configured free-surface shear parameter used by elutriation laws.
        REAL(wp) :: shear_surface=1.0E-4_wp

        !> Depth scale for suppressing the upper velocity in dry-limit slip [m].
        REAL(wp) :: upper_depth_gate=1.0E-3_wp

        !> Critical dimensionless Rouse threshold for particle lifting.
        REAL(wp) :: rouse_critical=2.5_wp

        !> Exponent controlling the Rouse-number lifting response.
        REAL(wp) :: rouse_exponent=1.5_wp

        !> Exponent for availability of the lower-layer solid inventory.
        REAL(wp) :: bed_availability_exponent=2.0_wp

        !> Sediment-to-carrier diffusivity ratio (dimensionless).
        REAL(wp) :: sediment_diffusivity_ratio=1.0_wp

        !> Maximum fraction of donor solid inventory withdrawn per source step [-].
        REAL(wp) :: elutriation_donor_cap=0.5_wp

        !> Critical Shields number for SHEAR_POWER mobilization [-].
        REAL(wp) :: shields_critical=-1.0_wp

        !> Exponent of the SHEAR_POWER Shields response [-].
        REAL(wp) :: shields_exponent=-1.0_wp

        !> Prescribed particle lifting distance in grain diameters [-].
        REAL(wp) :: lift_length_diameters=-1.0_wp

        !> Weight used for interfacial settling velocity interpolation [-].
        REAL(wp) :: settling_velocity_weight=1.0_wp

        !> Depth scale of the thin-layer plug blend [m].
        REAL(wp) :: settling_plug_thickness=0.02_wp

        !> Requested paired mass-transfer Lie integration method.
        CHARACTER(LEN=16) :: method='EXPLICIT'

        !> Lie source group assigned to paired mass transfer.
        INTEGER :: group=4
    END TYPE interlayer_mass_exchange_config_type

    !> Authoritative configuration of the L1/L2 mass-transfer source.
    TYPE(interlayer_mass_exchange_config_type), TARGET :: interlayer_mass_exchange
END MODULE interlayer_mass_exchange_parameters_2d
