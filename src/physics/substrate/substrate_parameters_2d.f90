!> @file substrate_parameters_2d.f90
!> @brief Shared substrate configuration and material properties.
!> @details Defines ground thermal properties, erodible-bed input and porosity data.
!> Mobile layers share this configuration; evolving inventories and terrain
!> are owned by the state and geometry modules.

!> @brief Shared substrate material properties and terrain input configuration.
!> @details All mobile layers interact with one underlying terrain. The prescribed
!> ground temperature and conductivity define the external thermal contact;
!> porosity and solid composition define the partition of erodible bed volume
!> between pore carrier and solids. Evolving bed inventories and terrain geometry
!> are not stored in this configuration.
MODULE substrate_parameters_2d
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: substrate_config_type, substrate, erodible_fract, coeff_porosity

    !> @brief Material properties and input controls of the common substrate.
    !> @details Negative material-property defaults denote unspecified input values,
    !> not admissible physical properties. Activation and validation belong to setup.
    TYPE :: substrate_config_type
        !> Prescribed ground temperature used by the thermal contact closure [K].
        REAL(wp) :: T_ground=-1.0_wp

        !> Ground thermal conductivity [W/(m K)] for lava basal conduction.
        REAL(wp) :: thermal_conductivity=-1.0_wp

        !> Pore-carrier volume divided by total erodible-bed volume [-].
        REAL(wp) :: erodible_porosity=-1.0_wp

        !> Path to the common terrain DEM input file.
        CHARACTER(LEN=40) :: topography_file='topography_dem.asc'

        !> Optional raster supplying erodible substrate information.
        CHARACTER(LEN=40) :: erodible_file=''

        !> Initial globally configured erodible-bed thickness [m].
        REAL(wp) :: initial_erodible_thickness=-1.0_wp

        !> Enable changes of terrain geometry from accepted substrate transfers.
        LOGICAL :: topo_change_flag=.FALSE.

        !> Enable substrate inventories associated with deposition.
        LOGICAL :: erodible_deposit_flag=.FALSE.
    END TYPE substrate_config_type

    !> Authoritative substrate configuration shared by all material layers.
    TYPE(substrate_config_type), TARGET :: substrate

    !> Solid volume fractions by grain class relative to total bed solid volume [-].
    !> Stored separately for NAMELIST input with runtime-dependent n_solid;
    !> this is the authoritative input composition, not the evolving bed inventory.
    REAL(wp), ALLOCATABLE :: erodible_fract(:)

    !> Derived pore-to-solid volume ratio, porosity/(1-porosity) [-].
    !> Converts deposited solid volume to associated pore-carrier volume.
    REAL(wp) :: coeff_porosity=0.0_wp
END MODULE substrate_parameters_2d
