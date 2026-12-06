!> @file substrate_parameters_2d.f90
!> @brief Shared substrate configuration and material properties.
!> @details Defines ground thermal properties, erodible-bed input and porosity data.
!> Mobile layers share this configuration; evolving inventories and terrain
!> are owned by the state and geometry modules.

!> @brief Canonical SHARED terrain configuration and derived substrate properties.
!> @details One substrate is used by all material layers. Dynamic bed inventories
!>          and topographic geometry remain owned by the simulation state/geometry.
MODULE substrate_parameters_2d
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: substrate_config_type, substrate, erodible_fract, coeff_porosity

    !> @brief Shared terrain and erodible-bed configuration (no layer-specific copies).
    TYPE :: substrate_config_type
        REAL(wp) :: T_ground=-1.0_wp              !< Ground temperature [K].
        !> Ground thermal conductivity [W/(m K)] for lava basal conduction.
        REAL(wp) :: thermal_conductivity=-1.0_wp
        REAL(wp) :: erodible_porosity=-1.0_wp     !< Pore volume fraction of the bed.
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

    TYPE(substrate_config_type), TARGET :: substrate

    !> Canonical class fractions are kept outside the derived type because gfortran
    !> NAMELIST input cannot read a derived object with ALLOCATABLE components.
    !> The array is allocated to n_solid before SUBSTRATE_PARAMETERS is read.
    REAL(wp), ALLOCATABLE :: erodible_fract(:)

    !> Derived values, not independent input parameters.
    REAL(wp) :: coeff_porosity=0.0_wp
END MODULE substrate_parameters_2d
