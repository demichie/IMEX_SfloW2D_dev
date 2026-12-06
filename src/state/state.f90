!> @file state.f90
!> @brief Public facade for the canonical state modules.
!> @details Collects the state interfaces in one import for consumers without
!> duplicating the underlying data or physical kernels.

!> @brief Canonical state API facade, exposing the physical and numerical representations.
!*******************************************************************************
!> @details Re-export the canonical state types, grid fields, mixture thermodynamics,
!> composition, primitive/conservative conversions and physical-state builders.
!> This facade contains no independent storage or alternative physical formulas;
!> implementations and ownership remain in the imported modules.
!*******************************************************************************
MODULE state
    USE state_types
    USE state_fields
    USE state_mixture
    USE state_conversions
    USE state_physical
    USE state_composition
    IMPLICIT NONE
    PUBLIC
END MODULE state
