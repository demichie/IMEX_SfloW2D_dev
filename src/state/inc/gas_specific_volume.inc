!> @file gas_specific_volume.inc
!> @brief Compute ideal-gas specific volume from temperature and gas constant.
!> @details Included by the elemental ideal-gas helpers for REAL and COMPLEX arguments.
!> At configured pressure p, specific volume is R T/p in m3/kg. The caller
!> supplies temperature in K and the material gas constant in J/(kg K).
!> Both arithmetic paths use the same expression with fixed reference pressure.
    inv_rho=gas_const*T*inv_pres
