!> @file thermal_cooling_rate.inc
!> @brief Shared convective and radiative cooling rate.
!> @details Included by full-state and temperature-only REAL/COMPLEX evaluators.
!> Return signed energy flux [W/m2] from fourth-power radiation and linear
!> convection relative to ambient temperature; coefficients are frozen.
        rate=-radiative*(temperature**4-ambient**4)-convective*(temperature-ambient)
