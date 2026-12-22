!> @file rheology_plastic_yield.inc
!> @brief Compute the frozen Plastic yield stress in Pa.
!> @details Multiply the layer strength in m2/s2 by the entry mixture density.
plastic_strength=state%rho_m*config%tau
