!> @file temperature_from_energy.inc
!> @brief Recover temperature from conservative thermal content and mixture heat capacity.
!> @details Included by uniform-column state and temperature decoders in REAL and COMPLEX.
!> For positive mass and mixture heat capacity, divide sensible thermal content
!> per horizontal area by their product to recover temperature in K. The callers
!> select the dry and admissibility branches; no profile correction is made here.
    T=q(idx_engyEqn)/(rho_h*cp_m)
