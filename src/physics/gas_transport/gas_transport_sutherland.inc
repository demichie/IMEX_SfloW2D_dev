!> @file gas_transport_sutherland.inc
!> @brief Shared single-component dynamic viscosity formula.
        mu=mu_ref*(temperature/t_ref)**1.5_wp*(t_ref+s)/(temperature+s)
