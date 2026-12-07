!> @file gas_transport_sutherland.inc
!> @brief Shared single-component dynamic viscosity formula.
!> @details Included by REAL and COMPLEX elemental Sutherland functions. Read absolute
!> temperature and the reference viscosity, reference temperature and Sutherland
!> constant; return dynamic viscosity [Pa s].
        ! Apply the Sutherland temperature scaling and molecular-interaction correction.
        ! The validated domain requires positive temperature and temperature sums.
        mu=mu_ref*(temperature/t_ref)**1.5_wp*(t_ref+s)/(temperature+s)
