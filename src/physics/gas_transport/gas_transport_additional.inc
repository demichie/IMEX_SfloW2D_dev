!> @file gas_transport_additional.inc
!> @brief Shared additional-gas dynamic viscosity selection.
!> @details Included by the REAL and COMPLEX additional-species dispatch functions.
!> Select dilute water vapour or the fixed CO2 Sutherland coefficients.
!> Reject unrecognized names; the input parser validates the catalog.
        SELECT CASE(TRIM(model))
        CASE('H2O')
            mu=water_vapour_viscosity(temperature)
        CASE('CO2')
            mu=sutherland_viscosity(temperature,1.370E-5_wp,273.0_wp,222.0_wp)
        CASE DEFAULT
            ERROR STOP 'Invalid additional-gas viscosity law'
        END SELECT
