!> @file gas_transport_additional.inc
!> @brief Shared additional-gas dynamic viscosity selection.
!> @details Included by the REAL and COMPLEX additional-species dispatch functions.
!> Select dilute water vapour or the fixed CO2 Sutherland coefficients.
!> Reject unrecognized names; the input parser validates the catalog.
        ! Select the pure-species correlation explicitly from the configured catalog.
        SELECT CASE(TRIM(model))
        CASE('H2O')
            ! Use the zero-density IAPWS term, with no critical or condensation correction.
            mu_dyn=water_vapour_viscosity(T)
        CASE('CO2')
            ! Use the prescribed CO2 reference viscosity, temperature and Sutherland constant.
            mu_dyn=sutherland_viscosity(T,1.370E-5_wp,273.0_wp,222.0_wp)
        CASE DEFAULT
            ! Unknown laws must not silently fall back to air properties.
            ERROR STOP 'Invalid additional-gas viscosity law'
        END SELECT
