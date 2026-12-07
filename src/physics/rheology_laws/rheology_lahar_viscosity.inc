!> @file rheology_lahar_viscosity.inc
!> @brief Shared temperature- and solids-dependent lahar dynamic viscosity.
!> @details Included by the REAL and COMPLEX dynamic-viscosity functions. Convert T
!> from kelvin to Celsius, select the water-viscosity correlation at 20 C
!> using real temperature, and multiply by exp(beta1*alphas_tot). Callers
!> supply local arithmetic-kind intermediates; output viscosity is in Pa s.
!> Shared REAL/COMPLEX lahar carrier viscosity correlation.
!> The caller declares T, alphas_tot, fluid_viscosity, temperature_celsius, cold_water_exponent,
!> warm_water_exponent and water_viscosity_scale
!> using the same REAL or COMPLEX kind, with the layer-specific config in scope.
! The empirical water-viscosity correlation is expressed in degrees Celsius.
temperature_celsius = T - 273.15_wp

! The real temperature selects the branch at 20 deg C; retain imaginary perturbations within it.
IF (REAL(temperature_celsius,wp) .LT. 20.0_wp) THEN
    cold_water_exponent = 1301.0_wp / (998.333_wp + 8.1855_wp *                                                        &
        (temperature_celsius - 20.0_wp) + 0.00585_wp *                                                                 &
        (temperature_celsius - 20.0_wp)**2) - 1.30223_wp
    water_viscosity_scale = config%alpha1_coeff * 1.0E-3_wp * 10.0_wp**cold_water_exponent
ELSE
    ! Evaluate the warm-water branch of the empirical correlation.
    warm_water_exponent = (1.3272_wp * (20.0_wp - temperature_celsius)                                                 &
        - 0.001053_wp * (temperature_celsius - 20.0_wp)**2)                                                            &
        / (temperature_celsius + 105.0_wp)
    water_viscosity_scale = config%alpha1_coeff * 1.002E-3_wp * 10.0_wp**warm_water_exponent
END IF

! Multiply the scaled water viscosity by the exponential concentration enhancement.
fluid_viscosity = water_viscosity_scale * EXP(config%beta1 * alphas_tot)
