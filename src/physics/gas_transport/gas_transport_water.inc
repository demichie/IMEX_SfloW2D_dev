!> @file gas_transport_water.inc
!> @brief IAPWS 2008 Eq. 11, dilute gas viscosity only.
!> @details Included by the REAL and COMPLEX water-vapour functions. Evaluate the
!> IAPWS 2008 dilute-gas correlation using inverse reduced temperature
!> 647.096/T. Output is Pa s; no density correction is included.
        ! Use the IAPWS critical temperature to form the inverse reduced temperature.
        inverse_reduced_temperature=647.096_wp/temperature
        ! Evaluate only the dilute-gas contribution in Pa s, preserving its complex
        ! continuation when temperature carries an imaginary perturbation.
        mu=1.0E-4_wp/SQRT(inverse_reduced_temperature)/(1.67752_wp+inverse_reduced_temperature*(2.20462_wp+            &
            inverse_reduced_temperature*(0.6366564_wp-inverse_reduced_temperature*0.241605_wp)))
