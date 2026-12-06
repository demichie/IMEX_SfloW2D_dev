!> @file gas_transport_water.inc
!> @brief IAPWS 2008 Eq. 11, dilute gas viscosity only.
!> @details Included by the REAL and COMPLEX water-vapour functions. Evaluate the
!> IAPWS 2008 dilute-gas correlation using inverse reduced temperature
!> 647.096/T. Output is Pa s; no density correction is included.
        inv_tr=647.096_wp/temperature
        mu=1.0E-4_wp/SQRT(inv_tr)/(1.67752_wp+inv_tr*(2.20462_wp+inv_tr*(0.6366564_wp-inv_tr*0.241605_wp)))
