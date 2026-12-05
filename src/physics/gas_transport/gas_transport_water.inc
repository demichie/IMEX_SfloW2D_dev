!> @file gas_transport_water.inc
!> @brief IAPWS 2008 Eq. 11, dilute gas viscosity only.
        inv_tr=647.096_wp/temperature
        mu=1.0E-4_wp/SQRT(inv_tr)/(1.67752_wp+inv_tr*(2.20462_wp+inv_tr*(0.6366564_wp-inv_tr*0.241605_wp)))
