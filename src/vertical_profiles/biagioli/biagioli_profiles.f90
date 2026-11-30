!> @brief Analytic velocity and thermal moments for the Biagioli lava closure.
MODULE biagioli_profiles
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: biagioli_moments

CONTAINS

    !> @brief Evaluate exact depth moments and one-sided endpoint factors.
    !> @param[in] temperature Unweighted depth mean [K].
    !> @param[in] soil_temperature Undisturbed ground temperature [K].
    !> @param[in] n Ratio of flow depth to fluid thermal boundary thickness.
    !> @param[in] m Ratio of soil thermal boundary thickness to flow depth.
    !> @param[in] k_fl Lava conductivity [W/(m K)].
    !> @param[in] k_soil Soil conductivity [W/(m K)].
    !> @param[out] bulk Averages of f, f^2, T/Tmean and f*T/Tmean.
    !> @param[out] ends Bottom/top f and bottom/top T/Tmean.
    SUBROUTINE biagioli_moments(temperature,soil_temperature,n,m,k_fl,k_soil,bulk,ends)
        REAL(wp), INTENT(IN) :: temperature,soil_temperature,n,m,k_fl,k_soil
        REAL(wp), INTENT(OUT) :: bulk(4),ends(4)
        REAL(wp) :: phi,zeta,theta,tb,tt

        IF (MIN(temperature,soil_temperature,k_fl,k_soil)<=0.0_wp) ERROR STOP 'invalid thermal properties'
        IF (n<1.0_wp .OR. m<1.0_wp) ERROR STOP 'invalid thermal boundary thickness'
        phi=1.0_wp/(1.0_wp+n*m*k_fl/k_soil)
        zeta=1.0_wp/(1.0_wp-phi/(2.0_wp*n))
        tt=zeta*temperature+(1.0_wp-zeta)*soil_temperature
        tb=(1.0_wp-phi)*tt+phi*soil_temperature
        IF (MIN(tb,tt)<=0.0_wp) ERROR STOP 'nonpositive boundary temperature'
        theta=(4.0_wp*n-1.0_wp)/(8.0_wp*n**3)
        bulk=[1.0_wp,1.2_wp,1.0_wp,((1.0_wp-theta)*tt+theta*tb)/temperature]
        ends=[0.0_wp,1.5_wp,tb/temperature,tt/temperature]

    END SUBROUTINE biagioli_moments

END MODULE biagioli_profiles
