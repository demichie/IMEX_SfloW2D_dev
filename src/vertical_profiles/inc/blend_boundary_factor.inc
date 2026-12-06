!> @file blend_boundary_factor.inc
!> @brief Blend a normalized vertical boundary factor with the uniform-profile limit.
!> @details Included by the REAL and COMPLEX boundary-factor functions. Blend the
!> endpoint of a unit-mean profile linearly toward unity. Select exact
!> limiting branches on the real activation weight.
        IF (REAL(omega,wp)==0.0_wp) THEN
            blended=1.0_wp
        ELSE IF (REAL(omega,wp)==1.0_wp) THEN
            blended=factor
        ELSE
            blended=(1.0_wp-omega)+omega*factor
        END IF
