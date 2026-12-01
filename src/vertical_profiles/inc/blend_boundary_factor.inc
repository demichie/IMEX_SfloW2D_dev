!> @file blend_boundary_factor.inc
!> @brief Blend a normalized vertical boundary factor with the uniform-profile limit.
!> @details Shared REAL/COMPLEX kernel; preserve exact limiting branches.
        IF (REAL(omega,wp)==0.0_wp) THEN
            blended=1.0_wp
        ELSE IF (REAL(omega,wp)==1.0_wp) THEN
            blended=factor
        ELSE
            blended=(1.0_wp-omega)+omega*factor
        END IF
