!> @file interpolate_tensor.inc
!> @brief Interpolate a real-valued scalar or tensor using multilinear coordinate weights.
!> @details Shared REAL/COMPLEX kernel; retain complex-step perturbations in the arithmetic.
        hi=0
        a(0,:)=1.0_wp
        a(1,:)=0.0_wp
        hi(:rank)=1
        a(0,:rank)=1.0_wp-weight(:rank)
        a(1,:rank)=weight(:rank)
        value=0.0_wp

        DO k=0,hi(3)
            DO j=0,hi(2)
                DO i=0,hi(1)
                    value=value+a(i,1)*a(j,2)*a(k,3)*data(lo(1)+i,lo(2)+j,lo(3)+k)
                END DO
            END DO
        END DO
