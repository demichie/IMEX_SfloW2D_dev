!> @brief Composite Gaussian quadrature for normalized vertical columns.
MODULE table_quadrature
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: column_grid

CONTAINS

    !> @brief Construct a quadrature grid on [0,1] with an optional profile transition.
    !> @param[in] panels Number of panels per nonempty interval.
    !> @param[in] split Transition coordinate in [0,1].
    !> @param[out] z Quadrature coordinates (dimensionless).
    !> @param[out] w Quadrature weights, including the coordinate Jacobian.
    SUBROUTINE column_grid(panels,split,z,w)
        INTEGER, INTENT(IN) :: panels
        REAL(wp), INTENT(IN) :: split
        REAL(wp), ALLOCATABLE, INTENT(OUT) :: z(:),w(:)
        REAL(wp), PARAMETER :: nodes(4)=[0.1834346424956498_wp,0.5255324099163290_wp,                                  &
            0.7966664774136267_wp,0.9602898564975363_wp]
        REAL(wp), PARAMETER :: weights(4)=[0.3626837833783620_wp,0.3137066458778873_wp,                                &
            0.2223810344533745_wp,0.1012285362903763_wp]
        REAL(wp) :: edge(3),left,right,t,half,mid
        INTEGER :: segments,j,p,k,sgn,i

        IF (panels<1 .OR. split<0.0_wp .OR. split>1.0_wp) ERROR STOP 'invalid quadrature grid'
        edge=[0.0_wp,split,1.0_wp]
        segments=2

        IF (split==0.0_wp .OR. split==1.0_wp) THEN
            edge(2)=1.0_wp
            segments=1
        END IF

        ALLOCATE(z(8*panels*segments),w(8*panels*segments))
        half=0.5_wp/REAL(panels,wp)
        i=0

        ! The fourth-power map resolves endpoint power laws and sharp basal gradients.
        DO j=1,segments
            left=edge(j)
            right=edge(j+1)

            DO p=1,panels
                mid=REAL(2*p-1,wp)*half

                DO k=1,4
                    DO sgn=-1,1,2
                        t=mid+REAL(sgn,wp)*half*nodes(k)
                        i=i+1
                        z(i)=left+(right-left)*t**4
                        w(i)=weights(k)*half*(right-left)*4.0_wp*t**3
                    END DO
                END DO
            END DO
        END DO

    END SUBROUTINE column_grid

END MODULE table_quadrature
