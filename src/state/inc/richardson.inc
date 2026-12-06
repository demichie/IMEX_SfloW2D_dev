!> @file richardson.inc
!> @brief Compute the depth-averaged Richardson number with a large-value cap.
!> @details Included by the REAL and COMPLEX Richardson helpers. Evaluate the signed
!> reduced gravity times flow depth divided by horizontal speed squared, using
!> zero at rest and capping large positive values at 1e15 before division.
!> The real part selects the branch, retaining the complex quotient where active.
    speed2=u**2+v**2
    ri=0.0_wp
    IF (REAL(speed2,wp)>0.0_wp) THEN
        IF (REAL(red_grav*h/1.0E15_wp,wp)>REAL(speed2,wp)) THEN
            ri=1.0E15_wp
        ELSE
            ri=red_grav*h/speed2
        END IF
    END IF
