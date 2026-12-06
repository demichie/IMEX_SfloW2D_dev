!> @file biagioli_temperature_integral.inc
!> @brief Shared REAL/COMPLEX partial-depth integral using effective thermal endpoints.
!> @details Included by both partial-depth integral procedures. Use the already
!> blended temperature endpoints of the local closure. Integrate the linear
!> ramp of depth h/n and its constant upper portion analytically. Full-depth
!> withdrawal uses T*h exactly; uniform temperature uses T*depth. Reject
!> negative depth, extrapolation or invalid thermal data.
        accepted=.FALSE.
        integral=0.0_wp

        IF (ANY(.NOT.profile_is_finite([h,depth,temperature,ends(3:4)]))) RETURN
        IF (.NOT.profile_is_finite(n)) RETURN
        IF (REAL(h,wp)<=0.0_wp .OR. REAL(temperature,wp)<=0.0_wp .OR. n<1.0_wp) RETURN
        IF (REAL(depth,wp)<0.0_wp .OR. REAL(depth,wp)>REAL(h,wp)) RETURN
        IF (MINVAL(REAL(ends(3:4),wp))<=0.0_wp) RETURN

        ! Full removal transfers the entire mean-temperature inventory exactly.
        IF (depth==h) THEN
            integral=temperature*h
        ELSE IF (ALL(ends(3:4)==1.0_wp)) THEN
            integral=temperature*depth
        ELSE
            delta=h/n
            IF (REAL(delta,wp)<=0.0_wp) RETURN
            tb=temperature*ends(3)
            tt=temperature*ends(4)

            IF (REAL(depth,wp)<=REAL(delta,wp)) THEN
                integral=depth*(tb+0.5_wp*(tt-tb)*(depth/delta))
            ELSE
                integral=0.5_wp*(tb+tt)*delta+tt*(depth-delta)
            END IF
        END IF

        accepted=profile_is_finite(integral) .AND. REAL(integral,wp)>=0.0_wp
