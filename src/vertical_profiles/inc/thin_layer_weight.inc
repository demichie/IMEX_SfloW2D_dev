!> @file thin_layer_weight.inc
!> @brief Evaluate the smoothstep activation weight in the validated thickness domain.
!> @details Included by both thin-layer weight functions. Set omega=0 below h_min,
!> omega=1 from h_min*transition_ratio upward, and cubic smoothstep
!> s**2*(3-2*s) in between. Real depth selects the branch.
        h_transition=h_min*transition_ratio

        IF (REAL(h,wp)<=h_min) THEN
            omega=0.0_wp
        ELSE IF (REAL(h,wp)>=h_transition) THEN
            omega=1.0_wp
        ELSE
            s=(h-h_min)/(h_transition-h_min)
            omega=s*s*(3.0_wp-2.0_wp*s)
        END IF
