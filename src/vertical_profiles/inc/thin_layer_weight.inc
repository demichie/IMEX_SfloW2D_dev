        h_transition=h_min*transition_ratio

        IF (REAL(h,wp)<=h_min) THEN
            omega=0.0_wp
        ELSE IF (REAL(h,wp)>=h_transition) THEN
            omega=1.0_wp
        ELSE
            s=(h-h_min)/(h_transition-h_min)
            omega=s*s*(3.0_wp-2.0_wp*s)
        END IF
