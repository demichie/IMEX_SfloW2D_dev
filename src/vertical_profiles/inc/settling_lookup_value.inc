!> @file settling_lookup_value.inc
!> @brief Shared terminal-speed interpolation for the degenerate and packed composition mesh.
        IF (table%composition_axis==0) THEN
            value=field_value(table,field,lo,weight)
            RETURN
        END IF

        t=lo(table%temperature_axis)
        wt=weight(table%temperature_axis)
        lower=0.0_wp
        upper=0.0_wp

        DO j=1,table%n_add_gas+1
            lower=lower+composition_weight(j)*table%fields(field)%values(vertices(j),t,1)
            upper=upper+composition_weight(j)*table%fields(field)%values(vertices(j),t+1,1)
        END DO

        value=(1.0_wp-wt)*lower+wt*upper
