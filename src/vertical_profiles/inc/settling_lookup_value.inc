!> @file settling_lookup_value.inc
!> @brief Shared terminal-speed interpolation for the degenerate and packed composition mesh.
!> @details Included by both terminal-speed lookup routines. For pure air delegate
!> to the standard field evaluator. For mixtures combine packed composition
!> vertices at each of two temperature knots using barycentric weights,
!> then interpolate in temperature. Preserve the selected local tangent.
        IF (table%composition_axis==0) THEN
            value=field_value(table,field,lo,weight)
            RETURN
        END IF

        t=lo(table%temperature_axis)
        wt=weight(table%temperature_axis)
        lower=0.0_wp
        upper=0.0_wp

        ! Interpolate the same composition cell at both temperature endpoints.
        DO j=1,table%n_add_gas+1
            lower=lower+composition_weight(j)*table%fields(field)%values(vertices(j),t,1)
            upper=upper+composition_weight(j)*table%fields(field)%values(vertices(j),t+1,1)
        END DO

        value=(1.0_wp-wt)*lower+wt*upper
