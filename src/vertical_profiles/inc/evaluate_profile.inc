!> @file evaluate_profile.inc
!> @brief Evaluate admissible tabulated moments and optional vertical boundary factors.
!> @details Included by both local table evaluators. Return exact unit moments on
!> uniform/thin branches, otherwise check depth, speed and material data.
!> Locate common coordinates and gas-phase composition once; evaluate each
!> present solid on its own nominal settling ratio and bound with the
!> upper envelope. Check local basal packing, residual carrier moments
!> and requested endpoint fractions before applying the common blend.
!> Conservative-only calls omit advective rows 2 and 4.
        ! Initialize all requested outputs before validating the physical and tabular domain.
        accepted=.FALSE.
        conservative_only_active=.FALSE.
        IF (PRESENT(conservative_only)) conservative_only_active=conservative_only
        stride=MERGE(2,1,conservative_only_active)
        bulk=1.0_wp
        solid=1.0_wp
        IF (conservative_only_active) THEN
            bulk(2:4:2)=0.0_wp
            solid(2:4:2,:)=0.0_wp
        END IF
        IF (PRESENT(ends)) ends=1.0_wp
        IF (PRESENT(factors)) factors=1.0_wp
        IF (.NOT.table%initialized) ERROR STOP 'profile table not initialized'
        n=table%n_solid
        IF (SIZE(x)<n+1 .OR. SIZE(rho)/=SIZE(x)) ERROR STOP 'profile material dimensions'
        IF (table%ratio_axis>0 .AND. SIZE(x)/=n+table%n_add_gas+1) RETURN
        IF (SIZE(solid,1)/=4 .OR. SIZE(solid,2)/=n) ERROR STOP 'profile moment dimensions'
        IF (PRESENT(factors)) THEN
            IF (SIZE(factors,1)/=2 .OR. SIZE(factors,2)/=n) ERROR STOP 'profile boundary dimensions'
        END IF

        ! Reject nonfinite or physically invalid coordinates and compositions before interpolation.
        IF (ANY(.NOT.profile_is_finite([h,speed,temperature]))) RETURN
        IF (ANY(.NOT.profile_is_finite(x)) .OR. ANY(.NOT.profile_is_finite(rho))) RETURN
        IF (REAL(h,wp)<0.0_wp .OR. REAL(speed,wp)<0.0_wp .OR. REAL(temperature,wp)<=0.0_wp) RETURN
        IF (ANY(REAL(x,wp)<0.0_wp) .OR. ANY(REAL(rho,wp)<=0.0_wp)) RETURN
        IF (ABS(REAL(SUM(x),wp)-1.0_wp)>1.0E-12_wp) RETURN
        ! Uniform and sufficiently thin layers require no table evaluation.
        IF (table%uniform .OR. REAL(h,wp)<=table%h_min) THEN
            accepted=.TRUE.
            RETURN
        END IF

        ! Do not extrapolate outside the validated depth or speed domain.
        IF (REAL(h,wp)>table%h_max) RETURN
        IF (table%ratio_axis>0) THEN
            IF (REAL(speed,wp)<table%speed_min .OR. REAL(speed,wp)>table%speed_max) RETURN
        END IF

        CALL mean_volume_fractions(x,rho,rho_m,alpha)
        x_s_tot=SUM(x(:n))
        coord=0.0_wp
        coord(AX_H)=h
        coord(AX_T)=temperature
        coord(AX_X)=x_s_tot
        x_c=SUM(x(n+1:))
        vertices=1
        composition_weight=0.0_wp
        composition_weight(1)=1.0_wp

        IF (table%composition_axis>0) THEN
            IF (REAL(x_c,wp)<=0.0_wp) RETURN
            CALL simplex_stencil(table%composition_subdivisions,x(n+1:n+table%n_add_gas)/x_c,                          &
                vertices,composition_weight,ok)
            IF (.NOT.ok) RETURN
        END IF

        IF (REAL(x_s_tot,wp)>0.0_wp) THEN
            rho_c=rho(n+1)
            IF (SIZE(x)>n+1) THEN
                ! All carrier constituents share the same normalized local volume profile.
                IF (REAL(x_c,wp)<=0.0_wp) RETURN
                rho_c=x_c/SUM(x(n+1:)/rho(n+1:))
            END IF
            coord(AX_B)=1.0_wp-rho_c*SUM(x(:n)/rho(:n))/x_s_tot
        END IF
        lo=1
        weight=0.0_wp

        ! Locate common coordinates once; settling ratios are class-specific.
        DO d=1,SIZE(table%axes)
            i=table%axes(d)%kind
            IF (i==AX_RATIO .OR. i==AX_COMP) CYCLE
            IF (REAL(x_s_tot,wp)==0.0_wp .AND. (i==AX_X .OR. i==AX_B)) THEN
                ! At the solid-free reduced-coordinate origin, changing solid composition
                ! has no unique density contrast. Only fixed-composition perturbations apply.
                IF (ANY(x(:n)/=0.0_wp)) RETURN
                CYCLE
            END IF
            CALL locate_interval(table%axes(d)%nodes,coord(i),lo(d),weight(d),ok)
            IF (.NOT.ok) RETURN
        END DO

        IF (.NOT.conservative_only_active) THEN
            bulk(2)=field_value(table,table%bulk(2),lo,weight)
            bulk(4)=field_value(table,table%bulk(4),lo,weight)
        END IF
        IF (PRESENT(ends)) THEN
            DO i=1,4
                ends(i)=field_value(table,table%ends(i),lo,weight)
            END DO
        END IF

        limit=0.0_wp
        ! Evaluate each present solid and accumulate the conservative basal bound.
        DO i=1,n
            IF (x(i)==0.0_wp) CYCLE
            IF (table%ratio_axis>0) THEN
                d=table%ratio_axis
                settling_ratio=settling_lookup_value(table,table%numerator(i),lo,weight,vertices,                      &
                    composition_weight)/speed
                settling_ratio_upper=settling_lookup_value(table,table%upper(i),lo,weight,vertices,                    &
                    composition_weight)/speed
                CALL locate_interval(table%axes(d)%nodes,settling_ratio_upper,lo(d),weight(d),ok)
                IF (.NOT.ok) RETURN
                upper_bound=REAL(field_value(table,table%bound,lo,weight),wp)
                CALL locate_interval(table%axes(d)%nodes,settling_ratio,lo(d),weight(d),ok)
                IF (.NOT.ok) RETURN
                bound=MAX(upper_bound,REAL(field_value(table,table%bound,lo,weight),wp))
                limit=limit+REAL(alpha(i),wp)*bound
            END IF

            DO j=1,4,stride
                solid(j,i)=field_value(table,table%solid(j,i),lo,weight)
            END DO

            IF (PRESENT(factors)) THEN
                DO j=1,2
                    factors(j,i)=field_value(table,table%factors(j,i),lo,weight)
                END DO
            END IF
        END DO

        ! Reject basal overpacking or inconsistent residual carrier moments before blending.
        IF (table%domain==DOMAIN_BASAL .AND. limit>table%solid_limit) RETURN
        carrier_moments=bulk-MATMUL(solid,alpha(:n))
        IF (ANY(REAL(carrier_moments,wp)<-1.0E-12_wp)) RETURN
        IF (REAL(x_c,wp)==0.0_wp .AND. MAXVAL(ABS(REAL(carrier_moments,wp)))>1.0E-12_wp) RETURN

        IF (PRESENT(factors)) THEN
            IF (ANY(REAL(MATMUL(factors,alpha(:n)),wp)>1.0_wp+1.0E-12_wp)) RETURN
        END IF

        ! Apply the same smooth thin-layer transition to all requested moment and endpoint factors.
        profile_weight=thin_layer_weight(h,table%h_min,table%transition_ratio)
        CALL blend_profile_moments(profile_weight,bulk,solid,conservative_only_active)
        IF (PRESENT(ends)) ends=blend_boundary_factor(profile_weight,ends)
        IF (PRESENT(factors)) factors=blend_boundary_factor(profile_weight,factors)
        accepted=.TRUE.
