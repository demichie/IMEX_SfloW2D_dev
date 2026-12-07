!> @file profile_encode.inc
!> @brief Map Cartesian primitives through the shared conservative profile moments.
!> @details Included by encode_profile_real and encode_profile_complex. Close the
!> residual carrier fraction and form scalar profile coordinates from depth,
!> geometric speed and temperature. Evaluate the shared moment map, then use
!> its unit-speed momentum coefficient for both Cartesian momentum components.
!> Map species inventories and optional advective corrections to equation order;
!> optional mass-specific scalars use the mass coefficient.
        accepted=.FALSE.
        q=0.0_wp
        n=SIZE(x)
        x(:n-1)=[x_s,x_g]
        x(n)=1.0_wp-(SUM(x_s)+SUM(x_g))
        IF (REAL(x(n),wp)<0.0_wp) x(n)=0.0_wp
        cp=profile_specific_heats()
        IF (ANY(.NOT.profile_is_finite(cp)) .OR. ANY(cp<=0.0_wp)) RETURN
        IF (ANY(.NOT.profile_is_finite(qp))) RETURN
        w=[qp(idx_h),profile_norm(qp(idx_u),qp(idx_v)),qp(idx_T)]
        IF (PRESENT(coefficients)) THEN
            CALL profile_coefficients(profile,w,x,cp,mapped,accepted,advective)
        ELSE
            CALL profile_coefficients(profile,w,x,cp,mapped,accepted)
        END IF
        IF (.NOT.accepted) RETURN
        ! Recover Cartesian inventories from the scalar moment map.
        rho_h=mapped(1)
        q(idx_totMassEqn)=rho_h
        q(idx_uEqn)=mapped(2)*qp(idx_u)
        q(idx_vEqn)=mapped(2)*qp(idx_v)
        q(idx_engyEqn)=mapped(3)
        q(idx_solid_first:idx_solid_last)=mapped(4:3+n_solid)
        q(idx_add_gas_first:idx_add_gas_last)=mapped(4+n_solid:n+2)
        IF (idx_stoch>0) q(idx_stoch)=rho_h*qp(idx_stoch)
        IF (idx_pore>0) q(idx_pore)=rho_h*qp(idx_pore)
        accepted=ALL(profile_is_finite(q))

        IF (PRESENT(coefficients)) THEN
            ! Translate scalar advective moments into the Cartesian equation layout.
            coefficients(idx_totMassEqn)=advective(1)
            coefficients(idx_uEqn)=advective(2)
            coefficients(idx_vEqn)=advective(2)
            coefficients(idx_engyEqn)=advective(3)
            coefficients(idx_solid_first:idx_solid_last)=advective(4:3+n_solid)
            coefficients(idx_add_gas_first:idx_add_gas_last)=advective(4+n_solid:n+2)
            ! Mass-specific optional scalars keep their existing uniform local value.
            IF (idx_stoch>0) coefficients(idx_stoch)=advective(1)
            IF (idx_pore>0) coefficients(idx_pore)=advective(1)
        END IF
