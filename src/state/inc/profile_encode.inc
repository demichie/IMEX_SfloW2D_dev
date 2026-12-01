!> @file profile_encode.inc
!> @brief Map Cartesian primitives through the shared conservative profile moments.
        accepted=.FALSE.
        q=0.0_wp
        n=SIZE(x)
        x(:n-1)=[xs,xg]
        x(n)=1.0_wp-(SUM(xs)+SUM(xg))
        IF (REAL(x(n),wp)<0.0_wp) x(n)=0.0_wp
        cp=profile_specific_heats()
        IF (ANY(.NOT.profile_is_finite(cp)) .OR. ANY(cp<=0.0_wp)) RETURN
        IF (ANY(.NOT.profile_is_finite(qp))) RETURN
        w=[qp(idx_h),profile_norm(qp(idx_u),qp(idx_v)),qp(idx_T)]
        CALL profile_coefficients(profile,w,x,cp,mapped,accepted)
        IF (.NOT.accepted) RETURN
        mass=mapped(1)
        q(idx_totMassEqn)=mass
        q(idx_uEqn)=mapped(2)*qp(idx_u)
        q(idx_vEqn)=mapped(2)*qp(idx_v)
        q(idx_engyEqn)=mapped(3)
        q(idx_solid_first:idx_solid_last)=mapped(4:3+n_solid)
        q(idx_add_gas_first:idx_add_gas_last)=mapped(4+n_solid:n+2)
        IF (idx_stoch>0) q(idx_stoch)=mass*qp(idx_stoch)
        IF (idx_pore>0) q(idx_pore)=mass*qp(idx_pore)
        accepted=ALL(profile_is_finite(q))
