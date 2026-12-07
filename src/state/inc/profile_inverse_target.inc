!> @file profile_inverse_target.inc
!> @brief Form the scalar inverse target from the canonical Cartesian conservative state.
!> @details Included by both profile decoders. Use the already closed composition of
!> the uniform seed to assemble the target mass, momentum magnitude, thermal
!> content and constituent inventories, including residual carrier. Keep the
!> original Cartesian conservative state unchanged. The real uniform seed
!> initializes the nonlinear inverse; the complex target carries derivatives.
        accepted=.FALSE.
        IF (ANY(.NOT.profile_is_finite(q)) .OR. ANY(.NOT.profile_is_finite(qp))) RETURN
        n=SIZE(x)
        rho_h=q(idx_totMassEqn)
        x(:n-1)=[qp(idx_solid_first:idx_solid_last),qp(idx_add_gas_first:idx_add_gas_last)]
        x(n)=1.0_wp-(SUM(x(:n_solid))+SUM(x(n_solid+1:n-1)))
        IF (REAL(x(n),wp)<0.0_wp) x(n)=0.0_wp
        cp=profile_specific_heats()
        IF (ANY(.NOT.profile_is_finite(cp)) .OR. ANY(cp<=0.0_wp)) RETURN
        ! The scalar solver needs momentum magnitude, not its Cartesian direction.
        target(1)=rho_h
        target(2)=profile_norm(q(idx_uEqn),q(idx_vEqn))
        target(3)=q(idx_engyEqn)
        target(4:)=rho_h*x
        seed=[REAL(qp(idx_h),wp),HYPOT(REAL(qp(idx_u),wp),REAL(qp(idx_v),wp)),REAL(qp(idx_T),wp)]
