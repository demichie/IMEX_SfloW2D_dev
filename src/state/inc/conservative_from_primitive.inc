!> @file conservative_from_primitive.inc
!> @brief Compute conserved mass, momenta, thermal content and species from primitive variables.
!> @details Included by the REAL and COMPLEX uniform encoders after wet composition and
!> temperature have been validated. Compute mass per horizontal area M=rho_m*h,
!> momenta M*u and M*v, sensible heat M*cp_m*T and mass-weighted constituent
!> and optional scalar inventories. Reject a nonpositive mixture heat capacity.
    CALL evaluate_mixture(qp(idx_T),x_s,x_g,rho_m,inv_rho_m,rho_c,inv_rho_c,cp_m,cp_c,alpha_s,alpha_g)
    IF (REAL(cp_m,wp)<=0.0_wp) RETURN
    rho_h=rho_m*qp(idx_h)
    q(idx_totMassEqn)=rho_h
    q(idx_uEqn)=rho_h*qp(idx_u)
    q(idx_vEqn)=rho_h*qp(idx_v)
    q(idx_engyEqn)=rho_h*cp_m*qp(idx_T)
    q(idx_solid_first:idx_solid_last)=rho_h*x_s
    q(idx_add_gas_first:idx_add_gas_last)=rho_h*x_g
    IF (idx_stoch>0) q(idx_stoch)=rho_h*qp(idx_stoch)
    IF (idx_pore>0) q(idx_pore)=rho_h*qp(idx_pore)
