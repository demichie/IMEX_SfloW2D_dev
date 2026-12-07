!> @file velocity_from_momentum.inc
!> @brief Recover momentum velocities with the existing near-dry regularization.
!> @details Included by the uniform conservative decoders in REAL and COMPLEX. Divide
!> momentum by mass above the configured desingularization scale; below it use
!> the bounded regularized quotient. The real mass selects the branch and both
!> Cartesian components use the same denominator. Dry-state handling is upstream.
    IF (REAL(rho_h,wp)>eps_sing) THEN
        u=q(idx_uEqn)/rho_h
        v=q(idx_vEqn)/rho_h
    ELSE
        u=SQRT(2.0_wp)*rho_h*q(idx_uEqn)/SQRT(rho_h**4+eps_sing4)
        v=SQRT(2.0_wp)*rho_h*q(idx_vEqn)/SQRT(rho_h**4+eps_sing4)
    END IF
