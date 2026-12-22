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
        ! Form the regularized inverse mass before multiplying a near-rest
        ! momentum. Otherwise even a representable velocity can round to zero.
        u=(SQRT(2.0_wp)*rho_h/SQRT(rho_h**4+eps_sing4))*q(idx_uEqn)
        v=(SQRT(2.0_wp)*rho_h/SQRT(rho_h**4+eps_sing4))*q(idx_vEqn)
    END IF
