!> @file profile_inverse_direction.inc
!> @brief Restore Cartesian velocity and all transported fractions after scalar inversion.
!> @details Included after the REAL or COMPLEX scalar inverse converges. Recover the
!> Cartesian velocity by multiplying the recovered speed by the momentum
!> direction. At zero real momentum use the finite unit-speed coefficient
!> for nonzero perturbations, rather than differentiating the norm at its
!> singular origin. Publish depth, temperature and species fractions and
!> accept only a finite primitive vector.
        IF (REAL(target(2),wp)>0.0_wp) THEN
            qp(idx_u)=w(2)*(q(idx_uEqn)/target(2))
            qp(idx_v)=w(2)*(q(idx_vEqn)/target(2))
        ELSE
            ! At zero real momentum use its finite linear vector coefficient.
            ! This preserves both independent Cartesian complex-step derivatives.
            qp(idx_u)=0.0_wp
            qp(idx_v)=0.0_wp

            IF (q(idx_uEqn)/=0.0_wp .OR. q(idx_vEqn)/=0.0_wp) THEN
                CALL profile_coefficients(profile,w,x,cp,mapped,accepted)
                IF (.NOT.accepted) RETURN
                qp(idx_u)=q(idx_uEqn)/mapped(2)
                qp(idx_v)=q(idx_vEqn)/mapped(2)
            END IF
        END IF

        ! Publish the recovered means and composition after restoring velocity.
        qp(idx_h)=w(1)
        qp(idx_T)=w(3)
        qp(idx_solid_first:idx_solid_last)=x(:n_solid)
        qp(idx_add_gas_first:idx_add_gas_last)=x(n_solid+1:n-1)
        accepted=ALL(profile_is_finite(qp))
