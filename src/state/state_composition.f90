!> @file state_composition.f90
!> @brief Composition closure and conservative mass positivity.
!> @details Provides distinct composition checks for decoded cells and reconstructed
!> traces, plus a timestep bound preserving the nonnegative mass inventories.

!> @brief Conservative mass budgets and closure of mass-fraction compositions.
!> @details The residual carrier is inferred from total mass minus the transported
!> solid and additional gas masses. Decoded cell compositions tolerate only
!> roundoff-scale closure defects; face traces may be normalized after reconstruction.
!> Conservative inventories are checked without clipping. A spatial timestep bound
!> prevents removal of more mass than is available for any constituent.
MODULE state_composition
    USE parameters_2d, ONLY : wp,n_solid,n_add_gas,n_eqns
    USE parameters_2d, ONLY : idx_totMassEqn,idx_solidEqn_first,idx_solidEqn_last,                                     &
        idx_add_gas_first,idx_add_gas_last
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    IMPLICIT NONE
    PRIVATE
    !> Dimensionless tolerance for negative roundoff and cell composition overfill.
    REAL(wp), PARAMETER :: tol=4096.0_wp*EPSILON(1.0_wp)
    PUBLIC :: close_composition, normalize_face_composition, conservative_mass_admissible
    PUBLIC :: conservative_mass_timestep
    INTERFACE close_composition
        MODULE PROCEDURE close_composition_real, close_composition_complex
    END INTERFACE
CONTAINS

    !> @brief Close REAL mass fractions without removing positive trace species.
    !> @details Positive trace species are retained; only negative roundoff is clipped.
    !> Reject materially negative fractions or a total above unity by more than tol.
    !> Normalize a small overfill, leaving the residual carrier nonnegative.
    !> @param[inout] x_s Solid mass fractions, with n_solid entries; may be clipped or normalized.
    !> @param[inout] x_g Additional-gas mass fractions, with n_add_gas entries; may be normalized.
    !> @return True if the corresponding mass-closure conditions are satisfied.
    LOGICAL FUNCTION close_composition_real(x_s,x_g)
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp), INTENT(INOUT)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp), INTENT(INOUT)  :: x_g(n_add_gas)

        !> Sum of explicit solid and additional-gas mass fractions [-]; real branch selector.
        REAL(wp) :: x_explicit_tot
        close_composition_real=.FALSE.
        ! Reject materially negative species before clipping roundoff.
        IF (ANY(x_s < -tol) .OR. ANY(x_g < -tol)) RETURN
        ! Retain every positive species fraction, including sub-roundoff values.
        ! The historical source-state closure only clipped negative roundoff;
        ! zeroing positive solids would suppress near-depleted settling rates.
        x_s=MAX(x_s,0.0_wp)
        x_g=MAX(x_g,0.0_wp)
        x_explicit_tot=SUM(x_s)+SUM(x_g)
        ! Unlike face traces, decoded cell inventories may not have a material overfill.
        IF (x_explicit_tot>1.0_wp+tol) RETURN

        IF (x_explicit_tot>1.0_wp) THEN
            x_s=x_s/x_explicit_tot; x_g=x_g/x_explicit_tot
        END IF

        close_composition_real=.TRUE.
    END FUNCTION close_composition_real

    !> @brief Close COMPLEX mass fractions while preserving complex-step derivatives.
    !> @details Composition branches use REAL parts; surviving imaginary steps remain active.
    !> Zero the derivative of a clipped negative fraction. For roundoff overfill,
    !> divide by the full complex sum so the normalization is differentiated.
    !> @param[inout] x_s Solid mass fractions, with n_solid entries; may be clipped or normalized.
    !> @param[inout] x_g Additional-gas mass fractions, with n_add_gas entries; may be normalized.
    !> @return True if the corresponding mass-closure conditions are satisfied.
    LOGICAL FUNCTION close_composition_complex(x_s,x_g)
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp), INTENT(INOUT)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp), INTENT(INOUT)  :: x_g(n_add_gas)

        !> Sum of explicit solid and additional-gas mass fractions [-]; real branch selector.
        REAL(wp) :: x_explicit_tot

        !> Complex sum of explicit mass fractions, retaining the normalization derivative [-].
        COMPLEX(wp) :: x_explicit_tot_complex
        close_composition_complex=.FALSE.
        ! Select admissibility from the unperturbed real composition.
        IF (ANY(REAL(x_s,wp)<-tol) .OR. ANY(REAL(x_g,wp)<-tol)) RETURN
        ! As in REAL, clip only roundoff-negative species. A clipped
        ! fraction has a zero local derivative; others retain complex steps.
        WHERE (REAL(x_s,wp)<0.0_wp) x_s=(0.0_wp,0.0_wp)
        WHERE (REAL(x_g,wp)<0.0_wp) x_g=(0.0_wp,0.0_wp)
        x_explicit_tot=SUM(REAL(x_s,wp))+SUM(REAL(x_g,wp))
        IF (x_explicit_tot>1.0_wp+tol) RETURN

        IF (x_explicit_tot>1.0_wp) THEN
            ! Select the branch by real composition but differentiate
            ! the complete normalization including the denominator.
            x_explicit_tot_complex=SUM(x_s)+SUM(x_g)
            x_s=x_s/x_explicit_tot_complex; x_g=x_g/x_explicit_tot_complex
        END IF

        close_composition_complex=.TRUE.
    END FUNCTION close_composition_complex

    !> @brief Normalize admissible reconstructed face mass fractions.
    !> @details A materially negative species is rejected; positive overfill is normalized.
    !> Unlike cell closure, any positive overfill may be corrected here because the
    !> reconstructed trace is not itself an evolved conservative inventory.
    !> @param[inout] x_s Solid mass fractions, with n_solid entries; may be clipped or normalized.
    !> @param[inout] x_g Additional-gas mass fractions, with n_add_gas entries; may be normalized.
    !> @return True if the corresponding mass-closure conditions are satisfied.
    LOGICAL FUNCTION normalize_face_composition(x_s,x_g)
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp), INTENT(INOUT)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp), INTENT(INOUT)  :: x_g(n_add_gas)

        !> Sum of explicit solid and additional-gas mass fractions [-]; real branch selector.
        REAL(wp) :: x_explicit_tot
        normalize_face_composition=.FALSE.
        ! Face reconstruction may overfill, but materially negative species remain invalid.
        IF (ANY(x_s<-tol) .OR. ANY(x_g<-tol)) RETURN
        x_s=MAX(x_s,0.0_wp)
        x_g=MAX(x_g,0.0_wp)
        x_explicit_tot=SUM(x_s)+SUM(x_g)

        IF (x_explicit_tot>1.0_wp) THEN
            x_s=x_s/x_explicit_tot
            x_g=x_g/x_explicit_tot
        END IF

        normalize_face_composition=.TRUE.
    END FUNCTION normalize_face_composition

    !> @brief Check the strict nonnegative conservative mass budget.
    !> @details Strict budget checking does not clip any conservative mass component.
    !> Require nonnegative total and individual masses and a nonnegative implicit
    !> carrier remainder. Finiteness is checked separately by the relevant caller.
    !> @param[in] q_cell Conservative cell vector; the mass components must satisfy strict closure.
    !> @return True if the corresponding mass-closure conditions are satisfied.
    PURE LOGICAL FUNCTION conservative_mass_admissible(q_cell) RESULT(valid)

        !> Conservative cell vector; the mass components must satisfy strict closure.
        REAL(wp), INTENT(IN) :: q_cell(n_eqns)
        valid=.FALSE.
        IF (q_cell(idx_totMassEqn)<0.0_wp) RETURN
        IF (ANY(q_cell(idx_solidEqn_first:idx_solidEqn_last)<0.0_wp)) RETURN
        IF (ANY(q_cell(idx_add_gas_first:idx_add_gas_last)<0.0_wp)) RETURN
        IF (SUM(q_cell(idx_solidEqn_first:idx_solidEqn_last))+                                                         &
            SUM(q_cell(idx_add_gas_first:idx_add_gas_last))>q_cell(idx_totMassEqn)) RETURN
        valid=.TRUE.
    END FUNCTION conservative_mass_admissible

    !> @brief Reduce a forward-Euler timestep to preserve all conservative masses.
    !> @details The spatial update is q-dt*rate. The residual carrier is not stored.
    !>          No flux is modified and no additional cell sweep is needed.
    !> For each positive outgoing residual R and available inventory M, impose
    !> @f$ \Delta t \le M/R @f$. Apply this to total mass, each explicit species
    !> and the inferred carrier. A depleted inventory with outgoing flux forces
    !> the bound to zero; invalid mass or residual sets valid to false.
    !> @param[in] q_cell Conservative cell vector.
    !> @param[in] rate Spatial residual in equation order.
    !> @param[in,out] dt Positive incoming timestep bound; zero if no positive step is possible.
    !> @param[out] valid False for negative or nonfinite mass or nonfinite mass residual.
    PURE SUBROUTINE conservative_mass_timestep(q_cell,rate,dt,valid)

        !> Conservative cell vector.
        REAL(wp), INTENT(IN) :: q_cell(n_eqns)

        !> Spatial residual in equation order.
        REAL(wp), INTENT(IN) :: rate(n_eqns)

        !> Positive incoming timestep bound; zero if no positive step is possible.
        REAL(wp), INTENT(INOUT) :: dt

        !> False for negative or nonfinite mass or nonfinite mass residual.
        LOGICAL, INTENT(OUT) :: valid

        !> Residual carrier inventory, excluding explicitly transported species [kg/m2].
        REAL(wp) :: rho_h_c_residual

        !> Outgoing spatial residual of the implicit carrier [kg/(m2 s)].
        REAL(wp) :: rho_h_c_residual_rate

        !> Conservative equation index for the transported species.
        INTEGER :: i

        valid=.TRUE.
        CALL reduce_mass_timestep(q_cell(idx_totMassEqn),rate(idx_totMassEqn),dt,valid)
        IF (.NOT.valid) RETURN
        IF (n_solid+n_add_gas==0) RETURN

        ! Bound the step for every independently transported species.
        DO i=idx_solidEqn_first,idx_add_gas_last
            CALL reduce_mass_timestep(q_cell(i),rate(i),dt,valid)
            IF (.NOT.valid) RETURN
        END DO

        ! The implicit carrier can be depleted even if all explicit masses are valid.
        rho_h_c_residual=q_cell(idx_totMassEqn)-(SUM(q_cell(idx_solidEqn_first:idx_solidEqn_last))                     &
            +SUM(q_cell(idx_add_gas_first:idx_add_gas_last)))
        rho_h_c_residual_rate=rate(idx_totMassEqn)-(SUM(rate(idx_solidEqn_first:idx_solidEqn_last))                    &
            +SUM(rate(idx_add_gas_first:idx_add_gas_last)))
        CALL reduce_mass_timestep(rho_h_c_residual,rho_h_c_residual_rate,dt,valid)
    END SUBROUTINE conservative_mass_timestep

    !> @brief Reduce the timestep for a single nonnegative mass inventory.
    !> @details Reject nonfinite or negative inputs before division. Incoming or zero
    !> residuals impose no additional bound. For outgoing mass, reduce the current
    !> positive bound only when necessary and round the computed ratio toward zero
    !> by one representable step to guard against roundoff at depletion.
    !> @param[in] mass Current mass per unit area.
    !> @param[in] rate Outgoing spatial mass residual per unit area and time.
    !> @param[in,out] dt Current timestep bound [s].
    !> @param[in,out] valid Accumulated mass and residual validity.
    PURE SUBROUTINE reduce_mass_timestep(mass,rate,dt,valid)

        !> Current mass per unit area.
        REAL(wp), INTENT(IN) :: mass

        !> Outgoing spatial mass residual per unit area and time.
        REAL(wp), INTENT(IN) :: rate

        !> Current timestep bound [s].
        REAL(wp), INTENT(INOUT) :: dt

        !> Accumulated mass and residual validity.
        LOGICAL, INTENT(INOUT) :: valid

        !> Candidate depletion-limited timestep [s].
        REAL(wp) :: bound

        IF (.NOT.ieee_is_finite(mass) .OR. .NOT.ieee_is_finite(rate) .OR. mass<0.0_wp) THEN
            valid=.FALSE.
            RETURN
        END IF

        IF (rate<=0.0_wp .OR. dt<=0.0_wp) RETURN
        IF (mass==0.0_wp) THEN
            dt=0.0_wp
            RETURN
        END IF

        ! Avoid overflow in the comparison with the current bound.
        IF (dt<1.0_wp) THEN
            IF (mass>HUGE(1.0_wp)*dt) RETURN
        END IF

        ! Tighten only when the proposed step can consume the available mass.
        IF (rate<mass/dt) RETURN
        bound=mass/rate
        IF (bound>0.0_wp) bound=NEAREST(bound,-1.0_wp)
        dt=MIN(dt,bound)
    END SUBROUTINE reduce_mass_timestep

END MODULE state_composition
