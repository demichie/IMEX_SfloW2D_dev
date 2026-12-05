!> @brief Conservative mass budgets and closure of mass-fraction compositions.
MODULE state_composition
    USE parameters_2d, ONLY : wp,n_solid,n_add_gas,n_eqns
    USE parameters_2d, ONLY : idx_totMassEqn,idx_solidEqn_first,idx_solidEqn_last,                                     &
        idx_add_gas_first,idx_add_gas_last
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    IMPLICIT NONE
    PRIVATE
    REAL(wp), PARAMETER :: tol=4096.0_wp*EPSILON(1.0_wp)
    PUBLIC :: close_composition, normalize_face_composition, conservative_mass_admissible
    PUBLIC :: conservative_mass_timestep
    INTERFACE close_composition
        MODULE PROCEDURE close_composition_real, close_composition_complex
    END INTERFACE
CONTAINS

    !> @brief Close REAL mass fractions without removing positive trace species.
    !> @details Positive trace species are retained; only negative roundoff is clipped.
    !> @param[inout] xs Solid mass fractions, with n_solid entries; may be clipped or normalized.
    !> @param[inout] xg Additional-gas mass fractions, with n_add_gas entries; may be normalized.
    !> @return True if the requested state or composition check succeeds.
    LOGICAL FUNCTION close_composition_real(xs,xg)
        REAL(wp), INTENT(INOUT) :: xs(n_solid), xg(n_add_gas)
        REAL(wp) :: total
        close_composition_real=.FALSE.
        IF (ANY(xs < -tol) .OR. ANY(xg < -tol)) RETURN
        ! Retain every positive species fraction, including sub-roundoff values.
        ! The historical source-state closure only clipped negative roundoff;
        ! zeroing positive solids would suppress near-depleted settling rates.
        xs=MAX(xs,0.0_wp)
        xg=MAX(xg,0.0_wp)
        total=SUM(xs)+SUM(xg)
        IF (total>1.0_wp+tol) RETURN

        IF (total>1.0_wp) THEN
            xs=xs/total; xg=xg/total
        END IF

        close_composition_real=.TRUE.
    END FUNCTION close_composition_real

    !> @brief Close COMPLEX mass fractions while preserving complex-step derivatives.
    !> @details Composition branches use REAL parts; surviving imaginary steps remain active.
    !> @param[inout] xs Solid mass fractions, with n_solid entries; may be clipped or normalized.
    !> @param[inout] xg Additional-gas mass fractions, with n_add_gas entries; may be normalized.
    !> @return True if the requested state or composition check succeeds.
    LOGICAL FUNCTION close_composition_complex(xs,xg)
        COMPLEX(wp), INTENT(INOUT) :: xs(n_solid), xg(n_add_gas)
        REAL(wp) :: total
        COMPLEX(wp) :: total_complex
        close_composition_complex=.FALSE.
        IF (ANY(REAL(xs,wp)<-tol) .OR. ANY(REAL(xg,wp)<-tol)) RETURN
        ! As in REAL, clip only roundoff-negative species. A clipped
        ! fraction has a zero local derivative; others retain complex steps.
        WHERE (REAL(xs,wp)<0.0_wp) xs=(0.0_wp,0.0_wp)
        WHERE (REAL(xg,wp)<0.0_wp) xg=(0.0_wp,0.0_wp)
        total=SUM(REAL(xs,wp))+SUM(REAL(xg,wp))
        IF (total>1.0_wp+tol) RETURN

        IF (total>1.0_wp) THEN
            ! Select the branch by real composition but differentiate
            ! the complete normalization including the denominator.
            total_complex=SUM(xs)+SUM(xg)
            xs=xs/total_complex; xg=xg/total_complex
        END IF

        close_composition_complex=.TRUE.
    END FUNCTION close_composition_complex

    !> @brief Normalize admissible reconstructed face mass fractions.
    !> @details A materially negative species is rejected; positive overfill is normalized.
    !> @param[inout] xs Solid mass fractions, with n_solid entries; may be clipped or normalized.
    !> @param[inout] xg Additional-gas mass fractions, with n_add_gas entries; may be normalized.
    !> @return True if the requested state or composition check succeeds.
    LOGICAL FUNCTION normalize_face_composition(xs,xg)
        REAL(wp), INTENT(INOUT) :: xs(n_solid), xg(n_add_gas)
        REAL(wp) :: total
        normalize_face_composition=.FALSE.
        IF (ANY(xs<-tol) .OR. ANY(xg<-tol)) RETURN
        xs=MAX(xs,0.0_wp)
        xg=MAX(xg,0.0_wp)
        total=SUM(xs)+SUM(xg)

        IF (total>1.0_wp) THEN
            xs=xs/total
            xg=xg/total
        END IF

        normalize_face_composition=.TRUE.
    END FUNCTION normalize_face_composition

    !> @brief Check the strict nonnegative conservative mass budget.
    !> @details Strict budget checking does not clip any conservative mass component.
    !> @param[in] q_cell Conservative cell vector; the mass components must satisfy strict closure.
    !> @return True if the requested state or composition check succeeds.
    PURE LOGICAL FUNCTION conservative_mass_admissible(q_cell) RESULT(valid)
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
    !> @param[in] q_cell Conservative cell vector.
    !> @param[in] rate Spatial residual in equation order.
    !> @param[in,out] dt Positive incoming timestep bound; zero if no positive step is possible.
    !> @param[out] valid False for negative or nonfinite mass or nonfinite mass residual.
    PURE SUBROUTINE conservative_mass_timestep(q_cell,rate,dt,valid)
        REAL(wp), INTENT(IN) :: q_cell(n_eqns),rate(n_eqns)
        REAL(wp), INTENT(INOUT) :: dt
        LOGICAL, INTENT(OUT) :: valid
        REAL(wp) :: carrier_mass,carrier_rate
        INTEGER :: i

        valid=.TRUE.
        CALL reduce_mass_timestep(q_cell(idx_totMassEqn),rate(idx_totMassEqn),dt,valid)
        IF (.NOT.valid) RETURN
        IF (n_solid+n_add_gas==0) RETURN

        DO i=idx_solidEqn_first,idx_add_gas_last
            CALL reduce_mass_timestep(q_cell(i),rate(i),dt,valid)
            IF (.NOT.valid) RETURN
        END DO

        carrier_mass=q_cell(idx_totMassEqn)-(SUM(q_cell(idx_solidEqn_first:idx_solidEqn_last))                         &
            +SUM(q_cell(idx_add_gas_first:idx_add_gas_last)))
        carrier_rate=rate(idx_totMassEqn)-(SUM(rate(idx_solidEqn_first:idx_solidEqn_last))                             &
            +SUM(rate(idx_add_gas_first:idx_add_gas_last)))
        CALL reduce_mass_timestep(carrier_mass,carrier_rate,dt,valid)
    END SUBROUTINE conservative_mass_timestep

    !> @brief Reduce the timestep for a single nonnegative mass inventory.
    !> @param[in] mass Current mass per unit area.
    !> @param[in] rate Outgoing spatial mass residual per unit area and time.
    !> @param[in,out] dt Current timestep bound [s].
    !> @param[in,out] valid Accumulated mass and residual validity.
    PURE SUBROUTINE reduce_mass_timestep(mass,rate,dt,valid)
        REAL(wp), INTENT(IN) :: mass,rate
        REAL(wp), INTENT(INOUT) :: dt
        LOGICAL, INTENT(INOUT) :: valid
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

        IF (dt<1.0_wp) THEN
            IF (mass>HUGE(1.0_wp)*dt) RETURN
        END IF

        IF (rate<mass/dt) RETURN
        bound=mass/rate
        IF (bound>0.0_wp) bound=NEAREST(bound,-1.0_wp)
        dt=MIN(dt,bound)
    END SUBROUTINE reduce_mass_timestep

END MODULE state_composition
