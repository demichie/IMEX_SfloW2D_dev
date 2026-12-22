!> @file nonlinear_solver_2d.f90
!> @brief Cell-local backward-Euler integration of implicit physical sources.
!> @details Implements normalized conservative Newton coordinates, complex-step Jacobians,
!> dense linear solves and safeguarded line search independently of the grid.

!********************************************************************************
!> \brief Cell-local backward-Euler source group nonlinear solver
!>
!> @details Newton iteration, line search, residual/Jacobian evaluation and small dense
!> linear solves.  This module is intentionally independent of the spatial
!> domain and operates on one cell state at a time. Semi-implicit forcing first
!> establishes a fixed group reference. Only the structurally affected conservative
!> equations enter Newton. Column and row scaling improve conditioning without
!> changing the dimensional residual; failed groups restore the input vector.
!********************************************************************************

MODULE nonlinear_solver_2d
    USE omp_lib, ONLY : omp_in_parallel
    USE diagnostics_2d, ONLY : debug_pause
    USE lapack_interfaces_2d, ONLY : solve_dense_system

    USE parameters_2d, ONLY : wp,n_eqns,n_vars,tol_abs,tol_rel,max_nl_iter,verbose_level,                              &
        idx_totMassEqn,idx_uEqn,idx_vEqn,idx_engyEqn


    USE source_registry_2d, ONLY : source_group_type
    USE thermal_parameters_2d, ONLY : thermal_config_type
    USE rheology_2d, ONLY : stop_radial_drag,constant_drag
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE source_catalog_2d, ONLY : SOURCE_METHOD_NEWTON
    USE source_terms_2d, ONLY : eval_source_semi_implicit, eval_source_implicit, eval_source_implicit_real
    USE source_terms_2d, ONLY : source_cell_context_type,advance_frozen_drag
    USE state_types, ONLY : physical_state_complex, physical_state_real, &
        initialize_physical_state_real, initialize_physical_state_complex

    IMPLICIT NONE

    PRIVATE
    PUBLIC :: solve_backward_euler_group

    !> Relative threshold used to reject numerically singular small systems.
    REAL(wp), PARAMETER :: pivot_tol_factor = 64.0_wp

CONTAINS

    !> For radial friction, solve for signed horizontal momentum along the
    !> limited group-entry direction, optionally coupled to sensible energy.
    !> In that local frame the transverse momentum is identically zero.
    !> Rotate only the local slope arguments. Thermal contact is unchanged.
    !> This relies on the current implicit kernels using no bed Hessian and
    !> no transverse forcing. Do not select this path for anisotropic laws.
    !> Every other conservative component remains fixed at its group input value.
    !> @param[in] thermal Immutable layer thermal configuration.
    !> @param[in] rheology Immutable layer rheology configuration.
    !> @brief Solve an ordered implicit source group with backward Euler/Newton.
    !> @details Validate the active equation set, evaluate the semi-implicit rate at
    !> group entry, and stop radial drag exactly before it can reverse
    !> either momentum component. The resulting conservative vector is both the
    !> frozen backward-Euler reference and the initial Newton guess. Reuse supplied
    !> worker-local scratch or initialize local fallback storage. Restore the
    !> original group input if Newton fails, and return the failure stage.
    !> @param[in] source_group Validated source group.
    !> @param[in,out] q_cell Local conservative state.
    !> @param[in] dt Integration time increment.
    !> @param[in] bprime_x Local x terrain slope used by the physical source.
    !> @param[in] bprime_y Local y terrain slope used by the physical source.
    !> @param[in] grav_correction Geometry-dependent gravitational source correction.
    !> @param[in] stochastic_value Cell-local stochastic rheology perturbation.
    !> @param[out] iterations_used Number of attempted Newton iterations.
    !> @param[out] converged True if the nonlinear solve converged.
    !> @param[out] linear_info Linear-system solver status from LAPACK.
    !> @param[out] line_search_failed True when the Newton line search cannot accept a candidate.
    !> @param[in,out] complex_workspace Complex nonlinear workspace.
    !> @param[in,out] real_workspace Real nonlinear workspace.
    !> @param[in] pore_enabled Whether this layer has an active pore-pressure equation.
    !> @param[in] stochastic_enabled Whether stochastic source is enabled.
    !> @param[in] context Frozen cell-local thermal contact for analytic lava.
    !> @param[out] failure_reason Optional description of the failed stage; empty on convergence.
    SUBROUTINE solve_backward_euler_group(source_group, q_cell, dt, Bprime_x, Bprime_y, grav_correction,               &
        stochastic_value, iterations_used, converged, linear_info, line_search_failed, complex_workspace,            &
        real_workspace,thermal,rheology,pore_enabled,stochastic_enabled,context,failure_reason)

        !> Validated source group.
        TYPE(source_group_type), INTENT(IN) :: source_group

        !> Immutable layer thermal configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Immutable layer rheology configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Whether this layer has an active pore-pressure equation.
        LOGICAL, INTENT(IN) :: pore_enabled

        !> Whether stochastic source is enabled.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> Frozen cell-local thermal contact for analytic lava.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        !> Optional description of the failed stage; empty on convergence.
        CHARACTER(*), OPTIONAL, INTENT(OUT) :: failure_reason

        !> Local conservative state.
        REAL(wp), INTENT(INOUT) :: q_cell(n_vars)

        !> Integration time increment.
        REAL(wp), INTENT(IN) :: dt

        !> Local x terrain slope used by the physical source.
        REAL(wp), INTENT(IN) :: Bprime_x

        !> Local y terrain slope used by the physical source.
        REAL(wp), INTENT(IN) :: Bprime_y

        !> Geometry-dependent gravitational source correction.
        REAL(wp), INTENT(IN) :: grav_correction

        !> Cell-local stochastic rheology perturbation.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Number of attempted Newton iterations.
        INTEGER, INTENT(OUT) :: iterations_used

        !> Linear-system solver status from LAPACK.
        INTEGER, INTENT(OUT) :: linear_info

        !> True if the nonlinear solve converged.
        LOGICAL, INTENT(OUT) :: converged

        !> True when the Newton line search cannot accept a candidate.
        LOGICAL, INTENT(OUT) :: line_search_failed
        ! Optional reusable per-worker workspace; the fallback stays cell-local.
        !> Complex nonlinear workspace.
        TYPE(physical_state_complex), OPTIONAL, TARGET, INTENT(INOUT) :: complex_workspace

        !> Fallback cell-local COMPLEX workspace when no worker workspace is supplied.
        TYPE(physical_state_complex), TARGET :: local_complex_workspace

        !> Pointer to the supplied or fallback COMPLEX workspace.
        TYPE(physical_state_complex), POINTER :: active_workspace

        !> Real nonlinear workspace.
        TYPE(physical_state_real), OPTIONAL, TARGET, INTENT(INOUT) :: real_workspace

        !> Fallback cell-local REAL workspace when no worker workspace is supplied.
        TYPE(physical_state_real), TARGET :: local_real_workspace

        !> Pointer to the supplied or fallback REAL workspace.
        TYPE(physical_state_real), POINTER :: active_real_workspace

        ! Local frame (e,normal) with signed momentum in the first slot.
        REAL(wp) :: e(2), slope_x, slope_y, p_in, norm_scale
        REAL(wp) :: entry_vector(2)
        REAL(wp), VOLATILE :: impulse
        REAL(wp) :: frozen_drag, entry_momentum
        INTEGER :: active(n_eqns)
        LOGICAL :: radial

        !> Original conservative group input, retained for restoration on failure.
        REAL(wp) :: q_in(n_vars)

        !> Conservative reference after the limited semi-implicit increment.
        REAL(wp) :: q_si(n_vars)

        !> Semi-implicit source rate evaluated at group entry, in conservative equation order.
        REAL(wp) :: semi_rate(n_eqns)

        !> Number of structurally active conservative equations.
        INTEGER :: n_active

        !> Index within the active equations or elimination rows, as applicable.
        INTEGER :: i

        !> Failure-stage diagnostic returned by the Newton solve.
        CHARACTER(96) :: reason

        q_in=q_cell
        iterations_used=0
        converged=.FALSE.
        line_search_failed=.FALSE.
        linear_info=-1
        IF (PRESENT(failure_reason)) failure_reason='invalid Newton group'
        ! Reject an invalid group before constructing any increment; q_cell still holds its entry state.
        IF (n_vars/=n_eqns .OR. source_group%method/=SOURCE_METHOD_NEWTON) RETURN
        IF (.NOT.ALLOCATED(source_group%equation_ids)) RETURN
        n_active=SIZE(source_group%equation_ids)
        IF (n_active<1 .OR. n_active>n_eqns) RETURN
        IF (ANY(source_group%equation_ids<1) .OR.                                                                      &
            ANY(source_group%equation_ids>n_eqns)) RETURN

        ! Reject duplicated active equations before forming the reduced system.
        DO i=1,n_active
            IF (COUNT(source_group%equation_ids==source_group%equation_ids(i))/=1) RETURN

        END DO
        active_real_workspace=>local_real_workspace
        IF (PRESENT(real_workspace)) THEN
            active_real_workspace=>real_workspace
        ELSE
            CALL initialize_physical_state_real(local_real_workspace)
        END IF
        ! A fully frozen momentum-only group has no nonlinear unknowns.
        IF (constant_drag(source_group%rheology_id) .AND. n_active==2 .AND. &
            ANY(source_group%equation_ids==idx_uEqn) .AND. ANY(source_group%equation_ids==idx_vEqn)) THEN
            CALL advance_frozen_drag(source_group,rheology,q_in,dt,Bprime_x,Bprime_y,entry_vector, &
                converged,active_real_workspace)
            IF (converged) THEN
                q_cell(idx_uEqn:idx_vEqn)=entry_vector
                linear_info=0
                IF (PRESENT(failure_reason)) failure_reason=''
            ELSE
                IF (PRESENT(failure_reason)) failure_reason='invalid frozen drag state'
            END IF
            RETURN
        END IF
        ! Only the catalogued collinear friction groups are reducible.
        ! No rotation of the stored state, other layers or geometry is published.
        radial=source_group%rheology_implicit .AND. ANY(source_group%equation_ids==idx_uEqn) .AND. &
            ANY(source_group%equation_ids==idx_vEqn) .AND. &
            ALL(source_group%equation_ids==idx_uEqn .OR. source_group%equation_ids==idx_vEqn .OR. &
                source_group%equation_ids==idx_engyEqn)
        slope_x=Bprime_x
        slope_y=Bprime_y
        active(:n_active)=source_group%equation_ids
        p_in=0.0_wp
        e=[1.0_wp,0.0_wp]
        CALL eval_source_semi_implicit(source_group,q_in,Bprime_x,Bprime_y,grav_correction,stochastic_value, &
            frozen_drag,active_real_workspace,rheology,pore_enabled,stochastic_enabled)
        q_si=q_in
        IF (radial) THEN
            entry_vector=q_in(idx_uEqn:idx_vEqn)
            ! Normalize in two stages even for subnormal input momenta.
            norm_scale=MAXVAL(ABS(q_si(idx_uEqn:idx_vEqn)))
            IF (norm_scale>0.0_wp) THEN
                e=q_si(idx_uEqn:idx_vEqn)/MAX(norm_scale,TINY(1.0_wp))
                e=e/HYPOT(e(1),e(2))
                p_in=HYPOT(q_si(idx_uEqn),q_si(idx_vEqn))
            END IF
            ! Apply the frozen stress along the entry direction. Round the
            ! scalar impulse before the exact stop comparison.
            entry_momentum=p_in
            IF (frozen_drag/=0.0_wp) THEN
                impulse=dt*(frozen_drag*active_real_workspace%mod_vel_hor)
                p_in=MAX(0.0_wp,p_in+impulse)
            END IF
            q_si(idx_uEqn:idx_vEqn)=[p_in,0.0_wp]
            slope_x=Bprime_x*e(1)+Bprime_y*e(2)
            slope_y=Bprime_y*e(1)-Bprime_x*e(2)

            n_active=0
            IF (q_si(idx_uEqn)>0.0_wp) THEN
                n_active=1
                active(1)=idx_uEqn
            END IF
            IF (ANY(source_group%equation_ids==idx_engyEqn)) THEN
                n_active=n_active+1
                active(n_active)=idx_engyEqn
            END IF
        ELSE IF (frozen_drag/=0.0_wp) THEN
            ! General Cartesian groups need the full conservative RHS.
            q_si(idx_uEqn:idx_vEqn)=q_in(idx_uEqn:idx_vEqn) + &
                dt*frozen_drag*[active_real_workspace%u,active_real_workspace%v]
            CALL stop_radial_drag(q_in(idx_uEqn:idx_vEqn),q_si(idx_uEqn:idx_vEqn))
        END IF
        ! q_si is both the corrected RHS and the Newton initial guess.
        q_cell=q_si
        linear_info=0
        IF (PRESENT(complex_workspace)) THEN
            active_workspace => complex_workspace
        ELSE
            active_workspace => local_complex_workspace
            CALL initialize_physical_state_complex(local_complex_workspace)
        END IF
        IF (n_active==0) THEN
            ! At rest the friction rate vanishes. Keep admissibility checks.
            CALL eval_source_implicit_real(slope_x,slope_y,stochastic_value,q_si,semi_rate,source_group, &
                active_real_workspace,converged,thermal,rheology,stochastic_enabled,context)
            reason=''
            IF (.NOT.converged) reason='invalid state at rest'
        ELSE
            CALL solve_newton_group(source_group,active(:n_active),q_cell,q_si,dt,slope_x,slope_y, &
                stochastic_value,tol_abs,tol_rel,iterations_used,converged,linear_info,line_search_failed, &
                active_workspace,active_real_workspace,thermal,rheology,stochastic_enabled,context,reason)
        END IF
        IF (converged .AND. radial) THEN
            IF (q_cell(idx_uEqn)==entry_momentum) THEN
                q_cell(idx_uEqn:idx_vEqn)=entry_vector
            ELSE
                q_cell(idx_uEqn:idx_vEqn)=q_cell(idx_uEqn)*e
            END IF
        END IF
        IF (.NOT.converged) q_cell=q_in
        IF (PRESENT(failure_reason)) failure_reason=reason
    END SUBROUTINE solve_backward_euler_group

    !> @brief Solve one backward-Euler Newton group in normalized conservative coordinates.
    !> @details With frozen group reference Q0 and implicit source S, solve
    !> @f$ F(Q)=Q-Q_0-\Delta t S(Q)=0 @f$ on the active equations.
    !> Write active components as Q_j=s_j z_j, where s_j is a frozen power of two.
    !> Use one common momentum scale (mass at exact rest as a unit-speed reference).
    !> Dimensional residual tolerances depend on column scale and initial forcing;
    !> separate row scales from the first Jacobian equilibrate the linear system
    !> and line-search merit. Every Newton step is globalized by backtracking.
    !> Accept dimensional residual convergence, or a precision-limited solution
    !> only after a failed search and both residual and correction ULP bounds hold.
    !> Rejected evaluations and singular systems terminate the group solve.
    !> @param[in] source_group Validated Newton group.
    !> @param[in] group_equations Indices of active conservative equations.
    !> @param[in,out] q_eval Local conservative state; inactive entries remain unchanged.
    !> @param[in] q_group_input Frozen conservative group reference state.
    !> @param[in] dt Backward-Euler interval [s].
    !> @param[in] Bprime_x Local bed x derivative.
    !> @param[in] Bprime_y Local bed y derivative.
    !> @param[in] Zs Frozen stochastic rheology value.
    !> @param[in] tol_abs_local Upper bound on dimensional absolute residual tolerance.
    !> @param[in] tol_rel_local Relative residual tolerance.
    !> @param[in,out] iterations_used Newton iterations attempted.
    !> @param[out] converged True for residual convergence or a precision-limited solution.
    !> @param[out] linear_info Linear solver status; zero denotes success.
    !> @param[out] line_search_failed True if backtracking cannot accept a usable candidate.
    !> @param[in,out] implicit_scratch Cell-local complex physical-state workspace.
    !> @param[in,out] real_scratch Cell-local real physical-state workspace.
    !> @param[in] thermal Layer thermal configuration.
    !> @param[in] rheology Layer rheology configuration.
    !> @param[in] stochastic_enabled Whether stochastic rheology is enabled.
    !> @param[in] context Frozen cell-local thermal contact.
    !> @param[out] failure_reason Description of the failed stage; empty on convergence.
    SUBROUTINE solve_newton_group(source_group,group_equations,q_eval,q_group_input,dt,Bprime_x,Bprime_y,Zs,           &
        tol_abs_local,tol_rel_local,iterations_used,converged,linear_info,line_search_failed,                          &
        implicit_scratch,real_scratch,thermal,rheology,stochastic_enabled,context,failure_reason)

        !> Validated Newton group.
        TYPE(source_group_type), INTENT(IN) :: source_group

        !> Layer thermal configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Layer rheology configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Whether stochastic rheology is enabled.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> Frozen cell-local thermal contact.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        !> Indices of active conservative equations.
        INTEGER, INTENT(IN) :: group_equations(:)

        !> Local conservative state; inactive entries remain unchanged.
        REAL(wp), INTENT(INOUT) :: q_eval(n_vars)

        !> Frozen conservative group reference state.
        REAL(wp), INTENT(IN) :: q_group_input(n_vars)

        !> Backward-Euler interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Local bed x derivative.
        REAL(wp), INTENT(IN) :: Bprime_x

        !> Local bed y derivative.
        REAL(wp), INTENT(IN) :: Bprime_y

        !> Frozen stochastic rheology value.
        REAL(wp), INTENT(IN) :: Zs

        !> Upper bound on dimensional absolute residual tolerance.
        REAL(wp), INTENT(IN) :: tol_abs_local

        !> Relative residual tolerance.
        REAL(wp), INTENT(IN) :: tol_rel_local

        !> Newton iterations attempted.
        INTEGER, INTENT(INOUT) :: iterations_used

        !> True for residual convergence or a precision-limited solution.
        LOGICAL, INTENT(OUT) :: converged

        !> True if backtracking cannot accept a usable candidate.
        LOGICAL, INTENT(OUT) :: line_search_failed

        !> Linear solver status; zero denotes success.
        INTEGER, INTENT(OUT) :: linear_info

        !> Description of the failed stage; empty on convergence.
        CHARACTER(*), INTENT(OUT) :: failure_reason

        !> Cell-local complex physical-state workspace.
        TYPE(physical_state_complex), INTENT(INOUT) :: implicit_scratch

        !> Cell-local real physical-state workspace.
        TYPE(physical_state_real), INTENT(INOUT) :: real_scratch

        !> Frozen power-of-two conservative column scales, in the units of the corresponding
        !> equations.
        REAL(wp) :: q_scale(n_vars)

        !> Current dimensionless conservative coordinates; inactive entries are not advanced.
        REAL(wp) :: q_normalized(n_vars)

        !> Normalized coordinates retained before the line search [-].
        REAL(wp) :: q_normalized_old(n_vars)

        !> Dimensional backward-Euler residual, zero on inactive equations.
        REAL(wp) :: residual(n_eqns)

        !> Componentwise dimensional residual convergence bounds.
        REAL(wp) :: residual_tol(n_eqns)

        !> Frozen positive dimensional row scales for the linear system and merit norm.
        REAL(wp) :: residual_scale(n_eqns)

        !> Common conservative momentum column scale [kg/(m s)].
        REAL(wp) :: momentum_scale

        !> Candidate column scale in the units of the selected conservative component.
        REAL(wp) :: variable_scale

        !> Four-ULP displacement bound in the normalized active coordinates [-].
        REAL(wp) :: roundoff_step(SIZE(group_equations))

        !> Newton correction in normalized conservative coordinates [-].
        REAL(wp) :: correction(n_vars)

        !> Maximum permitted norm of the normalized line-search correction [-].
        REAL(wp) :: max_step_norm

        LOGICAL :: step_ok

        !> Current Newton iteration.
        INTEGER :: iteration

        !> Index within the active equations or elimination rows, as applicable.
        INTEGER :: i

        !> Conservative equation index or elimination column, as applicable.
        INTEGER :: j

        !> Whether the source evaluation accepted its conservative state.
        LOGICAL :: evaluation_ok

        !> Whether both residual and displacement satisfy the precision-limited convergence bounds.
        LOGICAL :: roundoff_ok

        !> Diagnostic returned by the line search.
        CHARACTER(96) :: search_reason

        !> Multiplier setting the maximum normalized correction length [-].
        REAL(wp), PARAMETER :: step_norm_factor=100.0_wp

        converged=.FALSE.
        line_search_failed=.FALSE.
        linear_info=0
        failure_reason='Newton iteration limit reached'

        ! Freeze column scales at the group entry. Binary powers preserve
        ! the represented conservative value on normalization and recovery.
        ! Only active columns need scales. Use a common momentum scale;
        ! at exact rest mass times a unit reference velocity supplies it.
        q_scale=1.0_wp
        q_normalized=0.0_wp
        momentum_scale=MAX(ABS(q_eval(idx_uEqn)),ABS(q_eval(idx_vEqn)))
        IF (momentum_scale==0.0_wp) momentum_scale=ABS(q_eval(idx_totMassEqn))

        DO i=1,SIZE(group_equations)
            j=group_equations(i)
            variable_scale=ABS(q_eval(j))
            IF (j==idx_uEqn .OR. j==idx_vEqn) variable_scale=momentum_scale

            IF (variable_scale>0.0_wp) THEN
                ! TINY is an arithmetic bound, not a physical dry-state cutoff.
                q_scale(j)=SCALE(1.0_wp,EXPONENT(MAX(variable_scale,TINY(1.0_wp)))-1)
            END IF

            q_normalized(j)=q_eval(j)/q_scale(j)
        END DO

        CALL eval_f(q_eval,q_group_input,dt,Bprime_x,Bprime_y,residual,Zs,group_equations,                             &
            source_group,real_scratch,evaluation_ok,thermal,rheology,stochastic_enabled,context)
        IF (.NOT.evaluation_ok) THEN
            failure_reason='initial residual evaluation rejected'
            RETURN
        END IF

        ! The dimensional tolerance remains an upper bound; it must not
        ! exceed the accuracy of a small conservative inventory or grow
        ! without bound with the initial stiff forcing.
        residual_tol=0.0_wp

        DO i=1,SIZE(group_equations)
            j=group_equations(i)
            residual_tol(j)=tol_abs_local*MIN(1.0_wp,q_scale(j))+                                                      &
                tol_rel_local*MIN(ABS(residual(j)),q_scale(j))
        END DO

        residual_scale=1.0_wp

        ! Test the dimensional residual before constructing each Newton correction.
        DO iteration=1,max_nl_iter
            iterations_used=iterations_used+1

            IF (ALL(ABS(residual)<=residual_tol)) THEN
                converged=.TRUE.
                EXIT
            END IF

            roundoff_step=4.0_wp*SPACING(q_normalized(group_equations))
            ! For subnormal physical momenta a normalized ULP may be
            ! unrepresentable after multiplication by the power-of-two scale.
            DO i=1,SIZE(group_equations)
                j=group_equations(i)
                IF (j/=idx_uEqn .AND. j/=idx_vEqn) CYCLE
                IF (ABS(q_eval(j))>=TINY(1.0_wp) .OR. q_scale(j)>=1.0_wp) CYCLE
                roundoff_step(i)=MAX(roundoff_step(i), &
                    SCALE(EPSILON(1.0_wp),MINEXPONENT(1.0_wp)-EXPONENT(q_scale(j))))
            END DO

            step_ok=.FALSE.
            IF (SIZE(group_equations)==1) THEN
                CALL scalar_direction(group_equations(1))
            ELSE
                CALL block_direction()
            END IF
            IF (.NOT.step_ok) RETURN
            q_normalized_old=q_normalized
            max_step_norm=step_norm_factor*MAX(NORM2(q_normalized(group_equations)),REAL(SIZE(group_equations),wp))

            ! Globalize every Newton step, including the first one.
            CALL lnsrch(q_normalized_old,q_scale,q_eval,q_group_input,correction,residual_scale,q_normalized,residual, &
                max_step_norm,                                                                                         &
                search_reason,dt,Bprime_x,Bprime_y,Zs,group_equations,source_group,real_scratch,thermal,               &
                rheology,stochastic_enabled,context,residual_tol)
            IF (LEN_TRIM(search_reason)>0) THEN
                ! A small step alone is not convergence. Require both the
                ! local Jacobian residual bound and the correction ULP bound,
                ! after a search failed to find an improving represented state.
                converged=roundoff_ok
                line_search_failed=.NOT.converged
                failure_reason=search_reason
                IF (converged) failure_reason=''
                RETURN
            END IF

            DO i=1,SIZE(group_equations)
                j=group_equations(i)
                q_eval(j)=q_normalized(j)*q_scale(j)
            END DO

            IF (ALL(ABS(residual)<=residual_tol)) THEN
                converged=.TRUE.
                EXIT
            END IF
        END DO

        IF (converged) failure_reason=''

    CONTAINS

        ! Momentum alone or thermal energy alone. No matrix workspace on this path.
        !> @brief Compute one Newton component by division.
        !> @details Use the complex-step derivative for the single active equation.
        !> @param[in] k Index of the active equation.
        SUBROUTINE scalar_direction(k)

            !> Index of the active equation.
            INTEGER, INTENT(IN) :: k

            !> Complex source rates for the current Jacobian column.
            COMPLEX(wp) :: rate(n_eqns)

            !> Multiplier converting imaginary rates to scaled derivatives.
            REAL(wp) :: factor

            !> Scalar Jacobian entry before and after residual scaling.
            REAL(wp) :: derivative

            !> Negative normalized scalar residual.
            REAL(wp) :: rhs

            CALL eval_rate_probe(q_eval,q_scale,Bprime_x,Bprime_y,rate,factor,Zs,k,                                    &
                source_group,implicit_scratch,evaluation_ok,thermal,rheology,stochastic_enabled,context)
            IF (.NOT.evaluation_ok) THEN
                failure_reason='Jacobian evaluation rejected'
                RETURN
            END IF

            derivative=q_scale(k)-dt*(AIMAG(rate(k))*factor)
            IF (iteration==1) residual_scale(k)=MAX(ABS(derivative),ABS(residual(k)),q_scale(k))
            derivative=derivative/residual_scale(k)
            rhs=-residual(k)/residual_scale(k)
            IF (rhs==0.0_wp) THEN
                failure_reason='scaled Newton residual vanished before convergence'
                RETURN
            END IF
            IF (derivative==0.0_wp) THEN
                linear_info=1
                failure_reason='zero Newton derivative'
                RETURN
            END IF
            IF (ABS(derivative)<1.0_wp) THEN
                IF (ABS(rhs)>HUGE(rhs)*ABS(derivative)) THEN
                    linear_info=1
                    failure_reason='Newton correction overflow'
                    RETURN
                END IF
            END IF
            correction=0.0_wp
            correction(k)=rhs/derivative
            roundoff_ok=ABS(rhs)<=residual_tol(k)/residual_scale(k)+ABS(derivative)*roundoff_step(1)                   &
                .AND. ABS(correction(k))<=roundoff_step(1)
            step_ok=.TRUE.
        END SUBROUTINE scalar_direction

        ! Only coupled groups need storage for the active square block.
        !> @brief Compute the coupled Newton direction.
        !> @details Assemble the active Jacobian columns before solving the group system.
        SUBROUTINE block_direction()
            REAL(wp) :: group_matrix(SIZE(group_equations),SIZE(group_equations))

            !> Active right-hand side overwritten by the solution.
            REAL(wp) :: group_rhs(SIZE(group_equations))

            !> Residual bound associated with finite precision of the Newton step.
            REAL(wp) :: roundoff_residual(SIZE(group_equations))

            !> Row pivots of the active linear system.
            INTEGER :: group_pivot(SIZE(group_equations))

            !> Status returned by the linear solver.
            INTEGER :: ok

            !> Global equation index of the active column.
            INTEGER :: k

            !> Local row of the active Jacobian.
            INTEGER :: row

            !> Local column of the active Jacobian.
            INTEGER :: col

            !> Complex source rates for the current Jacobian column.
            COMPLEX(wp) :: rate(n_eqns)

            !> Multiplier converting imaginary rates to scaled derivatives.
            REAL(wp) :: factor

            DO col=1,SIZE(group_equations)
                k=group_equations(col)
                CALL eval_rate_probe(q_eval,q_scale,Bprime_x,Bprime_y,rate,factor,Zs,k,                                &
                    source_group,implicit_scratch,evaluation_ok,thermal,rheology,stochastic_enabled,context)
                IF (.NOT.evaluation_ok) THEN
                    failure_reason='Jacobian evaluation rejected'
                    RETURN
                END IF

                group_matrix(:,col)=-dt*(AIMAG(rate(group_equations))*factor)
                group_matrix(col,col)=q_scale(k)+group_matrix(col,col)
            END DO
            DO row=1,SIZE(group_equations)
                k=group_equations(row)
                IF (iteration==1) residual_scale(k)=MAX(MAXVAL(ABS(group_matrix(row,:))),ABS(residual(k)),q_scale(k))
                group_matrix(row,:)=group_matrix(row,:)/residual_scale(k)
                group_rhs(row)=-residual(k)/residual_scale(k)
            END DO
            IF (MAXVAL(ABS(group_rhs))==0.0_wp) THEN
                failure_reason='scaled Newton residual vanished before convergence'
                RETURN
            END IF

            ! Bound the attainable residual from a few ULPs of the actual
            ! active variables, not an absolute cutoff on their displacement.
            roundoff_residual=MATMUL(ABS(group_matrix),roundoff_step)
            roundoff_ok=ALL(ABS(group_rhs)<=residual_tol(group_equations)/                                             &
                residual_scale(group_equations)+roundoff_residual)

            roundoff_ok=roundoff_ok .AND. ALL((group_rhs/=0.0_wp) .OR.                                                 &
                ABS(residual(group_equations))<=residual_tol(group_equations))

            ! Use specialized tiny dense solves and LAPACK for other system sizes.
            SELECT CASE(SIZE(group_equations))
            CASE(2)
                CALL solve_2x2_pivoted(group_matrix,group_rhs,ok)
            CASE(3)
                CALL solve_3x3_pivoted(group_matrix,group_rhs,ok)
            CASE DEFAULT
                CALL solve_dense_system(group_matrix,group_rhs,group_pivot,ok)
            END SELECT

            IF (ok/=0) THEN
                linear_info=ok
                failure_reason='Newton linear solve failed'
                RETURN
            END IF

            roundoff_ok=roundoff_ok .AND. ALL(ABS(group_rhs)<=roundoff_step)
            correction=0.0_wp
            correction(group_equations)=group_rhs
            step_ok=.TRUE.
        END SUBROUTINE block_direction

    END SUBROUTINE solve_newton_group

    !******************************************************************************
    !> \brief Solve a two-equation dense system with guarded partial pivoting.
    !
    !> @details The matrix and right-hand side are overwritten with the elimination
    !> factors and the solution, respectively. Rows are equilibrated before
    !> elimination so that dimensional differences do not affect pivot tests.
    !> A nonzero info value identifies the first numerically singular pivot.
    !> After row equilibration, use partial pivoting, elimination and back substitution.
    !> The pivot threshold is 64 times working-precision machine epsilon.
    !>
    !> \param[in,out] matrix Coefficient matrix; overwritten by row scaling and elimination.
    !> \param[in,out] rhs Right-hand side on entry; solution vector on successful exit.
    !> \param[out] info Zero on success; positive for a singular pivot, negative for invalid
    !>                  arguments/shapes.
    !******************************************************************************

    SUBROUTINE solve_2x2_pivoted( matrix, rhs, info )

    IMPLICIT NONE

        !> Coefficient matrix; overwritten by row scaling and elimination.
        REAL(wp), INTENT(INOUT) :: matrix(2,2)

        !> Right-hand side on entry; solution vector on successful exit.
        REAL(wp), INTENT(INOUT) :: rhs(2)

        !> Zero on success; positive for a singular pivot, negative for invalid arguments/shapes.
        INTEGER, INTENT(OUT) :: info

        !> Index within the active equations or elimination rows, as applicable.
        INTEGER :: i

        !> Gaussian elimination multiplier [-].
        REAL(wp) :: factor

        !> Singularity threshold for the row-equilibrated matrix [-].
        REAL(wp) :: pivot_tol

        !> Largest absolute matrix entry in the current row before equilibration.
        REAL(wp) :: row_scale

        !> Temporary scalar used when exchanging pivot rows or RHS entries.
        REAL(wp) :: swap_value

        info = 0

        ! Equilibrate each row before testing pivots against machine precision.
        DO i = 1,2
            row_scale = MAXVAL(ABS(matrix(i,:)))

            IF ( row_scale .LE. TINY(1.0_wp) ) THEN
                info = i
                RETURN

            END IF

            matrix(i,:) = matrix(i,:) / row_scale
            rhs(i) = rhs(i) / row_scale

        END DO

        pivot_tol = pivot_tol_factor * EPSILON(1.0_wp)

        ! Select the larger first-column pivot and exchange the RHS consistently.
        IF ( ABS(matrix(2,1)) .GT. ABS(matrix(1,1)) ) THEN
            swap_value = matrix(1,1)
            matrix(1,1) = matrix(2,1)
            matrix(2,1) = swap_value

            swap_value = matrix(1,2)
            matrix(1,2) = matrix(2,2)
            matrix(2,2) = swap_value

            swap_value = rhs(1)
            rhs(1) = rhs(2)
            rhs(2) = swap_value

        END IF

        IF ( ABS(matrix(1,1)) .LE. pivot_tol ) THEN
            info = 1
            RETURN

        END IF

        factor = matrix(2,1) / matrix(1,1)
        matrix(2,1) = factor
        matrix(2,2) = matrix(2,2) - factor * matrix(1,2)
        rhs(2) = rhs(2) - factor * rhs(1)

        IF ( ABS(matrix(2,2)) .LE. pivot_tol ) THEN
            info = 2
            RETURN

        END IF

        rhs(2) = rhs(2) / matrix(2,2)
        rhs(1) = ( rhs(1) - matrix(1,2) * rhs(2) ) / matrix(1,1)

        RETURN

    END SUBROUTINE solve_2x2_pivoted


    !******************************************************************************
    !> \brief Solve a three-equation dense system with guarded partial pivoting.
    !
    !> @details The matrix and right-hand side are overwritten with the elimination
    !> factors and the solution, respectively. Rows are equilibrated before
    !> elimination so that dimensional differences do not affect pivot tests.
    !> A nonzero info value identifies the first numerically singular pivot.
    !> After row equilibration, use partial pivoting, elimination and back substitution.
    !> The pivot threshold is 64 times working-precision machine epsilon.
    !>
    !> \param[in,out] matrix Coefficient matrix; overwritten by row scaling and elimination.
    !> \param[in,out] rhs Right-hand side on entry; solution vector on successful exit.
    !> \param[out] info Zero on success; positive for a singular pivot, negative for invalid
    !>                  arguments/shapes.
    !******************************************************************************

    SUBROUTINE solve_3x3_pivoted( matrix, rhs, info )

    IMPLICIT NONE

        !> Coefficient matrix; overwritten by row scaling and elimination.
        REAL(wp), INTENT(INOUT) :: matrix(3,3)

        !> Right-hand side on entry; solution vector on successful exit.
        REAL(wp), INTENT(INOUT) :: rhs(3)

        !> Zero on success; positive for a singular pivot, negative for invalid arguments/shapes.
        INTEGER, INTENT(OUT) :: info

        !> Index within the active equations or elimination rows, as applicable.
        INTEGER :: i

        !> Conservative equation index or elimination column, as applicable.
        INTEGER :: j

        !> Selected partial-pivot row index.
        INTEGER :: pivot_row

        !> Gaussian elimination multiplier [-].
        REAL(wp) :: factor

        !> Absolute magnitude of the selected equilibrated pivot [-].
        REAL(wp) :: pivot_abs

        !> Singularity threshold for the row-equilibrated matrix [-].
        REAL(wp) :: pivot_tol

        !> Largest absolute matrix entry in the current row before equilibration.
        REAL(wp) :: row_scale

        !> Temporary scalar used when exchanging pivot rows or RHS entries.
        REAL(wp) :: swap_value

        info = 0

        ! Equilibrate each row before testing pivots against machine precision.
        DO i = 1,3
            row_scale = MAXVAL(ABS(matrix(i,:)))

            IF ( row_scale .LE. TINY(1.0_wp) ) THEN
                info = i
                RETURN

            END IF

            matrix(i,:) = matrix(i,:) / row_scale
            rhs(i) = rhs(i) / row_scale

        END DO

        pivot_tol = pivot_tol_factor * EPSILON(1.0_wp)

        ! First elimination column.
        pivot_row = 1
        pivot_abs = ABS(matrix(1,1))

        IF ( ABS(matrix(2,1)) .GT. pivot_abs ) THEN
            pivot_row = 2
            pivot_abs = ABS(matrix(2,1))

        END IF

        IF ( ABS(matrix(3,1)) .GT. pivot_abs ) THEN
            pivot_row = 3
            pivot_abs = ABS(matrix(3,1))

        END IF

        IF ( pivot_abs .LE. pivot_tol ) THEN
            info = 1
            RETURN

        END IF

        IF ( pivot_row .NE. 1 ) THEN

            DO j=1,3
                swap_value = matrix(1,j)
                matrix(1,j) = matrix(pivot_row,j)
                matrix(pivot_row,j) = swap_value

            END DO

            swap_value = rhs(1)
            rhs(1) = rhs(pivot_row)
            rhs(pivot_row) = swap_value

        END IF

        factor = matrix(2,1) / matrix(1,1)
        matrix(2,1) = factor
        matrix(2,2) = matrix(2,2) - factor * matrix(1,2)
        matrix(2,3) = matrix(2,3) - factor * matrix(1,3)
        rhs(2) = rhs(2) - factor * rhs(1)

        factor = matrix(3,1) / matrix(1,1)
        matrix(3,1) = factor
        matrix(3,2) = matrix(3,2) - factor * matrix(1,2)
        matrix(3,3) = matrix(3,3) - factor * matrix(1,3)
        rhs(3) = rhs(3) - factor * rhs(1)

        ! Second elimination column.
        pivot_row = 2
        pivot_abs = ABS(matrix(2,2))

        IF ( ABS(matrix(3,2)) .GT. pivot_abs ) THEN
            pivot_row = 3
            pivot_abs = ABS(matrix(3,2))

        END IF

        IF ( pivot_abs .LE. pivot_tol ) THEN
            info = 2
            RETURN

        END IF

        IF ( pivot_row .NE. 2 ) THEN

            DO j=1,3
                swap_value = matrix(2,j)
                matrix(2,j) = matrix(pivot_row,j)
                matrix(pivot_row,j) = swap_value

            END DO

            swap_value = rhs(2)
            rhs(2) = rhs(pivot_row)
            rhs(pivot_row) = swap_value

        END IF

        factor = matrix(3,2) / matrix(2,2)
        matrix(3,2) = factor
        matrix(3,3) = matrix(3,3) - factor * matrix(2,3)
        rhs(3) = rhs(3) - factor * rhs(2)

        IF ( ABS(matrix(3,3)) .LE. pivot_tol ) THEN
            info = 3
            RETURN

        END IF

        ! Back substitution.
        rhs(3) = rhs(3) / matrix(3,3)
        rhs(2) = ( rhs(2) - matrix(2,3) * rhs(3) ) / matrix(2,2)
        rhs(1) = ( rhs(1) - matrix(1,2) * rhs(2)                                                                       &
            - matrix(1,3) * rhs(3) ) / matrix(1,1)

        RETURN

    END SUBROUTINE solve_3x3_pivoted

    !******************************************************************************
    !> @brief Backtrack a conservative Newton direction using the frozen row-scaled residual norm.
    !> @details Divide both norms by the current largest scaled residual before comparison.
    !> The exact Newton model supplies the Armijo slope; acceptance always uses the actual trial residual.
    !> Cap the normalized correction norm, then halve the trial fraction until an
    !> admissible represented state satisfies the dimensional tolerances or reduces
    !> the frozen row-scaled norm by the Armijo bound. Keep inactive entries fixed.
    !> Stop if no distinct represented candidate remains; restore old coordinates
    !> on failure without replacing the entry residual.
    !> @param[in] q_normalized_old Active normalized coordinates at the current iterate.
    !> @param[in] q_scale Frozen conservative column scales.
    !> @param[in] q_fixed Conservative state with inactive components held fixed.
    !> @param[in] q_group_input Frozen backward-Euler group input.
    !> @param[in] correction Newton direction in normalized coordinates.
    !> @param[in] residual_scale Frozen positive residual row scales.
    !> @param[out] q_normalized Accepted normalized coordinates, or restored coordinates.
    !> @param[in,out] residual Unscaled residual at the current/accepted iterate.
    !> @param[in] max_step_norm Maximum normalized step length.
    !> @param[out] failure_reason Empty on acceptance; otherwise the cause of the failed search.
    !> @param[in] dt Backward-Euler interval [s].
    !> @param[in] Bprime_x Local bed x derivative.
    !> @param[in] Bprime_y Local bed y derivative.
    !> @param[in] Zs Frozen stochastic rheology value.
    !> @param[in] active_equations Active conservative indices.
    !> @param[in] source_group Validated Newton group.
    !> @param[in,out] real_scratch Cell-local physical-state workspace.
    !> @param[in] thermal Layer thermal configuration.
    !> @param[in] rheology Layer rheology configuration.
    !> @param[in] stochastic_enabled Whether stochastic rheology is enabled.
    !> @param[in] context Frozen cell-local thermal contact.
    !> @param[in] residual_tol Dimensional convergence limits.
    SUBROUTINE lnsrch(q_normalized_old,q_scale,q_fixed,q_group_input,correction,residual_scale,q_normalized,residual,  &
        max_step_norm,                                                                                                 &
        failure_reason,dt,Bprime_x,Bprime_y,Zs,active_equations,source_group,real_scratch,thermal,rheology,            &
        stochastic_enabled,context,residual_tol)

        !> Active normalized coordinates at the current iterate.
        REAL(wp), INTENT(IN) :: q_normalized_old(n_vars)

        !> Frozen conservative column scales.
        REAL(wp), INTENT(IN) :: q_scale(n_vars)

        !> Conservative state with inactive components held fixed.
        REAL(wp), INTENT(IN) :: q_fixed(n_vars)

        !> Frozen backward-Euler group input.
        REAL(wp), INTENT(IN) :: q_group_input(n_vars)

        !> Newton direction in normalized coordinates.
        REAL(wp), INTENT(IN) :: correction(n_vars)

        !> Frozen positive residual row scales.
        REAL(wp), INTENT(IN) :: residual_scale(n_eqns)

        !> Maximum normalized step length.
        REAL(wp), INTENT(IN) :: max_step_norm

        !> Accepted normalized coordinates, or restored coordinates.
        REAL(wp), INTENT(OUT) :: q_normalized(n_vars)

        !> Unscaled residual at the current/accepted iterate.
        REAL(wp), INTENT(INOUT) :: residual(n_eqns)

        !> Empty on acceptance; otherwise the cause of the failed search.
        CHARACTER(*), INTENT(OUT) :: failure_reason

        !> Backward-Euler interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Local bed x derivative.
        REAL(wp), INTENT(IN) :: Bprime_x

        !> Local bed y derivative.
        REAL(wp), INTENT(IN) :: Bprime_y

        !> Frozen stochastic rheology value.
        REAL(wp), INTENT(IN) :: Zs

        !> Dimensional convergence limits.
        REAL(wp), INTENT(IN) :: residual_tol(n_eqns)

        !> Active conservative indices.
        INTEGER, INTENT(IN) :: active_equations(:)

        !> Validated Newton group.
        TYPE(source_group_type), INTENT(IN) :: source_group

        !> Cell-local physical-state workspace.
        TYPE(physical_state_real), INTENT(INOUT) :: real_scratch

        !> Layer thermal configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Layer rheology configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Whether stochastic rheology is enabled.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> Frozen cell-local thermal contact.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        !> Sufficient-decrease coefficient for backtracking [-].
        REAL(wp), PARAMETER :: armijo=1.0E-4_wp

        !> Maximum number of halvings allowed for the represented line-search trial.
        INTEGER, PARAMETER :: max_backtracks=DIGITS(1.0_wp)+8

        !> Normalized Newton correction after applying the step-length cap [-].
        REAL(wp) :: direction(n_vars)

        !> Dimensional conservative state reconstructed for source evaluation.
        REAL(wp) :: q_eval(n_vars)

        !> Dimensional residual of the current line-search trial.
        REAL(wp) :: trial_residual(n_eqns)

        !> Entry residual divided by frozen row scales [-].
        REAL(wp) :: scaled_residual(SIZE(active_equations))

        !> Trial residual divided by frozen row scales [-].
        REAL(wp) :: trial_scaled(SIZE(active_equations))

        !> Backtracking multiplier applied to the capped normalized correction [-].
        REAL(wp) :: trial_fraction

        !> Euclidean norm of the proposed normalized correction [-].
        REAL(wp) :: step_norm

        !> Factor limiting the correction norm before backtracking [-].
        REAL(wp) :: step_fraction

        !> Largest absolute row-scaled entry residual [-].
        REAL(wp) :: merit_scale

        !> Entry norm after division by the common merit scale [-].
        REAL(wp) :: old_norm

        !> Trial norm after division by the common merit scale [-].
        REAL(wp) :: trial_norm

        !> Maximum trial norm allowed by the sufficient-decrease test [-].
        REAL(wp) :: armijo_bound

        !> Current backtracking iteration.
        INTEGER :: backtrack

        !> Index within the active equations or elimination rows, as applicable.
        INTEGER :: i

        !> Conservative equation index selected from the active set.
        INTEGER :: equation

        !> Whether the source evaluation accepted its conservative state.
        LOGICAL :: evaluation_ok

        !> Whether any distinct represented trial state was formed.
        LOGICAL :: saw_changed

        !> Whether any represented trial passed source admissibility.
        LOGICAL :: saw_admissible

        !> Whether the current trial satisfies a line-search acceptance criterion.
        LOGICAL :: accept_trial

        failure_reason='no represented line-search trial'
        q_normalized=q_normalized_old
        scaled_residual=residual(active_equations)/residual_scale(active_equations)
        merit_scale=MAXVAL(ABS(scaled_residual))

        IF (merit_scale==0.0_wp) THEN
            failure_reason='scaled line-search residual vanished'
            RETURN
        END IF

        ! The frozen row scaling defines the same merit as before. A common
        ! local factor cancels from the comparison but prevents the norm
        ! and its directional derivative from underflowing near a stiff root.
        old_norm=NORM2(scaled_residual/merit_scale)
        direction=correction
        step_norm=NORM2(direction(active_equations))
        step_fraction=1.0_wp
        IF (step_norm>max_step_norm) step_fraction=max_step_norm/step_norm
        direction=direction*step_fraction

        ! For J*d=-F the squared-merit directional derivative is -2*merit.
        ! Use its equivalent norm bound, not a numerically vanishing gradient
        ! dot product. Even an inexact linear solve must reduce the real merit.
        ! Never evaluate an unchanged trial; backtrack after physical rejection.
        saw_changed=.FALSE.
        saw_admissible=.FALSE.
        trial_fraction=1.0_wp

        DO backtrack=0,max_backtracks
            IF (verbose_level>=4 .AND. .NOT.omp_in_parallel()) WRITE(*,*) 'alam',trial_fraction
            q_normalized=q_normalized_old+trial_fraction*direction
            q_eval=q_fixed

            ! Reconstruct only active components; preserve the exact inactive state.
            DO i=1,SIZE(active_equations)
                equation=active_equations(i)
                q_eval(equation)=q_normalized(equation)*q_scale(equation)
            END DO

            IF (ALL(q_eval(active_equations)==q_fixed(active_equations))) EXIT
            saw_changed=.TRUE.

            CALL eval_f(q_eval,q_group_input,dt,Bprime_x,Bprime_y,trial_residual,Zs,active_equations,                  &
                source_group,real_scratch,evaluation_ok,thermal,rheology,stochastic_enabled,context)

            IF (evaluation_ok) THEN
                saw_admissible=.TRUE.
                accept_trial=ALL(ABS(trial_residual)<=residual_tol)
                trial_norm=HUGE(1.0_wp)

                IF (.NOT.accept_trial) THEN
                    trial_scaled=trial_residual(active_equations)/residual_scale(active_equations)

                    ! Reject a clearly larger norm before dividing by a very small reference.
                    IF (MAXVAL(ABS(trial_scaled))<=merit_scale*old_norm) THEN
                        trial_norm=NORM2(trial_scaled/merit_scale)
                        armijo_bound=old_norm*SQRT(1.0_wp-2.0_wp*armijo*trial_fraction*step_fraction)
                        accept_trial=trial_norm<old_norm .AND. trial_norm<=armijo_bound
                    END IF
                END IF

                IF (verbose_level>=4 .AND. .NOT.omp_in_parallel()) THEN
                    WRITE(*,*) 'lnsrch: scaled residual norms',old_norm,trial_norm
                    CALL debug_pause('nonlinear line-search iteration')
                END IF

                IF (accept_trial) THEN
                    failure_reason=''
                    residual=trial_residual
                    RETURN
                END IF
            END IF

            trial_fraction=0.5_wp*trial_fraction
        END DO

        q_normalized=q_normalized_old
        IF (saw_changed) failure_reason='all represented line-search trials rejected by source'
        IF (saw_admissible) failure_reason='no sufficient residual decrease in line search'
    END SUBROUTINE lnsrch

    !******************************************************************************
    !> @brief Evaluate the dimensional backward-Euler residual on the active equations.
    !> @details Evaluate the REAL implicit source at the full conservative trial.
    !> On acceptance form the stored difference Q-Q0 before subtracting dt*S,
    !> preserving cancellation-sensitive evaluation order. Only active equations
    !> receive nonzero residual entries; return immediately on physical rejection.
    !> @param[in] q_eval Local conservative state.
    !> @param[in] q_group_input Frozen conservative group input.
    !> @param[in] dt Backward-Euler interval [s].
    !> @param[in] Bprime_x Local bed x derivative.
    !> @param[in] Bprime_y Local bed y derivative.
    !> @param[out] residual Dimensional residual, zero on inactive equations.
    !> @param[in] Zs Frozen stochastic rheology value.
    !> @param[in] active_equations Active conservative indices.
    !> @param[in] source_group Validated Newton group.
    !> @param[in,out] real_scratch Cell-local physical-state workspace.
    !> @param[out] accepted Whether evaluation is admissible.
    !> @param[in] thermal Layer thermal configuration.
    !> @param[in] rheology Layer rheology configuration.
    !> @param[in] stochastic_enabled Whether stochastic rheology is enabled.
    !> @param[in] context Frozen cell-local thermal contact.
    SUBROUTINE eval_f(q_eval,q_group_input,dt,Bprime_x,Bprime_y,residual,Zs,active_equations,                          &
        source_group,real_scratch,accepted,thermal,rheology,stochastic_enabled,context)

        !> Local conservative state.
        REAL(wp), INTENT(IN) :: q_eval(n_vars)

        !> Frozen conservative group input.
        REAL(wp), INTENT(IN) :: q_group_input(n_vars)

        !> Backward-Euler interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Local bed x derivative.
        REAL(wp), INTENT(IN) :: Bprime_x

        !> Local bed y derivative.
        REAL(wp), INTENT(IN) :: Bprime_y

        !> Frozen stochastic rheology value.
        REAL(wp), INTENT(IN) :: Zs

        !> Dimensional residual, zero on inactive equations.
        REAL(wp), INTENT(OUT) :: residual(n_eqns)

        !> Active conservative indices.
        INTEGER, INTENT(IN) :: active_equations(:)

        !> Validated Newton group.
        TYPE(source_group_type), INTENT(IN) :: source_group

        !> Layer thermal configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Layer rheology configuration.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Whether stochastic rheology is enabled.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> Frozen cell-local thermal contact.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        !> Cell-local physical-state workspace.
        TYPE(physical_state_real), INTENT(INOUT) :: real_scratch

        !> Whether evaluation is admissible.
        LOGICAL, INTENT(OUT) :: accepted

        !> Implicit source rate evaluated on the REAL conservative state.
        REAL(wp) :: rate_implicit(n_eqns)

        !> Negative implicit source rate used in the backward-Euler residual.
        REAL(wp) :: negative_rate(n_eqns)

        !> Index within the active equations or elimination rows, as applicable.
        INTEGER :: i

        !> Conservative equation index selected from the active set.
        INTEGER :: equation
        ! Preserve the conservative difference even under reassociation.
        !> Stored conservative difference from the frozen group input; VOLATILE preserves evaluation
        !> order.
        REAL(wp), VOLATILE :: delta_q(n_vars)

        CALL eval_source_implicit_real(Bprime_x,Bprime_y,Zs,q_eval,rate_implicit,source_group,                         &
            real_scratch,accepted,thermal,rheology,stochastic_enabled,context)
        residual=0.0_wp
        ! No residual is available for a physically rejected source evaluation.
        IF (.NOT.accepted) RETURN

        negative_rate=-rate_implicit
        delta_q=q_eval-q_group_input

        DO i=1,SIZE(active_equations)
            equation=active_equations(i)
            residual(equation)=delta_q(equation)+dt*negative_rate(equation)
        END DO

    END SUBROUTINE eval_f

    !******************************************************************************
    !> One complex source evaluation. Multiply the imaginary response by
    !> response_factor to differentiate with respect to normalized coordinates.
    !> @brief Evaluate a complex-step source probe.
    !> @details Scale the imaginary displacement to protect squared momentum probes from underflow.
    !> @param[in] q_eval Conserved variables at the Newton iterate.
    !> @param[in] q_scale Scales for the Jacobian columns.
    !> @param[in] Bprime_x Local bed x derivative.
    !> @param[in] Bprime_y Local bed y derivative.
    !> @param[in] Zs Frozen stochastic rheology value.
    !> @param[in] equation Column index for the complex step.
    !> @param[out] rate_complex Source rates at the perturbed state.
    !> @param[out] response_factor Scale mapping the imaginary response to a normalized column.
    !> @param[in] source_group Active implicit source group.
    !> @param[in] thermal Selected thermal coefficients.
    !> @param[in] rheology Selected rheology coefficients.
    !> @param[in] stochastic_enabled Enable stochastic forcing.
    !> @param[in] context Optional cell data for the source evaluation.
    !> @param[in,out] implicit_scratch Reusable complex physical state.
    !> @param[out] accepted True for a valid source evaluation.
    SUBROUTINE eval_rate_probe(q_eval,q_scale,Bprime_x,Bprime_y,rate_complex,response_factor,Zs,equation,              &
        source_group,implicit_scratch,accepted,thermal,rheology,stochastic_enabled,context)

        !> Conserved variables at the Newton iterate.
        REAL(wp), INTENT(IN) :: q_eval(n_vars)

        !> Scales for the Jacobian columns.
        REAL(wp), INTENT(IN) :: q_scale(n_vars)
        !> Local bed x derivative.
        REAL(wp), INTENT(IN) :: Bprime_x
        !> Local bed y derivative.
        REAL(wp), INTENT(IN) :: Bprime_y
        !> Frozen stochastic rheology value.
        REAL(wp), INTENT(IN) :: Zs

        !> Column index for the complex step.
        INTEGER, INTENT(IN) :: equation

        !> Source rates at the perturbed state.
        COMPLEX(wp), INTENT(OUT) :: rate_complex(n_eqns)

        !> Scale mapping the imaginary response to a normalized column.
        REAL(wp), INTENT(OUT) :: response_factor

        !> Active implicit source group.
        TYPE(source_group_type), INTENT(IN) :: source_group

        !> Selected thermal coefficients.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Selected rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Enable stochastic forcing.
        LOGICAL, INTENT(IN) :: stochastic_enabled

        !> Optional cell data for the source evaluation.
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context

        !> Reusable complex physical state.
        TYPE(physical_state_complex), INTENT(INOUT) :: implicit_scratch

        !> True for a valid source evaluation.
        LOGICAL, INTENT(OUT) :: accepted

        !> Dimensionless imaginary step in scaled coordinates.
        REAL(wp) :: complex_step_perturbation

        !> Reciprocal of the normalized imaginary step.
        REAL(wp) :: inverse_complex_step_perturbation

        !> Imaginary increment in physical units of the active unknown.
        REAL(wp) :: displacement

        !> Conserved variables with a single imaginary displacement.
        COMPLEX(wp) :: q_perturbed(n_vars)
        accepted=.TRUE.
        complex_step_perturbation=n_vars*EPSILON(1.0_wp)
        inverse_complex_step_perturbation=1.0_wp/complex_step_perturbation
        q_perturbed=CMPLX(q_eval,0.0_wp,wp)
        displacement=complex_step_perturbation*q_scale(equation)
        response_factor=inverse_complex_step_perturbation
        IF (equation==idx_uEqn .OR. equation==idx_vEqn) THEN
            ! Protect the probe velocity from underflow when squared. The
            ! unit-speed mass reference is the same as at exact rest.
            IF (displacement<SQRT(TINY(1.0_wp))*ABS(q_eval(idx_totMassEqn))) THEN
                displacement=SQRT(TINY(1.0_wp))*ABS(q_eval(idx_totMassEqn))
                response_factor=q_scale(equation)/displacement
            END IF
        END IF
        q_perturbed(equation)=CMPLX(q_eval(equation),displacement,wp)
        CALL eval_source_implicit(Bprime_x,Bprime_y,Zs,q_cell=q_perturbed,rate=rate_complex,                           &
            group=source_group,physical_scratch=implicit_scratch,accepted=accepted,thermal=thermal,                    &
            rheology=rheology,stochastic_enabled=stochastic_enabled,context=context)
        ! An invalid complex source evaluation cannot provide a usable Jacobian column.
    END SUBROUTINE eval_rate_probe

END MODULE nonlinear_solver_2d
