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
        idx_totMassEqn,idx_uEqn,idx_vEqn


    USE source_registry_2d, ONLY : source_group_type
    USE thermal_parameters_2d, ONLY : thermal_config_type
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE source_catalog_2d, ONLY : SOURCE_METHOD_NEWTON
    USE source_terms_2d, ONLY : eval_source_semi_implicit, eval_source_implicit, eval_source_implicit_real
    USE source_terms_2d, ONLY : source_cell_context_type
    USE state_types, ONLY : physical_state_complex, physical_state_real, &
        initialize_physical_state_real, initialize_physical_state_complex

    IMPLICIT NONE

    PRIVATE
    PUBLIC :: solve_backward_euler_group

    !> Relative threshold used to reject numerically singular small systems.
    REAL(wp), PARAMETER :: pivot_tol_factor = 64.0_wp

CONTAINS

    !> Solve the entire structurally affected conservative equation set.
    !> Every other conservative component remains fixed at its group input value.
    !> @param[in] thermal Immutable layer thermal configuration.
    !> @param[in] rheology Immutable layer rheology configuration.
    !> @brief Solve an ordered implicit source group with backward Euler/Newton.
    !> @details Validate the active equation set, evaluate the semi-implicit rate at
    !> group entry, and apply one common increment factor to prevent reversal of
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
        TYPE(source_group_type), INTENT(IN) :: source_group
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        LOGICAL, INTENT(IN) :: pore_enabled,stochastic_enabled
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context
        CHARACTER(*), OPTIONAL, INTENT(OUT) :: failure_reason
        REAL(wp), INTENT(INOUT) :: q_cell(n_vars)
        REAL(wp), INTENT(IN) :: dt,Bprime_x,Bprime_y,grav_correction,stochastic_value
        INTEGER, INTENT(OUT) :: iterations_used,linear_info
        LOGICAL, INTENT(OUT) :: converged,line_search_failed
        ! Optional reusable per-worker workspace; the fallback stays cell-local.
        TYPE(physical_state_complex), OPTIONAL, TARGET, INTENT(INOUT) :: complex_workspace
        TYPE(physical_state_complex), TARGET :: local_complex_workspace
        TYPE(physical_state_complex), POINTER :: active_workspace
        TYPE(physical_state_real), OPTIONAL, TARGET, INTENT(INOUT) :: real_workspace
        TYPE(physical_state_real), TARGET :: local_real_workspace
        TYPE(physical_state_real), POINTER :: active_real_workspace
        REAL(wp) :: q_in(n_vars),q_si(n_vars),semi_rate(n_eqns)
        REAL(wp) :: semi_scale,delta_momentum
        INTEGER :: n_active,i
        CHARACTER(96) :: reason

        q_in=q_cell
        iterations_used=0
        converged=.FALSE.
        line_search_failed=.FALSE.
        linear_info=-1
        IF (PRESENT(failure_reason)) failure_reason='invalid Newton group'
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
        ! Freeze the semi-implicit rate and limit its entire increment by one
        ! nonnegative factor, so neither momentum component crosses zero.
        ! Components initially at rest must not acquire a sign from friction.
        active_real_workspace=>local_real_workspace
        IF (PRESENT(real_workspace)) THEN
            active_real_workspace=>real_workspace
        ELSE
            CALL initialize_physical_state_real(local_real_workspace)
        END IF
        CALL eval_source_semi_implicit(source_group,q_in,Bprime_x,Bprime_y,grav_correction,stochastic_value, &
            semi_rate,active_real_workspace,rheology,pore_enabled,stochastic_enabled)
        semi_scale=1.0_wp

        DO i=2,3
            delta_momentum=dt*semi_rate(i)

            IF (q_in(i)==0.0_wp) THEN
                IF (delta_momentum/=0.0_wp) semi_scale=0.0_wp
            ELSEIF ((q_in(i)>0.0_wp .AND. delta_momentum<0.0_wp) .OR.                                                  &
                (q_in(i)<0.0_wp .AND. delta_momentum>0.0_wp)) THEN
                semi_scale=MIN(semi_scale,ABS(q_in(i)/delta_momentum))

            END IF

        END DO

        q_si=q_in+dt*semi_scale*semi_rate
        ! Set a component exactly to zero at its limiting crossing.
        DO i=2,3
            IF (q_in(i)==0.0_wp) q_si(i)=0.0_wp
            IF ((q_in(i)>0.0_wp .AND. q_si(i)<0.0_wp) .OR.                                                             &
                (q_in(i)<0.0_wp .AND. q_si(i)>0.0_wp)) q_si(i)=0.0_wp

        END DO
        ! q_si is both the corrected RHS and the Newton initial guess.
        q_cell=q_si
        linear_info=0
        IF (PRESENT(complex_workspace)) THEN
            active_workspace => complex_workspace
        ELSE
            active_workspace => local_complex_workspace
            CALL initialize_physical_state_complex(local_complex_workspace)
        END IF
        CALL solve_newton_group(source_group, source_group%equation_ids, q_cell, q_si, dt, Bprime_x, Bprime_y,         &
            stochastic_value,tol_abs,tol_rel,iterations_used,converged,linear_info,line_search_failed,                 &
            active_workspace,active_real_workspace,thermal,rheology,stochastic_enabled,context,reason)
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
    !> @param[in,out] qj Local conservative state; inactive entries remain unchanged.
    !> @param[in] q_group_input Frozen conservative group reference state.
    !> @param[in] dt_step Backward-Euler interval [s].
    !> @param[in] Bprimej_x Local bed x derivative.
    !> @param[in] Bprimej_y Local bed y derivative.
    !> @param[in] Zij Frozen stochastic rheology value.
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
    SUBROUTINE solve_newton_group(source_group,group_equations,qj,q_group_input,dt_step,Bprimej_x,Bprimej_y,Zij,       &
        tol_abs_local,tol_rel_local,iterations_used,converged,linear_info,line_search_failed,                          &
        implicit_scratch,real_scratch,thermal,rheology,stochastic_enabled,context,failure_reason)
        TYPE(source_group_type), INTENT(IN) :: source_group
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        LOGICAL, INTENT(IN) :: stochastic_enabled
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context
        INTEGER, INTENT(IN) :: group_equations(:)
        REAL(wp), INTENT(INOUT) :: qj(n_vars)
        REAL(wp), INTENT(IN) :: q_group_input(n_vars),dt_step,Bprimej_x,Bprimej_y,Zij
        REAL(wp), INTENT(IN) :: tol_abs_local,tol_rel_local
        INTEGER, INTENT(INOUT) :: iterations_used
        LOGICAL, INTENT(OUT) :: converged,line_search_failed
        INTEGER, INTENT(OUT) :: linear_info
        CHARACTER(*), INTENT(OUT) :: failure_reason
        TYPE(physical_state_complex), INTENT(INOUT) :: implicit_scratch
        TYPE(physical_state_real), INTENT(INOUT) :: real_scratch

        REAL(wp) :: qj_org(n_vars),qj_rel(n_vars),qj_rel_old(n_vars)
        REAL(wp) :: left_matrix(n_eqns,n_vars),right_term(n_eqns)
        REAL(wp) :: residual_tol(n_eqns),residual_scale(n_eqns)
        REAL(wp) :: momentum_scale,variable_scale,roundoff_step(SIZE(group_equations))
        REAL(wp) :: roundoff_residual(SIZE(group_equations))
        REAL(wp) :: desc_dir(n_vars),stpmax
        REAL(wp) :: group_matrix(SIZE(group_equations),SIZE(group_equations))
        REAL(wp) :: group_rhs(SIZE(group_equations))
        INTEGER :: group_pivot(SIZE(group_equations))
        INTEGER :: nl_iter,i,j,ok
        LOGICAL :: evaluation_ok,roundoff_ok
        CHARACTER(96) :: search_reason
        REAL(wp), PARAMETER :: STPMX=100.0_wp

        converged=.FALSE.
        line_search_failed=.FALSE.
        linear_info=0
        failure_reason='Newton iteration limit reached'

        ! Freeze column scales at the group entry. Binary powers preserve
        ! the represented conservative value on normalization and recovery.
        ! Only active columns need scales. Use a common momentum scale;
        ! at exact rest mass times a unit reference velocity supplies it.
        qj_org=1.0_wp
        qj_rel=0.0_wp
        momentum_scale=MAX(ABS(qj(idx_uEqn)),ABS(qj(idx_vEqn)))
        IF (momentum_scale==0.0_wp) momentum_scale=ABS(qj(idx_totMassEqn))

        DO i=1,SIZE(group_equations)
            j=group_equations(i)
            variable_scale=ABS(qj(j))
            IF (j==idx_uEqn .OR. j==idx_vEqn) variable_scale=momentum_scale

            IF (variable_scale>0.0_wp) THEN
                ! TINY is an arithmetic bound, not a physical dry-state cutoff.
                qj_org(j)=SCALE(1.0_wp,EXPONENT(MAX(variable_scale,TINY(1.0_wp)))-1)
            END IF

            qj_rel(j)=qj(j)/qj_org(j)
        END DO

        CALL eval_f(qj,q_group_input,dt_step,Bprimej_x,Bprimej_y,right_term,Zij,group_equations,                       &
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
            residual_tol(j)=tol_abs_local*MIN(1.0_wp,qj_org(j))+                                                       &
                tol_rel_local*MIN(ABS(right_term(j)),qj_org(j))
        END DO

        residual_scale=1.0_wp

        ! Test the dimensional residual before constructing each Newton correction.
        DO nl_iter=1,max_nl_iter
            iterations_used=iterations_used+1

            IF (ALL(ABS(right_term)<=residual_tol)) THEN
                converged=.TRUE.
                EXIT
            END IF

            CALL eval_jacobian(qj,qj_org,dt_step,Bprimej_x,Bprimej_y,left_matrix,Zij,group_equations,                  &
                source_group,implicit_scratch,evaluation_ok,thermal,rheology,stochastic_enabled,context)
            IF (.NOT.evaluation_ok) THEN
                failure_reason='Jacobian evaluation rejected'
                RETURN
            END IF

            ! Freeze row scales from the initial Jacobian and forcing.
            ! They equilibrate the merit and linear solve, not the physical
            ! convergence test. Keeping them fixed preserves the merit gradient.
            IF (nl_iter==1) THEN
                DO i=1,SIZE(group_equations)
                    j=group_equations(i)
                    residual_scale(j)=MAX(MAXVAL(ABS(left_matrix(j,group_equations))),                                 &
                        ABS(right_term(j)),qj_org(j))
                END DO
            END IF

            DO i=1,SIZE(group_equations)
                j=group_equations(i)
                left_matrix(j,:)=left_matrix(j,:)/residual_scale(j)
                group_rhs(i)=-right_term(j)/residual_scale(j)
                group_matrix(i,:)=left_matrix(j,group_equations)
            END DO

            ! Do not infer convergence from an unrepresentable scaled residual.
            IF (MAXVAL(ABS(group_rhs))==0.0_wp) THEN
                failure_reason='scaled Newton residual vanished before convergence'
                RETURN
            END IF

            ! Bound the attainable residual from a few ULPs of the actual
            ! active variables, not an absolute cutoff on their displacement.
            roundoff_step=4.0_wp*SPACING(qj_rel(group_equations))
            roundoff_residual=MATMUL(ABS(group_matrix),roundoff_step)
            roundoff_ok=ALL(ABS(group_rhs)<=residual_tol(group_equations)/                                             &
                residual_scale(group_equations)+roundoff_residual)

            roundoff_ok=roundoff_ok .AND. ALL((group_rhs/=0.0_wp) .OR.                                                 &
                ABS(right_term(group_equations))<=residual_tol(group_equations))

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
            desc_dir=0.0_wp
            desc_dir(group_equations)=group_rhs
            qj_rel_old=qj_rel
            stpmax=STPMX*MAX(NORM2(qj_rel(group_equations)),REAL(SIZE(group_equations),wp))

            ! Globalize every Newton step, including the first one.
            CALL lnsrch(qj_rel_old,qj_org,qj,q_group_input,desc_dir,residual_scale,qj_rel,right_term,stpmax,           &
                search_reason,dt_step,Bprimej_x,Bprimej_y,Zij,group_equations,source_group,real_scratch,thermal,       &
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
                qj(j)=qj_rel(j)*qj_org(j)
            END DO

            IF (ALL(ABS(right_term)<=residual_tol)) THEN
                converged=.TRUE.
                EXIT
            END IF
        END DO

        IF (converged) failure_reason=''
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

        REAL(wp), INTENT(INOUT) :: matrix(2,2)
        REAL(wp), INTENT(INOUT) :: rhs(2)
        INTEGER, INTENT(OUT) :: info

        INTEGER :: i
        REAL(wp) :: factor
        REAL(wp) :: pivot_tol
        REAL(wp) :: row_scale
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

        REAL(wp), INTENT(INOUT) :: matrix(3,3)
        REAL(wp), INTENT(INOUT) :: rhs(3)
        INTEGER, INTENT(OUT) :: info

        INTEGER :: i
        INTEGER :: j
        INTEGER :: pivot_row
        REAL(wp) :: factor
        REAL(wp) :: pivot_abs
        REAL(wp) :: pivot_tol
        REAL(wp) :: row_scale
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
    !> @param[in] qj_rel_NR_old Active normalized coordinates at the current iterate.
    !> @param[in] qj_org Frozen conservative column scales.
    !> @param[in] qj_fixed Conservative state with inactive components held fixed.
    !> @param[in] q_group_input Frozen backward-Euler group input.
    !> @param[in] desc_dir Newton direction in normalized coordinates.
    !> @param[in] residual_scale Frozen positive residual row scales.
    !> @param[out] qj_rel Accepted normalized coordinates, or restored coordinates.
    !> @param[in,out] right_term Unscaled residual at the current/accepted iterate.
    !> @param[in] stpmax Maximum normalized step length.
    !> @param[out] failure_reason Empty on acceptance; otherwise the cause of the failed search.
    !> @param[in] dt_step Backward-Euler interval [s].
    !> @param[in] Bprimej_x Local bed x derivative.
    !> @param[in] Bprimej_y Local bed y derivative.
    !> @param[in] Zij Frozen stochastic rheology value.
    !> @param[in] active_equations Active conservative indices.
    !> @param[in] source_group Validated Newton group.
    !> @param[in,out] real_scratch Cell-local physical-state workspace.
    !> @param[in] thermal Layer thermal configuration.
    !> @param[in] rheology Layer rheology configuration.
    !> @param[in] stochastic_enabled Whether stochastic rheology is enabled.
    !> @param[in] context Frozen cell-local thermal contact.
    !> @param[in] residual_tol Dimensional convergence limits.
    SUBROUTINE lnsrch(qj_rel_NR_old,qj_org,qj_fixed,q_group_input,desc_dir,residual_scale,qj_rel,right_term,stpmax,    &
        failure_reason,dt_step,Bprimej_x,Bprimej_y,Zij,active_equations,source_group,real_scratch,thermal,rheology,    &
        stochastic_enabled,context,residual_tol)
        REAL(wp), INTENT(IN) :: qj_rel_NR_old(n_vars),qj_org(n_vars),qj_fixed(n_vars),q_group_input(n_vars)
        REAL(wp), INTENT(IN) :: desc_dir(n_vars),residual_scale(n_eqns),stpmax
        REAL(wp), INTENT(OUT) :: qj_rel(n_vars)
        REAL(wp), INTENT(INOUT) :: right_term(n_eqns)
        CHARACTER(*), INTENT(OUT) :: failure_reason
        REAL(wp), INTENT(IN) :: dt_step,Bprimej_x,Bprimej_y,Zij,residual_tol(n_eqns)
        INTEGER, INTENT(IN) :: active_equations(:)
        TYPE(source_group_type), INTENT(IN) :: source_group
        TYPE(physical_state_real), INTENT(INOUT) :: real_scratch
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        LOGICAL, INTENT(IN) :: stochastic_enabled
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context
        REAL(wp), PARAMETER :: armijo=1.0E-4_wp
        INTEGER, PARAMETER :: max_backtracks=DIGITS(1.0_wp)+8
        REAL(wp) :: direction(n_vars),qj(n_vars),trial_residual(n_eqns)
        REAL(wp) :: scaled_residual(SIZE(active_equations)),trial_scaled(SIZE(active_equations))
        REAL(wp) :: alam,step_norm,step_fraction,merit_scale,old_norm,trial_norm,armijo_bound
        INTEGER :: backtrack,i,equation
        LOGICAL :: evaluation_ok,saw_changed,saw_admissible,accept_trial

        failure_reason='no represented line-search trial'
        qj_rel=qj_rel_NR_old
        scaled_residual=right_term(active_equations)/residual_scale(active_equations)
        merit_scale=MAXVAL(ABS(scaled_residual))

        IF (merit_scale==0.0_wp) THEN
            failure_reason='scaled line-search residual vanished'
            RETURN
        END IF

        ! The frozen row scaling defines the same merit as before. A common
        ! local factor cancels from the comparison but prevents the norm
        ! and its directional derivative from underflowing near a stiff root.
        old_norm=NORM2(scaled_residual/merit_scale)
        direction=desc_dir
        step_norm=NORM2(direction(active_equations))
        step_fraction=1.0_wp
        IF (step_norm>stpmax) step_fraction=stpmax/step_norm
        direction=direction*step_fraction

        ! For J*d=-F the squared-merit directional derivative is -2*merit.
        ! Use its equivalent norm bound, not a numerically vanishing gradient
        ! dot product. Even an inexact linear solve must reduce the real merit.
        ! Never evaluate an unchanged trial; backtrack after physical rejection.
        saw_changed=.FALSE.
        saw_admissible=.FALSE.
        alam=1.0_wp

        DO backtrack=0,max_backtracks
            IF (verbose_level>=4 .AND. .NOT.omp_in_parallel()) WRITE(*,*) 'alam',alam
            qj_rel=qj_rel_NR_old+alam*direction
            qj=qj_fixed

            ! Reconstruct only active components; preserve the exact inactive state.
            DO i=1,SIZE(active_equations)
                equation=active_equations(i)
                qj(equation)=qj_rel(equation)*qj_org(equation)
            END DO

            IF (ALL(qj(active_equations)==qj_fixed(active_equations))) EXIT
            saw_changed=.TRUE.

            CALL eval_f(qj,q_group_input,dt_step,Bprimej_x,Bprimej_y,trial_residual,Zij,active_equations,              &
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
                        armijo_bound=old_norm*SQRT(1.0_wp-2.0_wp*armijo*alam*step_fraction)
                        accept_trial=trial_norm<old_norm .AND. trial_norm<=armijo_bound
                    END IF
                END IF

                IF (verbose_level>=4 .AND. .NOT.omp_in_parallel()) THEN
                    WRITE(*,*) 'lnsrch: scaled residual norms',old_norm,trial_norm
                    CALL debug_pause('nonlinear line-search iteration')
                END IF

                IF (accept_trial) THEN
                    failure_reason=''
                    right_term=trial_residual
                    RETURN
                END IF
            END IF

            alam=0.5_wp*alam
        END DO

        qj_rel=qj_rel_NR_old
        IF (saw_changed) failure_reason='all represented line-search trials rejected by source'
        IF (saw_admissible) failure_reason='no sufficient residual decrease in line search'
    END SUBROUTINE lnsrch

    !******************************************************************************
    !> @brief Evaluate the dimensional backward-Euler residual on the active equations.
    !> @details Evaluate the REAL implicit source at the full conservative trial.
    !> On acceptance form the stored difference Q-Q0 before subtracting dt*S,
    !> preserving cancellation-sensitive evaluation order. Only active equations
    !> receive nonzero residual entries; return immediately on physical rejection.
    !> @param[in] qj Local conservative state.
    !> @param[in] q_group_input Frozen conservative group input.
    !> @param[in] dt_step Backward-Euler interval [s].
    !> @param[in] Bprimej_x Local bed x derivative.
    !> @param[in] Bprimej_y Local bed y derivative.
    !> @param[out] f_nl Dimensional residual, zero on inactive equations.
    !> @param[in] Zij Frozen stochastic rheology value.
    !> @param[in] active_equations Active conservative indices.
    !> @param[in] source_group Validated Newton group.
    !> @param[in,out] real_scratch Cell-local physical-state workspace.
    !> @param[out] accepted Whether evaluation is admissible.
    !> @param[in] thermal Layer thermal configuration.
    !> @param[in] rheology Layer rheology configuration.
    !> @param[in] stochastic_enabled Whether stochastic rheology is enabled.
    !> @param[in] context Frozen cell-local thermal contact.
    SUBROUTINE eval_f(qj,q_group_input,dt_step,Bprimej_x,Bprimej_y,f_nl,Zij,active_equations,                          &
        source_group,real_scratch,accepted,thermal,rheology,stochastic_enabled,context)
        REAL(wp), INTENT(IN) :: qj(n_vars),q_group_input(n_vars),dt_step,Bprimej_x,Bprimej_y,Zij
        REAL(wp), INTENT(OUT) :: f_nl(n_eqns)
        INTEGER, INTENT(IN) :: active_equations(:)
        TYPE(source_group_type), INTENT(IN) :: source_group
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        LOGICAL, INTENT(IN) :: stochastic_enabled
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context
        TYPE(physical_state_real), INTENT(INOUT) :: real_scratch
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: nh_term_impl(n_eqns),Rj(n_eqns)
        INTEGER :: i,equation
        ! Preserve the conservative difference even under reassociation.
        REAL(wp), VOLATILE :: delta_q(n_vars)

        CALL eval_source_implicit_real(Bprimej_x,Bprimej_y,Zij,qj,nh_term_impl,source_group, &
            real_scratch,accepted,thermal,rheology,stochastic_enabled,context)
        f_nl=0.0_wp
        IF (.NOT.accepted) RETURN

        Rj=-nh_term_impl
        delta_q=qj-q_group_input

        DO i=1,SIZE(active_equations)
            equation=active_equations(i)
            f_nl(equation)=delta_q(equation)+dt_step*Rj(equation)
        END DO

    END SUBROUTINE eval_f

    !******************************************************************************
    !> @brief Differentiate the dimensional residual with respect to normalized active columns.
    !> @details For column j, perturb Q_j by i*epsilon_cs*s_j while preserving every
    !> represented real component. Here epsilon_cs is n_vars times machine epsilon.
    !> Add the diagonal derivative s_j and subtract dt times the imaginary source
    !> response divided by epsilon_cs. The result is the dimensional residual
    !> Jacobian with respect to z_j, before the caller applies row scaling.
    !> Reject the Jacobian if any complex source evaluation fails.
    !> @param[in] qj Exact represented conservative state.
    !> @param[in] qj_org Frozen conservative column scales.
    !> @param[in] dt_step Backward-Euler interval [s].
    !> @param[in] Bprimej_x Local bed x derivative.
    !> @param[in] Bprimej_y Local bed y derivative.
    !> @param[out] left_matrix Jacobian of the dimensional residual in normalized coordinates.
    !> @param[in] Zij Frozen stochastic rheology value.
    !> @param[in] active_equations Active conservative indices.
    !> @param[in] source_group Validated Newton group.
    !> @param[in,out] implicit_scratch Cell-local complex physical-state workspace.
    !> @param[out] accepted Whether evaluation is admissible.
    !> @param[in] thermal Layer thermal configuration.
    !> @param[in] rheology Layer rheology configuration.
    !> @param[in] stochastic_enabled Whether stochastic rheology is enabled.
    !> @param[in] context Frozen cell-local thermal contact.
    SUBROUTINE eval_jacobian(qj,qj_org,dt_step,Bprimej_x,Bprimej_y,left_matrix,Zij,active_equations,                   &
        source_group,implicit_scratch,accepted,thermal,rheology,stochastic_enabled,context)
        REAL(wp), INTENT(IN) :: qj(n_vars),qj_org(n_vars),dt_step,Bprimej_x,Bprimej_y,Zij
        REAL(wp), INTENT(OUT) :: left_matrix(n_eqns,n_vars)
        INTEGER, INTENT(IN) :: active_equations(:)
        TYPE(source_group_type), INTENT(IN) :: source_group
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        LOGICAL, INTENT(IN) :: stochastic_enabled
        TYPE(source_cell_context_type), OPTIONAL, INTENT(IN) :: context
        TYPE(physical_state_complex), INTENT(INOUT) :: implicit_scratch
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: complex_step_perturbation,inverse_complex_step_perturbation
        COMPLEX(wp) :: nh_terms_cmplx_impl(n_eqns),qj_cmplx(n_vars)
        INTEGER :: i,j,equation

        accepted=.TRUE.
        complex_step_perturbation=n_vars*EPSILON(1.0_wp)
        inverse_complex_step_perturbation=1.0_wp/complex_step_perturbation
        left_matrix=0.0_wp

        ! Perturb only the selected imaginary column. In particular, mass
        ! and other inactive real components are not reconstructed or rounded.
        DO i=1,SIZE(active_equations)
            equation=active_equations(i)
            left_matrix(equation,equation)=qj_org(equation)
            qj_cmplx=CMPLX(qj,0.0_wp,wp)
            qj_cmplx(equation)=CMPLX(qj(equation),complex_step_perturbation*qj_org(equation),wp)

            CALL eval_source_implicit(Bprimej_x,Bprimej_y,Zij,c_qj=qj_cmplx,c_nh_term_impl=nh_terms_cmplx_impl,        &
                group=source_group,physical_scratch=implicit_scratch,accepted=accepted,thermal=thermal,                &
                rheology=rheology,stochastic_enabled=stochastic_enabled,context=context)
            IF (.NOT.accepted) RETURN

            DO j=1,SIZE(active_equations)
                left_matrix(active_equations(j),equation)=left_matrix(active_equations(j),equation)-dt_step*           &
                    (AIMAG(nh_terms_cmplx_impl(active_equations(j)))*inverse_complex_step_perturbation)
            END DO
        END DO

    END SUBROUTINE eval_jacobian


END MODULE nonlinear_solver_2d
