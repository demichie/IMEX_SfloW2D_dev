!> @file table_inversion.f90
!> @brief Conservative-to-primitive inversion of the wet table map.
!> @details Recovers thickness, geometric speed and temperature at fixed integrated
!> constituent mass fractions using the same map as direct conversion.
!> Sequential ratio corrections with backtracking and optional vector
!> Aitken acceleration remain inside the physical domain. Complex-step
!> queries implicitly differentiate the converged REAL map, not the solver.

!> @brief Safeguarded nonlinear Gauss--Seidel inversion of the wet conservative profile map.
!> @details Recovers thickness, geometric speed and temperature at fixed integrated
!> constituent mass fractions using the same map as direct conversion.
!> Sequential ratio corrections with backtracking and optional vector
!> Aitken acceleration remain inside the physical domain. Complex-step
!> queries implicitly differentiate the converged REAL map, not the solver.
MODULE table_inversion
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp
    USE table_interpolation, ONLY : profile_table_type,evaluate_profile,limit_profile_seed,profile_solid_count
    USE table_moments, ONLY : assemble_moments,profile_is_finite
    USE lapack_interfaces_2d, ONLY : solve_dense_system
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: invert_profile,solve_inverse,inversion_stats_type

    !> @brief Cell-local convergence evidence; not part of the prognostic state.
    TYPE :: inversion_stats_type
        !> Completed Gauss--Seidel sweeps.
        INTEGER :: sweeps=0
        !> Direct conservative map evaluations, including rejected trials.
        INTEGER :: evaluations=0
        !> Additional initial-speed trials after rejection of the original seed.
        INTEGER :: seed_retries=0
        !> Additional COMPLEX map evaluations for implicit differentiation.
        INTEGER :: tangent_evaluations=0
        !> Number of accepted vector Aitken candidates.
        INTEGER :: accelerated=0

        !> Number of rejected vector Aitken candidates.
        INTEGER :: rejected=0
        !> Infinity norm of the scaled complete conservative residual.
        REAL(wp) :: residual=HUGE(1.0_wp)
    END TYPE inversion_stats_type

    ABSTRACT INTERFACE
        !> @brief Evaluate a wet conservative map at fixed integrated composition.
        !> @details Callback contract for a trial w=(h,U,T) and fixed mass fractions.
        !> Return mass, scalar momentum, sensible energy and constituent masses,
        !> or accepted=false for an inadmissible trial.
        !> @param[in] context Read-only caller-owned physical data.
        !> @param[in] w Thickness, mean speed and mean temperature.
        !> @param[in] x Integrated mass fractions including residual carrier.
        !> @param[out] q Total mass, momentum magnitude, energy and constituent inventories.
        !> @param[out] accepted True for an admissible evaluated state.
        SUBROUTINE conservative_map(context,w,x,q,accepted)
            IMPORT wp

            !> Read-only caller-owned physical data.
            CLASS(*), INTENT(IN) :: context

            !> Thickness, mean speed and mean temperature.
            REAL(wp), INTENT(IN) :: w(3)

            !> Integrated mass fractions including residual carrier.
            REAL(wp), INTENT(IN) :: x(:)

            !> Total mass, momentum magnitude, energy and constituent inventories.
            REAL(wp), INTENT(OUT) :: q(:)

            !> True for an admissible evaluated state.
            LOGICAL, INTENT(OUT) :: accepted
        END SUBROUTINE conservative_map

        !> @brief Evaluate vertically constant material densities at the trial temperature.
        !> @details Callback contract for the material-density closure at trial temperature
        !> and fixed mass fractions. Densities are vertically constant.
        !> @param[in] context Read-only authoritative material configuration.
        !> @param[in] temperature Trial geometrical mean temperature [K].
        !> @param[in] x Fixed integrated mass fractions.
        !> @param[out] rho Constituent material densities [kg/m3].
        !> @param[out] accepted True if material properties are defined at the trial state.
        SUBROUTINE material_density(context,temperature,x,rho,accepted)
            IMPORT wp

            !> Read-only authoritative material configuration.
            CLASS(*), INTENT(IN) :: context

            !> Trial geometrical mean temperature [K].
            REAL(wp), INTENT(IN) :: temperature

            !> Fixed integrated mass fractions.
            REAL(wp), INTENT(IN) :: x(:)

            !> Constituent material densities [kg/m3].
            REAL(wp), INTENT(OUT) :: rho(:)

            !> True if material properties are defined at the trial state.
            LOGICAL, INTENT(OUT) :: accepted
        END SUBROUTINE material_density
        !> @brief Evaluate the analytic continuation of the material density law.
        !> @details Complex-step counterpart of the material-density callback. Preserve
        !> temperature and composition perturbations while checking the base state.
        !> @param[in] context Read-only authoritative material configuration.
        !> @param[in] temperature Complex-step geometrical mean temperature.
        !> @param[in] x Complex-step integrated composition.
        !> @param[out] rho Constituent material densities retaining the perturbation.
        !> @param[out] accepted True for admissible real material properties.
        SUBROUTINE material_density_complex(context,temperature,x,rho,accepted)
            IMPORT wp

            !> Read-only authoritative material configuration.
            CLASS(*), INTENT(IN) :: context

            !> Complex-step geometrical mean temperature.
            COMPLEX(wp), INTENT(IN) :: temperature

            !> Complex-step integrated composition.
            COMPLEX(wp), INTENT(IN) :: x(:)

            !> Constituent material densities retaining the perturbation.
            COMPLEX(wp), INTENT(OUT) :: rho(:)

            !> True for admissible real material properties.
            LOGICAL, INTENT(OUT) :: accepted
        END SUBROUTINE material_density_complex
    END INTERFACE

    !> @brief Local borrowed arguments of the direct table map, with no copied configuration.
    TYPE :: profile_inverse_context
        !> Initialized read-only profile table.
        TYPE(profile_table_type), POINTER :: table=>NULL()
        !> Constant constituent heat capacities.
        REAL(wp), POINTER :: cp(:)=>NULL()
        !> Caller-owned material configuration.
        CLASS(*), POINTER :: material=>NULL()
        !> Caller-owned material density evaluation.
        PROCEDURE(material_density), POINTER, NOPASS :: density=>NULL()
    END TYPE profile_inverse_context

    !> @brief Select wet REAL inversion or implicit complex-step inversion.
    INTERFACE invert_profile
        MODULE PROCEDURE invert_profile_real,invert_profile_complex
    END INTERFACE invert_profile

CONTAINS

    !> @brief Invert the common wet table map without family-specific inverse formulas.
    !> @details Bind the read-only table, heat capacities and density callback into a
    !> local context. Restrict only the initial seed with explicit table limits,
    !> then invoke the common three-coordinate inverse with a speed ceiling.
    !> Return convergence evidence, never clip an accepted solution.
    !> @param[in] table Initialized compatible table.
    !> @param[in] cp Constant constituent heat capacities [J/(kg K)].
    !> @param[in] density Material density callback, evaluated at every trial state.
    !> @param[in] material Authoritative configuration borrowed by the callback.
    !> @param[in] target Total mass, momentum magnitude, energy and all constituent inventories.
    !> @param[in] initial Uniform-inversion estimate (thickness, mean speed, mean temperature).
    !> @param[in] tolerance Requested scaled conservative residual tolerance.
    !> @param[in] max_sweeps Maximum nonlinear iteration sweeps.
    !> @param[in] accelerate Enable safeguarded vector Aitken extrapolation.
    !> @param[out] w Recovered wet primitives; usable only when accepted.
    !> @param[out] x Integrated mass fractions recovered from target.
    !> @param[out] accepted True only for a converged, admissible state.
    !> @param[out] stats Cell-local iteration evidence.
    SUBROUTINE invert_profile_real(table,cp,density,material,target,initial,tolerance,max_sweeps,accelerate,           &
        w,x,accepted,stats)

        !> Initialized compatible table.
        TYPE(profile_table_type), TARGET, INTENT(IN) :: table

        !> Constant constituent heat capacities [J/(kg K)].
        REAL(wp), TARGET, INTENT(IN) :: cp(:)

        !> Material density callback, evaluated at every trial state.
        PROCEDURE(material_density) :: density

        !> Authoritative configuration borrowed by the callback.
        CLASS(*), TARGET, INTENT(IN) :: material

        !> Total mass, momentum magnitude, energy and all constituent inventories.
        REAL(wp), INTENT(IN) :: target(:)

        !> Uniform-inversion estimate (thickness, mean speed, mean temperature).
        REAL(wp), INTENT(IN) :: initial(3)

        !> Requested scaled conservative residual tolerance.
        REAL(wp), INTENT(IN) :: tolerance

        !> Maximum nonlinear iteration sweeps.
        INTEGER, INTENT(IN) :: max_sweeps

        !> Enable safeguarded vector Aitken extrapolation.
        LOGICAL, INTENT(IN) :: accelerate

        !> Recovered wet primitives; usable only when accepted.
        REAL(wp), INTENT(OUT) :: w(3)

        !> Integrated mass fractions recovered from target.
        REAL(wp), INTENT(OUT) :: x(:)

        !> True only for a converged, admissible state.
        LOGICAL, INTENT(OUT) :: accepted

        !> Cell-local iteration evidence.
        TYPE(inversion_stats_type), INTENT(OUT) :: stats
        TYPE(profile_inverse_context) :: context
        REAL(wp) :: seed(3),speed_ceiling

        IF (SIZE(cp)/=SIZE(x)) ERROR STOP 'invalid inverse heat capacity dimensions'
        context%table=>table
        context%cp=>cp
        context%material=>material
        context%density=>density
        seed=initial
        CALL limit_profile_seed(table,seed,speed_ceiling)
        CALL solve_inverse(table_map,context,target,seed,tolerance,max_sweeps,accelerate,w,x,accepted,stats,           &
            speed_ceiling)

    END SUBROUTINE invert_profile_real

    !> @brief Recover a complex-step state by implicit differentiation of the converged REAL map.
    !> @details This is a first-order complex-step continuation, not a nonlinear complex solve.
    !>          Differentiate the physical map, never the seed search or Aitken/backtracking.
    !>          The real base selects table intervals and physical branches.
    !> @param[in] table Initialized compatible table.
    !> @param[in] cp Constant constituent heat capacities.
    !> @param[in] density REAL material density evaluation.
    !> @param[in] density_complex Consistent COMPLEX material density evaluation.
    !> @param[in] material Authoritative configuration borrowed by both callbacks.
    !> @param[in] target Complex-step conservative quantities.
    !> @param[in] initial REAL initial primitive estimate, used only for the base solve.
    !> @param[in] tolerance Requested scaled conservative residual tolerance.
    !> @param[in] max_sweeps Maximum nonlinear REAL sweeps.
    !> @param[in] accelerate Enable safeguarded REAL Aitken extrapolation.
    !> @param[out] w Recovered base primitives and their imaginary perturbations.
    !> @param[out] x Integrated mass fractions and their imaginary perturbations.
    !> @param[out] accepted True when both base and tangent satisfy the conservative map.
    !> @param[out] stats REAL iteration evidence and additional tangent evaluation count.
    SUBROUTINE invert_profile_complex(table,cp,density,density_complex,material,target,initial,tolerance,              &
        max_sweeps,accelerate,w,x,accepted,stats)

        !> Initialized compatible table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Constant constituent heat capacities.
        REAL(wp), INTENT(IN) :: cp(:)

        !> REAL initial primitive estimate, used only for the base solve.
        REAL(wp), INTENT(IN) :: initial(3)

        !> Requested scaled conservative residual tolerance.
        REAL(wp), INTENT(IN) :: tolerance

        !> REAL material density evaluation.
        PROCEDURE(material_density) :: density

        !> Consistent COMPLEX material density evaluation.
        PROCEDURE(material_density_complex) :: density_complex

        !> Authoritative configuration borrowed by both callbacks.
        CLASS(*), INTENT(IN) :: material

        !> Complex-step conservative quantities.
        COMPLEX(wp), INTENT(IN) :: target(:)

        !> Maximum nonlinear REAL sweeps.
        INTEGER, INTENT(IN) :: max_sweeps

        !> Enable safeguarded REAL Aitken extrapolation.
        LOGICAL, INTENT(IN) :: accelerate

        !> Recovered base primitives and their imaginary perturbations.
        COMPLEX(wp), INTENT(OUT) :: w(3)

        !> Integrated mass fractions and their imaginary perturbations.
        COMPLEX(wp), INTENT(OUT) :: x(:)

        !> True when both base and tangent satisfy the conservative map.
        LOGICAL, INTENT(OUT) :: accepted

        !> REAL iteration evidence and additional tangent evaluation count.
        TYPE(inversion_stats_type), INTENT(OUT) :: stats
        REAL(wp), PARAMETER :: step=1.0E-30_wp
        REAL(wp) :: wr(3),xr(SIZE(x)),qr(SIZE(target)),qscale(SIZE(target)),wscale(3)
        REAL(wp) :: jac(3,3),rhs(3),perturbation,error,tangent_tolerance
        COMPLEX(wp) :: trial(3),q(SIZE(target))
        INTEGER :: k,ipiv(3),info
        LOGICAL :: ok

        accepted=.FALSE.
        stats=inversion_stats_type()
        w=initial
        x=0.0_wp
        IF (SIZE(target)/=SIZE(x)+3 .OR. SIZE(cp)/=SIZE(x)) ERROR STOP 'invalid complex inverse dimensions'
        IF (ANY(.NOT.profile_is_finite(target))) RETURN
        qr=REAL(target,wp)
        CALL invert_profile_real(table,cp,density,material,qr,initial,tolerance,max_sweeps,accelerate,                 &
            wr,xr,ok,stats)
        w=wr
        x=xr
        IF (.NOT.ok) RETURN

        ! The unperturbed result is the actual REAL inverse, not a second iteration.
        IF (ALL(AIMAG(target)==0.0_wp)) THEN
            accepted=.TRUE.
            RETURN
        END IF

        x=CMPLX(xr,AIMAG(target(4:)/target(1)),wp)
        qscale=MAX(ABS(qr),MAX(TINY(1.0_wp),EPSILON(1.0_wp)*qr(1)))
        wscale=ABS(wr)
        IF (wr(2)==0.0_wp) wscale(2)=1.0_wp
        perturbation=MAXVAL(ABS(AIMAG(target)/qscale))
        IF (perturbation<=0.0_wp) RETURN

        ! Remove the fixed-composition contribution from the target perturbation.
        CALL complex_table_map(table,cp,density_complex,material,w,x,q,ok,stats)
        IF (.NOT.ok) RETURN
        rhs=(AIMAG(target(:3)/qscale(:3))-AIMAG(q(:3)/qscale(:3)))/perturbation

        ! Assemble the scaled three-variable Jacobian at fixed REAL composition.
        ! Differentiate each scaled primitive coordinate at fixed real composition.
        DO k=1,3
            trial=wr
            trial(k)=CMPLX(wr(k),step*wscale(k),wp)
            CALL complex_table_map(table,cp,density_complex,material,trial,CMPLX(xr,0.0_wp,wp),q,ok,stats)
            IF (.NOT.ok) RETURN
            jac(:,k)=(AIMAG(q(:3))/step)/qscale(:3)
        END DO

        IF (ANY(.NOT.ieee_is_finite(jac)) .OR. ANY(.NOT.ieee_is_finite(rhs))) RETURN
        CALL solve_dense_system(jac,rhs,ipiv,info)
        IF (info/=0 .OR. ANY(.NOT.ieee_is_finite(rhs))) RETURN
        w=CMPLX(wr,(rhs*perturbation)*wscale,wp)

        ! Test the complete imaginary residual, including constituent inventories.
        CALL complex_table_map(table,cp,density_complex,material,w,x,q,ok,stats)
        IF (.NOT.ok) RETURN
        error=MAXVAL(ABS((AIMAG(q)/qscale-AIMAG(target)/qscale)/perturbation))
        tangent_tolerance=MAX(tolerance,100.0_wp*EPSILON(1.0_wp))
        IF (.NOT.ieee_is_finite(error) .OR. error>tangent_tolerance) RETURN
        IF (MAXVAL(ABS((REAL(q,wp)-qr)/qscale))>2.0_wp*tolerance) RETURN
        accepted=.TRUE.

    END SUBROUTINE invert_profile_complex

    !> @brief Evaluate the common conservative map with complex-step material and profile values.
    !> @details Validate finite complex trial coordinates and their physical real parts.
    !> Evaluate perturbed material densities and conservative-only profile
    !> moments, assemble the same direct map, and count tangent evaluations.
    !> Reject failed closures or nonfinite conservative outputs.
    !> @param[in] table Initialized compatible table.
    !> @param[in] cp Constant constituent heat capacities.
    !> @param[in] density Complex-step material density callback.
    !> @param[in] material Authoritative material configuration.
    !> @param[in] w Complex-step trial primitives.
    !> @param[in] x Complex-step integrated composition.
    !> @param[out] q Complex-step conservative state.
    !> @param[out] accepted True when the common direct map accepts the trial.
    !> @param[in,out] stats Counts additional tangent evaluations.
    SUBROUTINE complex_table_map(table,cp,density,material,w,x,q,accepted,stats)

        !> Initialized compatible table.
        TYPE(profile_table_type), INTENT(IN) :: table

        !> Constant constituent heat capacities.
        REAL(wp), INTENT(IN) :: cp(:)

        !> Complex-step material density callback.
        PROCEDURE(material_density_complex) :: density

        !> Authoritative material configuration.
        CLASS(*), INTENT(IN) :: material

        !> Complex-step trial primitives.
        COMPLEX(wp), INTENT(IN) :: w(3)

        !> Complex-step integrated composition.
        COMPLEX(wp), INTENT(IN) :: x(:)

        !> Complex-step conservative state.
        COMPLEX(wp), INTENT(OUT) :: q(:)

        !> True when the common direct map accepts the trial.
        LOGICAL, INTENT(OUT) :: accepted

        !> Counts additional tangent evaluations.
        TYPE(inversion_stats_type), INTENT(INOUT) :: stats
        COMPLEX(wp) :: rho(SIZE(x)),bulk(4),solid(4,profile_solid_count(table))

        accepted=.FALSE.
        IF (ANY(.NOT.profile_is_finite(w)) .OR. ANY(.NOT.profile_is_finite(x))) RETURN
        IF (REAL(w(1),wp)<=0.0_wp .OR. REAL(w(2),wp)<0.0_wp .OR. REAL(w(3),wp)<=0.0_wp) RETURN
        stats%tangent_evaluations=stats%tangent_evaluations+1
        CALL density(material,w(3),x,rho,accepted)
        IF (.NOT.accepted) RETURN
        CALL evaluate_profile(table,w(1),w(2),w(3),x,rho,bulk,solid,accepted,conservative_only=.TRUE.)
        IF (.NOT.accepted) RETURN
        CALL assemble_moments(w(1),w(2),w(3),x,rho,cp,bulk,solid,q)
        accepted=ALL(profile_is_finite(q))

    END SUBROUTINE complex_table_map

    !> @brief Evaluate the same conservative-only table map used by direct conversion.
    !> @details Recover the local inverse context, evaluate REAL densities and only the
    !> moments needed for conservative conversion. Reuse assemble_moments;
    !> invalid context or dimensions are fatal, out-of-domain trials reject.
    !> @param[in] context Borrowed table and material arguments.
    !> @param[in] w Trial thickness, speed and temperature.
    !> @param[in] x Fixed integrated mass fractions.
    !> @param[out] q Integrated conservative trial state.
    !> @param[out] accepted True if the trial state is physically and tabularly admissible.
    SUBROUTINE table_map(context,w,x,q,accepted)

        !> Borrowed table and material arguments.
        CLASS(*), INTENT(IN) :: context

        !> Trial thickness, speed and temperature.
        REAL(wp), INTENT(IN) :: w(3)

        !> Fixed integrated mass fractions.
        REAL(wp), INTENT(IN) :: x(:)

        !> Integrated conservative trial state.
        REAL(wp), INTENT(OUT) :: q(:)

        !> True if the trial state is physically and tabularly admissible.
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: rho(SIZE(x)),bulk(4),solid(4,SIZE(x)-1)
        INTEGER :: ns

        accepted=.FALSE.

        SELECT TYPE (context)
        TYPE IS (profile_inverse_context)
            CALL context%density(context%material,w(3),x,rho,accepted)
            IF (.NOT.accepted) RETURN
            ns=profile_solid_count(context%table)
            IF (ns>=SIZE(x)) ERROR STOP 'invalid inverse particle count'
            CALL evaluate_profile(context%table,w(1),w(2),w(3),x,rho,bulk,solid(:,:ns),accepted,&
                conservative_only=.TRUE.)
            IF (.NOT.accepted) RETURN
            CALL assemble_moments(w(1),w(2),w(3),x,rho,context%cp,bulk,solid(:,:ns),q)
        CLASS DEFAULT
            ERROR STOP 'invalid inverse map context'
        END SELECT

    END SUBROUTINE table_map

    !> @brief Solve three coupled conservative equations by sequential ratio corrections.
    !> @details Backtrack each coordinate correction until its residual decreases. Every
    !>          acceleration uses two complete sweeps and must improve the full residual.
    !>          No extrapolated or clipped conservative solution is accepted.
    !> @param[in] map Admissibility-checking conservative evaluator.
    !> @param[in] context Read-only map data.
    !> @param[in] target Total mass, momentum magnitude, energy and all constituent masses.
    !> @param[in] initial Wet primitive seed, supplied by the caller.
    !> @param[in] tolerance Scaled infinity-norm convergence tolerance.
    !> @param[in] max_sweeps Maximum number of complete sweeps.
    !> @param[in] accelerate Enable vector Aitken candidates.
    !> @param[out] w Recovered primitives, usable only when accepted.
    !> @param[out] x Fixed composition inferred from target inventories.
    !> @param[out] accepted True only if the entire conservative residual converged.
    !> @param[out] stats Iteration and residual evidence.
    !> @param[in] speed_ceiling Optional upper speed for recovery of an inadmissible seed.
    SUBROUTINE solve_inverse(map,context,target,initial,tolerance,max_sweeps,accelerate,w,x,accepted,stats,            &
        speed_ceiling)

        !> Admissibility-checking conservative evaluator.
        PROCEDURE(conservative_map) :: map

        !> Read-only map data.
        CLASS(*), INTENT(IN) :: context

        !> Total mass, momentum magnitude, energy and all constituent masses.
        REAL(wp), INTENT(IN) :: target(:)

        !> Wet primitive seed, supplied by the caller.
        REAL(wp), INTENT(IN) :: initial(3)

        !> Scaled infinity-norm convergence tolerance.
        REAL(wp), INTENT(IN) :: tolerance

        !> Maximum number of complete sweeps.
        INTEGER, INTENT(IN) :: max_sweeps

        !> Enable vector Aitken candidates.
        LOGICAL, INTENT(IN) :: accelerate

        !> Recovered primitives, usable only when accepted.
        REAL(wp), INTENT(OUT) :: w(3)

        !> Fixed composition inferred from target inventories.
        REAL(wp), INTENT(OUT) :: x(:)

        !> True only if the entire conservative residual converged.
        LOGICAL, INTENT(OUT) :: accepted

        !> Iteration and residual evidence.
        TYPE(inversion_stats_type), INTENT(OUT) :: stats

        !> Optional upper speed for recovery of an inadmissible seed.
        REAL(wp), INTENT(IN), OPTIONAL :: speed_ceiling
        REAL(wp) :: q(SIZE(target)),trial_q(SIZE(target)),scale(SIZE(target)),trial(3),candidate(3)
        REAL(wp) :: first(3),middle(3),start(3),wscale(3),d1(3),d2(3),dd(3),denom,ratio,step,error
        INTEGER :: k,j,sweep
        LOGICAL :: ok,changed

        accepted=.FALSE.
        stats=inversion_stats_type()
        w=initial
        x=0.0_wp
        IF (SIZE(x)<1 .OR. SIZE(target)/=SIZE(x)+3) ERROR STOP 'invalid inverse conservative dimensions'
        IF (.NOT.ieee_is_finite(tolerance)) ERROR STOP 'invalid inverse tolerance'
        IF (tolerance<=0.0_wp .OR. max_sweeps<1) ERROR STOP 'invalid inverse iteration controls'
        IF (ANY(.NOT.ieee_is_finite(target))) RETURN
        IF (ANY(target<0.0_wp) .OR. target(1)<=0.0_wp .OR. target(3)<=0.0_wp) RETURN
        IF (ANY(target(4:)>target(1))) RETURN
        x=target(4:)/target(1)
        IF (ABS(SUM(x)-1.0_wp)>1.0E-12_wp) RETURN

        ! Species and momentum are scaled by their own nonzero inventories, with
        ! a roundoff floor based on total mass. Exactly zero target momentum fixes speed.
        scale=MAX(ABS(target),MAX(TINY(1.0_wp),EPSILON(1.0_wp)*target(1)))
        IF (target(2)==0.0_wp) w(2)=0.0_wp
        IF (target(2)>0.0_wp .AND. w(2)<=0.0_wp) RETURN
        CALL evaluate_trial(map,context,w,x,q,ok,stats)

        ! A rejected stratified seed may be too slow to satisfy the coupled basal bound.
        ! Search only the supplied speed interval, keeping h, T and composition fixed.
        ! Every candidate must pass the same direct-map checks; no profile is substituted.
        IF (.NOT.ok .AND. PRESENT(speed_ceiling)) THEN
            IF (ALL(ieee_is_finite(w))) THEN
                IF (target(2)>0.0_wp .AND. w(1)>0.0_wp .AND. w(3)>0.0_wp .AND. w(2)>0.0_wp) THEN
                    DO WHILE (w(2)<speed_ceiling)
                        trial=w
                        trial(2)=w(2)+MIN(w(2),speed_ceiling-w(2))
                        IF (trial(2)<=w(2)) EXIT
                        w=trial
                        stats%seed_retries=stats%seed_retries+1
                        CALL evaluate_trial(map,context,w,x,q,ok,stats)
                        IF (ok) EXIT
                    END DO
                END IF
            END IF
        END IF

        IF (.NOT.ok) RETURN
        stats%residual=MAXVAL(ABS((q-target)/scale))

        IF (stats%residual<=tolerance) THEN
            accepted=.TRUE.
            RETURN
        END IF

        ! Sequential updates use the latest accepted conservative map after each coordinate.
        DO sweep=1,max_sweeps
            start=w
            IF (MOD(sweep,2)==1) first=w
            changed=.FALSE.

            DO k=1,3
                IF (ABS((q(k)-target(k))/scale(k))<=tolerance) CYCLE
                IF (q(k)<=0.0_wp .OR. target(k)<=0.0_wp) CYCLE
                ratio=target(k)/q(k)
                candidate=w
                candidate(k)=w(k)*ratio
                IF (.NOT.ieee_is_finite(candidate(k))) CYCLE
                step=1.0_wp

                ! Backtrack until this coordinate improves without leaving the physical domain.
                DO j=1,40
                    trial=w
                    trial(k)=w(k)+step*(candidate(k)-w(k))
                    IF (trial(k)==w(k)) EXIT
                    CALL evaluate_trial(map,context,trial,x,trial_q,ok,stats)

                    IF (ok) THEN
                        IF (ABS(trial_q(k)-target(k))<ABS(q(k)-target(k))) THEN
                            w=trial
                            q=trial_q
                            changed=.TRUE.
                            EXIT
                        END IF
                    END IF

                    step=0.5_wp*step
                END DO
            END DO

            stats%sweeps=sweep
            stats%residual=MAXVAL(ABS((q-target)/scale))
            IF (stats%residual<=tolerance) THEN
                accepted=.TRUE.
                RETURN
            END IF

            IF (accelerate) THEN
                IF (MOD(sweep,2)==1) THEN
                    middle=w
                ELSE
                    ! Vector Aitken in dimensionless primitive coordinates, anchored at
                    ! the latest iterate. In multiple dimensions, projecting the first
                    ! increment instead can pull the candidate towards an older state.
                    ! Use two complete sweeps for the scaled vector Aitken proposal.
                    wscale=MAX(ABS(first),ABS(middle),ABS(w),TINY(1.0_wp))
                    IF (target(2)==0.0_wp) wscale(2)=1.0_wp
                    d1=(middle-first)/wscale
                    d2=(w-middle)/wscale
                    dd=d2-d1
                    denom=DOT_PRODUCT(dd,dd)

                    IF (denom>EPSILON(1.0_wp)*MAX(DOT_PRODUCT(d1,d1),DOT_PRODUCT(d2,d2)) .AND.                         &
                        denom>TINY(1.0_wp)) THEN
                        trial=w-(w-middle)*(DOT_PRODUCT(d2,dd)/denom)
                        IF (target(2)==0.0_wp) trial(2)=0.0_wp
                        CALL evaluate_trial(map,context,trial,x,trial_q,ok,stats)

                        IF (ok) THEN
                            error=MAXVAL(ABS((trial_q-target)/scale))
                            IF (error<stats%residual) THEN
                                w=trial
                                q=trial_q
                                stats%residual=error
                                stats%accelerated=stats%accelerated+1
                                changed=.TRUE.
                            ELSE
                                stats%rejected=stats%rejected+1
                            END IF
                        ELSE
                            stats%rejected=stats%rejected+1
                        END IF
                    END IF
                END IF
            END IF

            IF (stats%residual<=tolerance) THEN
                accepted=.TRUE.
                RETURN
            END IF
            IF (.NOT.changed .OR. ALL(w==start)) RETURN
        END DO

    END SUBROUTINE solve_inverse

    !> @brief Check trial primitives and evaluate the direct map without changing the iterate.
    !> @details Reject nonfinite or nonphysical trial coordinates before invoking the
    !> callback and incrementing its evaluation count. Require finite,
    !> nonnegative conservative components with positive mass and energy.
    !> The caller changes its current iterate only after a separate error test.
    !> @param[in] map Admissibility-checking conservative evaluator.
    !> @param[in] context Read-only map data.
    !> @param[in] w Trial thickness, speed and temperature.
    !> @param[in] x Fixed integrated composition.
    !> @param[out] q Trial conservative quantities.
    !> @param[out] accepted True for a finite nonnegative conservative map at a wet state.
    !> @param[in,out] stats Counts direct evaluations.
    SUBROUTINE evaluate_trial(map,context,w,x,q,accepted,stats)

        !> Admissibility-checking conservative evaluator.
        PROCEDURE(conservative_map) :: map

        !> Read-only map data.
        CLASS(*), INTENT(IN) :: context

        !> Trial thickness, speed and temperature.
        REAL(wp), INTENT(IN) :: w(3)

        !> Fixed integrated composition.
        REAL(wp), INTENT(IN) :: x(:)

        !> Trial conservative quantities.
        REAL(wp), INTENT(OUT) :: q(:)

        !> True for a finite nonnegative conservative map at a wet state.
        LOGICAL, INTENT(OUT) :: accepted

        !> Counts direct evaluations.
        TYPE(inversion_stats_type), INTENT(INOUT) :: stats

        accepted=.FALSE.
        IF (ANY(.NOT.ieee_is_finite(w))) RETURN
        IF (w(1)<=0.0_wp .OR. w(2)<0.0_wp .OR. w(3)<=0.0_wp) RETURN
        stats%evaluations=stats%evaluations+1
        CALL map(context,w,x,q,accepted)
        IF (.NOT.accepted) RETURN
        accepted=ALL(ieee_is_finite(q))
        IF (.NOT.accepted) RETURN
        accepted=ALL(q>=0.0_wp) .AND. q(1)>0.0_wp .AND. q(3)>0.0_wp

    END SUBROUTINE evaluate_trial

END MODULE table_inversion
