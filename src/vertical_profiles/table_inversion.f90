!> @brief Safeguarded nonlinear Gauss--Seidel inversion of the wet conservative profile map.
MODULE table_inversion
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp
    USE table_interpolation, ONLY : profile_table_type,evaluate_profile,limit_profile_seed
    USE table_moments, ONLY : assemble_moments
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
        !> Accepted and rejected vector Aitken candidates.
        INTEGER :: accelerated=0,rejected=0
        !> Infinity norm of the scaled complete conservative residual.
        REAL(wp) :: residual=HUGE(1.0_wp)
    END TYPE inversion_stats_type

    ABSTRACT INTERFACE
        !> @brief Evaluate a wet conservative map at fixed integrated composition.
        !> @param[in] context Read-only caller-owned physical data.
        !> @param[in] w Thickness, mean speed and mean temperature.
        !> @param[in] x Integrated mass fractions including residual carrier.
        !> @param[out] q Total mass, momentum magnitude, energy and constituent inventories.
        !> @param[out] accepted True for an admissible evaluated state.
        SUBROUTINE conservative_map(context,w,x,q,accepted)
            IMPORT wp
            CLASS(*), INTENT(IN) :: context
            REAL(wp), INTENT(IN) :: w(3),x(:)
            REAL(wp), INTENT(OUT) :: q(:)
            LOGICAL, INTENT(OUT) :: accepted
        END SUBROUTINE conservative_map

        !> @brief Evaluate vertically constant material densities at the trial temperature.
        !> @param[in] context Read-only authoritative material configuration.
        !> @param[in] temperature Trial geometrical mean temperature [K].
        !> @param[in] x Fixed integrated mass fractions.
        !> @param[out] rho Constituent material densities [kg/m3].
        !> @param[out] accepted True if material properties are defined at the trial state.
        SUBROUTINE material_density(context,temperature,x,rho,accepted)
            IMPORT wp
            CLASS(*), INTENT(IN) :: context
            REAL(wp), INTENT(IN) :: temperature,x(:)
            REAL(wp), INTENT(OUT) :: rho(:)
            LOGICAL, INTENT(OUT) :: accepted
        END SUBROUTINE material_density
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

CONTAINS

    !> @brief Invert the common wet table map without family-specific inverse formulas.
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
    SUBROUTINE invert_profile(table,cp,density,material,target,initial,tolerance,max_sweeps,accelerate,                &
        w,x,accepted,stats)
        TYPE(profile_table_type), TARGET, INTENT(IN) :: table
        REAL(wp), TARGET, INTENT(IN) :: cp(:)
        PROCEDURE(material_density) :: density
        CLASS(*), TARGET, INTENT(IN) :: material
        REAL(wp), INTENT(IN) :: target(:),initial(3),tolerance
        INTEGER, INTENT(IN) :: max_sweeps
        LOGICAL, INTENT(IN) :: accelerate
        REAL(wp), INTENT(OUT) :: w(3),x(:)
        LOGICAL, INTENT(OUT) :: accepted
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

    END SUBROUTINE invert_profile

    !> @brief Evaluate the same conservative-only table map used by direct conversion.
    !> @param[in] context Borrowed table and material arguments.
    !> @param[in] w Trial thickness, speed and temperature.
    !> @param[in] x Fixed integrated mass fractions.
    !> @param[out] q Integrated conservative trial state.
    !> @param[out] accepted True if the trial state is physically and tabularly admissible.
    SUBROUTINE table_map(context,w,x,q,accepted)
        CLASS(*), INTENT(IN) :: context
        REAL(wp), INTENT(IN) :: w(3),x(:)
        REAL(wp), INTENT(OUT) :: q(:)
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: rho(SIZE(x)),bulk(4),solid(4,SIZE(x)-1)

        accepted=.FALSE.

        SELECT TYPE (context)
        TYPE IS (profile_inverse_context)
            CALL context%density(context%material,w(3),x,rho,accepted)
            IF (.NOT.accepted) RETURN
            CALL evaluate_profile(context%table,w(1),w(2),w(3),x,rho,bulk,solid,accepted,conservative_only=.TRUE.)
            IF (.NOT.accepted) RETURN
            CALL assemble_moments(w(1),w(2),w(3),x,rho,context%cp,bulk,solid,q)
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
        PROCEDURE(conservative_map) :: map
        CLASS(*), INTENT(IN) :: context
        REAL(wp), INTENT(IN) :: target(:),initial(3),tolerance
        INTEGER, INTENT(IN) :: max_sweeps
        LOGICAL, INTENT(IN) :: accelerate
        REAL(wp), INTENT(OUT) :: w(3),x(:)
        LOGICAL, INTENT(OUT) :: accepted
        TYPE(inversion_stats_type), INTENT(OUT) :: stats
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
    !> @param[in] map Admissibility-checking conservative evaluator.
    !> @param[in] context Read-only map data.
    !> @param[in] w Trial thickness, speed and temperature.
    !> @param[in] x Fixed integrated composition.
    !> @param[out] q Trial conservative quantities.
    !> @param[out] accepted True for a finite nonnegative conservative map at a wet state.
    !> @param[in,out] stats Counts direct evaluations.
    SUBROUTINE evaluate_trial(map,context,w,x,q,accepted,stats)
        PROCEDURE(conservative_map) :: map
        CLASS(*), INTENT(IN) :: context
        REAL(wp), INTENT(IN) :: w(3),x(:)
        REAL(wp), INTENT(OUT) :: q(:)
        LOGICAL, INTENT(OUT) :: accepted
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
