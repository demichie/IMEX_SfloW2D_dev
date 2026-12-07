!> @file packing_diagnostics_2d.f90
!> @brief Independent read-only witnesses for uniform-column solid packing.
!> @details Reports packing margins of conservative and primitive states at
!> spatial and source-group boundaries, without modifying candidate states or
!> production acceptance decisions.

!> @brief Read-only packing witnesses for uniform-profile conservative and primitive states.
!> @details This independent higher-precision reference is diagnostic only. It never limits
!>          a state or supplies production thermodynamics. Nonuniform columns are excluded.
MODULE packing_diagnostics_2d
    USE parameters_2d, ONLY : wp,n_vars,n_eqns,n_layers,n_solid,n_add_gas,gas_flag,idx_h,idx_T
    USE parameters_2d, ONLY : idx_totMassEqn,idx_engyEqn,idx_solidEqn_first,idx_solidEqn_last
    USE parameters_2d, ONLY : idx_solid_first,idx_solid_last,idx_add_gas_first,idx_add_gas_last
    USE constitutive_parameters_2d, ONLY : pres,rho_l,sp_heat_a,sp_heat_g,sp_gas_const_a,sp_gas_const_g
    USE solid_transport_parameters_2d, ONLY : rho_s,sp_heat_s,maximum_solid_packing
    USE state_mixture, ONLY : evaluate_mixture_phase_properties
    USE profile_configuration_2d, ONLY : has_nonuniform_profiles
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE, INTRINSIC :: iso_fortran_env, ONLY : error_unit
    IMPLICIT NONE
    PRIVATE

    !> Use at least 30 decimal digits when supported; otherwise report working precision.
    INTEGER, PARAMETER :: extended_kind=SELECTED_REAL_KIND(30)
    INTEGER, PARAMETER, PUBLIC :: packing_reference_kind=MERGE(extended_kind,wp,extended_kind>0)
    PUBLIC :: packing_diagnostics_requested,packing_reference_gap
    PUBLIC :: report_packing_transition,report_packing_group,report_packing_face

CONTAINS

    !> @brief Read the opt-in environment setting outside numerical kernels.
    !> @details Enable diagnostics only for a successful environment lookup with
    !> the value '1'. This setting affects reporting, not the physical update.
    !> @return True when IMEX_PACKING_DIAGNOSTICS is exactly one.
    LOGICAL FUNCTION packing_diagnostics_requested() RESULT(enabled)
        CHARACTER(LEN=8) :: value
        INTEGER :: status

        value=''
        CALL GET_ENVIRONMENT_VARIABLE('IMEX_PACKING_DIAGNOSTICS',value,STATUS=status)
        enabled=status==0 .AND. TRIM(value)=='1'
    END FUNCTION packing_diagnostics_requested

    !> @brief Independently evaluate alpha_max minus total solid volume fraction from stored masses.
    !> @details Use extensive heat capacity, gas-constant moment and sensible thermal content,
    !>          without the production mass-fraction reconstruction or numerical packing allowance.
    !>          Evaluate the ideal-gas or constant-density carrier EOS at reference precision.
    !> @param[in] q Conservative vector (or reference-precision affine candidate).
    !> @param[out] gap Dimensionless physical packing margin; negative means overpacking.
    !> @param[out] valid True when the reference evaluation has a defined physical composition.
    PURE SUBROUTINE packing_reference_gap(q,gap,valid)

        !> Conservative vector (or reference-precision affine candidate).
        REAL(packing_reference_kind), INTENT(IN) :: q(n_eqns)

        !> Dimensionless physical packing margin; negative means overpacking.
        REAL(packing_reference_kind), INTENT(OUT) :: gap

        !> True when the reference evaluation has a defined physical composition.
        LOGICAL, INTENT(OUT) :: valid

        !> Total mixture mass per unit horizontal area [kg/m2].
        REAL(packing_reference_kind) :: mass

        !> Combined solid mass per unit horizontal area [kg/m2].
        REAL(packing_reference_kind) :: solids

        !> Total carrier mass per unit horizontal area [kg/m2].
        REAL(packing_reference_kind) :: carrier

        !> Residual ambient-gas mass per unit horizontal area [kg/m2].
        REAL(packing_reference_kind) :: ambient

        !> Solid phase volume per unit mixture mass [m3/kg].
        REAL(packing_reference_kind) :: vs

        !> Carrier phase volume per unit mixture mass [m3/kg].
        REAL(packing_reference_kind) :: vc

        !> Mixture mass-specific heat capacity [J/(kg K)].
        REAL(packing_reference_kind) :: heat

        !> Gas-constant contribution per unit mixture mass [J/(kg K)].
        REAL(packing_reference_kind) :: gas_moment

        !> Recovered mixture temperature [K].
        REAL(packing_reference_kind) :: temperature
        INTEGER :: i,eq

        gap=0.0_packing_reference_kind
        valid=.FALSE.
        IF (n_solid<=0) RETURN
        IF (.NOT.ALL(ieee_is_finite(q))) RETURN
        IF (.NOT.ieee_is_finite(maximum_solid_packing)) RETURN
        IF (maximum_solid_packing<=0.0_wp .OR. maximum_solid_packing>1.0_wp) RETURN
        mass=q(idx_totMassEqn)
        IF (mass<0.0_packing_reference_kind) RETURN
        IF (ANY(q(idx_solidEqn_first:idx_solidEqn_last)<0.0_packing_reference_kind)) RETURN
        IF (ANY(q(idx_add_gas_first:idx_add_gas_last)<0.0_packing_reference_kind)) RETURN
        solids=SUM(q(idx_solidEqn_first:idx_solidEqn_last))
        carrier=mass-solids
        ambient=carrier-SUM(q(idx_add_gas_first:idx_add_gas_last))
        IF (carrier<0.0_packing_reference_kind .OR. ambient<0.0_packing_reference_kind) RETURN

        IF (mass==0.0_packing_reference_kind) THEN
            gap=REAL(maximum_solid_packing,packing_reference_kind)
            valid=.TRUE.
            RETURN
        END IF

        IF (q(idx_engyEqn)<=0.0_packing_reference_kind) RETURN
        vs=0.0_packing_reference_kind
        heat=0.0_packing_reference_kind

        ! Accumulate solid volume and sensible heat capacity at reference precision.
        DO i=1,n_solid
            eq=idx_solidEqn_first+i-1
            IF (rho_s(i)<=0.0_wp) RETURN
            vs=vs+(q(eq)/mass)/REAL(rho_s(i),packing_reference_kind)
            heat=heat+(q(eq)/mass)*REAL(sp_heat_s(i),packing_reference_kind)
        END DO

        IF (gas_flag) THEN
            IF (pres<=0.0_wp) RETURN
            heat=heat+(ambient/mass)*REAL(sp_heat_a,packing_reference_kind)
            gas_moment=(ambient/mass)*REAL(sp_gas_const_a,packing_reference_kind)

            ! Include additional gas species in both thermal and gas-constant moments.
            DO i=1,n_add_gas
                eq=idx_add_gas_first+i-1
                heat=heat+(q(eq)/mass)*REAL(sp_heat_g(i),packing_reference_kind)
                gas_moment=gas_moment+(q(eq)/mass)*REAL(sp_gas_const_g(i),packing_reference_kind)
            END DO

            IF (heat<=0.0_packing_reference_kind .OR. gas_moment<0.0_packing_reference_kind) RETURN
            temperature=(q(idx_engyEqn)/mass)/heat
            vc=(gas_moment*temperature)/REAL(pres,packing_reference_kind)
        ELSE
            IF (rho_l<=0.0_wp) RETURN
            vc=(carrier/mass)/REAL(rho_l,packing_reference_kind)
        END IF

        IF (.NOT.ALL(ieee_is_finite([vs,vc]))) RETURN
        IF (vs<0.0_packing_reference_kind .OR. vc<0.0_packing_reference_kind) RETURN
        IF (vs+vc<=0.0_packing_reference_kind) RETURN
        gap=REAL(maximum_solid_packing,packing_reference_kind)-vs/(vs+vc)
        valid=ieee_is_finite(gap)
    END SUBROUTINE packing_reference_gap

    !> @brief Measure the actual reconstructed primitive composition with the production EOS.
    !> @details Check finite thickness, temperature and closed fractions without
    !> clipping. Return the dry margin for numerical dry thickness; otherwise
    !> compute the difference between maximum packing and the actual solid volume
    !> fraction using the production mixture properties.
    !> @param[in] qp Primitive vector from the current numerical stage.
    !> @param[out] gap Dimensionless physical packing margin.
    !> @param[out] valid Whether the primitive composition can be evaluated without repair.
    SUBROUTINE primitive_gap(qp,gap,valid)

        !> Primitive vector from the current numerical stage.
        REAL(wp), INTENT(IN) :: qp(n_vars)

        !> Dimensionless physical packing margin.
        REAL(wp), INTENT(OUT) :: gap

        !> Whether the primitive composition can be evaluated without repair.
        LOGICAL, INTENT(OUT) :: valid
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp) :: x_g(n_add_gas)

        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        REAL(wp) :: alpha_s(n_solid)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        REAL(wp) :: alpha_g(n_add_gas)
        REAL(wp) :: rho_m,inv_rho_m,rho_c,inv_rho_c

        gap=0.0_wp
        valid=.FALSE.
        IF (.NOT.ALL(ieee_is_finite(qp))) RETURN
        IF (qp(idx_h)<0.0_wp) RETURN

        IF (qp(idx_h)<=EPSILON(1.0_wp)) THEN
            gap=maximum_solid_packing
            valid=.TRUE.
            RETURN
        END IF

        IF (qp(idx_T)<=0.0_wp) RETURN
        x_s=qp(idx_solid_first:idx_solid_last)
        x_g=qp(idx_add_gas_first:idx_add_gas_last)
        IF (ANY(x_s<0.0_wp) .OR. ANY(x_g<0.0_wp) .OR. SUM(x_s)+SUM(x_g)>1.0_wp) RETURN
        CALL evaluate_mixture_phase_properties(qp(idx_T),x_s,x_g,rho_m,inv_rho_m,rho_c,inv_rho_c,alpha_s,alpha_g)
        IF (.NOT.ALL(ieee_is_finite(alpha_s))) RETURN
        gap=maximum_solid_packing-SUM(alpha_s)
        valid=ieee_is_finite(gap)
    END SUBROUTINE primitive_gap

    !> @brief Observe a candidate transition without changing it.
    !> @details Record a new or worsening negative margin, or a rejected group. For spatial
    !>          transport, also evaluate q_before-dt*rate in reference precision using the
    !>          stored working-precision operands, before rounding the conservative update.
    !>          This separates arithmetic of the final update from the already computed residual.
    !> @param[in] stage Diagnostic stage label.
    !> @param[in] t Beginning of the physical timestep [s].
    !> @param[in] dt Physical timestep [s].
    !> @param[in] j Horizontal cell index.
    !> @param[in] k Vertical cell index.
    !> @param[in] layer Material layer.
    !> @param[in] group Configured Lie group ID, or -1 outside sources.
    !> @param[in] group_index Position in the ordered Lie schedule, or zero outside sources.
    !> @param[in] q0 Conservative state before the stage.
    !> @param[in] qp0 Primitive state before the stage.
    !> @param[in] q1 Conservative state after the stage.
    !> @param[in] qp1 Primitive state after the stage.
    !> @param[in] rate Optional outgoing spatial residual used by the actual update.
    !> @param[in] force Report the entry and current local state of a rejected group.
    !> @param[out] reported Optional true when a witness was written.
    SUBROUTINE report_packing_transition(stage,t,dt,j,k,layer,group,group_index,q0,qp0,q1,qp1,rate,force,reported)

        !> Diagnostic stage label.
        CHARACTER(LEN=*), INTENT(IN) :: stage

        !> Beginning of the physical timestep [s].
        REAL(wp), INTENT(IN) :: t

        !> Physical timestep [s].
        REAL(wp), INTENT(IN) :: dt

        !> Conservative state before the stage.
        REAL(wp), INTENT(IN) :: q0(n_vars)

        !> Primitive state before the stage.
        REAL(wp), INTENT(IN) :: qp0(n_vars)

        !> Conservative state after the stage.
        REAL(wp), INTENT(IN) :: q1(n_vars)

        !> Primitive state after the stage.
        REAL(wp), INTENT(IN) :: qp1(n_vars)

        !> Horizontal cell index.
        INTEGER, INTENT(IN) :: j

        !> Vertical cell index.
        INTEGER, INTENT(IN) :: k

        !> Material layer.
        INTEGER, INTENT(IN) :: layer

        !> Configured Lie group ID, or -1 outside sources.
        INTEGER, INTENT(IN) :: group

        !> Position in the ordered Lie schedule, or zero outside sources.
        INTEGER, INTENT(IN) :: group_index

        !> Optional outgoing spatial residual used by the actual update.
        REAL(wp), INTENT(IN), OPTIONAL :: rate(n_eqns)

        !> Report the entry and current local state of a rejected group.
        LOGICAL, INTENT(IN), OPTIONAL :: force

        !> Optional true when a witness was written.
        LOGICAL, INTENT(OUT), OPTIONAL :: reported

        !> Extended-precision packing gap before the update [-].
        REAL(packing_reference_kind) :: g0

        !> Extended-precision packing gap after the update [-].
        REAL(packing_reference_kind) :: g1

        !> Extended-precision gap of the independently reconstructed update [-].
        REAL(packing_reference_kind) :: g_exact

        !> Conservative update reconstructed in extended precision.
        REAL(packing_reference_kind) :: exact(n_eqns)

        !> Packing gap from the original primitive state [-].
        REAL(wp) :: gp0

        !> Packing gap from the candidate primitive state [-].
        REAL(wp) :: gp1

        !> True when the reference gap before the update is defined.
        LOGICAL :: v0

        !> True when the reference gap after the update is defined.
        LOGICAL :: v1

        !> True when the independently reconstructed gap is defined.
        LOGICAL :: ve

        !> True when the original primitive gap is defined.
        LOGICAL :: vp0

        !> True when the candidate primitive gap is defined.
        LOGICAL :: vp1

        !> True when the packing diagnostic must be reported.
        LOGICAL :: event

        IF (PRESENT(reported)) reported=.FALSE.
        IF (n_solid<=0) RETURN
        IF (has_nonuniform_profiles(layer,qp0(idx_h))) RETURN
        IF (has_nonuniform_profiles(layer,qp1(idx_h))) RETURN

        CALL packing_reference_gap(REAL(q0(1:n_eqns),packing_reference_kind),g0,v0)
        CALL packing_reference_gap(REAL(q1(1:n_eqns),packing_reference_kind),g1,v1)
        CALL primitive_gap(qp0,gp0,vp0)
        CALL primitive_gap(qp1,gp1,vp1)
        g_exact=0.0_packing_reference_kind
        ve=.FALSE.

        IF (PRESENT(rate)) THEN
            exact=REAL(q0(1:n_eqns),packing_reference_kind)-                                                           &
                REAL(dt,packing_reference_kind)*REAL(rate,packing_reference_kind)
            CALL packing_reference_gap(exact,g_exact,ve)
        END IF

        ! Report only new or worsening overpacking, initial violations or forced failures.
        event=v1 .AND. g1<0.0_packing_reference_kind .AND. (.NOT.v0 .OR. g1<g0)
        event=event .OR. (ve .AND. g_exact<0.0_packing_reference_kind .AND. (.NOT.v0 .OR. g_exact<g0))
        event=event .OR. (vp1 .AND. gp1<0.0_wp .AND. (.NOT.vp0 .OR. gp1<gp0))
        event=event .OR. (v0 .AND. g0<0.0_packing_reference_kind .AND. t==0.0_wp .AND. group_index==0)
        IF (PRESENT(force)) event=event .OR. force
        IF (.NOT.event) RETURN

        !$OMP CRITICAL(packing_diagnostic_output)
        WRITE(error_unit,'(A,A,A,ES24.16E3,A,ES24.16E3,A,2(I0,1X),A,I0,A,I0,A,I0,A,5(ES26.17E3,1X),A,5(L1,1X))')       &
            'PACKING_DIAG stage=',TRIM(stage),' t=',t,' dt=',dt,' cell=',j,k,' layer=',layer,' group=',group,          &
            ' group_index=',group_index,' gaps(q0,exact,q1,qp0,qp1)=',g0,g_exact,g1,gp0,gp1,                           &
            ' valid=',v0,ve,v1,vp0,vp1
        WRITE(error_unit,'(A,*(1X,ES25.16E3))') 'PACKING_Q_BEFORE:',q0
        WRITE(error_unit,'(A,*(1X,ES25.16E3))') 'PACKING_Q_AFTER:',q1
        IF (PRESENT(rate)) WRITE(error_unit,'(A,*(1X,ES25.16E3))') 'PACKING_SPATIAL_RATE:',rate
        WRITE(error_unit,'(A,*(1X,ES25.16E3))') 'PACKING_QP_BEFORE:',qp0
        WRITE(error_unit,'(A,*(1X,ES25.16E3))') 'PACKING_QP_AFTER:',qp1
        !$OMP END CRITICAL(packing_diagnostic_output)
        IF (PRESENT(reported)) reported=.TRUE.
    END SUBROUTINE report_packing_transition

    !> @brief Observe every layer at an ordered source-group boundary.
    !> @details Label an accepted or rejected group transition, then compare the
    !> entry and candidate state independently for each layer. A failed group
    !> forces a witness request, subject to the uniform-profile diagnostic scope.
    !> @param[in] t Beginning of the timestep [s].
    !> @param[in] dt Source interval [s].
    !> @param[in] j Horizontal cell index.
    !> @param[in] k Vertical cell index.
    !> @param[in] group Configured group ID.
    !> @param[in] group_index Position of this group in the ordered schedule.
    !> @param[in] q0 Conservative pair before the group.
    !> @param[in] qp0 Primitive pair before the group.
    !> @param[in] q1 Conservative pair after the group.
    !> @param[in] qp1 Primitive pair after the group.
    !> @param[in] failed True if the current group rejected its transaction.
    SUBROUTINE report_packing_group(t,dt,j,k,group,group_index,q0,qp0,q1,qp1,failed)

        !> Beginning of the timestep [s].
        REAL(wp), INTENT(IN) :: t

        !> Source interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Conservative pair before the group.
        REAL(wp), INTENT(IN) :: q0(n_vars,n_layers)

        !> Primitive pair before the group.
        REAL(wp), INTENT(IN) :: qp0(n_vars,n_layers)

        !> Conservative pair after the group.
        REAL(wp), INTENT(IN) :: q1(n_vars,n_layers)

        !> Primitive pair after the group.
        REAL(wp), INTENT(IN) :: qp1(n_vars,n_layers)

        !> Horizontal cell index.
        INTEGER, INTENT(IN) :: j

        !> Vertical cell index.
        INTEGER, INTENT(IN) :: k

        !> Configured group ID.
        INTEGER, INTENT(IN) :: group

        !> Position of this group in the ordered schedule.
        INTEGER, INTENT(IN) :: group_index

        !> True if the current group rejected its transaction.
        LOGICAL, INTENT(IN) :: failed
        CHARACTER(LEN=12) :: stage
        INTEGER :: layer

        stage='lie'
        IF (failed) stage='lie_rejected'

        ! Evaluate every layer separately at the same group boundary.
        DO layer=1,n_layers
            CALL report_packing_transition(stage,t,dt,j,k,layer,group,group_index,q0(:,layer),qp0(:,layer),            &
                q1(:,layer),qp1(:,layer),force=failed)
        END DO
    END SUBROUTINE report_packing_group

    !> @brief Observe the actual selected PCCU trace and its conservative map before flux evaluation.
    !> @details Compare both representations of a wet uniform-profile face trace.
    !> Emit a serialized diagnostic only when either valid packing margin is
    !> negative. Never change the trace, flux or acceptance decision.
    !> @param[in] t Beginning of the timestep [s].
    !> @param[in] i Face x index.
    !> @param[in] j Face y index.
    !> @param[in] layer Material layer.
    !> @param[in] direction Existing PCCU direction identifier.
    !> @param[in] side Negative or positive side of the face.
    !> @param[in] q Actual mapped conservative face trace.
    !> @param[in] qp Actual selected primitive face trace.
    SUBROUTINE report_packing_face(t,i,j,layer,direction,side,q,qp)

        !> Beginning of the timestep [s].
        REAL(wp), INTENT(IN) :: t

        !> Actual mapped conservative face trace.
        REAL(wp), INTENT(IN) :: q(n_vars)

        !> Actual selected primitive face trace.
        REAL(wp), INTENT(IN) :: qp(n_vars)

        !> Face x index.
        INTEGER, INTENT(IN) :: i

        !> Face y index.
        INTEGER, INTENT(IN) :: j

        !> Material layer.
        INTEGER, INTENT(IN) :: layer

        !> Existing PCCU direction identifier.
        INTEGER, INTENT(IN) :: direction

        !> Negative or positive side of the face.
        CHARACTER(LEN=*), INTENT(IN) :: side

        !> Packing gap evaluated from the conservative face state [-].
        REAL(packing_reference_kind) :: gq

        !> Packing gap evaluated from the primitive face state [-].
        REAL(wp) :: gp

        !> True when the conservative face gap is defined.
        LOGICAL :: vq

        !> True when the primitive face gap is defined.
        LOGICAL :: vp

        IF (n_solid<=0 .OR. qp(idx_h)<=0.0_wp) RETURN
        IF (has_nonuniform_profiles(layer,qp(idx_h))) RETURN
        CALL packing_reference_gap(REAL(q(1:n_eqns),packing_reference_kind),gq,vq)
        CALL primitive_gap(qp,gp,vp)
        IF (.NOT.((vq .AND. gq<0.0_packing_reference_kind) .OR. (vp .AND. gp<0.0_wp))) RETURN

        !$OMP CRITICAL(packing_diagnostic_output)
        WRITE(error_unit,'(A,ES24.16E3,A,2(I0,1X),A,I0,A,I0,A,A,A,2(ES26.17E3,1X),A,2(L1,1X))')                        &
            'PACKING_FACE t=',t,' face=',i,j,' layer=',layer,' direction=',direction,' side=',TRIM(side),              &
            ' gaps(q,qp)=',gq,gp,' valid=',vq,vp
        WRITE(error_unit,'(A,*(1X,ES25.16E3))') 'PACKING_FACE_Q:',q
        WRITE(error_unit,'(A,*(1X,ES25.16E3))') 'PACKING_FACE_QP:',qp
        !$OMP END CRITICAL(packing_diagnostic_output)
    END SUBROUTINE report_packing_face

END MODULE packing_diagnostics_2d
