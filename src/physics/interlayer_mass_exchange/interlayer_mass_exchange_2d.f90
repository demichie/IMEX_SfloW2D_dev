!> @brief Conservative cell-local settling, elutriation and paired carrier exchange.
!> @details Gross withdrawal bounds and final packing use the current conservative state.
!>          The Lie evaluation snapshot supplies physical rates and transfer properties.
!>          Both recipients commit together after one common candidate validation.
MODULE interlayer_mass_exchange_2d
    USE parameters_2d, ONLY : wp,n_solid,n_vars,n_eqns,gas_flag
    USE parameters_2d, ONLY : idx_totMassEqn,idx_uEqn,idx_vEqn,idx_engyEqn
    USE parameters_2d, ONLY : idx_solidEqn_first,idx_solidEqn_last,idx_addGasEqn_first,idx_addGasEqn_last,idx_poreEqn
    USE constitutive_parameters_2d, ONLY : inv_pres,inv_rho_l
    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real,physical_state_complex
    USE state_physical, ONLY : build_physical_state_from_qp
    USE state_conversions, ONLY : conservative_to_primitive
    USE profile_configuration_2d, ONLY : layer_profiles
    USE state_composition, ONLY : conservative_mass_admissible,conservative_mass_timestep
    USE state_mixture, ONLY : conservative_thermal_moments,conservative_phase_volumes,conservative_packing_bound,      &
        volume_packing_bound
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE solid_transport_parameters_2d, ONLY : rho_s,sp_heat_s,maximum_solid_packing
    USE interlayer_settling_2d, ONLY : eval_interlayer_settling_explicit
    USE interlayer_elutriation_2d, ONLY : eval_interlayer_elutriation_explicit
    USE interlayer_mass_exchange_parameters_2d, ONLY : interlayer_mass_exchange_config_type
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE, INTRINSIC :: iso_fortran_env, ONLY : error_unit
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: limit_interlayer_mass_transfer, eval_interlayer_mass_exchange_explicit
    PUBLIC :: apply_interlayer_lie_group

    ! Four physical treatment entry points; unsupported methods fail explicitly.
    PUBLIC :: eval_interlayer_mass_exchange_semi_implicit
    PUBLIC :: eval_interlayer_mass_exchange_implicit
    PUBLIC :: solve_interlayer_mass_exchange_analytic

    !> @brief Local coefficients of the fixed-density transfer constraints.
    TYPE :: transfer_bounds_type
        REAL(wp) :: solid(2)          !< Solid volumes per area in L1 and L2 [m].
        REAL(wp) :: carrier(2)        !< Carrier volumes per area in L1 and L2 [m].
        REAL(wp) :: solid_rate(2)       !< Gross capped settling and elutriation rates [m/s].
        REAL(wp) :: co_lift             !< Requested capped upward carrier rate [m/s].
        REAL(wp) :: cap(2)              !< Gross carrier rate caps by donor [m/s].
        REAL(wp) :: ratio(2,2)          !< Density ratio (donor,recipient).
        REAL(wp) :: dt                  !< Source interval [s].
        REAL(wp) :: beta(2)            !< Local non-worsening carrier/solid volume ratios.
        REAL(wp) :: margin(2)          !< Available carrier volume above the local packing bound [m].
    END TYPE transfer_bounds_type

CONTAINS

    !> @brief Conservative payload per unit mass of carrier from the Lie evaluation state.
    !> @param[in] donor Physical evaluation state.
    !> @param[in] lower True if outgoing carrier removes L1 excess pore-pressure load.
    !> @param[out] payload Conservative quantities per unit transferred carrier mass.
    !> @param[out] valid Whether the donor composition and payload are admissible.
    PURE SUBROUTINE carrier_payload(donor,lower,payload,valid)
        TYPE(physical_state_real), INTENT(IN) :: donor
        LOGICAL, INTENT(IN) :: lower
        REAL(wp), INTENT(OUT) :: payload(n_eqns)
        LOGICAL, INTENT(OUT) :: valid
        REAL(wp) :: fraction,total

        payload=0.0_wp
        valid=.FALSE.
        fraction=1.0_wp-SUM(donor%xs)
        IF (fraction<=0.0_wp) THEN
            valid=.TRUE.
            RETURN
        END IF

        payload(idx_totMassEqn)=1.0_wp
        payload(idx_uEqn)=donor%u
        payload(idx_vEqn)=donor%v
        payload(idx_engyEqn)=donor%cp_c*donor%T
        payload(idx_addGasEqn_first:idx_addGasEqn_last)=donor%xg/fraction
        total=SUM(payload(idx_addGasEqn_first:idx_addGasEqn_last))
        IF (total>1.0_wp+128.0_wp*EPSILON(1.0_wp)) RETURN
        IF (total>1.0_wp) payload(idx_addGasEqn_first:idx_addGasEqn_last)=                                             &
            payload(idx_addGasEqn_first:idx_addGasEqn_last)/total
        IF (lower .AND. idx_poreEqn>0) payload(idx_poreEqn)=donor%exc_pore_pres
        valid=ALL(ieee_is_finite(payload)) .AND. ALL(payload(idx_addGasEqn_first:idx_addGasEqn_last)>=0.0_wp)
    END SUBROUTINE carrier_payload

    !> @brief Limit carrier by every current conservative constituent, including residual ambient gas.
    !> @param[in] q Current conservative donor vector.
    !> @param[in] payload Carrier composition of the evaluation state.
    !> @return Maximum transferable gross carrier mass per area [kg/m2].
    PURE REAL(wp) FUNCTION carrier_capacity(q,payload) RESULT(cap)
        REAL(wp), INTENT(IN) :: q(n_eqns),payload(n_eqns)
        REAL(wp) :: solids,gases,ambient_fraction
        INTEGER :: i

        cap=0.0_wp
        IF (payload(idx_totMassEqn)<=0.0_wp) RETURN
        solids=SUM(q(idx_solidEqn_first:idx_solidEqn_last))
        gases=SUM(q(idx_addGasEqn_first:idx_addGasEqn_last))
        cap=q(idx_totMassEqn)-solids

        DO i=idx_addGasEqn_first,idx_addGasEqn_last
            IF (payload(i)<=0.0_wp) CYCLE
            IF (cap*payload(i)>q(i)) cap=q(i)/payload(i)
        END DO

        ambient_fraction=MAX(0.0_wp,1.0_wp-SUM(payload(idx_addGasEqn_first:idx_addGasEqn_last)))
        IF (ambient_fraction>0.0_wp) THEN
            IF (cap*ambient_fraction>q(idx_totMassEqn)-(solids+gases))                                                 &
                cap=(q(idx_totMassEqn)-(solids+gases))/ambient_fraction
        END IF

        ! Reserve only relative arithmetic headroom at exhaustion; zero stays zero.
        cap=MAX(0.0_wp,cap)*(1.0_wp-64.0_wp*EPSILON(1.0_wp))
    END FUNCTION carrier_capacity

    !> @brief Add a signed solid stream to the lower-layer conservative rate.
    !> @param[in,out] rate Lower-layer conservative rate.
    !> @param[in] mass Signed solid mass rate [kg/m2/s].
    !> @param[in] u Horizontal transfer velocity [m/s].
    !> @param[in] v Transverse transfer velocity [m/s].
    !> @param[in] thermal Signed sensible thermal rate [J/m2/s].
    !> @param[in] species Conservative solid species equation index.
    PURE SUBROUTINE add_solid_stream(rate,mass,u,v,thermal,species)
        REAL(wp), INTENT(INOUT) :: rate(n_eqns)
        REAL(wp), INTENT(IN) :: mass,u,v,thermal
        INTEGER, INTENT(IN) :: species

        rate(idx_totMassEqn)=rate(idx_totMassEqn)+mass
        rate(idx_uEqn)=rate(idx_uEqn)+mass*u
        rate(idx_vEqn)=rate(idx_vEqn)+mass*v
        rate(idx_engyEqn)=rate(idx_engyEqn)+thermal
        rate(species)=rate(species)+mass
    END SUBROUTINE add_solid_stream

    !> @brief Complete the opposite paired rate or increment from its L1 value.
    !> @param[in] lower Signed L1 conservative rate or increment.
    !> @return Opposite L2 vector, without excess pore-pressure load.
    PURE FUNCTION opposite_transfer(lower) RESULT(upper)
        REAL(wp), INTENT(IN) :: lower(n_eqns)
        REAL(wp) :: upper(n_eqns)

        upper=-lower
        IF (idx_poreEqn>0) upper(idx_poreEqn)=0.0_wp
    END FUNCTION opposite_transfer

    !> @brief Limit gross two-way solid and carrier fluxes against both layer inventories.
    !> @details All volumes are phase volumes per horizontal area [m]; proposed
    !>          and accepted fluxes are [m/s]. The solid rates for all classes in
    !>          each direction share a donor scale, but the two process scales
    !>          are independent when constrained by packing or carrier supply.
    !>          Gross withdrawals never spend same-substep receipts; final
    !>          packing accounts for both gross processes and carrier streams.
    !>          LIMIT_SOLIDS preserves the parcel solid fraction; ALLOW_CONCENTRATED
    !>          may reduce co-lift independently. With the default -1 fraction,
    !>          the lifted parcel takes its solid fraction from the current L1
    !>          donor inventory. Downward carrier is the minimum
    !>          required to keep L1 admissible after both solid fluxes and co-lift.
    !> @param[in] solid_l1 Existing L1 per-class solid volume inventories [m].
    !> @param[in] solid_l2 Existing L2 per-class solid volume inventories [m].
    !> @param[in] carrier_l1 Existing L1 carrier volume inventory [m].
    !> @param[in] carrier_l2 Existing L2 carrier volume inventory [m].
    !> @param[in] settling Proposed per-class downward solid rates [m/s].
    !> @param[in] elutriation Proposed per-class upward solid rates [m/s].
    !> @param[in] dt Common timestep [s].
    !> @param[in] packing Maximum admissible solid volume fraction of either layer.
    !> @param[in] config Canonical pair-wide co-lift configuration.
    !> @param[out] accepted_settling Limited downward solid fluxes [m/s].
    !> @param[out] accepted_elutriation Limited upward solid fluxes [m/s].
    !> @param[out] carrier_down Limited downward carrier volume flux [m/s].
    !> @param[out] carrier_up Limited upward carrier volume flux [m/s].
    !> @param[out] valid False on invalid input; outputs are then zero.
    !> @param[in] rho_carrier_l1 Optional L1 carrier donor density [kg/m3].
    !> @param[in] rho_carrier_l2 Optional L2 carrier donor density [kg/m3].
    !> @param[in] candidate_rho_l1 Optional L1 recipient carrier density [kg/m3].
    !> @param[in] candidate_rho_l2 Optional L2 recipient carrier density [kg/m3].
    !>          Omitted densities default to unity or their corresponding donors.
    !> @param[in] carrier_mass_caps Optional gross carrier mass inventory caps by donor [kg/m2].
    PURE SUBROUTINE limit_interlayer_mass_transfer(solid_l1,solid_l2,carrier_l1,carrier_l2,                            &
            settling,elutriation,dt,packing,config,accepted_settling,accepted_elutriation,                             &
            carrier_down,carrier_up,valid,rho_carrier_l1,rho_carrier_l2,candidate_rho_l1,candidate_rho_l2,             &
            carrier_mass_caps)
        REAL(wp), INTENT(IN) :: solid_l1(:),solid_l2(:),carrier_l1,carrier_l2,settling(:),elutriation(:),dt,packing
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        REAL(wp), INTENT(OUT) :: accepted_settling(:),accepted_elutriation(:),carrier_down,carrier_up
        LOGICAL, INTENT(OUT) :: valid
        REAL(wp), INTENT(IN), OPTIONAL :: rho_carrier_l1,rho_carrier_l2,candidate_rho_l1,candidate_rho_l2
        REAL(wp), INTENT(IN), OPTIONAL :: carrier_mass_caps(2)
        TYPE(transfer_bounds_type) :: bounds
        REAL(wp) :: donor_rho(2),recipient_rho(2),alpha,requested,fs,fe,scales(3),target(3),flow(2)
        REAL(wp) :: capped_s(SIZE(settling)),capped_e(SIZE(elutriation))
        LOGICAL :: strict
        INTEGER :: i,n

        accepted_settling=0.0_wp
        accepted_elutriation=0.0_wp
        carrier_down=0.0_wp
        carrier_up=0.0_wp
        valid=.FALSE.
        n=SIZE(solid_l1)
        IF (SIZE(solid_l2)/=n .OR. SIZE(settling)/=n .OR. SIZE(elutriation)/=n) RETURN
        IF (SIZE(accepted_settling)/=n .OR. SIZE(accepted_elutriation)/=n) RETURN
        IF (.NOT.ALL(ieee_is_finite([dt,packing,carrier_l1,carrier_l2]))) RETURN
        IF (dt<=0.0_wp .OR. packing<=0.0_wp .OR. packing>=1.0_wp) RETURN
        IF (.NOT.ALL(ieee_is_finite([solid_l1,solid_l2,settling,elutriation]))) RETURN
        IF (ANY([solid_l1,solid_l2,settling,elutriation,carrier_l1,carrier_l2]<0.0_wp)) RETURN
        IF (.NOT.config%settling_flag .AND. ANY(settling>0.0_wp)) RETURN
        IF (.NOT.config%elutriation_flag .AND. ANY(elutriation>0.0_wp)) RETURN

        donor_rho=1.0_wp
        IF (PRESENT(rho_carrier_l1)) donor_rho(1)=rho_carrier_l1
        IF (PRESENT(rho_carrier_l2)) donor_rho(2)=rho_carrier_l2
        recipient_rho=donor_rho
        IF (PRESENT(candidate_rho_l1)) recipient_rho(1)=candidate_rho_l1
        IF (PRESENT(candidate_rho_l2)) recipient_rho(2)=candidate_rho_l2
        IF (.NOT.ALL(ieee_is_finite([donor_rho,recipient_rho]))) RETURN
        IF (ANY(donor_rho<=0.0_wp) .OR. ANY(recipient_rho<=0.0_wp)) RETURN

        bounds%dt=dt
        bounds%solid=[SUM(solid_l1),SUM(solid_l2)]
        bounds%carrier=[carrier_l1,carrier_l2]
        bounds%ratio(:,1)=donor_rho/recipient_rho(1)
        bounds%ratio(:,2)=donor_rho/recipient_rho(2)
        bounds%cap=bounds%carrier/(dt*[bounds%ratio(1,1),bounds%ratio(2,2)])
        IF (PRESENT(carrier_mass_caps)) THEN
            IF (.NOT.ALL(ieee_is_finite(carrier_mass_caps)) .OR. ANY(carrier_mass_caps<0.0_wp)) RETURN
            bounds%cap=MIN(bounds%cap,carrier_mass_caps/(dt*donor_rho))
        END IF

        ! Zero transfer is feasible even for a pre-existing overpacked state.
        DO i=1,2
            bounds%beta(i)=volume_packing_bound(bounds%solid(i),bounds%carrier(i),packing)
        END DO

        bounds%margin=MAX(0.0_wp,bounds%carrier-bounds%beta*bounds%solid)
        strict=config%elutriation_carrier_mode=='LIMIT_SOLIDS'
        alpha=1.0_wp
        IF (config%elutriation_flag) THEN
            IF (.NOT.strict .AND. config%elutriation_carrier_mode/='ALLOW_CONCENTRATED') RETURN
            alpha=config%elutriation_solid_volume_fraction
            IF (alpha==-1.0_wp) THEN
                alpha=1.0_wp
                IF (bounds%solid(1)>0.0_wp) alpha=bounds%solid(1)/(bounds%solid(1)+bounds%carrier(1))
            END IF
            IF (.NOT.ieee_is_finite(alpha)) RETURN
            IF (alpha<=0.0_wp .OR. alpha>1.0_wp) RETURN
        END IF

        ! No gross solid stream may spend material arriving in the opposite stream.
        fs=1.0_wp
        fe=1.0_wp
        DO i=1,n
            IF (settling(i)>0.0_wp) fs=MIN(fs,solid_l2(i)/(dt*settling(i)))
            IF (elutriation(i)>0.0_wp) fe=MIN(fe,solid_l1(i)/(dt*elutriation(i)))
        END DO

        IF (fs<1.0_wp) fs=fs*(1.0_wp-64.0_wp*EPSILON(1.0_wp))
        IF (fe<1.0_wp) fe=fe*(1.0_wp-64.0_wp*EPSILON(1.0_wp))
        capped_s=fs*settling
        capped_e=fe*elutriation
        bounds%solid_rate=[SUM(capped_s),SUM(capped_e)]
        requested=(1.0_wp-alpha)/alpha*bounds%solid_rate(2)
        IF (.NOT.ieee_is_finite(requested)) RETURN
        IF (strict .AND. requested>bounds%cap(1)) THEN
            capped_e=(bounds%cap(1)/requested)*capped_e
            bounds%solid_rate(2)=SUM(capped_e)
            requested=(1.0_wp-alpha)/alpha*bounds%solid_rate(2)
        END IF

        bounds%co_lift=MIN(requested,bounds%cap(1))
        IF (ALL(bounds%solid_rate<=0.0_wp)) THEN
            ! No physical solid transfer requires no carrier correction.
            valid=.TRUE.
            RETURN
        END IF

        scales=1.0_wp
        IF (.NOT.feasible_scales(bounds,scales)) THEN
            IF (.NOT.strict .AND. feasible_scales(bounds,[1.0_wp,1.0_wp,0.0_wp])) THEN
                scales=extend_scales(bounds,[1.0_wp,1.0_wp,0.0_wp],scales)
            ELSE
                scales=extend_scales(bounds,[0.0_wp,0.0_wp,0.0_wp],scales)
                target=[1.0_wp,scales(2),scales(3)]
                scales=extend_scales(bounds,scales,target)
                target=[scales(1),1.0_wp,1.0_wp]
                scales=extend_scales(bounds,scales,target)
            END IF
        END IF

        CALL carrier_interval(bounds,scales,flow,valid)
        IF (.NOT.valid) RETURN
        accepted_settling=scales(1)*capped_s
        accepted_elutriation=scales(2)*capped_e
        carrier_up=flow(1)
        carrier_down=flow(2)
    END SUBROUTINE limit_interlayer_mass_transfer

    !> @brief Find the carrier interval consistent with both final packing constraints.
    !> @param[in] bounds Local inventory and packing coefficients.
    !> @param[in] scales Settling, elutriation and upward carrier factors.
    !> @param[out] flow Gross carrier rates by donor, upward then downward [m/s].
    !> @param[out] valid Whether the jointly admissible interval is nonempty.
    PURE SUBROUTINE carrier_interval(bounds,scales,flow,valid)
        TYPE(transfer_bounds_type), INTENT(IN) :: bounds
        REAL(wp), INTENT(IN) :: scales(3)
        REAL(wp), INTENT(OUT) :: flow(2)
        LOGICAL, INTENT(OUT) :: valid
        REAL(wp) :: change,lower,upper

        flow=0.0_wp
        valid=.FALSE.
        IF (ANY(scales<0.0_wp) .OR. ANY(scales>1.0_wp) .OR. scales(3)>scales(2)) RETURN
        change=bounds%dt*(scales(1)*bounds%solid_rate(1)-scales(2)*bounds%solid_rate(2))
        flow(1)=MIN(scales(3)*bounds%co_lift,bounds%cap(1))
        lower=MAX(0.0_wp,(bounds%beta(1)*change-bounds%margin(1)+                                                      &
            bounds%dt*bounds%ratio(1,1)*flow(1))/(bounds%dt*bounds%ratio(2,1)))
        upper=MIN(bounds%cap(2),(bounds%margin(2)+bounds%beta(2)*change+                                               &
            bounds%dt*bounds%ratio(1,2)*flow(1))/(bounds%dt*bounds%ratio(2,2)))
        IF (.NOT.ieee_is_finite(lower) .OR. .NOT.ieee_is_finite(upper)) RETURN
        IF (lower>upper) RETURN

        ! The minimum feasible downward carrier is the physical choice.
        flow(2)=lower
        valid=ALL(ieee_is_finite(flow)) .AND. ALL(flow<=bounds%cap)
    END SUBROUTINE carrier_interval

    !> @brief Test whether the common carrier interval admits a scale vector.
    !> @param[in] bounds Local inventory and packing coefficients.
    !> @param[in] scales Settling, elutriation and carrier factors.
    !> @return True when the carrier interval is nonempty.
    PURE LOGICAL FUNCTION feasible_scales(bounds,scales) RESULT(valid)
        TYPE(transfer_bounds_type), INTENT(IN) :: bounds
        REAL(wp), INTENT(IN) :: scales(3)
        REAL(wp) :: flow(2)

        CALL carrier_interval(bounds,scales,flow,valid)
    END FUNCTION feasible_scales

    !> @brief Extend an admissible scale vector toward a preferred target.
    !> @param[in] bounds Local inventory and packing coefficients.
    !> @param[in] start Feasible starting point.
    !> @param[in] target Preferred end point.
    !> @return Largest admissible point along the convex segment.
    PURE FUNCTION extend_scales(bounds,start,target) RESULT(point)
        TYPE(transfer_bounds_type), INTENT(IN) :: bounds
        REAL(wp), INTENT(IN) :: start(3),target(3)
        REAL(wp) :: point(3),trial(3),lo,hi,mid
        INTEGER :: k

        point=start
        IF (feasible_scales(bounds,target)) THEN
            point=target
            RETURN
        END IF

        lo=0.0_wp
        hi=1.0_wp
        DO k=1,56
            mid=0.5_wp*(lo+hi)
            trial=start+mid*(target-start)
            IF (feasible_scales(bounds,trial)) THEN
                lo=mid
                point=trial
            ELSE
                hi=mid
            END IF
        END DO

        trial=start+(lo*(1.0_wp-128.0_wp*EPSILON(1.0_wp)))*(target-start)
        IF (feasible_scales(bounds,trial)) point=trial
    END FUNCTION extend_scales

    !> @brief Evaluate physical laws and limit gross transfers using current conservative inventories.
    !> @param[in] config Pair-wide source configuration.
    !> @param[in] rheology_l2 Upper-layer settling rheology.
    !> @param[in] mass_l2 Upper-layer particle settling closure.
    !> @param[in] eval_l1 Physical evaluation state of L1.
    !> @param[in] eval_l2 Physical evaluation state of L2.
    !> @param[in] q Current conservative states, owning the withdrawal inventories.
    !> @param[in] rho_recipient Current carrier densities of L1 and L2 [kg/m3].
    !> @param[in] dt Common source interval [s].
    !> @param[out] source_l1 Signed lower-layer conservative rate.
    !> @param[out] source_l2 Opposite upper-layer conservative rate.
    !> @param[out] valid Whether the fixed-density transfer was admissible.
    !> @param[out] payload Conservative carrier payloads by donor, per unit carrier mass.
    !> @param[out] cap Gross available carrier masses per area, by donor [kg/m2].
    !> @param[out] used Accepted gross carrier mass rates by donor [kg/m2/s].
    SUBROUTINE eval_interlayer_mass_exchange_explicit(config,rheology_l2,mass_l2,eval_l1,eval_l2,                      &
            q,rho_recipient,dt,source_l1,source_l2,valid,payload,cap,used)
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2
        TYPE(physical_state_real), INTENT(IN) :: eval_l1,eval_l2
        REAL(wp), INTENT(IN) :: q(n_eqns,2),rho_recipient(2),dt
        REAL(wp), INTENT(OUT) :: source_l1(n_eqns),source_l2(n_eqns),payload(n_eqns,2),cap(2),used(2)
        LOGICAL, INTENT(OUT) :: valid
        REAL(wp) :: solid(n_solid,2),carrier(2),rho_eval(2),rho_limit(2)
        REAL(wp) :: proposed_s(n_solid),proposed_e(n_solid),limited_s(n_solid),limited_e(n_solid)
        REAL(wp) :: down,up,chi,u_interface,v_interface,solid_mass,pore_mass_out
        INTEGER :: i,layer
        LOGICAL :: ok

        source_l1=0.0_wp
        source_l2=0.0_wp
        payload=0.0_wp
        cap=0.0_wp
        used=0.0_wp
        valid=.FALSE.
        IF (.NOT.ieee_is_finite(dt) .OR. dt<=0.0_wp) RETURN
        IF (.NOT.ALL(ieee_is_finite(q))) RETURN

        rho_eval=[eval_l1%rho_c,eval_l2%rho_c]
        rho_limit=rho_recipient
        IF (q(idx_totMassEqn,1)==0.0_wp) rho_limit(1)=rho_eval(2)
        IF (q(idx_totMassEqn,2)==0.0_wp) rho_limit(2)=rho_eval(1)
        IF (.NOT.ALL(ieee_is_finite([rho_eval,rho_limit]))) RETURN
        IF (ANY(rho_eval<=0.0_wp) .OR. ANY(rho_limit<=0.0_wp)) RETURN

        CALL carrier_payload(eval_l1,.TRUE.,payload(:,1),ok)
        IF (.NOT.ok) RETURN
        CALL carrier_payload(eval_l2,.FALSE.,payload(:,2),ok)
        IF (.NOT.ok) RETURN

        DO layer=1,2
            IF (.NOT.conservative_mass_admissible(q(:,layer))) RETURN
            solid(:,layer)=q(idx_solidEqn_first:idx_solidEqn_last,layer)/rho_s
            carrier(layer)=(q(idx_totMassEqn,layer)-SUM(q(idx_solidEqn_first:idx_solidEqn_last,layer)))/rho_limit(layer)
            cap(layer)=carrier_capacity(q(:,layer),payload(:,layer))
        END DO

        CALL eval_interlayer_settling_explicit(config,rheology_l2,mass_l2,eval_l2,dt,proposed_s)
        CALL eval_interlayer_elutriation_explicit(config,mass_l2,eval_l1,eval_l2,dt,proposed_e)
        CALL limit_interlayer_mass_transfer(solid(:,1),solid(:,2),carrier(1),carrier(2),proposed_s,proposed_e,         &
            dt,maximum_solid_packing,config,limited_s,limited_e,down,up,valid,rho_eval(1),rho_eval(2),                 &
            rho_limit(1),rho_limit(2),cap)

        IF (.NOT.valid) THEN
            !$OMP CRITICAL(interlayer_mass_failure)
            WRITE(error_unit,'(A,ES25.16E3)') 'INTERLAYER_PHYSICAL_REJECT dt=',dt
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  solid L1:',solid(:,1)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  solid L2:',solid(:,2)
            WRITE(error_unit,'(A,2(1X,ES25.16E3))') '  carrier volumes:',carrier
            WRITE(error_unit,'(A,2(1X,ES25.16E3))') '  gross carrier mass caps:',cap
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  proposed settling:',proposed_s
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  proposed elutriation:',proposed_e
            WRITE(error_unit,'(A,4(1X,ES25.16E3))') '  donor/recipient densities:',rho_eval,rho_limit
            !$OMP END CRITICAL(interlayer_mass_failure)
            RETURN
        END IF

        ! Assemble only L1; L2 receives its exact opposite, excluding pore load.
        chi=config%settling_velocity_weight+(1.0_wp-config%settling_velocity_weight)*                                  &
            config%settling_plug_thickness/(MAX(0.0_wp,eval_l2%h)+config%settling_plug_thickness)
        u_interface=eval_l1%u+chi*(eval_l2%u-eval_l1%u)
        v_interface=eval_l1%v+chi*(eval_l2%v-eval_l1%v)
        pore_mass_out=0.0_wp
        DO i=1,n_solid
            solid_mass=rho_s(i)*limited_s(i)
            CALL add_solid_stream(source_l1,solid_mass,u_interface,v_interface,                                        &
                solid_mass*sp_heat_s(i)*eval_l2%T,idx_solidEqn_first+i-1)
            solid_mass=rho_s(i)*limited_e(i)
            CALL add_solid_stream(source_l1,-solid_mass,eval_l1%u,eval_l1%v,                                           &
                -solid_mass*sp_heat_s(i)*eval_l1%T,idx_solidEqn_first+i-1)
            pore_mass_out=pore_mass_out+solid_mass
        END DO

        used=rho_eval*[up,down]
        source_l1=source_l1+used(2)*payload(:,2)-used(1)*payload(:,1)
        IF (idx_poreEqn>0) source_l1(idx_poreEqn)=-(pore_mass_out+used(1))*eval_l1%exc_pore_pres
        source_l2=opposite_transfer(source_l1)
        valid=ALL(ieee_is_finite(source_l1))
    END SUBROUTINE eval_interlayer_mass_exchange_explicit

    !> @brief Coefficients of uniform-column packing along a conservative carrier transfer.
    !> @details The local bound is fixed by the conservative entry state and the physical limit.
    !>          Solid volumes stay fixed along a carrier-only direction. For a liquid
    !>          the constraint is linear. Nonuniform paired profiles are not supported.
    !> @param[in] base Conservative state at zero additional carrier transfer.
    !> @param[in] delta Conservative change at unit normalized carrier-transfer fraction.
    !> @param[in] beta Local non-worsening carrier/solid volume ratio.
    !> @param[out] coeff Constant, linear and quadratic coefficients.
    PURE SUBROUTINE packing_polynomial(base,delta,beta,coeff)
        REAL(wp), INTENT(IN) :: base(n_eqns),delta(n_eqns),beta
        REAL(wp), INTENT(OUT) :: coeff(3)
        REAL(wp) :: scale,solid,h0,h1,g0,g1,e0,e1

        coeff=0.0_wp
        scale=MAX(ABS(base(idx_totMassEqn)),ABS(delta(idx_totMassEqn)))
        IF (scale<=0.0_wp) RETURN
        solid=SUM((base(idx_solidEqn_first:idx_solidEqn_last)/scale)/rho_s)
        IF (gas_flag) THEN
            CALL conservative_thermal_moments(base,scale,h0,g0)
            CALL conservative_thermal_moments(delta,scale,h1,g1)
            e0=base(idx_engyEqn)/scale
            e1=delta(idx_engyEqn)/scale
            coeff=[e0*g0*inv_pres-beta*solid*h0,(e0*g1+e1*g0)*inv_pres-beta*solid*h1,e1*g1*inv_pres]
        ELSE
            coeff(1)=((base(idx_totMassEqn)-SUM(base(idx_solidEqn_first:idx_solidEqn_last)))/scale)*                   &
                inv_rho_l-beta*solid
            coeff(2)=(delta(idx_totMassEqn)/scale)*inv_rho_l
        END IF
    END SUBROUTINE packing_polynomial

    !> @brief Construct and validate the only candidate representation used by the transaction.
    !> @details Inventory and packing checks use q. Primitive reconstruction is required only
    !>          for a feasible candidate, before either layer is committed.
    !> @param[in] q Original conservative pair.
    !> @param[in] qp Original synchronized primitive pair.
    !> @param[in] increment Paired conservative increments over the Lie interval.
    !> @param[out] candidate Conservative candidate, never committed here.
    !> @param[out] primitive Reconstructed primitive candidate when feasible.
    !> @param[out] status Zero for valid inventories and thermodynamics, otherwise 20 or 21.
    !> @param[out] fits Whether both conservative packing constraints are satisfied.
    !> @param[in] beta Local packing bounds of the two entry states.
    SUBROUTINE validate_candidate(q,qp,increment,beta,candidate,primitive,status,fits)
        REAL(wp), INTENT(IN) :: q(n_vars,2),qp(n_vars,2),increment(n_eqns,2),beta(2)
        REAL(wp), INTENT(OUT) :: candidate(n_vars,2),primitive(n_vars,2)
        INTEGER, INTENT(OUT) :: status
        LOGICAL, INTENT(OUT) :: fits
        REAL(wp) :: candidate_beta
        INTEGER :: layer
        LOGICAL :: ok

        candidate=q
        candidate(1:n_eqns,:)=q(1:n_eqns,:)+increment
        primitive=qp
        fits=.FALSE.
        status=20
        IF (.NOT.ALL(ieee_is_finite(candidate))) RETURN

        DO layer=1,2
            IF (.NOT.conservative_mass_admissible(candidate(1:n_eqns,layer))) RETURN
        END DO

        status=21
        fits=.TRUE.
        DO layer=1,2
            IF (ALL(candidate(1:n_eqns,layer)==q(1:n_eqns,layer))) CYCLE
            CALL conservative_packing_bound(candidate(1:n_eqns,layer),maximum_solid_packing,candidate_beta,ok)
            IF (.NOT.ok) RETURN
            fits=fits .AND. candidate_beta>=beta(layer)
        END DO

        status=0
        IF (.NOT.fits) RETURN

        status=21
        DO layer=1,2
            IF (.NOT.ANY(candidate(:,layer)/=q(:,layer))) CYCLE
            CALL conservative_to_primitive(candidate(:,layer),primitive(:,layer),accepted=ok,                          &
                profile=layer_profiles(layer)%table)
            IF (.NOT.ok) RETURN
        END DO

        status=0
    END SUBROUTINE validate_candidate

    !> @brief Insert an interior root without dividing by a denominator outside the search interval.
    !> @param[in] numerator Root numerator.
    !> @param[in] denominator Root denominator.
    !> @param[in,out] points Carrier-interval breakpoints.
    !> @param[in,out] n Number of stored breakpoints.
    PURE SUBROUTINE append_root(numerator,denominator,points,n)
        REAL(wp), INTENT(IN) :: numerator,denominator
        REAL(wp), INTENT(INOUT) :: points(6)
        INTEGER, INTENT(INOUT) :: n

        IF (denominator==0.0_wp .OR. numerator==0.0_wp) RETURN
        IF (SIGN(1.0_wp,numerator)/=SIGN(1.0_wp,denominator)) RETURN
        IF (ABS(numerator)>=ABS(denominator)) RETURN
        n=n+1
        points(n)=numerator/denominator
    END SUBROUTINE append_root

    !> @brief Insert all linear or quadratic packing roots inside the unit interval.
    !> @param[in] coeff Constant, linear and quadratic coefficients.
    !> @param[in,out] points Carrier-interval breakpoints.
    !> @param[in,out] n Number of stored breakpoints.
    PURE SUBROUTINE packing_roots(coeff,points,n)
        REAL(wp), INTENT(IN) :: coeff(3)
        REAL(wp), INTENT(INOUT) :: points(6)
        INTEGER, INTENT(INOUT) :: n
        REAL(wp) :: norm,p(3),discriminant,root

        norm=MAXVAL(ABS(coeff))
        IF (norm<=0.0_wp .OR. .NOT.ieee_is_finite(norm)) RETURN
        p=coeff/norm
        IF (p(3)==0.0_wp) THEN
            CALL append_root(-p(1),p(2),points,n)
            RETURN
        END IF

        discriminant=p(2)*p(2)-4.0_wp*p(3)*p(1)
        IF (discriminant<0.0_wp) RETURN
        root=-0.5_wp*(p(2)+SIGN(SQRT(discriminant),p(2)))
        IF (root==0.0_wp) THEN
            CALL append_root(-p(2),2.0_wp*p(3),points,n)
        ELSE
            CALL append_root(root,p(3),points,n)
            CALL append_root(p(1),root,points,n)
        END IF
    END SUBROUTINE packing_roots

    !> @brief Find the first admissible carrier correction along one donor direction.
    !> @details Polynomial roots partition the carrier interval into constant-sign regions.
    !>          The common candidate check also handles finite-precision endpoints.
    !> @param[in] q Original conservative pair.
    !> @param[in] qp Original primitive pair.
    !> @param[in] base Baseline conservative increments after solid/co-lift limitation.
    !> @param[in] delta Maximum additional paired carrier increment.
    !> @param[out] candidate Accepted conservative pair when found.
    !> @param[out] primitive Accepted primitive pair when found.
    !> @param[out] found Whether an admissible carrier correction exists.
    !> @param[in] beta Local packing bounds of both recipients.
    SUBROUTINE find_carrier_interval(q,qp,base,delta,beta,candidate,primitive,found)
        REAL(wp), INTENT(IN) :: q(n_vars,2),qp(n_vars,2),base(n_eqns,2),delta(n_eqns,2),beta(2)
        REAL(wp), INTENT(OUT) :: candidate(n_vars,2),primitive(n_vars,2)
        LOGICAL, INTENT(OUT) :: found
        REAL(wp) :: points(6),coeff(3),value,lo,hi,mid,trial_q(n_vars,2),trial_qp(n_vars,2)
        INTEGER :: n,i,j,k,layer,status
        LOGICAL :: fits

        found=.FALSE.
        IF (.NOT.ANY(delta/=0.0_wp)) RETURN
        points(1:2)=[0.0_wp,1.0_wp]
        n=2
        DO layer=1,2
            CALL packing_polynomial(q(1:n_eqns,layer)+base(:,layer),delta(:,layer),beta(layer),coeff)
            CALL packing_roots(coeff,points,n)
        END DO

        ! At most four interior roots, plus the two endpoints.
        DO i=2,n
            value=points(i)
            j=i-1
            DO WHILE (j>=1)
                IF (points(j)<=value) EXIT
                points(j+1)=points(j)
                j=j-1
            END DO
            points(j+1)=value
        END DO

        DO i=1,n
            CALL validate_candidate(q,qp,base+points(i)*delta,beta,candidate,primitive,status,fits)
            IF (status==0 .AND. fits) THEN
                found=.TRUE.
                RETURN
            END IF
            IF (i==n) EXIT

            lo=points(i)
            hi=0.5_wp*(lo+points(i+1))
            IF (hi<=lo) CYCLE
            CALL validate_candidate(q,qp,base+hi*delta,beta,candidate,primitive,status,fits)
            IF (status/=0 .OR. .NOT.fits) CYCLE

            found=.TRUE.
            DO k=1,56
                mid=0.5_wp*(lo+hi)
                IF (mid==lo .OR. mid==hi) EXIT
                CALL validate_candidate(q,qp,base+mid*delta,beta,trial_q,trial_qp,status,fits)
                IF (status==0 .AND. fits) THEN
                    hi=mid
                    candidate=trial_q
                    primitive=trial_qp
                ELSE
                    lo=mid
                END IF
            END DO
            RETURN
        END DO
    END SUBROUTINE find_carrier_interval

    !> @brief Select one admissible paired transfer without a carrier sampling grid.
    !> @details First retain the physical rates. Solve both carrier intervals before
    !>          reducing the common source scale using the established dyadic policy.
    !> @param[in] q Original conservative pair.
    !> @param[in] qp Original primitive pair.
    !> @param[in] rate Fixed-density limited paired rates.
    !> @param[in] payload Conservative carrier payload by donor.
    !> @param[in] cap Gross donor carrier mass caps per area.
    !> @param[in] used Gross carrier mass rates by donor.
    !> @param[in] dt Common source interval.
    !> @param[out] candidate Accepted conservative pair.
    !> @param[out] primitive Accepted primitive pair.
    !> @param[out] status Zero on success, otherwise conservative or thermodynamic rejection.
    !> @param[in] beta Local packing bounds of the original conservative pair.
    SUBROUTINE select_transfer(q,qp,rate,payload,cap,used,dt,beta,candidate,primitive,status)
        REAL(wp), INTENT(IN) :: q(n_vars,2),qp(n_vars,2),rate(n_eqns,2),payload(n_eqns,2),cap(2),used(2),dt,beta(2)
        REAL(wp), INTENT(OUT) :: candidate(n_vars,2),primitive(n_vars,2)
        INTEGER, INTENT(OUT) :: status
        REAL(wp) :: base(n_eqns,2),delta(n_eqns,2),scale,step,extra,margin
        INTEGER :: attempt,donor,layer
        LOGICAL :: fits,ok

        ! The entry state has already passed conservative inventory and thermodynamic checks.
        IF (ALL(rate==0.0_wp)) THEN
            candidate=q
            primitive=qp
            status=0
            RETURN
        END IF

        margin=1.0_wp
        DO attempt=1,13
            scale=margin*2.0_wp**(1-attempt)
            base=dt*(scale*rate)
            CALL validate_candidate(q,qp,base,beta,candidate,primitive,status,fits)

            IF (status==20 .AND. attempt==1) THEN
                ! Only a roundoff-size conservative over-withdrawal may be repaired.
                step=dt
                DO layer=1,2
                    CALL conservative_mass_timestep(q(1:n_eqns,layer),-rate(:,layer),step,ok)
                    IF (.NOT.ok) RETURN
                END DO
                IF (dt-step>16.0_wp*SPACING(dt)) RETURN
                margin=MIN(step/dt,1.0_wp-64.0_wp*EPSILON(1.0_wp))
                scale=margin
                base=dt*(scale*rate)
                CALL validate_candidate(q,qp,base,beta,candidate,primitive,status,fits)
            END IF

            IF (status/=0) RETURN
            IF (fits) RETURN

            ! Downward correction is preferred as in the original algorithm.
            DO donor=2,1,-1
                extra=MAX(0.0_wp,cap(donor)-dt*scale*used(donor))
                extra=extra*(1.0_wp-64.0_wp*EPSILON(1.0_wp))
                delta(:,1)=REAL(2*donor-3,wp)*extra*payload(:,donor)
                delta(:,2)=opposite_transfer(delta(:,1))
                CALL find_carrier_interval(q,qp,base,delta,beta,candidate,primitive,ok)
                IF (ok) THEN
                    status=0
                    RETURN
                END IF
            END DO
        END DO

        CALL validate_candidate(q,qp,0.0_wp*rate,beta,candidate,primitive,status,fits)
        IF (status==0 .AND. .NOT.fits) status=21
    END SUBROUTINE select_transfer

    !> @brief Apply one atomic paired Lie source group.
    !> @param[in] config Pair-wide mass exchange configuration.
    !> @param[in] rheology_l2 Upper-layer settling rheology.
    !> @param[in] mass_l2 Upper-layer settling closure.
    !> @param[in] pre_spatial_qp Pre-spatial primitives of both layers.
    !> @param[in] group_zero Evaluate physical laws on the pre-spatial snapshot if true.
    !> @param[in] dt Common source interval [s].
    !> @param[in,out] q Current conservative pair, unchanged on failure.
    !> @param[in,out] qp Current primitive pair, unchanged on failure.
    !> @param[in,out] physical Two reusable physical workspaces owned by the caller.
    !> @param[out] status Zero on success; 18-21 identify rejected transactions.
    SUBROUTINE apply_interlayer_lie_group(config,rheology_l2,mass_l2,pre_spatial_qp,group_zero,dt,q,qp,physical,status)
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2
        REAL(wp), INTENT(IN) :: pre_spatial_qp(n_vars,2),dt
        LOGICAL, INTENT(IN) :: group_zero
        REAL(wp), INTENT(INOUT) :: q(n_vars,2),qp(n_vars,2)
        TYPE(physical_state_real), INTENT(INOUT) :: physical(2)
        INTEGER, INTENT(OUT) :: status
        REAL(wp) :: rho_recipient(2),beta(2),rate(n_eqns,2),payload(n_eqns,2),cap(2),used(2)
        REAL(wp) :: vs,vc,mass
        REAL(wp) :: candidate(n_vars,2),primitive(n_vars,2)
        INTEGER :: layer
        LOGICAL :: ok

        status=20
        IF (.NOT.ALL(ieee_is_finite(q))) RETURN
        DO layer=1,2
            IF (.NOT.conservative_mass_admissible(q(1:n_eqns,layer))) RETURN
        END DO

        status=18
        DO layer=1,2
            IF (group_zero) THEN
                CALL build_physical_state_from_qp(pre_spatial_qp(:,layer),physical(layer),accepted=ok)
            ELSE
                CALL build_physical_state_from_qp(qp(:,layer),physical(layer),accepted=ok)
            END IF
            IF (.NOT.ok) RETURN
            rho_recipient(layer)=physical(layer)%rho_c
            CALL conservative_phase_volumes(q(1:n_eqns,layer),vs,vc,ok)
            IF (.NOT.ok) RETURN
            mass=q(idx_totMassEqn,layer)
            IF (vc>0.0_wp) rho_recipient(layer)=                                                                       &
                ((mass-SUM(q(idx_solidEqn_first:idx_solidEqn_last,layer)))/mass)/vc
            beta(layer)=volume_packing_bound(vs,vc,maximum_solid_packing)
        END DO

        status=19
        CALL eval_interlayer_mass_exchange_explicit(config,rheology_l2,mass_l2,physical(1),physical(2),                &
            q(1:n_eqns,:),rho_recipient,dt,rate(:,1),rate(:,2),ok,payload,cap,used)
        IF (ok) CALL select_transfer(q,qp,rate,payload,cap,used,dt,beta,candidate,primitive,status)

        IF (status/=0) THEN
            !$OMP CRITICAL(interlayer_mass_failure)
            WRITE(error_unit,'(A,I0,A,ES25.16E3)') 'INTERLAYER_REJECT status=',status,' dt=',dt
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  before L1:',q(:,1)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  before L2:',q(:,2)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  primitive L1:',qp(:,1)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  primitive L2:',qp(:,2)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  rate L1:',rate(:,1)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  rate L2:',rate(:,2)
            WRITE(error_unit,'(A,4(1X,ES25.16E3))') '  carrier cap/used:',cap,used
            !$OMP END CRITICAL(interlayer_mass_failure)
            RETURN
        END IF

        q=candidate
        qp=primitive
    END SUBROUTINE apply_interlayer_lie_group

    !> @brief Reject unsupported semi-implicit treatment for interlayer mass exchange.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide solid transfer and carrier co-lift closure.
    !> @param[in] rheology_l2 L2 rheology configuration used by interlayer settling.
    !> @param[in] mass_l2 L2 particle drag and carrier configuration.
    !> @param[in] eval_l1 Lower-layer physical snapshot for law evaluation.
    !> @param[in] eval_l2 Upper-layer physical snapshot for law evaluation.
    !> @param[in] q Current conservative pair.
    !> @param[in] rho_recipient Current recipient carrier densities.
    !> @param[in] dt Proposed paired-source duration [s].
    !> @param[out] source_l1 Zeroed lower-layer conservative source vector before failure.
    !> @param[out] source_l2 Zeroed upper-layer conservative source vector before failure.
    !> @param[out] valid False because this source method is unsupported.
    SUBROUTINE eval_interlayer_mass_exchange_semi_implicit(config,rheology_l2,mass_l2,eval_l1,eval_l2,                 &
        q,rho_recipient,dt,source_l1,source_l2,valid)
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2
        TYPE(physical_state_real), INTENT(IN) :: eval_l1,eval_l2
        REAL(wp), INTENT(IN) :: q(n_eqns,2),rho_recipient(2),dt
        REAL(wp), INTENT(OUT) :: source_l1(n_eqns),source_l2(n_eqns)
        LOGICAL, INTENT(OUT) :: valid

        source_l1=0.0_wp
        source_l2=0.0_wp
        valid=.FALSE.
        CALL fatal_error('interlayer_mass_exchange: unsupported semi-implicit physical treatment')
    END SUBROUTINE eval_interlayer_mass_exchange_semi_implicit

    !> @brief Reject unsupported implicit treatment for interlayer mass exchange.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide solid transfer and carrier co-lift closure.
    !> @param[in] rheology_l2 L2 rheology configuration used by interlayer settling.
    !> @param[in] mass_l2 L2 particle drag and carrier configuration.
    !> @param[in] eval_l1 Lower-layer physical snapshot for law evaluation.
    !> @param[in] eval_l2 Upper-layer physical snapshot for law evaluation.
    !> @param[in] q Current conservative pair.
    !> @param[in] rho_recipient Current recipient carrier densities.
    !> @param[in] dt Proposed paired-source duration [s].
    !> @param[out] source_l1 Zeroed lower-layer conservative source vector before failure.
    !> @param[out] source_l2 Zeroed upper-layer conservative source vector before failure.
    !> @param[out] valid False because this source method is unsupported.
    SUBROUTINE eval_interlayer_mass_exchange_implicit(config,rheology_l2,mass_l2,eval_l1,eval_l2,q,rho_recipient,dt,   &
        source_l1,source_l2,valid)
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2
        TYPE(physical_state_complex), INTENT(IN) :: eval_l1,eval_l2
        COMPLEX(wp), INTENT(IN) :: q(n_eqns,2),rho_recipient(2)
        REAL(wp), INTENT(IN) :: dt
        REAL(wp), INTENT(OUT) :: source_l1(n_eqns),source_l2(n_eqns)
        LOGICAL, INTENT(OUT) :: valid

        source_l1=0.0_wp
        source_l2=0.0_wp
        valid=.FALSE.
        CALL fatal_error('interlayer_mass_exchange: unsupported implicit physical treatment')
    END SUBROUTINE eval_interlayer_mass_exchange_implicit

    !> @brief Reject unsupported analytic treatment for interlayer mass exchange.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide solid transfer and carrier co-lift closure.
    !> @param[in] rheology_l2 L2 rheology configuration used by interlayer settling.
    !> @param[in] mass_l2 L2 particle drag and carrier configuration.
    !> @param[in] eval_l1 Lower-layer physical snapshot for law evaluation.
    !> @param[in] eval_l2 Upper-layer physical snapshot for law evaluation.
    !> @param[in] q Current conservative pair.
    !> @param[in] rho_recipient Current recipient carrier densities.
    !> @param[in] dt Proposed paired-source duration [s].
    !> @param[out] source_l1 Zeroed lower-layer conservative source vector before failure.
    !> @param[out] source_l2 Zeroed upper-layer conservative source vector before failure.
    !> @param[out] valid False because this source method is unsupported.
    SUBROUTINE solve_interlayer_mass_exchange_analytic(config,rheology_l2,mass_l2,eval_l1,eval_l2,q,rho_recipient,dt,  &
        source_l1,source_l2,valid)
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2
        TYPE(physical_state_real), INTENT(IN) :: eval_l1,eval_l2
        REAL(wp), INTENT(IN) :: q(n_eqns,2),rho_recipient(2),dt
        REAL(wp), INTENT(OUT) :: source_l1(n_eqns),source_l2(n_eqns)
        LOGICAL, INTENT(OUT) :: valid

        source_l1=0.0_wp
        source_l2=0.0_wp
        valid=.FALSE.
        CALL fatal_error('interlayer_mass_exchange: unsupported analytic physical treatment')
    END SUBROUTINE solve_interlayer_mass_exchange_analytic

END MODULE interlayer_mass_exchange_2d
