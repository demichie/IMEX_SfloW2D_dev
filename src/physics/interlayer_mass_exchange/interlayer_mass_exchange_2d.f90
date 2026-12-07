!> @file interlayer_mass_exchange_2d.f90
!> @brief Paired conservative mass-transfer selection and publication.
!> @details Evaluates settling and elutriation on the selected Lie evaluation states,
!> limits gross withdrawals using current conservative inventories, and
!> checks paired thermodynamic packing before publishing either recipient.
!> A single signed L1 stream supplies the opposite L2 mass and momentum.

!> @brief Conservative cell-local settling, elutriation and paired carrier exchange.
!> @details Gross withdrawal bounds and final packing use the current conservative state.
!>          The Lie evaluation snapshot supplies physical rates and transfer properties.
!>          One signed L1 transfer defines the L2 change; both recipients commit together.
MODULE interlayer_mass_exchange_2d
    USE parameters_2d, ONLY : wp,n_solid,n_vars,n_eqns
    USE parameters_2d, ONLY : idx_totMassEqn,idx_uEqn,idx_vEqn,idx_engyEqn
    USE parameters_2d, ONLY : idx_solidEqn_first,idx_solidEqn_last,idx_addGasEqn_first,idx_addGasEqn_last,idx_poreEqn
    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real,physical_state_complex
    USE state_physical, ONLY : build_physical_state_from_qp
    USE state_conversions, ONLY : conservative_to_primitive
    USE profile_configuration_2d, ONLY : layer_profiles
    USE state_composition, ONLY : conservative_mass_admissible,conservative_mass_timestep
    USE state_mixture, ONLY : conservative_packing_polynomial,conservative_phase_volumes,conservative_packing_bound, &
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
    PUBLIC :: apply_interlayer_lie_group, opposite_transfer

    ! Four physical treatment entry points; unsupported methods fail explicitly.
    PUBLIC :: eval_interlayer_mass_exchange_semi_implicit
    PUBLIC :: eval_interlayer_mass_exchange_implicit
    PUBLIC :: solve_interlayer_mass_exchange_analytic

CONTAINS

    !> @brief Conservative payload per unit mass of carrier from the Lie evaluation state.
    !> @details A carrier stream transports unit total mass, donor horizontal velocity and
    !> mass-specific
    !> sensible heat. Additional gas composition is expressed per carrier mass, not mixture mass.
    !> Excess pore-pressure load can leave L1 but is not carried into L2. Absent carrier gives zero
    !> payload.
    !> @param[in] donor Physical evaluation state.
    !> @param[in] lower True if outgoing carrier removes L1 excess pore-pressure load.
    !> @param[out] payload Conservative quantities per unit transferred carrier mass.
    !> @param[out] valid Whether the donor composition and payload are admissible.
    PURE SUBROUTINE carrier_payload(donor,lower,payload,valid)

        !> Physical evaluation state.
        TYPE(physical_state_real), INTENT(IN) :: donor

        !> True if outgoing carrier removes L1 excess pore-pressure load.
        LOGICAL, INTENT(IN) :: lower

        !> Conservative quantities per unit transferred carrier mass.
        REAL(wp), INTENT(OUT) :: payload(n_eqns)

        !> Whether the donor composition and payload are admissible.
        LOGICAL, INTENT(OUT) :: valid

        !> Carrier mass fraction in the evaluation mixture [-].
        REAL(wp) :: carrier_mass_fraction

        !> Sum of additional gas mass fractions within the carrier [-].
        REAL(wp) :: additional_gas_fraction

        ! Initialize a zero payload and reject by default.
        payload=0.0_wp
        valid=.FALSE.

        ! Subtract solid mass fractions to obtain the carrier mass fraction.
        carrier_mass_fraction=1.0_wp-SUM(donor%xs)

        ! Absent carrier supplies no payload; this is a valid no-op.
        IF (carrier_mass_fraction<=0.0_wp) THEN
            valid=.TRUE.
            RETURN
        END IF

        ! Express transported quantities per unit carrier mass.
        payload(idx_totMassEqn)=1.0_wp
        payload(idx_uEqn)=donor%u
        payload(idx_vEqn)=donor%v
        payload(idx_engyEqn)=donor%cp_c*donor%T

        ! Convert mixture-based gas fractions into carrier-based fractions.
        payload(idx_addGasEqn_first:idx_addGasEqn_last)=donor%xg/carrier_mass_fraction
        additional_gas_fraction=SUM(payload(idx_addGasEqn_first:idx_addGasEqn_last))

        ! Reject material overfill; only roundoff-sized excess is renormalized.
        IF (additional_gas_fraction>1.0_wp+128.0_wp*EPSILON(1.0_wp)) RETURN
        IF (additional_gas_fraction>1.0_wp) payload(idx_addGasEqn_first:idx_addGasEqn_last)=                           &
            payload(idx_addGasEqn_first:idx_addGasEqn_last)/additional_gas_fraction

        ! Only withdrawal from L1 removes its excess pore-pressure load.
        IF (lower .AND. idx_poreEqn>0) payload(idx_poreEqn)=donor%exc_pore_pres

        ! Require finite transported quantities and nonnegative additional-gas fractions.
        valid=ALL(ieee_is_finite(payload)) .AND. ALL(payload(idx_addGasEqn_first:idx_addGasEqn_last)>=0.0_wp)
    END SUBROUTINE carrier_payload

    !> @brief Limit carrier by every current conservative constituent, including residual ambient gas.
    !> @details The maximum gross withdrawal must leave all current constituent inventories
    !> nonnegative,
    !> including the implicit residual ambient constituent. The donor composition may come from a
    !> different evaluation time level. Relative arithmetic headroom protects exhaustion without
    !> introducing an absolute mass floor.
    !> @param[in] q Current conservative donor vector.
    !> @param[in] payload Carrier composition of the evaluation state.
    !> @return Maximum transferable gross carrier mass per area [kg/m2].
    PURE REAL(wp) FUNCTION carrier_capacity(q,payload) RESULT(cap)

        !> Current conservative donor vector.
        REAL(wp), INTENT(IN) :: q(n_eqns)

        !> Carrier composition of the evaluation state.
        REAL(wp), INTENT(IN) :: payload(n_eqns)

        !> Total donor solid mass per unit area [kg/m2].
        REAL(wp) :: solid_mass

        !> Total donor additional-gas mass per unit area [kg/m2].
        REAL(wp) :: additional_gas_mass

        !> Residual ambient-carrier fraction of the payload [-].
        REAL(wp) :: ambient_fraction

        !> Conservative equation index of an additional gas.
        INTEGER :: i_eqn

        ! An absent carrier payload cannot withdraw any current donor inventory.
        cap=0.0_wp
        IF (payload(idx_totMassEqn)<=0.0_wp) RETURN

        ! Recover gross carrier inventory by subtracting all solid masses.
        solid_mass=SUM(q(idx_solidEqn_first:idx_solidEqn_last))
        additional_gas_mass=SUM(q(idx_addGasEqn_first:idx_addGasEqn_last))
        cap=q(idx_totMassEqn)-solid_mass

        ! Every explicit gas constituent must support the requested donor composition.
        DO i_eqn=idx_addGasEqn_first,idx_addGasEqn_last

            ! A gas absent from the requested composition imposes no withdrawal bound.
            IF (payload(i_eqn)<=0.0_wp) CYCLE
            IF (cap*payload(i_eqn)>q(i_eqn)) cap=q(i_eqn)/payload(i_eqn)
        END DO

        ! Protect the implicit residual ambient constituent as well.
        ambient_fraction=MAX(0.0_wp,1.0_wp-SUM(payload(idx_addGasEqn_first:idx_addGasEqn_last)))
        IF (ambient_fraction>0.0_wp) THEN
            IF (cap*ambient_fraction>q(idx_totMassEqn)-(solid_mass+additional_gas_mass))                               &
                cap=(q(idx_totMassEqn)-(solid_mass+additional_gas_mass))/ambient_fraction
        END IF

        ! Reserve only relative arithmetic headroom at exhaustion; zero stays zero.
        cap=MAX(0.0_wp,cap)*(1.0_wp-64.0_wp*EPSILON(1.0_wp))
    END FUNCTION carrier_capacity

    !> @brief Add a signed solid stream to the lower-layer conservative rate.
    !> @details Add one signed solid mass flux to total mass and its species equation,
    !> with the supplied transfer velocity and sensible thermal rate. The
    !> paired L2 stream is subsequently derived from the signed L1 vector.
    !> @param[in,out] rate Lower-layer conservative rate.
    !> @param[in] mass Signed solid mass rate [kg/m2/s].
    !> @param[in] u Horizontal transfer velocity [m/s].
    !> @param[in] v Transverse transfer velocity [m/s].
    !> @param[in] thermal Signed sensible thermal rate [J/m2/s].
    !> @param[in] species Conservative solid species equation index.
    PURE SUBROUTINE add_solid_stream(rate,mass,u,v,thermal,species)

        !> Lower-layer conservative rate.
        REAL(wp), INTENT(INOUT) :: rate(n_eqns)

        !> Signed solid mass rate [kg/m2/s].
        REAL(wp), INTENT(IN) :: mass

        !> Horizontal transfer velocity [m/s].
        REAL(wp), INTENT(IN) :: u

        !> Transverse transfer velocity [m/s].
        REAL(wp), INTENT(IN) :: v

        !> Signed sensible thermal rate [J/m2/s].
        REAL(wp), INTENT(IN) :: thermal

        !> Conservative solid species equation index.
        INTEGER, INTENT(IN) :: species

        ! Accumulate the same signed solid mass in total mass and its species equation; use the
        ! prescribed velocity and thermal content for the other components.
        rate(idx_totMassEqn)=rate(idx_totMassEqn)+mass
        rate(idx_uEqn)=rate(idx_uEqn)+mass*u
        rate(idx_vEqn)=rate(idx_vEqn)+mass*v
        rate(idx_engyEqn)=rate(idx_engyEqn)+thermal
        rate(species)=rate(species)+mass
    END SUBROUTINE add_solid_stream

    !> @brief Complete the opposite paired rate or increment from its L1 value.
    !> @details Negate the complete L1 transfer, except the excess pore-pressure slot,
    !> which is zero in L2. Newly transferred material does not carry excess
    !> pore pressure into the upper layer.
    !> @param[in] lower Signed L1 conservative rate or increment.
    !> @return Opposite L2 vector, without excess pore-pressure load.
    PURE FUNCTION opposite_transfer(lower) RESULT(upper)

        !> Signed L1 conservative rate or increment.
        REAL(wp), INTENT(IN) :: lower(n_eqns)

        !> Signed upper-layer transfer in the same units as lower.
        REAL(wp) :: upper(n_eqns)

        ! Conserve transported mass, momentum and sensible heat using one signed stream.
        upper=-lower

        ! Excess pore pressure is not transported into the upper layer.
        IF (idx_poreEqn>0) upper(idx_poreEqn)=0.0_wp
    END FUNCTION opposite_transfer

    !> @brief Limit gross two-way solid and carrier fluxes against both layer inventories.
    !> @details All volumes are phase volumes per horizontal area [m]; proposed
    !>          and accepted fluxes are [m/s]. The solid rates for all classes in
    !>          each direction share a donor scale, but the two process scales
    !>          are selected jointly to maximize their minimum, then settling, then elutriation.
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

        !> Existing L1 per-class solid volume inventories [m].
        REAL(wp), INTENT(IN) :: solid_l1(:)

        !> Existing L2 per-class solid volume inventories [m].
        REAL(wp), INTENT(IN) :: solid_l2(:)

        !> Existing L1 carrier volume inventory [m].
        REAL(wp), INTENT(IN) :: carrier_l1

        !> Existing L2 carrier volume inventory [m].
        REAL(wp), INTENT(IN) :: carrier_l2

        !> Proposed per-class downward solid rates [m/s].
        REAL(wp), INTENT(IN) :: settling(:)

        !> Proposed per-class upward solid rates [m/s].
        REAL(wp), INTENT(IN) :: elutriation(:)

        !> Common timestep [s].
        REAL(wp), INTENT(IN) :: dt

        !> Maximum admissible solid volume fraction of either layer.
        REAL(wp), INTENT(IN) :: packing

        !> Canonical pair-wide co-lift configuration.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> Limited downward solid fluxes [m/s].
        REAL(wp), INTENT(OUT) :: accepted_settling(:)

        !> Limited upward solid fluxes [m/s].
        REAL(wp), INTENT(OUT) :: accepted_elutriation(:)

        !> Limited downward carrier volume flux [m/s].
        REAL(wp), INTENT(OUT) :: carrier_down

        !> Limited upward carrier volume flux [m/s].
        REAL(wp), INTENT(OUT) :: carrier_up

        !> False on invalid input; outputs are then zero.
        LOGICAL, INTENT(OUT) :: valid

        !> Optional L1 carrier donor density [kg/m3].
        REAL(wp), INTENT(IN), OPTIONAL :: rho_carrier_l1

        !> Optional L2 carrier donor density [kg/m3].
        REAL(wp), INTENT(IN), OPTIONAL :: rho_carrier_l2

        !> Optional L1 recipient carrier density [kg/m3].
        REAL(wp), INTENT(IN), OPTIONAL :: candidate_rho_l1

        !> Optional L2 recipient carrier density [kg/m3]. Omitted densities default to unity or
        !> their corresponding donors.
        REAL(wp), INTENT(IN), OPTIONAL :: candidate_rho_l2

        !> Optional gross carrier mass inventory caps by donor [kg/m2].
        REAL(wp), INTENT(IN), OPTIONAL :: carrier_mass_caps(2)

        !> Carrier densities of evaluation donors by layer [kg/m3].
        REAL(wp) :: donor_rho(2)

        !> Frozen carrier densities of current recipients by layer [kg/m3].
        REAL(wp) :: recipient_rho(2)

        !> Prescribed upward parcel solid volume fraction [-].
        REAL(wp) :: lifted_solid_fraction

        !> Upward carrier volume rate required by parcel composition [m/s].
        REAL(wp) :: requested_carrier_up

        !> Common downward solid factor imposed by gross inventory [-].
        REAL(wp) :: settling_inventory_factor

        !> Common upward solid factor imposed by gross inventory [-].
        REAL(wp) :: elutriation_inventory_factor

        !> Joint settling and elutriation factors [-].
        REAL(wp) :: solid_factors(2)

        !> Selected upward and downward carrier volume rates [m/s].
        REAL(wp) :: carrier_rates(2)

        !> Total solid volume per unit area by layer [m].
        REAL(wp) :: solid_volume(2)

        !> Current carrier volume per unit area by layer [m].
        REAL(wp) :: carrier_volume(2)

        !> Gross inventory-limited settling and elutriation rates [m/s].
        REAL(wp) :: solid_rate(2)

        !> Upward carrier volume rate after its gross cap [m/s].
        REAL(wp) :: co_lift

        !> Gross donor carrier volume-rate caps by layer [m/s].
        REAL(wp) :: carrier_rate_caps(2)

        !> Minimum non-worsening carrier-to-solid volume ratio by layer [-].
        REAL(wp) :: beta(2)

        !> Carrier volume above the local packing bound by layer [m].
        REAL(wp) :: packing_margin(2)

        !> Per-class settling rates after gross inventory limitation [m/s].
        REAL(wp) :: capped_settling(SIZE(settling))

        !> Per-class elutriation rates after gross inventory limitation [m/s].
        REAL(wp) :: capped_elutriation(SIZE(elutriation))

        !> True when co-lift must preserve the prescribed parcel composition.
        LOGICAL :: preserve_parcel_fraction

        !> Layer index in the packing loop and class index in the inventory loop.
        INTEGER :: i

        !> Number of solid classes in the supplied inventories.
        INTEGER :: n_classes

        ! Initialize all outputs before validating the inputs, so rejection returns zero fluxes.
        accepted_settling=0.0_wp
        accepted_elutriation=0.0_wp
        carrier_down=0.0_wp
        carrier_up=0.0_wp
        valid=.FALSE.

        ! Require matching class dimensions for inventories, proposals and outputs.
        n_classes=SIZE(solid_l1)
        IF (SIZE(solid_l2)/=n_classes .OR. SIZE(settling)/=n_classes .OR. SIZE(elutriation)/=n_classes) RETURN
        IF (SIZE(accepted_settling)/=n_classes .OR. SIZE(accepted_elutriation)/=n_classes) RETURN

        ! Require finite scalars, positive duration and a physical packing fraction in (0,1).
        IF (.NOT.ALL(ieee_is_finite([dt,packing,carrier_l1,carrier_l2]))) RETURN
        IF (dt<=0.0_wp .OR. packing<=0.0_wp .OR. packing>=1.0_wp) RETURN

        ! Reject nonfinite or negative gross inventories and proposed rates.
        IF (.NOT.ALL(ieee_is_finite([solid_l1,solid_l2,settling,elutriation]))) RETURN
        IF (ANY([solid_l1,solid_l2,settling,elutriation,carrier_l1,carrier_l2]<0.0_wp)) RETURN

        ! A disabled physical process cannot supply a positive proposed flux.
        IF (.NOT.config%settling_flag .AND. ANY(settling>0.0_wp)) RETURN
        IF (.NOT.config%elutriation_flag .AND. ANY(elutriation>0.0_wp)) RETURN

        ! Resolve optional frozen densities; unit density recovers the volume-only problem.
        donor_rho=1.0_wp
        IF (PRESENT(rho_carrier_l1)) donor_rho(1)=rho_carrier_l1
        IF (PRESENT(rho_carrier_l2)) donor_rho(2)=rho_carrier_l2
        recipient_rho=donor_rho
        IF (PRESENT(candidate_rho_l1)) recipient_rho(1)=candidate_rho_l1
        IF (PRESENT(candidate_rho_l2)) recipient_rho(2)=candidate_rho_l2

        ! Positive finite densities are required to convert mass and volume rates.
        IF (.NOT.ALL(ieee_is_finite([donor_rho,recipient_rho]))) RETURN
        IF (ANY(donor_rho<=0.0_wp) .OR. ANY(recipient_rho<=0.0_wp)) RETURN

        ! Aggregate current phase volumes and convert carrier inventory into donor-rate caps.
        solid_volume=[SUM(solid_l1),SUM(solid_l2)]
        carrier_volume=[carrier_l1,carrier_l2]
        carrier_rate_caps=carrier_volume/(dt*(donor_rho/recipient_rho))

        ! Intersect volume-based bounds with independently available gross mass bounds.
        IF (PRESENT(carrier_mass_caps)) THEN
            ! Reject nonfinite or negative supplied carrier mass bounds.
            IF (.NOT.ALL(ieee_is_finite(carrier_mass_caps)) .OR. ANY(carrier_mass_caps<0.0_wp)) RETURN
            carrier_rate_caps=MIN(carrier_rate_caps,carrier_mass_caps/(dt*donor_rho))
        END IF

        ! Zero transfer is feasible even for a pre-existing overpacked state.
        DO i=1,2
            beta(i)=volume_packing_bound(solid_volume(i),carrier_volume(i),packing)
        END DO

        ! Compute nonnegative packing headroom using the local non-worsening bound.
        packing_margin=MAX(0.0_wp,carrier_volume-beta*solid_volume)
        preserve_parcel_fraction=config%elutriation_carrier_mode=='LIMIT_SOLIDS'
        lifted_solid_fraction=1.0_wp
        IF (config%elutriation_flag) THEN
            ! Reject unknown co-lift policies rather than assigning an unintended composition.
            IF (.NOT.preserve_parcel_fraction .AND. config%elutriation_carrier_mode/='ALLOW_CONCENTRATED') RETURN
            lifted_solid_fraction=config%elutriation_solid_volume_fraction

            ! The sentinel -1 selects the current lower-layer solid fraction; use unity if no solid
            ! exists.
            IF (lifted_solid_fraction==-1.0_wp) THEN
                lifted_solid_fraction=1.0_wp
                IF (solid_volume(1)>0.0_wp) lifted_solid_fraction=solid_volume(1)/(solid_volume(1)+carrier_volume(1))
            END IF

            ! The parcel composition must be finite with a solid fraction in (0,1].
            IF (.NOT.ieee_is_finite(lifted_solid_fraction)) RETURN
            IF (lifted_solid_fraction<=0.0_wp .OR. lifted_solid_fraction>1.0_wp) RETURN
        END IF

        ! No gross solid stream may spend material arriving in the opposite stream.
        settling_inventory_factor=1.0_wp
        elutriation_inventory_factor=1.0_wp
        DO i=1,n_classes
            IF (settling(i)>0.0_wp) settling_inventory_factor=MIN(settling_inventory_factor,solid_l2(i)/(dt*           &
                settling(i)))
            IF (elutriation(i)>0.0_wp) elutriation_inventory_factor=MIN(elutriation_inventory_factor,solid_l1(i)/      &
                (dt*elutriation(i)))
        END DO

        ! Reserve relative roundoff headroom when a gross solid inventory limits a stream.
        IF (settling_inventory_factor<1.0_wp) settling_inventory_factor=settling_inventory_factor*(1.0_wp-64.0_wp*     &
            EPSILON(1.0_wp))
        IF (elutriation_inventory_factor<1.0_wp) elutriation_inventory_factor=elutriation_inventory_factor*(1.0_wp-    &
            64.0_wp*EPSILON(1.0_wp))
        capped_settling=settling_inventory_factor*settling
        capped_elutriation=elutriation_inventory_factor*elutriation
        solid_rate=[SUM(capped_settling),SUM(capped_elutriation)]

        ! Convert lifted solid rate to the required carrier rate at the parcel fraction.
        requested_carrier_up=(1.0_wp-lifted_solid_fraction)/lifted_solid_fraction*solid_rate(2)

        ! Reject an unrepresentable carrier requirement before using it as a bound.
        IF (.NOT.ieee_is_finite(requested_carrier_up)) RETURN

        ! Strict composition requires reducing solids when carrier is insufficient; concentrated
        ! mode can reduce upward carrier independently.
        IF (preserve_parcel_fraction .AND. requested_carrier_up>carrier_rate_caps(1)) THEN
            capped_elutriation=(carrier_rate_caps(1)/requested_carrier_up)*capped_elutriation
            solid_rate(2)=SUM(capped_elutriation)
            requested_carrier_up=(1.0_wp-lifted_solid_fraction)/lifted_solid_fraction*solid_rate(2)
        END IF

        co_lift=MIN(requested_carrier_up,carrier_rate_caps(1))
        IF (ALL(solid_rate<=0.0_wp)) THEN
            ! No physical solid transfer requires no carrier correction.
            valid=.TRUE.
            RETURN
        END IF

        ! The joint geometric selection requires finite constraint coefficients.
        IF (.NOT.ALL(ieee_is_finite([carrier_rate_caps,beta,packing_margin,solid_rate,co_lift]))) RETURN
        CALL select_fixed_density_transfer(solid_rate,co_lift,carrier_rate_caps,donor_rho,recipient_rho,dt,beta,       &
            packing_margin,                                                                                            &
            preserve_parcel_fraction,solid_factors,carrier_rates)

        ! Accept only finite factors in the unit interval and carrier rates within gross caps.
        valid=ALL(ieee_is_finite([solid_factors,carrier_rates])) .AND. ALL(solid_factors>=                             &
            0.0_wp) .AND. ALL(solid_factors<=1.0_wp) .AND.                                                             &
            ALL(carrier_rates>=0.0_wp) .AND. ALL(carrier_rates<=carrier_rate_caps)
        IF (.NOT.valid) RETURN

        ! Publish the joint solution preserving the original class proportions in each stream.
        accepted_settling=solid_factors(1)*capped_settling
        accepted_elutriation=solid_factors(2)*capped_elutriation
        carrier_up=carrier_rates(1)
        carrier_down=carrier_rates(2)
    END SUBROUTINE limit_interlayer_mass_transfer

    !> @brief Select gross solid factors jointly in the fixed-density mass constraints.
    !> @details Maximize (MIN(s,e),s,e) lexicographically on the feasible unit square.
    !>          The square split by s=e has linear objectives, so its vertices suffice.
    !>          The small geometric solve uses additional precision when available.
    !>          Arithmetic slack in vertex tests is relative to the evaluated row only;
    !>          the actual conservative candidate still undergoes strict packing checks.
    !> @param[in] solid_rate Gross capped settling and elutriation volume rates [m/s].
    !> @param[in] co_lift Capped proposed upward carrier volume rate [m/s].
    !> @param[in] cap Gross donor carrier volume rate caps [m/s].
    !> @param[in] donor_rho Carrier donor densities [kg/m3].
    !> @param[in] recipient_rho Frozen recipient carrier densities [kg/m3].
    !> @param[in] dt Source interval [s].
    !> @param[in] beta Local non-worsening carrier/solid volume ratios.
    !> @param[in] margin Available carrier volume above each local bound [m].
    !> @param[in] strict True when upward carrier must follow the lifted solid factor.
    !> @param[out] scales Selected settling and elutriation factors.
    !> @param[out] flow Upward and downward carrier volume rates [m/s].
    PURE SUBROUTINE select_fixed_density_transfer(solid_rate,co_lift,cap,donor_rho,recipient_rho,dt,beta,margin,       &
            strict,scales,flow)

        !> Gross capped settling and elutriation volume rates [m/s].
        REAL(wp), INTENT(IN) :: solid_rate(2)

        !> Capped proposed upward carrier volume rate [m/s].
        REAL(wp), INTENT(IN) :: co_lift

        !> Gross donor carrier volume rate caps [m/s].
        REAL(wp), INTENT(IN) :: cap(2)

        !> Carrier donor densities [kg/m3].
        REAL(wp), INTENT(IN) :: donor_rho(2)

        !> Frozen recipient carrier densities [kg/m3].
        REAL(wp), INTENT(IN) :: recipient_rho(2)

        !> Source interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Local non-worsening carrier/solid volume ratios.
        REAL(wp), INTENT(IN) :: beta(2)

        !> Available carrier volume above each local bound [m].
        REAL(wp), INTENT(IN) :: margin(2)

        !> True when upward carrier must follow the lifted solid factor.
        LOGICAL, INTENT(IN) :: strict

        !> Selected settling and elutriation factors.
        REAL(wp), INTENT(OUT) :: scales(2)

        !> Upward and downward carrier volume rates [m/s].
        REAL(wp), INTENT(OUT) :: flow(2)

        !> Requested real kind with twice the working decimal precision.
        INTEGER, PARAMETER :: extended_kind=SELECTED_REAL_KIND(2*PRECISION(1.0_wp))

        !> Real kind for the geometric solve, falling back to wp.
        INTEGER, PARAMETER :: rk=MERGE(extended_kind,wp,extended_kind>0)

        !> Relative arithmetic tolerance for vertex and score comparisons [-].
        REAL(rk), PARAMETER :: rounding=16.0_rk*EPSILON(1.0_rk)

        !> Carrier mass required per unit solid volume at each packing bound [kg/m3].
        REAL(rk) :: packing_mass_per_volume(2)

        !> Available carrier mass above each packing bound [kg/m2].
        REAL(rk) :: packing_mass_margin(2)

        !> Signed L1 solid increments for unit settling and elutriation factors [m].
        REAL(rk) :: signed_solid_volume(2)

        !> Upward carrier mass per area, initially the co-lift cap [kg/m2].
        REAL(rk) :: upward_carrier_mass

        !> Downward carrier mass per area, initially its gross cap [kg/m2].
        REAL(rk) :: downward_carrier_mass

        !> Net signed solid volume added to L1 per unit area [m].
        REAL(rk) :: net_solid_volume

        !> Lower bound on net carrier mass entering L1 [kg/m2].
        REAL(rk) :: minimum_net_carrier_mass

        !> Determinant of two active normalized constraint rows.
        REAL(rk) :: determinant

        !> Cramer-rule numerators for a candidate vertex.
        REAL(rk) :: vertex_numerators(2)

        !> Normalization scale of a packing constraint row.
        REAL(rk) :: row_norm

        !> Coefficients of feasibility boundaries and the objective breakpoint.
        REAL(rk) :: constraint_coeff(2,8)

        !> Right-hand sides of feasibility boundaries and the objective breakpoint.
        REAL(rk) :: constraint_rhs(8)

        !> Best feasible settling and elutriation factors so far [-].
        REAL(rk) :: best_factors(2)

        !> Candidate solid factors at a boundary intersection [-].
        REAL(rk) :: trial_factors(2)

        !> Lexicographic objective: minimum factor, settling factor, elutriation factor [-].
        REAL(rk) :: score(3)

        !> Objective of the best feasible candidate so far [-].
        REAL(rk) :: best_score(3)

        !> Evaluated left-hand sides of the seven feasibility constraints.
        REAL(rk) :: constraint_lhs(7)

        !> Row-relative arithmetic slack used only in the vertex test.
        REAL(rk) :: constraint_roundoff(7)

        !> First constraint row index.
        INTEGER :: i_row

        !> Second boundary row index.
        INTEGER :: j_row

        !> Index of the lexicographic objective component.
        INTEGER :: i_score

        ! Express packing requirements and gross stream capacities in carrier mass per area.
        packing_mass_per_volume=REAL(recipient_rho,rk)*REAL(beta,rk)
        packing_mass_margin=REAL(recipient_rho,rk)*REAL(margin,rk)
        signed_solid_volume=REAL(dt,rk)*REAL(solid_rate,rk)*[1.0_rk,-1.0_rk]
        upward_carrier_mass=REAL(dt,rk)*REAL(donor_rho(1),rk)*REAL(co_lift,rk)
        downward_carrier_mass=REAL(dt,rk)*REAL(donor_rho(2),rk)*REAL(cap(2),rk)

        ! Net carrier mass N=D-U must satisfy A <= N <= B, where
        ! A=w(1)*X-m(1), B=w(2)*X+m(2), X=volume dot scales.
        ! Eliminating D and U gives three half-planes in addition to the unit square.
        constraint_coeff(:,1)=[-1.0_rk,0.0_rk]
        constraint_coeff(:,2)=[0.0_rk,-1.0_rk]
        constraint_coeff(:,3)=[1.0_rk,0.0_rk]
        constraint_coeff(:,4)=[0.0_rk,1.0_rk]
        constraint_coeff(:,5)=(packing_mass_per_volume(1)-packing_mass_per_volume(2))*signed_solid_volume
        constraint_coeff(:,6)=packing_mass_per_volume(1)*signed_solid_volume
        IF (strict) constraint_coeff(2,6)=constraint_coeff(2,6)+upward_carrier_mass
        constraint_coeff(:,7)=-packing_mass_per_volume(2)*signed_solid_volume-[0.0_rk,upward_carrier_mass]
        constraint_coeff(:,8)=[1.0_rk,-1.0_rk] ! Objective breakpoint, not a feasibility constraint.
        constraint_rhs=[0.0_rk,0.0_rk,1.0_rk,1.0_rk,SUM(packing_mass_margin),downward_carrier_mass+                    &
            packing_mass_margin(1),packing_mass_margin(2),0.0_rk]

        ! Prefer both complete solid streams when their joint transfer satisfies every constraint.
        best_factors=1.0_rk
        IF (ANY(MATMUL(TRANSPOSE(constraint_coeff(:,1:7)),best_factors)>constraint_rhs(1:7))) THEN
            ! Row normalization avoids products of dimensional magnitudes in determinants.
            DO i_row=5,7
                row_norm=MAX(MAXVAL(ABS(constraint_coeff(:,i_row))),constraint_rhs(i_row))
                IF (row_norm>0.0_rk) THEN
                    constraint_coeff(:,i_row)=constraint_coeff(:,i_row)/row_norm
                    constraint_rhs(i_row)=constraint_rhs(i_row)/row_norm
                END IF
            END DO

            ! Zero transfer is feasible. Enumerate intersections of constraint boundaries and the
            ! objective breakpoint to find the lexicographic optimum.
            best_factors=0.0_rk
            best_score=0.0_rk
            DO i_row=1,7
                DO j_row=i_row+1,8
                    determinant=constraint_coeff(1,i_row)*constraint_coeff(2,j_row)-constraint_coeff(2,i_row)*         &
                        constraint_coeff(1,j_row)

                    ! Parallel or coincident boundaries do not define an isolated vertex.
                    IF (determinant==0.0_rk) CYCLE
                    vertex_numerators=[constraint_rhs(i_row)*constraint_coeff(2,j_row)-constraint_coeff(2,i_row)*      &
                        constraint_rhs(j_row),constraint_coeff(1,i_row)*constraint_rhs(j_row)-                         &
                        constraint_rhs(i_row)*constraint_coeff(1,j_row)]

                    ! Discard intersections far outside the unit square before dividing.
                    IF (MAXVAL(ABS(vertex_numerators))>2.0_rk*ABS(determinant)) CYCLE
                    trial_factors=vertex_numerators/determinant

                    ! Reject factors outside the unit square except for arithmetic-scale endpoint
                    ! error.
                    IF (ANY(trial_factors< -rounding) .OR. ANY(trial_factors>1.0_rk+rounding)) CYCLE
                    trial_factors=MAX(0.0_rk,MIN(1.0_rk,trial_factors))

                    ! Test the feasibility rows using only row-relative arithmetic slack.
                    constraint_lhs=MATMUL(TRANSPOSE(constraint_coeff(:,1:7)),trial_factors)
                    constraint_roundoff=rounding*(MATMUL(TRANSPOSE(ABS(constraint_coeff(:,1:7))),trial_factors)+       &
                        constraint_rhs(1:7))

                    ! A vertex violating a packing or gross-capacity constraint is not feasible.
                    IF (ANY(constraint_lhs-constraint_rhs(1:7)>constraint_roundoff)) CYCLE

                    ! Maximize the smaller factor first; break ties by settling and then
                    ! elutriation.
                    score=[MINVAL(trial_factors),trial_factors]
                    DO i_score=1,3

                        ! Skip arithmetic ties and stop at the first distinguishable objective
                        ! component.
                        IF (ABS(score(i_score)-best_score(i_score))<=rounding*MAX(score(i_score),                      &
                            best_score(i_score))) CYCLE
                        IF (score(i_score)>best_score(i_score)) THEN
                            best_factors=trial_factors
                            best_score=score
                        END IF
                        EXIT
                    END DO
                END DO
            END DO
        END IF

        ! Recover the minimum downward carrier required by the selected net solid transfer. In
        ! concentrated mode reduce upward co-lift if needed to respect the downward cap.
        net_solid_volume=DOT_PRODUCT(signed_solid_volume,best_factors)
        minimum_net_carrier_mass=packing_mass_per_volume(1)*net_solid_volume-packing_mass_margin(1)
        upward_carrier_mass=best_factors(2)*upward_carrier_mass
        IF (.NOT.strict) upward_carrier_mass=MIN(upward_carrier_mass,MAX(0.0_rk,downward_carrier_mass-                 &
            minimum_net_carrier_mass))
        downward_carrier_mass=MAX(0.0_rk,minimum_net_carrier_mass+upward_carrier_mass)

        ! Return working-precision factors and convert gross carrier masses back to volume rates.
        scales=REAL(best_factors,wp)
        flow=MIN(cap,REAL([upward_carrier_mass,downward_carrier_mass]/(REAL(dt,rk)*REAL(donor_rho,rk)),wp))
    END SUBROUTINE select_fixed_density_transfer

    !> @brief Evaluate physical laws and limit gross transfers using current conservative inventories.
    !> @details Settling and elutriation exchange solids between layers together with carrier
    !> streams
    !> required by packing and the chosen lifted parcel composition. Settling momentum uses a
    !> depth-dependent interfacial velocity; elutriation uses L1 velocity. Sensible heat is
    !> transported at donor temperature. Physical rates and payloads use evaluation states, whereas
    !> withdrawals are bounded by current inventories. The frozen-density approximation requires a
    !> subsequent thermodynamic candidate check.
    !> @param[in] config Pair-wide source configuration.
    !> @param[in] rheology_l2 Upper-layer settling rheology.
    !> @param[in] mass_l2 Upper-layer particle settling closure.
    !> @param[in] eval_l1 Physical evaluation state of L1.
    !> @param[in] eval_l2 Physical evaluation state of L2.
    !> @param[in] q Current conservative states, owning the withdrawal inventories.
    !> @param[in] rho_recipient Current carrier densities of L1 and L2 [kg/m3].
    !> @param[in] dt Common source interval [s].
    !> @param[out] source_l1 Signed lower-layer conservative rate, defining the paired transfer.
    !> @param[out] valid Whether the fixed-density transfer was admissible.
    !> @param[out] payload Conservative carrier payloads by donor, per unit carrier mass.
    !> @param[out] cap Gross available carrier masses per area, by donor [kg/m2].
    !> @param[out] used Accepted gross carrier mass rates by donor [kg/m2/s].
    SUBROUTINE eval_interlayer_mass_exchange_explicit(config,rheology_l2,mass_l2,eval_l1,eval_l2,                      &
            q,rho_recipient,dt,source_l1,valid,payload,cap,used)

        !> Pair-wide source configuration.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> Upper-layer settling rheology.
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2

        !> Upper-layer particle settling closure.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2

        !> Physical evaluation state of L1.
        TYPE(physical_state_real), INTENT(IN) :: eval_l1

        !> Physical evaluation state of L2.
        TYPE(physical_state_real), INTENT(IN) :: eval_l2

        !> Current conservative states, owning the withdrawal inventories.
        REAL(wp), INTENT(IN) :: q(n_eqns,2)

        !> Current carrier densities of L1 and L2 [kg/m3].
        REAL(wp), INTENT(IN) :: rho_recipient(2)

        !> Common source interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Signed lower-layer conservative rate, defining the paired transfer.
        REAL(wp), INTENT(OUT) :: source_l1(n_eqns)

        !> Conservative carrier payloads by donor, per unit carrier mass.
        REAL(wp), INTENT(OUT) :: payload(n_eqns,2)

        !> Gross available carrier masses per area, by donor [kg/m2].
        REAL(wp), INTENT(OUT) :: cap(2)

        !> Accepted gross carrier mass rates by donor [kg/m2/s].
        REAL(wp), INTENT(OUT) :: used(2)

        !> Whether the fixed-density transfer was admissible.
        LOGICAL, INTENT(OUT) :: valid

        !> Current solid volume per unit area by class and layer [m].
        REAL(wp) :: solid_volume(n_solid,2)

        !> Current carrier volume per unit area by layer [m].
        REAL(wp) :: carrier_volume(2)

        !> Carrier density in each physical evaluation state [kg/m3].
        REAL(wp) :: rho_c_eval(2)

        !> Frozen recipient carrier density used for volume constraints [kg/m3].
        REAL(wp) :: rho_c_limit(2)

        !> Physical downward solid rates by class before joint limitation [m/s].
        REAL(wp) :: proposed_settling(n_solid)

        !> Physical upward solid rates by class before joint limitation [m/s].
        REAL(wp) :: proposed_elutriation(n_solid)

        !> Accepted downward solid rates by class [m/s].
        REAL(wp) :: limited_settling(n_solid)

        !> Accepted upward solid rates by class [m/s].
        REAL(wp) :: limited_elutriation(n_solid)

        !> Accepted downward carrier volume rate [m/s].
        REAL(wp) :: carrier_down

        !> Accepted upward carrier volume rate [m/s].
        REAL(wp) :: carrier_up

        !> Depth-dependent weight of the upper velocity in settling momentum [-].
        REAL(wp) :: settling_velocity_weight

        !> Horizontal x-component of settling transfer velocity [m/s].
        REAL(wp) :: u_interface

        !> Horizontal y-component of settling transfer velocity [m/s].
        REAL(wp) :: v_interface

        !> Current class solid mass transfer rate magnitude [kg/m2/s].
        REAL(wp) :: solid_mass_rate

        !> Gross solid mass leaving L1 and removing pore-pressure load [kg/m2/s].
        REAL(wp) :: lifted_solid_mass_rate

        !> Solid class index.
        INTEGER :: i_solid

        !> Layer index, 1 for lower and 2 for upper.
        INTEGER :: layer

        !> Validity of a donor carrier payload.
        LOGICAL :: payload_valid

        ! Initialize the signed transfer and donor resource outputs before any rejection.
        source_l1=0.0_wp
        payload=0.0_wp
        cap=0.0_wp
        used=0.0_wp
        valid=.FALSE.

        ! Require a positive finite duration and finite conservative inventories.
        IF (.NOT.ieee_is_finite(dt) .OR. dt<=0.0_wp) RETURN
        IF (.NOT.ALL(ieee_is_finite(q))) RETURN

        ! Use evaluation density for transported carrier mass and current recipient density for
        ! packing. A dry recipient adopts the opposite donor density.
        rho_c_eval=[eval_l1%rho_c,eval_l2%rho_c]
        rho_c_limit=rho_recipient
        IF (q(idx_totMassEqn,1)==0.0_wp) rho_c_limit(1)=rho_c_eval(2)
        IF (q(idx_totMassEqn,2)==0.0_wp) rho_c_limit(2)=rho_c_eval(1)

        ! Reject densities that cannot define finite positive carrier volumes.
        IF (.NOT.ALL(ieee_is_finite([rho_c_eval,rho_c_limit]))) RETURN
        IF (ANY(rho_c_eval<=0.0_wp) .OR. ANY(rho_c_limit<=0.0_wp)) RETURN

        ! Build donor payloads from evaluation states; reject invalid compositions.
        CALL carrier_payload(eval_l1,.TRUE.,payload(:,1),payload_valid)
        IF (.NOT.payload_valid) RETURN
        CALL carrier_payload(eval_l2,.FALSE.,payload(:,2),payload_valid)
        IF (.NOT.payload_valid) RETURN

        ! Use only current conservative inventories to bound withdrawals, not the evaluation
        ! snapshot.
        DO layer=1,2

            ! A donor with invalid constituent masses cannot supply a bounded transfer.
            IF (.NOT.conservative_mass_admissible(q(:,layer))) RETURN
            solid_volume(:,layer)=q(idx_solidEqn_first:idx_solidEqn_last,layer)/rho_s
            carrier_volume(layer)=(q(idx_totMassEqn,layer)-SUM(q(idx_solidEqn_first:idx_solidEqn_last,layer)))/        &
                rho_c_limit(layer)
            cap(layer)=carrier_capacity(q(:,layer),payload(:,layer))
        END DO

        ! Evaluate both directions before allocating their shared gross resources.
        CALL eval_interlayer_settling_explicit(config,rheology_l2,mass_l2,eval_l2,dt,proposed_settling)
        CALL eval_interlayer_elutriation_explicit(config,mass_l2,eval_l1,eval_l2,dt,proposed_elutriation)
        CALL limit_interlayer_mass_transfer(solid_volume(:,1),solid_volume(:,2),carrier_volume(1),                     &
            carrier_volume(2),proposed_settling,proposed_elutriation,                                                  &
            dt,maximum_solid_packing,config,limited_settling,limited_elutriation,carrier_down,carrier_up,valid,        &
                rho_c_eval(1),rho_c_eval(2),                                                                           &
            rho_c_limit(1),rho_c_limit(2),cap)

        ! The fixed-density selection failed. Serialize diagnostics from worker threads and return
        ! without assembling a partial physical source.
        IF (.NOT.valid) THEN
            !$OMP CRITICAL(interlayer_mass_failure)
            WRITE(error_unit,'(A,ES25.16E3)') 'INTERLAYER_PHYSICAL_REJECT dt=',dt
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  solid L1:',solid_volume(:,1)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  solid L2:',solid_volume(:,2)
            WRITE(error_unit,'(A,2(1X,ES25.16E3))') '  carrier volumes:',carrier_volume
            WRITE(error_unit,'(A,2(1X,ES25.16E3))') '  gross carrier mass caps:',cap
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  proposed settling:',proposed_settling
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  proposed elutriation:',proposed_elutriation
            WRITE(error_unit,'(A,4(1X,ES25.16E3))') '  donor/recipient densities:',rho_c_eval,rho_c_limit
            !$OMP END CRITICAL(interlayer_mass_failure)
            RETURN
        END IF

        ! Assemble the single signed transfer; opposite_transfer defines the L2 increment.
        ! Blend the settling transfer velocity toward the upper-layer velocity in the thin-layer
        ! limit.
        settling_velocity_weight=config%settling_velocity_weight+(1.0_wp-config%settling_velocity_weight)*             &
            config%settling_plug_thickness/(MAX(0.0_wp,eval_l2%h)+config%settling_plug_thickness)
        u_interface=eval_l1%u+settling_velocity_weight*(eval_l2%u-eval_l1%u)
        v_interface=eval_l1%v+settling_velocity_weight*(eval_l2%v-eval_l1%v)
        lifted_solid_mass_rate=0.0_wp

        ! For each class, add settling with the interfacial velocity and L2 temperature; subtract
        ! elutriation with the L1 velocity and temperature.
        DO i_solid=1,n_solid
            solid_mass_rate=rho_s(i_solid)*limited_settling(i_solid)
            CALL add_solid_stream(source_l1,solid_mass_rate,u_interface,v_interface,                                   &
                solid_mass_rate*sp_heat_s(i_solid)*eval_l2%T,idx_solidEqn_first+i_solid-1)
            solid_mass_rate=rho_s(i_solid)*limited_elutriation(i_solid)
            CALL add_solid_stream(source_l1,-solid_mass_rate,eval_l1%u,eval_l1%v,                                      &
                -solid_mass_rate*sp_heat_s(i_solid)*eval_l1%T,idx_solidEqn_first+i_solid-1)
            lifted_solid_mass_rate=lifted_solid_mass_rate+solid_mass_rate
        END DO

        ! Convert gross carrier volume rates to mass rates using donor densities and add the signed
        ! carrier payloads to the solid contribution.
        used=rho_c_eval*[carrier_up,carrier_down]
        source_l1=source_l1+used(2)*payload(:,2)-used(1)*payload(:,1)

        ! Only gross mass leaving L1 removes its excess pore-pressure load.
        IF (idx_poreEqn>0) source_l1(idx_poreEqn)=-(lifted_solid_mass_rate+used(1))*eval_l1%exc_pore_pres

        ! A nonfinite assembled rate cannot form a conservative candidate.
        valid=ALL(ieee_is_finite(source_l1))
    END SUBROUTINE eval_interlayer_mass_exchange_explicit

    !> @brief Construct and validate the only candidate representation used by the transaction.
    !> @details A paired transfer must preserve nonnegative constituent inventories and must not
    !> worsen
    !> either recipient's local packing bound. Primitive reconstruction must be consistent with the
    !> accepted conservative state and layer profile. Neither recipient is committed here.
    !> @param[in] q Original conservative pair.
    !> @param[in] qp Original synchronized primitive pair.
    !> @param[in] increment Signed L1 conservative increment over the Lie interval.
    !> @param[out] candidate Conservative candidate, never committed here.
    !> @param[out] primitive Reconstructed primitive candidate when feasible.
    !> @param[out] status Zero for valid inventories and thermodynamics, otherwise 20 or 21.
    !> @param[out] fits Whether both conservative packing constraints are satisfied.
    !> @param[in] beta Local packing bounds of the two entry states.
    SUBROUTINE validate_candidate(q,qp,increment,beta,candidate,primitive,status,fits)

        !> Original conservative pair.
        REAL(wp), INTENT(IN) :: q(n_vars,2)

        !> Original synchronized primitive pair.
        REAL(wp), INTENT(IN) :: qp(n_vars,2)

        !> Signed L1 conservative increment over the Lie interval.
        REAL(wp), INTENT(IN) :: increment(n_eqns)

        !> Local packing bounds of the two entry states.
        REAL(wp), INTENT(IN) :: beta(2)

        !> Conservative candidate, never committed here.
        REAL(wp), INTENT(OUT) :: candidate(n_vars,2)

        !> Reconstructed primitive candidate when feasible.
        REAL(wp), INTENT(OUT) :: primitive(n_vars,2)

        !> Zero for valid inventories and thermodynamics, otherwise 20 or 21.
        INTEGER, INTENT(OUT) :: status

        !> Whether both conservative packing constraints are satisfied.
        LOGICAL, INTENT(OUT) :: fits

        !> Candidate non-worsening carrier-to-solid volume ratio [-].
        REAL(wp) :: candidate_beta

        !> Index of the lower or upper recipient.
        INTEGER :: layer

        !> Validity of packing or primitive reconstruction.
        LOGICAL :: state_valid

        ! Construct both tentative conservative states from one signed L1 increment. Retain all
        ! components outside the physical equation range.
        candidate=q
        candidate(1:n_eqns,1)=q(1:n_eqns,1)+increment
        candidate(1:n_eqns,2)=q(1:n_eqns,2)+opposite_transfer(increment)
        primitive=qp
        fits=.FALSE.
        status=20

        ! Reject nonfinite candidate inventories with conservative failure status 20.
        IF (.NOT.ALL(ieee_is_finite(candidate))) RETURN

        DO layer=1,2

            ! Reject the pair if any recipient has inadmissible constituent masses.
            IF (.NOT.conservative_mass_admissible(candidate(1:n_eqns,layer))) RETURN
        END DO

        ! Packing evaluation and primitive reconstruction failures use status 21.
        status=21
        fits=.TRUE.
        DO layer=1,2

            ! An unchanged recipient already satisfies its own entry-state packing bound.
            IF (ALL(candidate(1:n_eqns,layer)==q(1:n_eqns,layer))) CYCLE
            CALL conservative_packing_bound(candidate(1:n_eqns,layer),maximum_solid_packing,candidate_beta,state_valid)

            ! Reject an undefined thermodynamic packing ratio.
            IF (.NOT.state_valid) RETURN
            fits=fits .AND. candidate_beta>=beta(layer)
        END DO

        ! An inventory-valid candidate may still fail the non-worsening packing test.
        status=0

        ! Return packing failure separately from an invalid thermodynamic state.
        IF (.NOT.fits) RETURN

        status=21
        DO layer=1,2

            ! Reuse synchronized primitives of an unchanged recipient.
            IF (.NOT.ANY(candidate(:,layer)/=q(:,layer))) CYCLE

            ! Reconstruct only packing-feasible changed states using the configured layer profile.
            CALL conservative_to_primitive(candidate(:,layer),primitive(:,layer),accepted=state_valid,                 &
                profile=layer_profiles(layer)%table)

            ! Reject failed reconstruction before either recipient is published.
            IF (.NOT.state_valid) RETURN
        END DO

        status=0
    END SUBROUTINE validate_candidate

    !> @brief Insert an interior root without dividing by a denominator outside the search interval.
    !> @details Only roots strictly inside the unit carrier-correction interval are relevant; its
    !> endpoints
    !> are already included by the caller.
    !> @param[in] numerator Root numerator.
    !> @param[in] denominator Root denominator.
    !> @param[in,out] points Carrier-interval breakpoints.
    !> @param[in,out] n Number of stored breakpoints.
    PURE SUBROUTINE append_root(numerator,denominator,points,n)

        !> Root numerator.
        REAL(wp), INTENT(IN) :: numerator

        !> Root denominator.
        REAL(wp), INTENT(IN) :: denominator

        !> Carrier-interval breakpoints.
        REAL(wp), INTENT(INOUT) :: points(6)

        !> Number of stored breakpoints.
        INTEGER, INTENT(INOUT) :: n

        ! A zero denominator has no finite root; a zero numerator is the existing endpoint.
        IF (denominator==0.0_wp .OR. numerator==0.0_wp) RETURN

        ! Opposite signs imply a negative root outside the search interval.
        IF (SIGN(1.0_wp,numerator)/=SIGN(1.0_wp,denominator)) RETURN

        ! A ratio at or above one is outside the interior interval.
        IF (ABS(numerator)>=ABS(denominator)) RETURN

        ! Store only strictly interior roots, avoiding unnecessary or unsafe division.
        n=n+1
        points(n)=numerator/denominator
    END SUBROUTINE append_root

    !> @brief Insert all linear or quadratic packing roots inside the unit interval.
    !> @details Along an affine carrier-only transfer, the conservative packing residual is
    !> quadratic for a
    !> gas carrier and linear for a constant-density liquid. Real interior roots delimit regions of
    !> constant residual sign.
    !> @param[in] coeff Constant, linear and quadratic coefficients.
    !> @param[in,out] points Carrier-interval breakpoints.
    !> @param[in,out] n Number of stored breakpoints.
    PURE SUBROUTINE packing_roots(coeff,points,n)

        !> Constant, linear and quadratic coefficients.
        REAL(wp), INTENT(IN) :: coeff(3)

        !> Carrier-interval breakpoints.
        REAL(wp), INTENT(INOUT) :: points(6)

        !> Number of stored breakpoints.
        INTEGER, INTENT(INOUT) :: n

        !> Maximum absolute polynomial coefficient used for normalization.
        REAL(wp) :: coefficient_norm

        !> Normalized constant, linear and quadratic coefficients.
        REAL(wp) :: normalized_coeff(3)

        !> Quadratic discriminant of the normalized polynomial.
        REAL(wp) :: discriminant

        !> Cancellation-resistant numerator for recovering the two roots.
        REAL(wp) :: stable_root_numerator

        ! Normalize before forming products to control arithmetic magnitudes.
        coefficient_norm=MAXVAL(ABS(coeff))

        ! A zero polynomial has no isolated boundary; nonfinite coefficients cannot define roots.
        IF (coefficient_norm<=0.0_wp .OR. .NOT.ieee_is_finite(coefficient_norm)) RETURN
        normalized_coeff=coeff/coefficient_norm

        ! A vanishing quadratic term reduces the equation to a linear root search.
        IF (normalized_coeff(3)==0.0_wp) THEN
            CALL append_root(-normalized_coeff(1),normalized_coeff(2),points,n)
            RETURN
        END IF

        discriminant=normalized_coeff(2)*normalized_coeff(2)-4.0_wp*normalized_coeff(3)*normalized_coeff(1)

        ! A negative discriminant yields no real interval boundary.
        IF (discriminant<0.0_wp) RETURN

        ! Choose the stable quadratic numerator to avoid subtracting nearly equal terms.
        stable_root_numerator=-0.5_wp*(normalized_coeff(2)+SIGN(SQRT(discriminant),normalized_coeff(2)))

        ! Use the repeated-root expression when the stable numerator vanishes; otherwise recover the
        ! second root from the product of roots.
        IF (stable_root_numerator==0.0_wp) THEN
            CALL append_root(-normalized_coeff(2),2.0_wp*normalized_coeff(3),points,n)
        ELSE
            CALL append_root(stable_root_numerator,normalized_coeff(3),points,n)
            CALL append_root(normalized_coeff(1),stable_root_numerator,points,n)
        END IF
    END SUBROUTINE packing_roots

    !> @brief Find the first admissible carrier correction along one donor direction.
    !> @details At fixed solid transfer, additional carrier changes recipient composition and
    !> sensible heat,
    !> hence the thermodynamic packing residual. Real polynomial roots partition its unit interval
    !> into constant-sign regions. The selection uses the common conservative and primitive-state
    !> admissibility contract.
    !> @param[in] q Original conservative pair.
    !> @param[in] qp Original primitive pair.
    !> @param[in] base Signed L1 increment after solid/co-lift limitation.
    !> @param[in] delta Maximum additional signed L1 carrier increment.
    !> @param[out] candidate Accepted conservative pair when found.
    !> @param[out] primitive Accepted primitive pair when found.
    !> @param[out] found Whether an admissible carrier correction exists.
    !> @param[in] beta Local packing bounds of both recipients.
    SUBROUTINE find_carrier_interval(q,qp,base,delta,beta,candidate,primitive,found)

        !> Original conservative pair.
        REAL(wp), INTENT(IN) :: q(n_vars,2)

        !> Original primitive pair.
        REAL(wp), INTENT(IN) :: qp(n_vars,2)

        !> Signed L1 increment after solid/co-lift limitation.
        REAL(wp), INTENT(IN) :: base(n_eqns)

        !> Maximum additional signed L1 carrier increment.
        REAL(wp), INTENT(IN) :: delta(n_eqns)

        !> Local packing bounds of both recipients.
        REAL(wp), INTENT(IN) :: beta(2)

        !> Accepted conservative pair when found.
        REAL(wp), INTENT(OUT) :: candidate(n_vars,2)

        !> Accepted primitive pair when found.
        REAL(wp), INTENT(OUT) :: primitive(n_vars,2)

        !> Whether an admissible carrier correction exists.
        LOGICAL, INTENT(OUT) :: found

        !> Carrier correction fractions delimiting candidate packing intervals [-].
        REAL(wp) :: breakpoints(6)

        !> Constant, linear and quadratic packing residual coefficients.
        REAL(wp) :: packing_coeff(3)

        !> Breakpoint temporarily held during insertion sort [-].
        REAL(wp) :: sort_value

        !> Lower search fraction, rejected or not yet accepted [-].
        REAL(wp) :: lower_fraction

        !> Upper search fraction, holding an accepted trial during bisection [-].
        REAL(wp) :: upper_fraction

        !> Midpoint fraction of the current bisection bracket [-].
        REAL(wp) :: mid_fraction

        !> Temporary conservative pair used for the midpoint test.
        REAL(wp) :: trial_q(n_vars,2)

        !> Temporary primitive pair associated with the midpoint test.
        REAL(wp) :: trial_qp(n_vars,2)

        !> Number of stored interval breakpoints.
        INTEGER :: n_points

        !> Current breakpoint index.
        INTEGER :: i_point

        !> Insertion-sort index of the preceding breakpoint.
        INTEGER :: sort_index

        !> Bisection iteration index.
        INTEGER :: iteration

        !> Candidate validation status code.
        INTEGER :: status

        !> True if both candidate packing bounds are satisfied.
        LOGICAL :: fits

        ! No correction is available if this donor direction has a zero increment.
        found=.FALSE.
        IF (.NOT.ANY(delta/=0.0_wp)) RETURN

        ! Include both endpoints and the real packing roots of each recipient; these partition the
        ! carrier-only path into constant-sign regions.
        breakpoints(1:2)=[0.0_wp,1.0_wp]
        n_points=2
        CALL conservative_packing_polynomial(q(1:n_eqns,1)+base,delta,beta(1),packing_coeff)
        CALL packing_roots(packing_coeff,breakpoints,n_points)
        CALL conservative_packing_polynomial(q(1:n_eqns,2)+opposite_transfer(base),opposite_transfer(delta),           &
            beta(2),packing_coeff)
        CALL packing_roots(packing_coeff,breakpoints,n_points)

        ! At most four interior roots, plus the two endpoints.
        DO i_point=2,n_points
            sort_value=breakpoints(i_point)
            sort_index=i_point-1
            DO WHILE (sort_index>=1)

                ! The insertion position is reached when the preceding point is no larger.
                IF (breakpoints(sort_index)<=sort_value) EXIT
                breakpoints(sort_index+1)=breakpoints(sort_index)
                sort_index=sort_index-1
            END DO
            breakpoints(sort_index+1)=sort_value
        END DO

        ! Search from the smallest correction fraction to retain the physical transfer as closely as
        ! possible.
        DO i_point=1,n_points
            CALL validate_candidate(q,qp,base+breakpoints(i_point)*delta,beta,candidate,primitive,status,fits)

            ! An admissible endpoint is the first accepted correction in the ordered search.
            IF (status==0 .AND. fits) THEN
                found=.TRUE.
                RETURN
            END IF

            ! There is no interval after the final endpoint.
            IF (i_point==n_points) EXIT

            lower_fraction=breakpoints(i_point)
            upper_fraction=0.5_wp*(lower_fraction+breakpoints(i_point+1))

            ! Repeated or numerically indistinguishable points enclose no searchable interval.
            IF (upper_fraction<=lower_fraction) CYCLE
            CALL validate_candidate(q,qp,base+upper_fraction*delta,beta,candidate,primitive,status,fits)

            ! A rejected midpoint does not supply an admissible bracket for this interval.
            IF (status/=0 .OR. .NOT.fits) CYCLE

            ! An accepted midpoint supplies the upper bracket and its paired states.
            found=.TRUE.

            ! Bisect toward the first admissible correction using the established iteration limit.
            DO iteration=1,56
                mid_fraction=0.5_wp*(lower_fraction+upper_fraction)

                ! Stop when working precision cannot distinguish a new midpoint from an endpoint.
                IF (mid_fraction==lower_fraction .OR. mid_fraction==upper_fraction) EXIT
                CALL validate_candidate(q,qp,base+mid_fraction*delta,beta,trial_q,trial_qp,status,fits)

                ! Move the accepted endpoint down on success; otherwise raise the rejected endpoint.
                IF (status==0 .AND. fits) THEN
                    upper_fraction=mid_fraction
                    candidate=trial_q
                    primitive=trial_qp
                ELSE
                    lower_fraction=mid_fraction
                END IF
            END DO

            ! Return the retained admissible pair after refining the first bracket.
            RETURN
        END DO
    END SUBROUTINE find_carrier_interval

    !> @brief Select one admissible paired transfer without a carrier sampling grid.
    !> @details An admissible thermodynamic transfer should retain the physical rates when possible.
    !> Additional carrier can restore packing without changing solid rates. If neither donor
    !> direction yields an admissible correction, the established common dyadic source reduction is
    !> used; zero transfer is the final fallback.
    !> @param[in] q Original conservative pair.
    !> @param[in] qp Original primitive pair.
    !> @param[in] rate Fixed-density limited signed L1 rate.
    !> @param[in] payload Conservative carrier payload by donor.
    !> @param[in] cap Gross donor carrier mass caps per area.
    !> @param[in] used Gross carrier mass rates by donor.
    !> @param[in] dt Common source interval.
    !> @param[out] candidate Accepted conservative pair.
    !> @param[out] primitive Accepted primitive pair.
    !> @param[out] status Zero on success, otherwise conservative or thermodynamic rejection.
    !> @param[in] beta Local packing bounds of the original conservative pair.
    SUBROUTINE select_transfer(q,qp,rate,payload,cap,used,dt,beta,candidate,primitive,status)

        !> Original conservative pair.
        REAL(wp), INTENT(IN) :: q(n_vars,2)

        !> Original primitive pair.
        REAL(wp), INTENT(IN) :: qp(n_vars,2)

        !> Fixed-density limited signed L1 rate.
        REAL(wp), INTENT(IN) :: rate(n_eqns)

        !> Conservative carrier payload by donor.
        REAL(wp), INTENT(IN) :: payload(n_eqns,2)

        !> Gross donor carrier mass caps per area.
        REAL(wp), INTENT(IN) :: cap(2)

        !> Gross carrier mass rates by donor.
        REAL(wp), INTENT(IN) :: used(2)

        !> Common source interval.
        REAL(wp), INTENT(IN) :: dt

        !> Local packing bounds of the original conservative pair.
        REAL(wp), INTENT(IN) :: beta(2)

        !> Accepted conservative pair.
        REAL(wp), INTENT(OUT) :: candidate(n_vars,2)

        !> Accepted primitive pair.
        REAL(wp), INTENT(OUT) :: primitive(n_vars,2)

        !> Zero on success, otherwise conservative or thermodynamic rejection.
        INTEGER, INTENT(OUT) :: status

        !> Signed L1 increment from the scaled physical transfer.
        REAL(wp) :: base_increment(n_eqns)

        !> Maximum additional signed L1 carrier increment for the donor.
        REAL(wp) :: carrier_increment(n_eqns)

        !> Common factor applied to the physical transfer rate [-].
        REAL(wp) :: source_scale

        !> Conservative mass-limited source duration [s].
        REAL(wp) :: admissible_step

        !> Additional available gross carrier mass per area [kg/m2].
        REAL(wp) :: remaining_carrier_mass

        !> Common source factor reserved for arithmetic headroom [-].
        REAL(wp) :: roundoff_scale

        !> Index of the dyadic source-scale trial.
        INTEGER :: attempt

        !> Carrier donor layer index, 2 tested before 1.
        INTEGER :: donor

        !> True when both candidate packing bounds are satisfied.
        LOGICAL :: fits

        !> Validity of the mass-duration test or carrier interval search.
        LOGICAL :: ok

        ! The entry state has already passed conservative inventory and thermodynamic checks.
        IF (ALL(rate==0.0_wp)) THEN
            candidate=q
            primitive=qp
            status=0
            RETURN
        END IF

        ! Try the full physical source first; halve the common factor only after both correction
        ! directions fail, using the established 13-trial policy.
        roundoff_scale=1.0_wp
        DO attempt=1,13
            source_scale=roundoff_scale*2.0_wp**(1-attempt)
            base_increment=dt*(source_scale*rate)
            CALL validate_candidate(q,qp,base_increment,beta,candidate,primitive,status,fits)

            IF (status==20 .AND. attempt==1) THEN
                ! Only a roundoff-size conservative over-withdrawal may be repaired.
                admissible_step=dt
                CALL conservative_mass_timestep(q(1:n_eqns,1),-rate,admissible_step,ok)

                ! Reject a failed donor mass-duration bound rather than masking an invalid
                ! inventory.
                IF (.NOT.ok) RETURN
                CALL conservative_mass_timestep(q(1:n_eqns,2),-opposite_transfer(rate),admissible_step,ok)

                ! Both donor mass bounds must be valid before retrying.
                IF (.NOT.ok) RETURN

                ! A material withdrawal error is not repaired by the roundoff-only retry.
                IF (dt-admissible_step>16.0_wp*SPACING(dt)) RETURN

                ! Use the admissible duration ratio and reserve relative arithmetic headroom.
                roundoff_scale=MIN(admissible_step/dt,1.0_wp-64.0_wp*EPSILON(1.0_wp))
                source_scale=roundoff_scale
                base_increment=dt*(source_scale*rate)
                CALL validate_candidate(q,qp,base_increment,beta,candidate,primitive,status,fits)
            END IF

            ! An invalid conservative or thermodynamic state is a transaction failure, not merely a
            ! packing deficit.
            IF (status/=0) RETURN

            ! The scaled physical transfer already satisfies both packing constraints.
            IF (fits) RETURN

            ! Downward correction is preferred as in the original algorithm.
            DO donor=2,1,-1

                ! Protect gross carrier inventory spent by the scaled source; only remaining donor
                ! mass can correct packing.
                remaining_carrier_mass=MAX(0.0_wp,cap(donor)-dt*source_scale*used(donor))
                remaining_carrier_mass=remaining_carrier_mass*(1.0_wp-64.0_wp*EPSILON(1.0_wp))

                ! Assign the carrier increment sign from the donor: upward removes L1 mass, downward
                ! adds L1 mass.
                carrier_increment=REAL(2*donor-3,wp)*remaining_carrier_mass*payload(:,donor)
                CALL find_carrier_interval(q,qp,base_increment,carrier_increment,beta,candidate,primitive,ok)

                ! Accept the first carrier correction with a valid paired candidate.
                IF (ok) THEN
                    status=0
                    RETURN
                END IF
            END DO
        END DO

        ! If no nonzero transfer is found, validate the unchanged pair against its entry bounds.
        CALL validate_candidate(q,qp,0.0_wp*rate,beta,candidate,primitive,status,fits)
        IF (status==0 .AND. .NOT.fits) status=21
    END SUBROUTINE select_transfer

    !> @brief Apply one atomic paired Lie source group.
    !> @details The paired Lie mass source conserves transferred constituent mass, horizontal
    !> momentum and
    !> sensible heat through opposite signed increments. Excess pore pressure is confined to L1.
    !> Evaluation time level follows the Lie group policy, whereas inventories and packing
    !> constraints belong to current recipients. Both conservative and synchronized primitive states
    !> must be admissible before either is published. Rejection leaves both recipients unchanged.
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

        !> Pair-wide mass exchange configuration.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> Upper-layer settling rheology.
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2

        !> Upper-layer settling closure.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2

        !> Pre-spatial primitives of both layers.
        REAL(wp), INTENT(IN) :: pre_spatial_qp(n_vars,2)

        !> Common source interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Evaluate physical laws on the pre-spatial snapshot if true.
        LOGICAL, INTENT(IN) :: group_zero

        !> Current conservative pair, unchanged on failure.
        REAL(wp), INTENT(INOUT) :: q(n_vars,2)

        !> Current primitive pair, unchanged on failure.
        REAL(wp), INTENT(INOUT) :: qp(n_vars,2)

        !> Two reusable physical workspaces owned by the caller.
        TYPE(physical_state_real), INTENT(INOUT) :: physical(2)

        !> Zero on success; 18-21 identify rejected transactions.
        INTEGER, INTENT(OUT) :: status

        !> Current recipient carrier density by layer [kg/m3].
        REAL(wp) :: rho_c_recipient(2)

        !> Entry-state non-worsening carrier-to-solid volume ratio by layer [-].
        REAL(wp) :: beta(2)

        !> Signed L1 conservative source before final thermodynamic correction.
        REAL(wp) :: source_l1(n_eqns)

        !> Conservative transport quantities per unit carrier mass by donor.
        REAL(wp) :: payload(n_eqns,2)

        !> Gross donor carrier mass inventories per area [kg/m2].
        REAL(wp) :: carrier_mass_caps(2)

        !> Gross carrier mass rates selected by the evaluator [kg/m2/s].
        REAL(wp) :: carrier_mass_rates(2)

        !> Solid volume per unit mixture mass [m3/kg].
        REAL(wp) :: solid_specific_volume

        !> Carrier volume per unit mixture mass [m3/kg].
        REAL(wp) :: carrier_specific_volume

        !> Current mixture mass per unit horizontal area [kg/m2].
        REAL(wp) :: rho_h

        !> Staged conservative pair, not published until validation succeeds.
        REAL(wp) :: candidate(n_vars,2)

        !> Staged primitive pair synchronized with the conservative candidate.
        REAL(wp) :: primitive(n_vars,2)

        !> Index of the lower or upper layer.
        INTEGER :: layer

        !> Validity returned by the state or physical source evaluator.
        LOGICAL :: ok

        ! Reject nonfinite or constituent-inadmissible current conservative states before
        ! evaluation.
        status=20
        IF (.NOT.ALL(ieee_is_finite(q))) RETURN
        DO layer=1,2
            IF (.NOT.conservative_mass_admissible(q(1:n_eqns,layer))) RETURN
        END DO

        ! Construct evaluation states from the correct Lie time level: pre-spatial primitives for
        ! group zero, current primitives otherwise.
        status=18
        DO layer=1,2
            IF (group_zero) THEN
                CALL build_physical_state_from_qp(pre_spatial_qp(:,layer),physical(layer),accepted=ok)
            ELSE
                CALL build_physical_state_from_qp(qp(:,layer),physical(layer),accepted=ok)
            END IF

            ! Failed physical reconstruction prevents evaluation of the paired source.
            IF (.NOT.ok) RETURN
            rho_c_recipient(layer)=physical(layer)%rho_c

            ! Recover current phase specific volumes directly from conservative inventories,
            ! independently of the evaluation snapshot.
            CALL conservative_phase_volumes(q(1:n_eqns,layer),solid_specific_volume,carrier_specific_volume,ok)

            ! Reject an undefined current thermodynamic state.
            IF (.NOT.ok) RETURN

            ! Use current carrier mass fraction divided by carrier specific volume for density.
            ! Retain the evaluation-state fallback if the current carrier volume is zero.
            rho_h=q(idx_totMassEqn,layer)
            IF (carrier_specific_volume>0.0_wp) rho_c_recipient(layer)=                                                &
                ((rho_h-SUM(q(idx_solidEqn_first:idx_solidEqn_last,layer)))/rho_h)/carrier_specific_volume

            ! Preserve the physical packing limit or the existing ratio for an overpacked state.
            beta(layer)=volume_packing_bound(solid_specific_volume,carrier_specific_volume,maximum_solid_packing)
        END DO

        ! Evaluate the physical proposal and search the actual thermodynamic candidate, retaining
        ! failure status if the proposal is invalid.
        status=19
        CALL eval_interlayer_mass_exchange_explicit(config,rheology_l2,mass_l2,physical(1),physical(2),                &
            q(1:n_eqns,:),rho_c_recipient,dt,source_l1,ok,payload,carrier_mass_caps,carrier_mass_rates)
        IF (ok) CALL select_transfer(q,qp,source_l1,payload,carrier_mass_caps,carrier_mass_rates,dt,beta,candidate,    &
            primitive,status)

        ! On rejection, serialize diagnostics and leave both original recipient states unchanged.
        IF (status/=0) THEN
            !$OMP CRITICAL(interlayer_mass_failure)
            WRITE(error_unit,'(A,I0,A,ES25.16E3)') 'INTERLAYER_REJECT status=',status,' dt=',dt
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  before L1:',q(:,1)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  before L2:',q(:,2)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  primitive L1:',qp(:,1)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  primitive L2:',qp(:,2)
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  rate L1:',source_l1
            WRITE(error_unit,'(A,*(1X,ES25.16E3))') '  rate L2:',opposite_transfer(source_l1)
            WRITE(error_unit,'(A,4(1X,ES25.16E3))') '  carrier cap/used:',carrier_mass_caps,carrier_mass_rates
            !$OMP END CRITICAL(interlayer_mass_failure)
            RETURN
        END IF

        ! Commit both validated conservative and primitive recipients together.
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
    !> @param[out] source_l1 Zeroed signed conservative transfer rate before failure.
    !> @param[out] valid False because this source method is unsupported.
    SUBROUTINE eval_interlayer_mass_exchange_semi_implicit(config,rheology_l2,mass_l2,eval_l1,eval_l2,                 &
        q,rho_recipient,dt,source_l1,valid)

        !> Pair-wide solid transfer and carrier co-lift closure.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> L2 rheology configuration used by interlayer settling.
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2

        !> L2 particle drag and carrier configuration.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2

        !> Lower-layer physical snapshot for law evaluation.
        TYPE(physical_state_real), INTENT(IN) :: eval_l1

        !> Upper-layer physical snapshot for law evaluation.
        TYPE(physical_state_real), INTENT(IN) :: eval_l2

        !> Current conservative pair.
        REAL(wp), INTENT(IN) :: q(n_eqns,2)

        !> Current recipient carrier densities.
        REAL(wp), INTENT(IN) :: rho_recipient(2)

        !> Proposed paired-source duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Zeroed signed conservative transfer rate before failure.
        REAL(wp), INTENT(OUT) :: source_l1(n_eqns)

        !> False because this source method is unsupported.
        LOGICAL, INTENT(OUT) :: valid

        ! Reject unavailable methods without returning an active physical source.
        source_l1=0.0_wp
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
    !> @param[out] source_l1 Zeroed signed conservative transfer rate before failure.
    !> @param[out] valid False because this source method is unsupported.
    SUBROUTINE eval_interlayer_mass_exchange_implicit(config,rheology_l2,mass_l2,eval_l1,eval_l2,q,rho_recipient,dt,   &
        source_l1,valid)

        !> Pair-wide solid transfer and carrier co-lift closure.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> L2 rheology configuration used by interlayer settling.
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2

        !> L2 particle drag and carrier configuration.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2

        !> Lower-layer physical snapshot for law evaluation.
        TYPE(physical_state_complex), INTENT(IN) :: eval_l1

        !> Upper-layer physical snapshot for law evaluation.
        TYPE(physical_state_complex), INTENT(IN) :: eval_l2

        !> Current conservative pair.
        COMPLEX(wp), INTENT(IN) :: q(n_eqns,2)

        !> Current recipient carrier densities.
        COMPLEX(wp), INTENT(IN) :: rho_recipient(2)

        !> Proposed paired-source duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Zeroed signed conservative transfer rate before failure.
        REAL(wp), INTENT(OUT) :: source_l1(n_eqns)

        !> False because this source method is unsupported.
        LOGICAL, INTENT(OUT) :: valid

        ! Reject unavailable methods without returning an active physical source.
        source_l1=0.0_wp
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
    !> @param[out] source_l1 Zeroed signed conservative transfer rate before failure.
    !> @param[out] valid False because this source method is unsupported.
    SUBROUTINE solve_interlayer_mass_exchange_analytic(config,rheology_l2,mass_l2,eval_l1,eval_l2,q,rho_recipient,dt,  &
        source_l1,valid)

        !> Pair-wide solid transfer and carrier co-lift closure.
        TYPE(interlayer_mass_exchange_config_type), INTENT(IN) :: config

        !> L2 rheology configuration used by interlayer settling.
        TYPE(rheology_config_type), INTENT(IN) :: rheology_l2

        !> L2 particle drag and carrier configuration.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_l2

        !> Lower-layer physical snapshot for law evaluation.
        TYPE(physical_state_real), INTENT(IN) :: eval_l1

        !> Upper-layer physical snapshot for law evaluation.
        TYPE(physical_state_real), INTENT(IN) :: eval_l2

        !> Current conservative pair.
        REAL(wp), INTENT(IN) :: q(n_eqns,2)

        !> Current recipient carrier densities.
        REAL(wp), INTENT(IN) :: rho_recipient(2)

        !> Proposed paired-source duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Zeroed signed conservative transfer rate before failure.
        REAL(wp), INTENT(OUT) :: source_l1(n_eqns)

        !> False because this source method is unsupported.
        LOGICAL, INTENT(OUT) :: valid

        ! Reject unavailable methods without returning an active physical source.
        source_l1=0.0_wp
        valid=.FALSE.
        CALL fatal_error('interlayer_mass_exchange: unsupported analytic physical treatment')
    END SUBROUTINE solve_interlayer_mass_exchange_analytic

END MODULE interlayer_mass_exchange_2d
