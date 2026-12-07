!> @file mass_exchange_2d.f90
!> @brief Cell-local mass-exchange coordination and shared inventory constraints.
!> @details Combines explicit process records in a fixed order, respecting terrain
!> and atmosphere exposure, finite carrier resources and solid packing.
!> Conservative rates and substrate rates are kept consistent by scaling
!> whole processes, rather than clipping individual conservative components.

!> @brief mass exchange 2d: physical mass-exchange components and rate evaluation.
!> @details Explicit physics is evaluated locally; unsupported treatment entry points
!> fail explicitly. The coordinator alone enforces shared carrier inventories.
MODULE mass_exchange_2d
    USE parameters_2d, ONLY : idx_totMassEqn, idx_uEqn, idx_vEqn, idx_engyEqn
    USE parameters_2d, ONLY : wp, n_vars, n_eqns, n_solid, n_add_gas,                                                  &
                    idx_stochEqn, idx_poreEqn,                                                                         &
                    idx_solidEqn_first, idx_solidEqn_last,                                                             &
                    idx_addGasEqn_first, idx_addGasEqn_last, gas_flag, liquid_flag,                                    &
                    mass_exchange_rates_type,                                &
                    reset_mass_exchange_rates
    USE diagnostics_2d, ONLY : fatal_error
    USE source_catalog_2d, ONLY : SOURCE_ID_EXCHANGE_EROSION, SOURCE_ID_EXCHANGE_DEPOSITION,                           &
        SOURCE_ID_EXCHANGE_CARRIER_LIQUID_LOSS, SOURCE_ID_EXCHANGE_ENTRAINMENT,                                        &
        SOURCE_ID_EXCHANGE_VAPORIZATION, SOURCE_ID_EXCHANGE_LAVA_DEPOSITION
    USE solid_transport_parameters_2d, ONLY : maximum_solid_packing
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_erosion_2d, ONLY : eval_mass_exchange_erosion_explicit
    USE mass_exchange_deposition_2d, ONLY : eval_mass_exchange_deposition_explicit
    USE mass_exchange_carrier_liquid_loss_2d, ONLY : eval_mass_exchange_carrier_liquid_loss_explicit
    USE mass_exchange_entrainment_2d, ONLY : eval_mass_exchange_entrainment_explicit
    USE mass_exchange_vaporization_2d, ONLY : eval_mass_exchange_vaporization_explicit
    USE mass_exchange_lava_deposition_2d, ONLY : eval_mass_exchange_lava_deposition_explicit

    IMPLICIT NONE
    PRIVATE

    PUBLIC :: eval_mass_exchange_explicit, eval_mass_exchange_semi_implicit
    PUBLIC :: eval_mass_exchange_implicit, solve_mass_exchange_analytic
    PUBLIC :: mass_exchange_scratch_type

    !> @brief Reusable cell-local mass-exchange accumulators, owned by the invoking worker.
    TYPE :: mass_exchange_scratch_type
        !> Reusable proposal for the current exchange process.
        TYPE(mass_exchange_rates_type) :: process_rates

        !> Deposition proposal retained for shared limitation and steam generation.
        TYPE(mass_exchange_rates_type) :: deposition_rates

        !> Prescribed liquid-loss proposal retained for shared carrier limitation.
        TYPE(mass_exchange_rates_type) :: liquid_loss_rates
    END TYPE mass_exchange_scratch_type

CONTAINS

        !> @brief Assemble explicit cell-local exchange rates with shared inventory limiters.
        !> @details External mass exchange couples the mobile layer to substrate and atmosphere through
        !> process-specific mass, momentum, sensible heat and volume rates. Gross carrier withdrawals may
        !> not spend concurrent positive sources. Solid packing may not worsen beyond the greater of the
        !> physical packing limit and the entry concentration. Steam generation depends on accepted basal
        !> deposition. A common process factor preserves the physical ratios between mobile and substrate
        !> contributions; geometric exposure and layer eligibility determine the permitted contacts.
        !> @param[in] config Layer rheology closure.
        !> @param[in] mass_config Layer combined mass-exchange closure.
        !> @param[in] physical_state Local frozen physical state.
        !> @param[in] B_zone Substrate zone selecting eligible processes.
        !> @param[in] erodible Available erodible solid thickness by class.
        !> @param[in] dt Positive source integration interval [s].
        !> @param[in,out] total_rates Aggregated substrate and carrier exchange rates.
        !> @param[out] eqns_term Conservative source vector [equations/s].
        !> @param[in] transport_stochastic Selected layer stochastic transport.
        !> @param[in] pore_enabled Selected layer pore pressure.
        !> @param[in] terrain_exposed True when this layer contacts the substrate.
        !> @param[in] atmosphere_exposed True when this layer contacts the atmosphere.
        !> @param[in] static_deposition_allowed True only for L1; independent of geometric contact.
    !> @param[in] source_mask Bitmask of active mass-exchange processes.
    !> @param[in,out] scratch Reusable local exchange workspace.
    SUBROUTINE eval_mass_exchange_explicit(config,mass_config,physical_state,B_zone,erodible,dt,source_mask,           &
            total_rates,eqns_term,                                                                                     &
            scratch,transport_stochastic,pore_enabled,terrain_exposed,atmosphere_exposed,static_deposition_allowed)

            !> Layer rheology closure.
            TYPE(rheology_config_type), INTENT(IN) :: config

            !> Layer combined mass-exchange closure.
            TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config

            !> Local frozen physical state.
            TYPE(physical_state_real), INTENT(IN) :: physical_state

            !> Available erodible solid thickness by class.
            REAL(wp), INTENT(IN) :: erodible(n_solid)

            !> Positive source integration interval [s].
            REAL(wp), INTENT(IN) :: dt

            !> Substrate zone selecting eligible processes.
            INTEGER, INTENT(IN) :: B_zone

            !> Bitmask of active mass-exchange processes.
            INTEGER, INTENT(IN) :: source_mask

            !> Selected layer stochastic transport.
            LOGICAL, INTENT(IN) :: transport_stochastic

            !> Selected layer pore pressure.
            LOGICAL, INTENT(IN) :: pore_enabled

            !> True when this layer contacts the substrate.
            LOGICAL, INTENT(IN) :: terrain_exposed

            !> True when this layer contacts the atmosphere.
            LOGICAL, INTENT(IN) :: atmosphere_exposed

            !> True only for L1; independent of geometric contact.
            LOGICAL, INTENT(IN) :: static_deposition_allowed

            !> Aggregated substrate and carrier exchange rates.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: total_rates

            !> Conservative source vector [equations/s].
            REAL(wp), INTENT(OUT) :: eqns_term(n_eqns)

            !> Reusable local exchange workspace.
            TYPE(mass_exchange_scratch_type), TARGET, INTENT(INOUT), OPTIONAL :: scratch

            !> Fallback cell-local workspace when no reusable worker scratch is supplied.
            TYPE(mass_exchange_scratch_type), TARGET :: local_scratch

            !> Pointer to the selected cell-local or caller-owned workspace.
            TYPE(mass_exchange_scratch_type), POINTER :: work

            !> Total mobile solid volume fraction at the evaluation state [-].
            REAL(wp) :: total_solid_fraction

            !> Non-worsening upper bound on the mobile solid volume fraction [-].
            REAL(wp) :: packing_limit

            !> Gross available carrier volume divided by the source duration [m/s].
            REAL(wp) :: available_carrier_rate

            !> Common scaling factor for deposition and prescribed liquid loss [-].
            REAL(wp) :: withdrawal_factor

            !> Proposed companion carrier deposition volume flux [m/s].
            REAL(wp) :: carrier_deposition_rate

            !> Proposed prescribed liquid withdrawal volume flux [m/s].
            REAL(wp) :: liquid_withdrawal_rate

            !> Signed deposition and liquid-loss carrier volume fluxes [m/s].
            REAL(wp) :: carrier_withdrawals(2)

            !> Accepted total solid erosion influx [m/s].
            REAL(wp) :: solid_erosion_rate

            !> Accepted companion carrier erosion influx [m/s].
            REAL(wp) :: carrier_erosion_rate

            !> Proposed total solid deposition flux [m/s].
            REAL(wp) :: solid_deposition_rate

            !> Withdrawal factor allowed by the final packing bound [-].
            REAL(wp) :: packing_factor

            !> Erosion factor allowed by the packing bound [-].
            REAL(wp) :: erosion_factor

            !> True when erosion is selected and terrain is exposed.
            LOGICAL :: do_erosion

            !> True when static basal deposition is selected and permitted.
            LOGICAL :: do_deposition

            !> True when prescribed liquid loss is selected at terrain contact.
            LOGICAL :: do_liquid_loss

            !> True when ambient entrainment is selected at atmospheric contact.
            LOGICAL :: do_entrainment

            !> True when steam generation is selected at eligible substrate contact.
            LOGICAL :: do_vaporization

            !> True when lava immobilization is selected at terrain contact.
            LOGICAL :: do_lava

            ! Prefer the caller-owned reusable workspace when present; otherwise use cell-local storage.
            work=>local_scratch
            IF (PRESENT(scratch)) work=>scratch
            ASSOCIATE(process_rates=>work%process_rates, deposition_rates=>work%deposition_rates,                      &
                liquid_loss_rates=>work%liquid_loss_rates)
            ! Contact eligibility applies only to external exchanges.
            ! Geometric terrain contact alone does not authorize static
            ! deposition: only L1 can deposit into the substrate. L2 settling
            ! must first transfer material to L1, even when L1 starts dry.
            do_erosion=terrain_exposed .AND. BTEST(source_mask,SOURCE_ID_EXCHANGE_EROSION-1)
            do_deposition=terrain_exposed .AND. static_deposition_allowed .AND.                                        &
                BTEST(source_mask,SOURCE_ID_EXCHANGE_DEPOSITION-1)
            do_liquid_loss=terrain_exposed .AND. BTEST(source_mask,SOURCE_ID_EXCHANGE_CARRIER_LIQUID_LOSS-1)
            do_entrainment=atmosphere_exposed .AND. BTEST(source_mask,SOURCE_ID_EXCHANGE_ENTRAINMENT-1)
            ! Steam generation is coupled to the actual substrate deposition.
            do_vaporization=terrain_exposed .AND. static_deposition_allowed .AND.                                      &
                BTEST(source_mask,SOURCE_ID_EXCHANGE_VAPORIZATION-1)
            do_lava=terrain_exposed .AND. BTEST(source_mask,SOURCE_ID_EXCHANGE_LAVA_DEPOSITION-1)
            ! Steam production requires the accepted basal deposition of the same Lie group.
            IF (do_vaporization .AND. .NOT.do_deposition)                                                              &
                    CALL fatal_error('mass_exchange: vaporization requires same-group deposition')
            CALL reset_mass_exchange_rates(total_rates)
            eqns_term=0.0_wp
            ! An effectively dry evaluation state has no active external exchange in this coordinator.
            IF (physical_state%h<=EPSILON(1.0_wp)) RETURN

            ! Processes requiring a gas/liquid carrier are evaluated only when that
            ! physical phase exists. Lava deposition is dispatched independently below.
            IF (gas_flag .OR. liquid_flag) THEN
                total_solid_fraction=SUM(physical_state%alphas)
                ! For an initially overpacked state, enforce non-worsening concentration rather than an
                ! artificial repair.
                packing_limit=MAX(maximum_solid_packing,total_solid_fraction)
                CALL reset_mass_exchange_rates(process_rates)
                IF (do_erosion) CALL eval_mass_exchange_erosion_explicit(mass_config,physical_state,erodible,          &
                                dt,process_rates)
                ! Erosion can increase packing by importing a solid-rich substrate.
                ! Limit it before accumulating any conservative or bed contribution.
                IF (do_erosion) THEN
                        erosion_factor=erosion_packing_factor(physical_state%h,total_solid_fraction,                   &
                                SUM(MAX(0.0_wp,process_rates%solid_erosion_rate)),                                     &
                                MAX(0.0_wp,process_rates%carrier_erosion_rate),                                        &
                                packing_limit,dt)
                        CALL scale_process(process_rates,erosion_factor)
                        CALL accumulate_process(process_rates,physical_state,total_rates,eqns_term)

                END IF

                ! Keep the competing deposition and liquid-loss proposals separate until their common
                ! resource factor is known.
                CALL reset_mass_exchange_rates(deposition_rates)
                CALL reset_mass_exchange_rates(liquid_loss_rates)
                IF (do_deposition)                                                                                     &
                    CALL eval_mass_exchange_deposition_explicit(config,mass_config,physical_state,dt,deposition_rates)
                IF (do_liquid_loss)                                                                                    &
                        CALL eval_mass_exchange_carrier_liquid_loss_explicit(                                          &
                            mass_config,physical_state,liquid_loss_rates)

                ! Deposition and liquid carrier loss share the exchange inventory.
                ! Darcy gas loss is owned exclusively by the pore-pressure family.
                carrier_deposition_rate=MAX(0.0_wp,deposition_rates%carrier_deposition_rate)
                solid_deposition_rate=SUM(MAX(0.0_wp,deposition_rates%solid_deposition_rate))
                solid_erosion_rate=SUM(MAX(0.0_wp,process_rates%solid_erosion_rate))
                carrier_erosion_rate=MAX(0.0_wp,process_rates%carrier_erosion_rate)
                liquid_withdrawal_rate=MAX(0.0_wp,liquid_loss_rates%carrier_withdrawal_volume_rate)

                ! The carrier occupies the volume not filled by dispersed solids.
                ! Limit gross withdrawals independently of positive erosion inputs.
                ! Budget gross carrier withdrawals without crediting positive sources.
                available_carrier_rate=physical_state%h*MAX(0.0_wp,1.0_wp-total_solid_fraction)/dt
                carrier_withdrawals=[-carrier_deposition_rate,-liquid_withdrawal_rate]
                withdrawal_factor=shared_withdrawal_factor(carrier_withdrawals,available_carrier_rate)

                ! The packing constraint acts on the coupled changes in solid and
                ! total volumes, including the solid removed by deposition.
                packing_factor=packing_withdrawal_factor(physical_state%h,total_solid_fraction,solid_erosion_rate,     &
                                carrier_erosion_rate,solid_deposition_rate,carrier_deposition_rate,                    &
                                liquid_withdrawal_rate,0.0_wp,packing_limit,dt)
                ! Both gross inventory and packing constraints must hold; use the more restrictive
                ! factor.
                withdrawal_factor=MIN(withdrawal_factor,packing_factor)

                ! Scale each complete process record, not just its carrier sink, to preserve mass, heat
                ! and bed consistency.
                CALL scale_process(deposition_rates,withdrawal_factor)

                CALL scale_process(liquid_loss_rates,withdrawal_factor)

                ! Assemble only the rates after all common-inventory limiters have acted.
                CALL accumulate_process(deposition_rates,physical_state,total_rates,eqns_term)
                CALL accumulate_process(liquid_loss_rates,physical_state,total_rates,eqns_term)

                ! Atmospheric entrainment is a positive external source and does not fund gross
                ! withdrawals.
                IF (do_entrainment) THEN
                        CALL eval_mass_exchange_entrainment_explicit(mass_config,physical_state,process_rates)
                        CALL accumulate_process(process_rates,physical_state,total_rates,eqns_term)

                END IF

                ! Steam production uses the already scaled deposition record.
                IF (do_vaporization) THEN
                        CALL eval_mass_exchange_vaporization_explicit(mass_config,physical_state,B_zone,               &
                            deposition_rates%solid_deposition_rate, process_rates)
                        CALL accumulate_process(process_rates,physical_state,total_rates,eqns_term)

                END IF

                ! Scalar transport and pore-pressure sources inherit the net mass exchange.
                IF (transport_stochastic) eqns_term(idx_stochEqn)=eqns_term(idx_totMassEqn)*physical_state%Zs
                IF (pore_enabled) eqns_term(idx_poreEqn)=                                                              &
                                eqns_term(idx_totMassEqn)*physical_state%exc_pore_pres

            END IF  ! gas_flag .OR. liquid_flag

            ! Lava deposition follows the same process_rates-rate accumulation contract.
            ! Lava immobilization uses its own mobile-depth cap and deposit ledger.
            IF (do_lava .AND. mass_config%lava_deposition%flag) THEN
                CALL eval_mass_exchange_lava_deposition_explicit(config,mass_config,physical_state,dt,process_rates)
                CALL accumulate_process(process_rates,physical_state,total_rates,eqns_term)

            END IF
            END ASSOCIATE

    END SUBROUTINE eval_mass_exchange_explicit

        !> This family currently supports only explicit coordination.
        !> @brief Reject unsupported semi-implicit mass-exchange scheduling.
        !> @details The coordinator preserves the four-treatment contract;
        !>          unsupported treatments terminate with a diagnostic.
        !> @param[in] state Local real physical state.
        !> @param[in,out] total_rates Reset mass exchange rates before reporting error.
        !> @param[out] eqns_term Zero-initialized conservative rate before reporting error.
    SUBROUTINE eval_mass_exchange_semi_implicit(state,total_rates,eqns_term)

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Reset mass exchange rates before reporting error.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: total_rates

            !> Zero-initialized conservative rate before reporting error.
            REAL(wp), INTENT(OUT) :: eqns_term(n_eqns)

            ! Clear the rates before rejecting the unavailable integration treatment.
            CALL reset_mass_exchange_rates(total_rates)
            eqns_term=0.0_wp
            CALL fatal_error('mass_exchange: semi-implicit coordination is unsupported')
    END SUBROUTINE eval_mass_exchange_semi_implicit

        !> @brief Reject unsupported Newton mass-exchange scheduling.
        !> @details The coordinator preserves the four-treatment contract;
        !>          unsupported treatments terminate with a diagnostic.
        !> @param[in] state Local complex physical state.
        !> @param[in,out] total_rates Reset mass exchange rates before reporting error.
        !> @param[out] eqns_term Zero-initialized complex conservative rate before reporting error.
    SUBROUTINE eval_mass_exchange_implicit(state,total_rates,eqns_term)

            !> Local complex physical state.
            TYPE(physical_state_complex), INTENT(IN) :: state

            !> Reset mass exchange rates before reporting error.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: total_rates

            !> Zero-initialized complex conservative rate before reporting error.
            COMPLEX(wp), INTENT(OUT) :: eqns_term(n_eqns)

            ! Clear the rates before rejecting the unavailable integration treatment.
            CALL reset_mass_exchange_rates(total_rates)
            eqns_term=CMPLX(0.0_wp,0.0_wp,wp)
            CALL fatal_error('mass_exchange: implicit coordination is unsupported')
    END SUBROUTINE eval_mass_exchange_implicit

        !> @brief Reject unsupported analytic mass-exchange scheduling.
        !> @details The coordinator preserves the four-treatment contract;
        !>          unsupported treatments terminate with a diagnostic.
        !> @param[in] state Local real physical state.
        !> @param[in,out] total_rates Reset mass exchange rates before reporting error.
        !> @param[out] eqns_term Zero-initialized conservative rate before reporting error.
    SUBROUTINE solve_mass_exchange_analytic(state,total_rates,eqns_term)

            !> Local real physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Reset mass exchange rates before reporting error.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: total_rates

            !> Zero-initialized conservative rate before reporting error.
            REAL(wp), INTENT(OUT) :: eqns_term(n_eqns)

            ! Clear the rates before rejecting the unavailable integration treatment.
            CALL reset_mass_exchange_rates(total_rates)
            eqns_term=0.0_wp
            CALL fatal_error('mass_exchange: analytic coordination is unsupported')
    END SUBROUTINE solve_mass_exchange_analytic

        ! Limit simultaneous withdrawal demands from one physical inventory.
        ! Positive source total_rates are excluded from the budget, not netted against sinks.

        !> @brief Limit simultaneous positive withdrawal demands against a single available
        !> inventory.
        !> @details Positive signed rates are excluded from gross withdrawal budgets.
        !> @param[in] signed_rates Signed process flux demands; negative values mean withdrawals.
        !> @param[in] available Maximum withdrawal flux available from the shared phase inventory.
        !> @return Dimensionless limiter in [0, 1].
        PURE REAL(wp) FUNCTION shared_withdrawal_factor(signed_rates,available) RESULT(f)

            !> Signed process flux demands; negative values mean withdrawals.
            REAL(wp), INTENT(IN) :: signed_rates(:)

            !> Maximum withdrawal flux available from the shared phase inventory.
            REAL(wp), INTENT(IN) :: available

            !> Sum of gross negative process flux magnitudes in the units of available.
            REAL(wp) :: total_withdrawal

            ! Exclude positive sources from the gross withdrawal budget.
            total_withdrawal=SUM(MAX(0.0_wp,-signed_rates))
            ! No withdrawal needs no reduction; otherwise cap all competing demands by the same inventory
            ! ratio.
            f=1.0_wp
            IF (total_withdrawal>0.0_wp)                                                                               &
                        f=MIN(1.0_wp,MAX(0.0_wp,available)/total_withdrawal)
    END FUNCTION shared_withdrawal_factor

        !> @brief Bound solid-rich substrate erosion by the final packing limit.
        !> @details The eroded carrier and solid volumes are scaled together.
        !> @param[in] h Initial mobile thickness [m].
        !> @param[in] alpha Initial solid volume fraction.
        !> @param[in] solid_erosion Proposed solid erosion flux [m/s].
        !> @param[in] carrier_erosion Proposed carrier erosion flux [m/s].
        !> @param[in] packing Maximum admissible solid volume fraction.
        !> @param[in] dt Physical timestep [s].
        !> @return Common erosion factor within [0,1].
        PURE REAL(wp) FUNCTION erosion_packing_factor(h,alpha,solid_erosion,                                           &
                    carrier_erosion,packing,dt) RESULT(f)

            !> Initial mobile thickness [m].
            REAL(wp), INTENT(IN) :: h

            !> Initial solid volume fraction.
            REAL(wp), INTENT(IN) :: alpha

            !> Proposed solid erosion flux [m/s].
            REAL(wp), INTENT(IN) :: solid_erosion

            !> Proposed carrier erosion flux [m/s].
            REAL(wp), INTENT(IN) :: carrier_erosion

            !> Maximum admissible solid volume fraction.
            REAL(wp), INTENT(IN) :: packing

            !> Physical timestep [s].
            REAL(wp), INTENT(IN) :: dt

            !> Rate at which erosion consumes the packing margin [m/s].
            REAL(wp) :: packing_deficit_rate

            !> Available solid-equivalent packing margin before erosion [m].
            REAL(wp) :: packing_margin

            ! Default to unrestricted erosion; no positive integration interval consumes the margin.
            f=1.0_wp
            IF (dt<=0.0_wp) RETURN
            ! From S_final <= packing*H_final, erosion consumes margin only when its solid fraction
            ! exceeds the allowed packing.
            packing_deficit_rate=(1.0_wp-packing)*solid_erosion-packing*carrier_erosion
            packing_margin=MAX(0.0_wp,h*(packing-alpha))
            ! Limit solid-rich erosion by the available margin; dilute erosion needs no packing
            ! reduction.
            IF (packing_deficit_rate>0.0_wp) f=MIN(1.0_wp,packing_margin/(dt*packing_deficit_rate))
    END FUNCTION erosion_packing_factor

        !> @brief Limit a coupled deposition/carrier withdrawal by final solid packing.
        !> @details The accepted erosion rate is fixed in this local budget. Deposition removes both mobile
        !> solids and its associated pore carrier; other_loss is independently
        !> limited and therefore included in the fixed depth budget.
        !> @param[in] h Initial mobile thickness [m].
        !> @param[in] alpha Initial total solid volume fraction.
        !> @param[in] solid_erosion Solid-volume influx from erosion [m/s].
        !> @param[in] carrier_erosion Carrier-volume influx from erosion [m/s].
        !> @param[in] solid_deposition Solid-volume sink proposed for deposition [m/s].
        !> @param[in] carrier_deposition Carrier-volume sink proposed by deposition [m/s].
        !> @param[in] shared_loss Additional carrier sink sharing the deposition factor [m/s].
        !> @param[in] other_loss Separately limited carrier sink [m/s].
        !> @param[in] packing Maximum admissible solid volume fraction.
        !> @param[in] dt Physical exchange step duration [s].
        !> @return Maximum permitted common scaling factor in [0,1].
        PURE REAL(wp) FUNCTION packing_withdrawal_factor(h,alpha,solid_erosion,                                        &
                    carrier_erosion,solid_deposition,carrier_deposition,shared_loss,                                   &
                    other_loss,packing,dt) RESULT(f)

            !> Initial mobile thickness [m].
            REAL(wp), INTENT(IN) :: h

            !> Initial total solid volume fraction.
            REAL(wp), INTENT(IN) :: alpha

            !> Solid-volume influx from erosion [m/s].
            REAL(wp), INTENT(IN) :: solid_erosion

            !> Carrier-volume influx from erosion [m/s].
            REAL(wp), INTENT(IN) :: carrier_erosion

            !> Solid-volume sink proposed for deposition [m/s].
            REAL(wp), INTENT(IN) :: solid_deposition

            !> Carrier-volume sink proposed by deposition [m/s].
            REAL(wp), INTENT(IN) :: carrier_deposition

            !> Additional carrier sink sharing the deposition factor [m/s].
            REAL(wp), INTENT(IN) :: shared_loss

            !> Separately limited carrier sink [m/s].
            REAL(wp), INTENT(IN) :: other_loss

            !> Maximum admissible solid volume fraction.
            REAL(wp), INTENT(IN) :: packing

            !> Physical exchange step duration [s].
            REAL(wp), INTENT(IN) :: dt

            !> Solid-equivalent packing margin after fixed sources and independent losses [m].
            REAL(wp) :: packing_margin

            !> Rate at which the shared withdrawal consumes the margin [m/s].
            REAL(wp) :: packing_deficit_rate

            ! Enforce S_final <= packing * H_final without assuming that
            ! deposition leaves the solid volume unchanged.
            packing_margin=packing*(h+dt*(solid_erosion+carrier_erosion-other_loss))                                   &
                        -(h*alpha+dt*solid_erosion)
            ! The shared withdrawal changes both total and solid volumes; only a positive net deficit
            ! consumes packing margin.
            packing_deficit_rate=packing*(solid_deposition+carrier_deposition+shared_loss)                             &
                        -solid_deposition
            f=1.0_wp

            ! Reduce the shared process factor only when its proposed withdrawals would worsen packing.
            IF (packing_deficit_rate>0.0_wp) THEN

                f=MIN(1.0_wp,MAX(0.0_wp,packing_margin)/(dt*packing_deficit_rate))

            END IF

    END FUNCTION packing_withdrawal_factor

        !> @brief Add one process contribution to conserved equations and diagnostic rate totals.
        !> @details Sink momentum is advected with the local horizontal velocity.
        !> @param[in] p Rates produced by one mass-exchange process.
        !> @param[in,out] total Accumulated mass-exchange rates for the cell.
        !> @param[in,out] eqns_term Conservative mass, momentum, energy and species source vector.
    !> @param[in] state Local physical state.
    SUBROUTINE accumulate_process(p,state,total,eqns_term)

            !> Rates produced by one mass-exchange process.
            TYPE(mass_exchange_rates_type), INTENT(IN) :: p

            !> Accumulated mass-exchange rates for the cell.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: total

            !> Local physical state.
            TYPE(physical_state_real), INTENT(IN) :: state

            !> Conservative mass, momentum, energy and species source vector.
            REAL(wp), INTENT(INOUT) :: eqns_term(n_eqns)

            ! Add the signed mass source. Sinks remove local horizontal momentum; positive sources add no
            ! prescribed horizontal momentum.
            eqns_term(idx_totMassEqn)=eqns_term(idx_totMassEqn)+p%mixture_mass_rate
            eqns_term(idx_uEqn)=eqns_term(idx_uEqn)+state%u*MIN(0.0_wp,p%mixture_mass_rate)
            eqns_term(idx_vEqn)=eqns_term(idx_vEqn)+state%v*MIN(0.0_wp,p%mixture_mass_rate)
            ! Accumulate sensible heat and constituent mass sources in their conservative equations.
            eqns_term(idx_engyEqn)=eqns_term(idx_engyEqn)+p%energy_rate
            eqns_term(idx_solidEqn_first:idx_solidEqn_last)=                                                           &
                        eqns_term(idx_solidEqn_first:idx_solidEqn_last)+p%solid_mass_rate
            IF (n_add_gas>0) eqns_term(idx_addGasEqn_first:idx_addGasEqn_last)=                                        &
                        eqns_term(idx_addGasEqn_first:idx_addGasEqn_last)+p%add_gas_mass_rate
            ! Accumulate the same accepted process record in the diagnostic and substrate ledgers.
            total%mixture_mass_rate=total%mixture_mass_rate+p%mixture_mass_rate
            total%energy_rate=total%energy_rate+p%energy_rate
            total%solid_mass_rate=total%solid_mass_rate+p%solid_mass_rate
            total%add_gas_mass_rate=total%add_gas_mass_rate+p%add_gas_mass_rate
            total%solid_erosion_rate=total%solid_erosion_rate+p%solid_erosion_rate
            total%solid_deposition_rate=total%solid_deposition_rate+p%solid_deposition_rate
            total%carrier_erosion_rate=                                                                                &
                        total%carrier_erosion_rate+p%carrier_erosion_rate
            total%carrier_deposition_rate=                                                                             &
                        total%carrier_deposition_rate+p%carrier_deposition_rate
            total%dB_dt=total%dB_dt+p%dB_dt
            total%lava_deposit_rate=total%lava_deposit_rate+p%lava_deposit_rate
            total%lava_deposit_energy_rate=total%lava_deposit_energy_rate+p%lava_deposit_energy_rate
            total%carrier_withdrawal_volume_rate=                                                                      &
                        total%carrier_withdrawal_volume_rate+p%carrier_withdrawal_volume_rate
    END SUBROUTINE accumulate_process

        !> @brief Apply a common resource-limiting factor to every contribution from one process.
        !> @details Multiply every signed mobile mass/heat source and every substrate,
        !> carrier and lava deposit rate by the same limiter. This preserves the
        !> physical ratios and paired inventory changes of the process.
        !> @param[in,out] p Rates produced by one mass-exchange process.
        !> @param[in] factor Common dimensionless reduction factor between zero and one.
    SUBROUTINE scale_process(p,factor)

            !> Rates produced by one mass-exchange process.
            TYPE(mass_exchange_rates_type), INTENT(INOUT) :: p

            !> Common dimensionless reduction factor between zero and one.
            REAL(wp), INTENT(IN) :: factor

            ! Scale every mobile, carrier and substrate contribution together to preserve the process
            ! transfer ratios.
            p%mixture_mass_rate=p%mixture_mass_rate*factor
            p%energy_rate=p%energy_rate*factor
            p%solid_mass_rate=p%solid_mass_rate*factor
            p%add_gas_mass_rate=p%add_gas_mass_rate*factor
            p%solid_erosion_rate=p%solid_erosion_rate*factor
            p%solid_deposition_rate=p%solid_deposition_rate*factor
            p%carrier_erosion_rate=p%carrier_erosion_rate*factor
            p%carrier_deposition_rate=p%carrier_deposition_rate*factor
            p%dB_dt=p%dB_dt*factor
            p%lava_deposit_rate=p%lava_deposit_rate*factor
            p%lava_deposit_energy_rate=p%lava_deposit_energy_rate*factor
            p%carrier_withdrawal_volume_rate=p%carrier_withdrawal_volume_rate*factor
    END SUBROUTINE scale_process

END MODULE mass_exchange_2d
