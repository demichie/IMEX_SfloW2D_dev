!> @file assemble_lie_explicit.inc
!> @brief Shared explicit transaction and limiter for production and diagnostic specialization.
!> @details Included by both explicit transaction assemblers, with compile-time
!> inventory bookkeeping selection. Evaluate non-exchange and exchange
!> rates at qp_eval but limit against q_recipient and any pre-step caps.
!> Scale all coupled rates consistently, including substrate increments.
!> For analytic lava immobilization integrate the accepted lower profile
!> portion, and use exact conservative exhaustion or the upper remainder
!> when needed to avoid subtractive cancellation. Return candidate q_after
!> and paired deposit increments; this kernel never publishes grid state.
        INTEGER, INTENT(IN) :: B_zone_cell
        TYPE(source_cell_context_type), INTENT(IN) :: context
        REAL(wp), INTENT(IN) :: cell_fract,cell_fissure_fract(:)
        REAL(wp), INTENT(IN) :: arc_perim,arc_n_x,arc_n_y,cell_area
        REAL(wp), INTENT(IN) :: qp_eval(n_vars),q_recipient(n_eqns),dt,t
        TYPE(source_group_type), INTENT(IN) :: group
        ! The Lie executor precomputes the exchange-free mask during initialization.
        INTEGER, INTENT(IN) :: non_exchange_mask
        LOGICAL, INTENT(IN) :: exchange_selected
        TYPE(physical_state_real), INTENT(INOUT), OPTIONAL :: physical_scratch
        TYPE(mass_exchange_scratch_type), INTENT(INOUT), OPTIONAL :: exchange_scratch
        TYPE(injection_material_set_type), INTENT(IN) :: materials
        TYPE(thermal_config_type), INTENT(IN) :: thermal
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config
        LOGICAL, INTENT(IN) :: transport_stochastic,pore_enabled,stochastic_enabled
        LOGICAL, INTENT(IN) :: terrain_exposed,atmosphere_exposed
        ! Inventory at the beginning of the timestep: exchange cannot consume
        ! source mass introduced by preceding groups during this same step.
        REAL(wp), INTENT(IN), OPTIONAL :: q_preexisting(n_eqns)
        REAL(wp), INTENT(IN) :: inventory(n_solid)
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        ! Retain allocations in the thread-owned transfer record across cells.
        TYPE(mass_exchange_rates_type), INTENT(INOUT) :: transfer
        LOGICAL, INTENT(OUT) :: has_exchange,valid
        REAL(wp), OPTIONAL, INTENT(OUT) :: basal_energy
        REAL(wp), INTENT(OUT) :: q_after(n_eqns),lava_depth_increment,lava_energy_increment
        REAL(wp) :: physical(n_eqns),exchange(n_eqns),coverage,scale,basal_rate
        REAL(wp) :: h,temperature,depth,omega,bulk(4),ends(4),flux,integral,energy_before_removal
        REAL(wp) :: remaining_fraction,ramp_fraction
        LOGICAL :: physical_ready,source_ok,synchronized_deposition,complete_deposition,check_packing
        IF (record_inventory) source_parts=0.0_wp
        has_exchange=exchange_selected
        valid=.FALSE.
        physical=0.0_wp
        exchange=0.0_wp
        rate=0.0_wp
        physical_ready=.FALSE.
        synchronized_deposition=.FALSE.
        complete_deposition=.FALSE.
        basal_rate=0.0_wp
        q_after=q_recipient
        lava_depth_increment=0.0_wp
        lava_energy_increment=0.0_wp
        IF (PRESENT(basal_energy)) basal_energy=0.0_wp
        ! Partitioned immutable metadata comes from the Lie registry/executor.
        ! Never copy allocatable group members or PACK source names inside cells.
        IF (non_exchange_mask/=0) THEN
            IF (record_inventory) THEN
                CALL eval_geometry_cell_source_explicit_budget(context%Bprime_x,context%Bprime_y,                      &
                    context%Bsecond_xx,context%Bsecond_xy,context%Bsecond_yy,                                          &
                    context%grav_coeff,qp_eval,physical,t,cell_fract,cell_fissure_fract,                               &
                    arc_perim,arc_n_x,arc_n_y,cell_area,group,stochastic_value,physical_scratch,                       &
                    physical_ready,materials,thermal,rheology,pore_enabled,stochastic_enabled,                         &
                    non_exchange_mask=non_exchange_mask,context=context,source_accepted=source_ok,                     &
                    basal_rate=basal_rate,source_parts=source_parts)
            ELSE
                CALL eval_source_explicit(context%Bprime_x,context%Bprime_y,                                           &
                    context%Bsecond_xx,context%Bsecond_xy,context%Bsecond_yy,                                          &
                    context%grav_coeff,qp_eval,physical,t,cell_fract,cell_fissure_fract,                               &
                    arc_perim,arc_n_x,arc_n_y,cell_area,group,stochastic_value,physical_scratch,                       &
                    physical_ready,materials,thermal,rheology,pore_enabled,stochastic_enabled,                         &
                    non_exchange_mask=non_exchange_mask,context=context,source_accepted=source_ok,basal_rate=basal_rate)
            END IF
            IF (.NOT.source_ok) RETURN
        END IF

        IF (has_exchange) THEN
            ! The registry already identifies L1; no second contact representation
            ! is needed to restrict static substrate deposition to that layer.
            CALL eval_source_explicit(qp_eval,B_zone_cell,                                                             &
                context%Bprime_x,context%Bprime_y,inventory,dt,                                                        &
                group%source_mask,transfer,exchange,physical_scratch,exchange_scratch,physical_ready,rheology, &
                mass_config,transport_stochastic,pore_enabled,                                                         &
                terrain_exposed .AND. .NOT.(layer_profiles(group%scope)%analytic_lava .AND. context%source_cell),      &
                atmosphere_exposed,group%scope==SOURCE_SCOPE_L1)

            IF (.NOT.layer_profiles(group%scope)%analytic_lava .AND.                                                   &
                (bottom_radial_source_flag .OR. bottom_fissural_source_flag)) THEN
                coverage=1.0_wp-cell_fract
                IF (coverage<0.0_wp .OR. coverage>1.0_wp) RETURN
                exchange=coverage*exchange
                CALL scale_mass_exchange_transfer(transfer,coverage)

            END IF

        END IF

        rate=physical+exchange

        ! In a deposition-only positive Lie group, the evaluation state is
        ! the current recipient. Identify physical saturation before the
        ! common rate limiter can reserve a fictitious roundoff remainder.
        ! No mass introduced by transport may evade the pre-existing cap.
        IF (has_exchange) THEN
            synchronized_deposition=layer_profiles(group%scope)%analytic_lava .AND.                                    &
                group%id>0 .AND. non_exchange_mask==0 .AND. transfer%lava_deposit_rate>0.0_wp
            IF (synchronized_deposition) THEN
                IF (dt<=0.0_wp .OR. q_recipient(idx_totMassEqn)<=0.0_wp) RETURN
                complete_deposition=transfer%lava_deposit_rate>=qp_eval(idx_h)/dt
                IF (PRESENT(q_preexisting)) THEN
                    complete_deposition=complete_deposition .AND.                                                      &
                        q_preexisting(idx_totMassEqn)>=q_recipient(idx_totMassEqn)
                END IF
            END IF
        END IF

        IF (complete_deposition) THEN
            ! Integrated full withdrawal is bounded exactly by the recipient
            ! and the pre-existing cap. There is no rate-product subtraction
            ! to protect with the generic rate limiter's safety margin.
            scale=1.0_wp
            valid=.TRUE.
        ELSE IF (has_exchange) THEN
            check_packing=.FALSE.
            IF (n_solid>0 .AND. (gas_flag .OR. liquid_flag) .AND. ANY(exchange/=0.0_wp))                               &
                check_packing=.NOT.has_nonuniform_profiles(group%scope)
            CALL limit_explicit_source_rates(q_recipient,inventory,dt,rate,                                            &
                transfer%solid_erosion_rate,scale,valid,q_preexisting,enforce_packing=check_packing)
        ELSE
            CALL limit_explicit_source_rates(q_recipient,[REAL(wp)::],dt,rate,                                         &
                [REAL(wp)::],scale,valid)

        END IF

        IF (.NOT.valid) RETURN
        rate=scale*rate
        q_after=q_recipient+dt*rate
        IF (PRESENT(basal_energy)) basal_energy=dt*(scale*basal_rate)
        IF (record_inventory) source_parts=dt*(scale*source_parts)
        IF (has_exchange) THEN
            CALL scale_mass_exchange_transfer(transfer,scale)
            lava_depth_increment=dt*transfer%lava_deposit_rate
            lava_energy_increment=dt*transfer%lava_deposit_energy_rate

            ! The common limiter has fixed the actual removed depth. For pure
            ! analytic lava, replace the provisional uniform energy sink with
            ! the integral over that lower portion, never a scaled integral
            ! of the originally requested depth. The paired gain travels in
            ! the same accepted exchange record.
            IF (layer_profiles(group%scope)%analytic_lava .AND. transfer%lava_deposit_rate>0.0_wp) THEN
                valid=.FALSE.
                h=qp_eval(idx_h)
                temperature=qp_eval(idx_T)
                depth=lava_depth_increment
                IF (complete_deposition) depth=h
                ! Roundoff at complete removal must not create a depth outside the donor.
                IF (depth>h) THEN
                    IF (depth-h>8.0_wp*EPSILON(1.0_wp)*h) RETURN
                    depth=h
                END IF
                ASSOCIATE (profile=>layer_profiles(group%scope))
                    IF (h>profile%h_max) RETURN
                    omega=thin_layer_weight(h,profile%h_min,profile%transition_ratio)
                    CALL biagioli_moments(h,temperature,context%deposit_depth,context%deposit_temperature,             &
                        substrate%T_ground,thermal%enne,thermal%emme,thermal%thermal_conductivity,                     &
                        substrate%thermal_conductivity,omega,bulk,ends,flux,source_ok)
                END ASSOCIATE
                IF (.NOT.source_ok) RETURN
                CALL biagioli_temperature_integral(h,depth,temperature,thermal%enne,ends,integral,source_ok)
                IF (.NOT.source_ok) RETURN
                transfer%lava_deposit_energy_rate=rho_l*sp_heat_l*integral/dt
                IF (.NOT.profile_is_finite(transfer%lava_deposit_energy_rate)) RETURN
                ! No other mass-exchange family is supported for analytic pure lava.
                transfer%energy_rate=-transfer%lava_deposit_energy_rate
                rate(idx_engyEqn)=scale*physical(idx_engyEqn)+transfer%energy_rate
                lava_energy_increment=dt*transfer%lava_deposit_energy_rate
                q_after=q_recipient+dt*rate
                IF (.NOT.ALL(profile_is_finite(q_after))) RETURN
                IF (.NOT.complete_deposition) THEN
                    IF (.NOT.conservative_mass_admissible(q_after)) RETURN
                END IF

                IF (complete_deposition .OR. q_after(idx_totMassEqn)==0.0_wp) THEN
                    ! The accepted mass transfer exhausts the recipient. Use its
                    ! conservative energy directly, including any independently
                    ! accepted physical source contribution in this group.
                    ! Do not reconstruct a full integral from rounded primitives
                    ! or subtract a divide/multiply round trip to obtain zero.
                    energy_before_removal=q_recipient(idx_engyEqn)+dt*(scale*physical(idx_engyEqn))
                    IF (.NOT.profile_is_finite(energy_before_removal)) RETURN
                    IF (energy_before_removal<=0.0_wp) RETURN
                    ! A genuine mismatch with the evaluation snapshot is not
                    ! a rounding residual and must still reject the transaction.
                    IF (ABS(energy_before_removal-lava_energy_increment)>                                              &
                        64.0_wp*EPSILON(1.0_wp)*MAX(ABS(energy_before_removal),ABS(lava_energy_increment))) RETURN

                    lava_depth_increment=q_recipient(idx_totMassEqn)/rho_l
                    lava_energy_increment=energy_before_removal
                    ! The complete removal has no remaining mobile momentum.
                    ! Rates remain available for the existing diagnostics/bed
                    ! bookkeeping, but the integrated transfer is authoritative.
                    rate=-q_recipient/dt
                    transfer%mixture_mass_rate=rate(idx_totMassEqn)
                    transfer%carrier_deposition_rate=lava_depth_increment/dt
                    transfer%lava_deposit_rate=transfer%carrier_deposition_rate
                    transfer%dB_dt=transfer%lava_deposit_rate
                    transfer%lava_deposit_energy_rate=lava_energy_increment/dt
                    transfer%energy_rate=-transfer%lava_deposit_energy_rate
                    q_after=0.0_wp
                ELSE
                    IF (synchronized_deposition) THEN
                        ! A genuinely limited withdrawal can leave a positive
                        ! trace mass. Integrate the upper remainder directly
                        ! when it is small, instead of subtracting nearly
                        ! equal thermal inventories. This is the complement
                        ! of the same piecewise-linear blended profile.
                        remaining_fraction=q_after(idx_totMassEqn)/q_recipient(idx_totMassEqn)
                        IF (remaining_fraction<=0.5_wp) THEN
                            ramp_fraction=MAX(0.0_wp,remaining_fraction-(1.0_wp-1.0_wp/thermal%enne))
                            q_after(idx_engyEqn)=q_recipient(idx_engyEqn)*(ends(4)*remaining_fraction-                 &
                                0.5_wp*thermal%enne*(ends(4)-ends(3))*ramp_fraction**2)
                            lava_energy_increment=q_recipient(idx_engyEqn)-q_after(idx_engyEqn)
                            transfer%lava_deposit_energy_rate=lava_energy_increment/dt
                            transfer%energy_rate=-transfer%lava_deposit_energy_rate
                            rate(idx_engyEqn)=transfer%energy_rate
                        END IF

                        ! The state converter's dry primitive threshold is
                        ! not a license to discard a positive inventory.
                        IF (.NOT.profile_is_finite(q_after(idx_engyEqn))) RETURN
                        IF (q_after(idx_engyEqn)<=0.0_wp) RETURN
                    ELSE IF (q_after(idx_totMassEqn)>EPSILON(1.0_wp)) THEN
                        IF (q_after(idx_engyEqn)<=0.0_wp) RETURN
                    ELSE
                        IF (ABS(q_after(idx_engyEqn))>64.0_wp*EPSILON(1.0_wp)*                                         &
                            MAX(1.0_wp,ABS(q_recipient(idx_engyEqn)))) RETURN
                    END IF
                END IF

                valid=.TRUE.
            END IF
        END IF
