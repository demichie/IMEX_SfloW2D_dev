!> @file lava_group_rate.inc
!> @brief Shared REAL/COMPLEX dispatch using frozen local thermal contact.
!> @details Atmospheric exchange acts on the effective upper-profile temperature;
!> basal conduction acts through the resistance to the adjacent deposit or ground.
!> Each contribution requires both its selection in the source group and exposure
!> of the corresponding boundary. Permanent bottom-source cells use the uniform
!> atmospheric law without basal conduction. The shared REAL/COMPLEX dispatch
!> evaluates signed mobile sensible-energy rates without advancing inventories.
!> Contact geometry and external temperatures remain frozen during differentiation.
        ! Initialize rejected evaluations to zero; only the thermal closure can accept them.
        rate=0.0_wp
        IF (PRESENT(basal_rate)) basal_rate=0.0_wp
        accepted=.FALSE.
        ! Without the frozen cell context, neither boundary exposure nor the external
        ! thermal contact can be established. Leave the evaluation unaccepted.
        IF (.NOT.PRESENT(context)) RETURN
        ! This entry point requires the analytic lava closure, not the generic
        ! uniform cooling dispatcher. An incompatible profile is rejected.
        IF (.NOT.layer_profiles(group%scope)%analytic_lava) RETURN

        ! Borrow the authoritative profile configuration of the selected layer.
        ! The common thermal evaluator handles thin-layer blending, the source-cell
        ! exception and admissibility. Intersect the registered source mask with
        ! actual atmosphere/terrain exposure; forward the optional signed basal
        ! rate separately so the caller can account for the paired heat transfer.
        ASSOCIATE (profile=>layer_profiles(group%scope))
            CALL eval_lava_thermal_rate(h,T,context%deposit_depth,context%deposit_temperature,                         &
                thermal,substrate,profile%h_min,profile%h_max,profile%transition_ratio,T_ambient,                      &
                BTEST(group%source_mask,SOURCE_ID_THERMAL_COOLING-1) .AND. context%atmosphere_exposed,                 &
                BTEST(group%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1) .AND. context%terrain_exposed,           &
                rate,accepted,basal_rate,source_cell=context%source_cell)
        END ASSOCIATE
