!> @file lava_group_rate.inc
!> @brief Shared REAL/COMPLEX dispatch using frozen local thermal contact.
!> @details Included by REAL and COMPLEX lava group-rate evaluators. Require an
!> analytic lava profile and frozen cell context. Pass the layer thermal
!> configuration, deposit contact and thin-layer controls to the common
!> thermal law. Contact exposure and source mask select the active terms.
        rate=0.0_wp
        IF (PRESENT(basal_rate)) basal_rate=0.0_wp
        accepted=.FALSE.
        IF (.NOT.PRESENT(context)) RETURN
        IF (.NOT.layer_profiles(group%scope)%analytic_lava) RETURN

        ASSOCIATE (profile=>layer_profiles(group%scope))
            CALL eval_lava_thermal_rate(h,temperature,context%deposit_depth,context%deposit_temperature,               &
                thermal,substrate,profile%h_min,profile%h_max,profile%transition_ratio,T_ambient,                      &
                BTEST(group%source_mask,SOURCE_ID_THERMAL_COOLING-1) .AND. context%atmosphere_exposed,                 &
                BTEST(group%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1) .AND. context%terrain_exposed,           &
                rate,accepted,basal_rate,source_cell=context%source_cell)
        END ASSOCIATE
