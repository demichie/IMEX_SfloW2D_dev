!> @file pore_pressure_2d.f90
!> @brief Common numerical interfaces for pore-pressure sources.
!> @details Dispatches canonical Darcy model names. Only analytic integration is
!> supported for Darcy; the other interfaces reject attempts to use it.

!> @brief Dispatch pore-pressure models through four standard numerical interfaces.
!> @details Dispatches canonical Darcy model names. Only analytic integration is
!> supported for Darcy; the other interfaces reject attempts to use it.
!> The model list contains canonical names, allowing future physical models
!> to be added without changing any caller. Darcy is the only model today.
MODULE pore_pressure_2d
    USE parameters_2d, ONLY : wp, n_solid, n_eqns
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE diagnostics_2d, ONLY : fatal_error
    USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type, pore_pressure_cache_type
    USE pore_pressure_darcy_2d, ONLY :                                                                                 &
            darcy_explicit => eval_pore_pressure_darcy_explicit,                                                       &
            darcy_semi_implicit => eval_pore_pressure_darcy_semi_implicit,                                             &
            darcy_implicit => eval_pore_pressure_darcy_implicit,                                                       &
            darcy_analytic => eval_pore_pressure_darcy_analytic
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_pore_pressure_explicit, eval_pore_pressure_semi_implicit
    PUBLIC :: eval_pore_pressure_implicit, eval_pore_pressure_analytic
CONTAINS

    !> @brief Dispatch explicit pressure sources; unsupported Darcy treatment is an error.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] config Immutable Darcy closure configuration.
    !> @param[in] models Canonical pressure model names.
    !> @param[in] state Read-only real physical cell state.
    !> @param[out] rate Conservative explicit rate vector.
    !> @param[in] include_gas_loss Optional switch for coupled interstitial gas loss.
    SUBROUTINE eval_pore_pressure_explicit(config,models,state,rate,include_gas_loss)

        !> Immutable Darcy closure configuration.
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Canonical pressure model names.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Read-only real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative explicit rate vector.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Optional switch for coupled interstitial gas loss.
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss

        !> Index of the selected pore-pressure model.
        INTEGER :: i
        rate=0.0_wp

        DO i=1,SIZE(models)

            SELECT CASE(TRIM(models(i)))
            CASE('pore_pressure_darcy')
                CALL darcy_explicit(config,state,rate,include_gas_loss)
            CASE DEFAULT
                CALL fatal_error('Unknown explicit pore-pressure model: '//TRIM(models(i)))

            END SELECT

        END DO
    END SUBROUTINE eval_pore_pressure_explicit

    !> @brief Dispatch pressure sources through the semi-implicit interface.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] config Immutable Darcy closure configuration.
    !> @param[in] models Canonical pressure model names.
    !> @param[in] state Read-only real physical cell state.
    !> @param[out] rate Conservative semi-implicit rate vector.
    SUBROUTINE eval_pore_pressure_semi_implicit(config,models,state,rate)

        !> Immutable Darcy closure configuration.
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Canonical pressure model names.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Read-only real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative semi-implicit rate vector.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Index of the selected pore-pressure model.
        INTEGER :: i
        rate=0.0_wp

        DO i=1,SIZE(models)

            SELECT CASE(TRIM(models(i)))
            CASE('pore_pressure_darcy')
                CALL darcy_semi_implicit(config,state,rate)
            CASE DEFAULT
                CALL fatal_error('Unknown semi-implicit pore-pressure model: '//TRIM(models(i)))

            END SELECT

        END DO
    END SUBROUTINE eval_pore_pressure_semi_implicit

    !> @brief Dispatch pressure sources through the complex Newton interface.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] config Immutable Darcy closure configuration.
    !> @param[in] models Canonical pressure model names.
    !> @param[in] state Read-only complex physical cell state.
    !> @param[out] rate Complex conservative source vector.
    SUBROUTINE eval_pore_pressure_implicit(config,models,state,rate)

        !> Immutable Darcy closure configuration.
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Canonical pressure model names.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Read-only complex physical cell state.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Complex conservative source vector.
        COMPLEX(wp), INTENT(OUT) :: rate(n_eqns)

        !> Index of the selected pore-pressure model.
        INTEGER :: i
        rate=CMPLX(0.0_wp,0.0_wp,wp)

        DO i=1,SIZE(models)

            SELECT CASE(TRIM(models(i)))
            CASE('pore_pressure_darcy')
                CALL darcy_implicit(config,state,rate)
            CASE DEFAULT
                CALL fatal_error('Unknown implicit pore-pressure model: '//TRIM(models(i)))

            END SELECT

        END DO
    END SUBROUTINE eval_pore_pressure_implicit

    !> Complete conservative average rate for the selected analytic operator.
    !> For sequential operators, reconstruct the physical state before
    !> extending this dispatch; do not reuse stale primitive coefficients.
    !> @brief Integrate supported pore-pressure sources analytically over a Lie substep.
    !> Allow an empty list or one analytic Darcy operator. More than one source
    !> requires intermediate state reconstruction and is rejected.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] config Immutable Darcy closure configuration.
    !> @param[in] models Canonical pressure model names.
    !> @param[in] cache Derived Pascal coefficients for the selected layer.
    !> @param[in] state Frozen real physical cell state.
    !> @param[in] q_before Conservative state at the beginning of the substep.
    !> @param[in] interval Nonnegative substep duration [s].
    !> @param[out] rate Mean conservative rate across the substep.
    !> @param[out] admissible Acceptance flag for the resulting local state.
    !> @param[in] include_gas_loss Optional coupled pore-gas loss switch.
    SUBROUTINE eval_pore_pressure_analytic(config,cache,models,state,q_before,interval,rate,admissible, &
        include_gas_loss)

        !> Immutable Darcy closure configuration.
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Derived Pascal coefficients for the selected layer.
        TYPE(pore_pressure_cache_type), INTENT(IN) :: cache

        !> Canonical pressure model names.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Frozen real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative state at the beginning of the substep.
        REAL(wp), INTENT(IN) :: q_before(n_eqns)

        !> Nonnegative substep duration [s].
        REAL(wp), INTENT(IN) :: interval

        !> Mean conservative rate across the substep.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Acceptance flag for the resulting local state.
        LOGICAL, INTENT(OUT) :: admissible

        !> Optional coupled pore-gas loss switch.
        LOGICAL, INTENT(IN), OPTIONAL :: include_gas_loss

        !> Index of the selected pore-pressure model.
        INTEGER :: i
        rate=0.0_wp
        admissible=.TRUE.
        ! The caller selects active models for this layer; no global activation flag is consulted.
        ! More than one analytic operator requires intermediate conservative-to-primitive
        ! reconstruction.
        IF (SIZE(models)>1) THEN
        CALL fatal_error('Coupled pore-pressure analytic models require state reconstruction')

        END IF

        DO i=1,SIZE(models)

            SELECT CASE(TRIM(models(i)))
            CASE('pore_pressure_darcy')
                CALL darcy_analytic(config,cache,state,q_before,interval,rate,admissible,include_gas_loss)
            CASE DEFAULT
                CALL fatal_error('Unknown analytic pore-pressure model: '//TRIM(models(i)))

            END SELECT

            ! Propagate a rejected Darcy candidate to the Lie executor without applying its rate.
            IF (.NOT.admissible) RETURN

        END DO
    END SUBROUTINE eval_pore_pressure_analytic

END MODULE pore_pressure_2d
