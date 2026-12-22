!> @file rheology_2d.f90
!> @brief Layer-local rheology dispatch and momentum safeguards.
!> @details Routes source names or validated source IDs to physical resistance kernels
!> and the scalar frozen-coefficient velocity integrators.

!********************************************************************************
!> @brief Layer-local rheology dispatch and momentum safeguards.
!> @details Dispatch common momentum-rate and analytic velocity interfaces to the
!> selected law using canonical source names and IDs. The local reversal
!> guard removes a negative projection onto the entry momentum while leaving
!> perpendicular components unchanged. It does not by itself constrain the
!> final norm or enforce collinearity. Apply it only to an isolated rheology
!> update, not the full spatial and source timestep.
!********************************************************************************

MODULE rheology_2d

    USE parameters_2d, ONLY : wp
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE diagnostics_2d, ONLY : fatal_error
    USE source_catalog_2d, ONLY : rheology_source_id,RHEOLOGY_ID_NONE,                                                 &
            RHEOLOGY_ID_VOELLMY,RHEOLOGY_ID_PLASTIC,RHEOLOGY_ID_LAVA,RHEOLOGY_ID_LAHAR,                                &
            RHEOLOGY_ID_EMPIRICAL,RHEOLOGY_ID_QUADRATIC,RHEOLOGY_ID_FROUDE,                                            &
            RHEOLOGY_ID_LUCAS,RHEOLOGY_ID_MUI,RHEOLOGY_ID_MUI_VOELLMY
    USE rheology_voellmy_2d, ONLY : eval_rheology_voellmy_explicit,                                                    &
                eval_rheology_voellmy_implicit_real,                                                                   &
                eval_rheology_voellmy_implicit,                                                                        &
                eval_rheology_voellmy_semi_implicit,                                                                   &
                eval_rheology_voellmy_analytic
    USE rheology_plastic_2d, ONLY : eval_rheology_plastic_explicit,                                                    &
                eval_rheology_plastic_implicit_real,                                                                   &
                eval_rheology_plastic_implicit,                                                                        &
                eval_rheology_plastic_analytic, eval_rheology_plastic_semi_implicit, plastic_strength
    USE rheology_lava_2d, ONLY : eval_rheology_lava_explicit,                                                          &
                eval_rheology_lava_implicit_real,                                                                      &
                eval_rheology_lava_implicit,                                                                           &
                eval_rheology_lava_semi_implicit,                                                                      &
                eval_rheology_lava_analytic
    USE rheology_lahar_2d, ONLY : eval_rheology_lahar_explicit,                                                        &
                eval_rheology_lahar_implicit_real,                                                                     &
                eval_rheology_lahar_implicit,                                                                          &
                eval_rheology_lahar_semi_implicit,                                                                     &
                eval_rheology_lahar_analytic
    USE rheology_empirical_2d, ONLY : eval_rheology_empirical_explicit,                                                &
                eval_rheology_empirical_implicit_real,                                                                 &
                eval_rheology_empirical_implicit,                                                                      &
                eval_rheology_empirical_analytic
    USE rheology_quadratic_2d, ONLY : eval_rheology_quadratic_explicit,                                                &
                eval_rheology_quadratic_implicit_real,                                                                 &
                eval_rheology_quadratic_implicit,                                                                      &
                eval_rheology_quadratic_analytic
    USE rheology_froude_2d, ONLY : eval_rheology_froude_explicit,                                                      &
                eval_rheology_froude_semi_implicit,                                                                    &
                eval_rheology_froude_analytic
    USE rheology_lucas_2d, ONLY : eval_rheology_lucas_explicit,                                                        &
                eval_rheology_lucas_semi_implicit,                                                                     &
                eval_rheology_lucas_analytic
    USE rheology_mui_2d, ONLY : eval_rheology_mui_explicit,                                                            &
                eval_rheology_mui_semi_implicit,                                                                       &
                eval_rheology_mui_analytic
    USE rheology_mui_voellmy_2d, ONLY : eval_rheology_mui_voellmy_explicit,                                            &
                eval_rheology_mui_voellmy_semi_implicit,                                                               &
                eval_rheology_mui_voellmy_implicit_real,                                                               &
                eval_rheology_mui_voellmy_implicit,                                                                    &
                eval_rheology_mui_voellmy_analytic

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: curvature_acceleration, constant_drag, frozen_strength
    PUBLIC :: eval_rheology_explicit, eval_rheology_semi_implicit
    PUBLIC :: eval_rheology_implicit, eval_rheology_analytic
    PUBLIC :: eval_rheology_implicit_id, eval_rheology_implicit_real_id, eval_rheology_semi_implicit_id
    PUBLIC :: limit_rheology_momentum_reversal, stop_radial_drag

CONTAINS

    !> Only constant-strength laws admit this exact conservative impulse.
    !> @brief Identify constant-strength drag.
    !> @details Select the Plastic law for the frozen impulse update.
    !> @param[in] model_id Rheology identifier.
    !> @return True when the selected law has constant strength during this step.
    PURE LOGICAL FUNCTION constant_drag(model_id)

        !> Rheology identifier.
        INTEGER, INTENT(IN) :: model_id
        constant_drag=model_id==RHEOLOGY_ID_PLASTIC
    END FUNCTION constant_drag

    !> @brief Evaluate the selected yield stress.
    !> @details Dispatch on the layer rheology using the incoming mixture state.
    !> @param[in] model_id Rheology identifier.
    !> @param[in] config Layer rheology coefficients.
    !> @param[in] state Physical state at the current stage.
    !> @return Frozen stress in Pa.
    REAL(wp) FUNCTION frozen_strength(model_id,config,state)

        !> Rheology identifier.
        INTEGER, INTENT(IN) :: model_id
        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Physical state at the current stage.
        TYPE(physical_state_real), INTENT(IN) :: state
        SELECT CASE(model_id)
        CASE(RHEOLOGY_ID_PLASTIC)
            frozen_strength=plastic_strength(config,state)
        CASE DEFAULT
            CALL fatal_error('No frozen yield strength for this rheology')
        END SELECT
    END FUNCTION frozen_strength

    !> Exact stop for an isolated radial drag step evaluated at momentum_before.
    !> The two components have the same scalar multiplier. Its sign is read
    !> from the larger input component, including equality at the stop.
    !> No products of momenta, speed cutoffs or divisions by a small component.
    !> Never apply this to a combined transport/forcing update.
    !> @brief Limit a radial momentum update at rest.
    !> @details Check the dominant incoming component for reversal and preserve the incoming
    !> direction.
    !> @param[in] momentum_before Incoming horizontal momentum vector.
    !> @param[in,out] momentum_after Updated horizontal momentum vector.
    PURE SUBROUTINE stop_radial_drag(momentum_before,momentum_after)

        !> Incoming horizontal momentum vector.
        REAL(wp), INTENT(IN) :: momentum_before(2)

        !> Updated horizontal momentum vector.
        REAL(wp), INTENT(INOUT) :: momentum_after(2)

        !> Index of the largest incoming momentum component in magnitude.
        INTEGER :: k

        !> Component transverse to the selected coordinate axis.
        INTEGER :: other

        k=MERGE(1,2,ABS(momentum_before(1))>=ABS(momentum_before(2)))
        other=3-k
        IF (momentum_before(k)==0.0_wp .OR.                                                                            &
            (momentum_before(k)>0.0_wp .AND. momentum_after(k)<=0.0_wp) .OR.                                           &
            (momentum_before(k)<0.0_wp .AND. momentum_after(k)>=0.0_wp)) THEN
            momentum_after=0.0_wp
        ELSE IF (momentum_after(k)/=momentum_before(k)) THEN
            ! Reconstruct the transverse component from the same signed factor.
            momentum_after(other)=momentum_after(k)*(momentum_before(other)/momentum_before(k))
        ELSE
            momentum_after(other)=momentum_before(other)
        END IF
    END SUBROUTINE stop_radial_drag

    !> Reject only motion reversal caused by an isolated rheology update.
    !> @brief Prevent a rheology-only momentum update from reversing the original flow.
    !> @details For nonzero input momentum, test the dot product of candidate and entry
    !> vectors. If negative, remove only the reversed component parallel to the
    !> entry vector. Perpendicular components are retained; the helper alone
    !> does not enforce collinearity or a bound on the total momentum norm.
    !> @param[in] momentum_before Two-dimensional momentum immediately before the rheology substep.
    !> @param[in,out] momentum_after Proposed momentum; its reversed projection is removed in place.
    PURE SUBROUTINE limit_rheology_momentum_reversal(momentum_before, momentum_after)

        !> Two-dimensional momentum immediately before the rheology substep.
        REAL(wp), INTENT(IN) :: momentum_before(2)

        !> Proposed momentum; its reversed projection is removed in place.
        REAL(wp), INTENT(INOUT) :: momentum_after(2)

        !> Squared norm of entry momentum.
        REAL(wp) :: initial_norm2

        !> Dot product of candidate momentum with entry momentum.
        REAL(wp) :: reversed_component

        initial_norm2=DOT_PRODUCT(momentum_before,momentum_before)
        ! No entry direction exists at rest; do not project onto a zero vector.
        IF (initial_norm2<=0.0_wp) RETURN
        reversed_component=DOT_PRODUCT(momentum_after,momentum_before)

        ! Remove only the negative parallel projection; retain perpendicular momentum.
        IF (reversed_component<0.0_wp) THEN
            momentum_after=momentum_after-                                                                             &
                (reversed_component/initial_norm2)*momentum_before

        END IF
    END SUBROUTINE limit_rheology_momentum_reversal

    !> @brief Evaluate the explicit scalar resistance coefficient for one resolved rheology source.
    !> @details Select the resolved source ID and evaluate the complete REAL rate at the
    !> supplied physical state. Invalid IDs (including a disabled law passed to this explicit entry point)
    !> terminate rather than selecting a fallback law.
    !> @param[in] config Immutable constitutive coefficients of the active layer.
    !> @param[in] model_id Pre-resolved rheology source identifier.
    !> @param[in] state Real-valued physical cell state for source evaluation.
    !> @param[in] grav_coeff Topographic gravity correction in the momentum law.
    !> @param[in] use_pore_pressure Whether effective stress includes pore pressure.
    !> @param[in] use_stochastic Whether the stochastic rheology perturbation is active.
    !> @param[in] stochastic_value Cell-local stochastic rheology multiplier.
    !> @param[out] rate Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_explicit(config,model_id, state, grav_coeff,                                              &
        use_pore_pressure, use_stochastic, stochastic_value,                                                           &
        rate)

        !> Immutable constitutive coefficients of the active layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Pre-resolved rheology source identifier.
        INTEGER, INTENT(IN) :: model_id

        !> Real-valued physical cell state for source evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Topographic gravity correction in the momentum law.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Cell-local stochastic rheology multiplier.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Whether effective stress includes pore pressure.
        LOGICAL, INTENT(IN) :: use_pore_pressure

        !> Whether the stochastic rheology perturbation is active.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Signed coefficient multiplying horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: rate

        !> Contribution of the currently selected rheological law [Pa].
        REAL(wp) :: process_rate
        rate=0.0_wp
        process_rate=0.0_wp
        ! Use the resolved source identity; no state or configuration is modified.
        SELECT CASE(model_id)
            CASE(RHEOLOGY_ID_VOELLMY)
                CALL eval_rheology_voellmy_explicit(config,state, grav_coeff, use_pore_pressure, use_stochastic,       &
                    stochastic_value, process_rate)
            CASE(RHEOLOGY_ID_PLASTIC)
                CALL eval_rheology_plastic_explicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_LAVA)
                CALL eval_rheology_lava_explicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_LAHAR)
                CALL eval_rheology_lahar_explicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_EMPIRICAL)
                CALL eval_rheology_empirical_explicit(state, process_rate)
            CASE(RHEOLOGY_ID_QUADRATIC)
                CALL eval_rheology_quadratic_explicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_FROUDE)
                CALL eval_rheology_froude_explicit(config,state, grav_coeff,                                           &
                    use_stochastic, stochastic_value, process_rate)
            CASE(RHEOLOGY_ID_LUCAS)
                CALL eval_rheology_lucas_explicit(config,state, grav_coeff,                                            &
                    use_stochastic, stochastic_value, process_rate)
            CASE(RHEOLOGY_ID_MUI)
                CALL eval_rheology_mui_explicit(config,state, grav_coeff, use_pore_pressure, process_rate)
            CASE(RHEOLOGY_ID_MUI_VOELLMY)
                CALL eval_rheology_mui_voellmy_explicit(config,state, grav_coeff, use_pore_pressure, use_stochastic,   &
                    stochastic_value, process_rate)
            CASE DEFAULT
                CALL fatal_error('Invalid rheology name in explicit dispatch')

        END SELECT
        rate=process_rate
    END SUBROUTINE eval_rheology_explicit

    !> @brief Sum frozen-state semi-implicit momentum rates for the selected rheologies.
    !> @details Resolve each source name through the catalogue and sum its REAL semi-implicit
    !> contribution at the same frozen state. No sequential update occurs.
    !> @param[in] config Canonical rheology coefficients for the current layer.
    !> @param[in] models Names of the rheology sources to evaluate.
    !> @param[in] state Frozen real physical state for this Newton evaluation.
    !> @param[in] grav_coeff Topographic gravity correction.
    !> @param[in] use_pore_pressure Whether the effective-stress correction is active.
    !> @param[in] use_stochastic Whether stochastic friction is enabled.
    !> @param[in] stochastic_value Cell-local stochastic rheology coefficient.
    !> @param[out] rate Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_semi_implicit(config,models, state, grav_coeff, use_pore_pressure, use_stochastic,        &
        stochastic_value, rate)

        !> Canonical rheology coefficients for the current layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Names of the rheology sources to evaluate.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Frozen real physical state for this Newton evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Topographic gravity correction.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Cell-local stochastic rheology coefficient.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Whether the effective-stress correction is active.
        LOGICAL, INTENT(IN) :: use_pore_pressure

        !> Whether stochastic friction is enabled.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Signed coefficient multiplying horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: rate

        !> Contribution of the currently selected rheological law [Pa].
        REAL(wp) :: process_rate
        !> Index in the ordered list of selected rheology laws.
        INTEGER :: i
        rate=0.0_wp

        ! Sum the selected rates at the same frozen or perturbed state.
        DO i=1,SIZE(models)
            process_rate = 0.0_wp

            CALL eval_rheology_semi_implicit_id(config,rheology_source_id(models(i)),state,                            &
                grav_coeff,use_pore_pressure,use_stochastic,stochastic_value,process_rate)

            rate=rate+process_rate

        END DO
    END SUBROUTINE eval_rheology_semi_implicit

    !> Frozen Newton semi-implicit dispatch with pre-resolved source identity.
    !> @brief Evaluate a frozen real rheology rate using a pre-resolved source identifier.
    !> @details Dispatch the resolved ID to the frozen basal contribution.
    !> empirical and quadratic laws have no semi-implicit component; unknown IDs
    !> terminate. Use the supplied geometry and pore-pressure flags.
    !> @param[in] config Current layer rheology coefficients.
    !> @param[in] model_id Rheology source ID resolved during configuration.
    !> @param[in] state Frozen physical state for the Newton residual.
    !> @param[in] grav_coeff Corrected gravitational acceleration factor.
    !> @param[in] use_pore_pressure Enable effective-stress pore-pressure correction.
    !> @param[in] use_stochastic Enable stochastic rheology coefficients.
    !> @param[in] stochastic_value Local stochastic coefficient for the source law.
    !> @param[out] rate Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_semi_implicit_id(config,model_id,state,grav_coeff,use_pore_pressure,                      &
            use_stochastic,stochastic_value,rate)

        !> Current layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Rheology source ID resolved during configuration.
        INTEGER, INTENT(IN) :: model_id

        !> Frozen physical state for the Newton residual.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Corrected gravitational acceleration factor.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Local stochastic coefficient for the source law.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Enable effective-stress pore-pressure correction.
        LOGICAL, INTENT(IN) :: use_pore_pressure

        !> Enable stochastic rheology coefficients.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Signed coefficient multiplying horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: rate

        !> Contribution of the currently selected rheological law [Pa].
        REAL(wp) :: process_rate
        process_rate=0.0_wp
        ! Use the resolved source identity; no state or configuration is modified.
        SELECT CASE(model_id)
            CASE(RHEOLOGY_ID_VOELLMY)
                CALL eval_rheology_voellmy_semi_implicit(config,state, grav_coeff, use_pore_pressure, process_rate)
            CASE(RHEOLOGY_ID_LAVA)
                CALL eval_rheology_lava_semi_implicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_LAHAR)
                CALL eval_rheology_lahar_semi_implicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_FROUDE)
                CALL eval_rheology_froude_semi_implicit(config,state, grav_coeff, use_stochastic, stochastic_value,    &
                    process_rate)
            CASE(RHEOLOGY_ID_LUCAS)
                CALL eval_rheology_lucas_semi_implicit(config,state, grav_coeff, use_stochastic, stochastic_value,     &
                    process_rate)
            CASE(RHEOLOGY_ID_MUI)
                CALL eval_rheology_mui_semi_implicit(config,state, grav_coeff, use_pore_pressure, process_rate)
            CASE(RHEOLOGY_ID_MUI_VOELLMY)
                CALL eval_rheology_mui_voellmy_semi_implicit(config,state, grav_coeff,                                 &
                    use_pore_pressure, process_rate)
            CASE(RHEOLOGY_ID_PLASTIC)
                CALL eval_rheology_plastic_semi_implicit(config,state,process_rate)
            CASE(RHEOLOGY_ID_NONE,RHEOLOGY_ID_EMPIRICAL,                                           &
                    RHEOLOGY_ID_QUADRATIC)
                CONTINUE
            CASE DEFAULT
                CALL fatal_error('Invalid rheology name in semi-implicit momentum-process_rate dispatch')

        END SELECT
        rate=process_rate
    END SUBROUTINE eval_rheology_semi_implicit_id

        ! Newton/complex-step contract: read-only state and coefficients; return rates only.
        ! Never advance shared inventories or geometry while evaluating this dispatch.
    !> @brief Sum complex rheology momentum rates for a Newton complex-step evaluation.
    !> @details Resolve the named sources and sum their COMPLEX implicit contributions
    !> at the same perturbed state. The caller assembles the residual and Jacobian.
    !> @param[in] config Current layer rheology coefficients.
    !> @param[in] models Names of complex-differentiated rheology laws to evaluate.
    !> @param[in] state Unmodified complex physical cell state for differentiation.
    !> @param[in] use_stochastic Whether stochastic rheology coefficients are active.
    !> @param[in] stochastic_value Frozen cell-local stochastic coefficient.
    !> @param[out] rate Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_implicit(config,models, state, use_stochastic, stochastic_value, rate)

        !> Current layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Names of complex-differentiated rheology laws to evaluate.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Unmodified complex physical cell state for differentiation.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Whether stochastic rheology coefficients are active.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Frozen cell-local stochastic coefficient.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Signed coefficient multiplying horizontal velocity [Pa s/m].
        COMPLEX(wp), INTENT(OUT) :: rate

        !> Contribution of the currently selected rheological law [Pa].
        COMPLEX(wp) :: process_rate
        !> Index in the ordered list of selected rheology laws.
        INTEGER :: i
        rate=CMPLX(0.0_wp,0.0_wp,wp)

        ! Sum the selected rates at the same frozen or perturbed state.
        DO i=1,SIZE(models)
            process_rate = CMPLX(0.0_wp,0.0_wp,wp)

            CALL eval_rheology_implicit_id(config,rheology_source_id(models(i)),state,                                 &
                use_stochastic,stochastic_value,process_rate)

            rate=rate+process_rate

        END DO
    END SUBROUTINE eval_rheology_implicit

    !> Newton complex-rate dispatch with source identity resolved at initialization.
    !> @brief Evaluate a complex rheology momentum rate using a resolved source ID.
    !> @details Dispatch the resolved ID to the active COMPLEX resistance kernel. Froude,
    !> Lucas and mu(I) have no implicit term in the Newton split. Disabled
    !> rheology contributes zero; an unknown ID is fatal.
    !> @param[in] config Current layer rheology parameters.
    !> @param[in] model_id Rheology source identifier selected during setup.
    !> @param[in] state Complex physical cell state for Jacobian differentiation.
    !> @param[in] use_stochastic Whether the stochastic coefficient is applied.
    !> @param[in] stochastic_value Frozen cell-local stochastic coefficient.
    !> @param[out] rate Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_implicit_id(config,model_id,state,use_stochastic,stochastic_value,rate)

        !> Current layer rheology parameters.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Rheology source identifier selected during setup.
        INTEGER, INTENT(IN) :: model_id

        !> Complex physical cell state for Jacobian differentiation.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Whether the stochastic coefficient is applied.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Frozen cell-local stochastic coefficient.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Signed coefficient multiplying horizontal velocity [Pa s/m].
        COMPLEX(wp), INTENT(OUT) :: rate

        !> Contribution of the currently selected rheological law [Pa].
        COMPLEX(wp) :: process_rate
        process_rate=CMPLX(0.0_wp,0.0_wp,wp)
        ! Use the resolved source identity; no state or configuration is modified.
        SELECT CASE(model_id)
            CASE(RHEOLOGY_ID_VOELLMY)
                CALL eval_rheology_voellmy_implicit(config,state, use_stochastic, stochastic_value, process_rate)
            CASE(RHEOLOGY_ID_MUI_VOELLMY)
                CALL eval_rheology_mui_voellmy_implicit(config,state, use_stochastic,                                  &
                    stochastic_value, process_rate)
            CASE(RHEOLOGY_ID_PLASTIC)
                CALL eval_rheology_plastic_implicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_LAVA)
                CALL eval_rheology_lava_implicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_LAHAR)
                CALL eval_rheology_lahar_implicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_EMPIRICAL)
                CALL eval_rheology_empirical_implicit(state, process_rate)
            CASE(RHEOLOGY_ID_QUADRATIC)
                CALL eval_rheology_quadratic_implicit(config,state, process_rate)
            CASE(RHEOLOGY_ID_NONE, RHEOLOGY_ID_FROUDE, RHEOLOGY_ID_LUCAS, RHEOLOGY_ID_MUI)
                CONTINUE
            CASE DEFAULT
                CALL fatal_error('Invalid rheology name in implicit momentum-process_rate dispatch')

        END SELECT
        rate=process_rate
    END SUBROUTINE eval_rheology_implicit_id

    !> Evaluate the implicit rheology contribution in REAL for Newton residuals.
    !> @brief Evaluate the real counterpart of a Newton rheology rate without complex conversion.
    !> @details Evaluate the REAL implicit term using the same source selection and shared
    !> algebra as the COMPLEX dispatch. This is the Newton residual path;
    !> it neither constructs a complex state nor differentiates a rate.
    !> @param[in] config Layer-specific rheology coefficients.
    !> @param[in] model_id Selected rheology source identifier.
    !> @param[in] state Real physical cell state at the Newton evaluation point.
    !> @param[in] use_stochastic Whether stochastic rheology is active.
    !> @param[in] stochastic_value Frozen stochastic coefficient.
    !> @param[out] rate Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_implicit_real_id(config,model_id,state,use_stochastic,stochastic_value,rate)

        !> Layer-specific rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Selected rheology source identifier.
        INTEGER, INTENT(IN) :: model_id

        !> Real physical cell state at the Newton evaluation point.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Whether stochastic rheology is active.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Frozen stochastic coefficient.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Signed coefficient multiplying horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: rate

        rate=0.0_wp
        ! Use the resolved source identity; no state or configuration is modified.
        SELECT CASE(model_id)
        CASE(RHEOLOGY_ID_VOELLMY)
            CALL eval_rheology_voellmy_implicit_real(config,state,use_stochastic,stochastic_value,rate)
        CASE(RHEOLOGY_ID_MUI_VOELLMY)
            CALL eval_rheology_mui_voellmy_implicit_real(config,state,use_stochastic,stochastic_value,rate)
        CASE(RHEOLOGY_ID_PLASTIC)
            CALL eval_rheology_plastic_implicit_real(config,state,rate)
        CASE(RHEOLOGY_ID_LAVA)
            CALL eval_rheology_lava_implicit_real(config,state,rate)
        CASE(RHEOLOGY_ID_LAHAR)
            CALL eval_rheology_lahar_implicit_real(config,state,rate)
        CASE(RHEOLOGY_ID_EMPIRICAL)
            CALL eval_rheology_empirical_implicit_real(state,rate)
        CASE(RHEOLOGY_ID_QUADRATIC)
            CALL eval_rheology_quadratic_implicit_real(config,state,rate)
        CASE(RHEOLOGY_ID_NONE,RHEOLOGY_ID_FROUDE,RHEOLOGY_ID_LUCAS,RHEOLOGY_ID_MUI)
            CONTINUE
        CASE DEFAULT
            CALL fatal_error('Invalid rheology ID in REAL implicit dispatch')
        END SELECT
    END SUBROUTINE eval_rheology_implicit_real_id

    !> Integrate analytic rheology without copying state in the single-law Lie case.
    !> @brief Integrate the selected analytic rheologies over one Lie source substep.
    !> @details Compose scalar speed maps at fixed slope ratio and curvature.
    !> @param[in] config Current layer rheology coefficients.
    !> @param[in] models Ordered rheology law names to integrate sequentially.
    !> @param[in] dt Positive source integration interval [s].
    !> @param[in] state Physical state before analytic momentum integration.
    !> @param[in] speed_ratio Ratio of total to horizontal speed used by friction laws.
    !> @param[in] grav_coeff Topographic gravitational correction.
    !> @param[in] curvature_acceleration Normal acceleration induced by terrain curvature.
    !> @param[in] use_pore_pressure Enable effective-stress pore correction.
    !> @param[in] use_stochastic Enable stochastic rheological coefficients.
    !> @param[in] stochastic_value Frozen local stochastic coefficient.
    !> @param[out] speed_after Horizontal speed after all supported analytic substeps.
    !> @param[out] model_supported False if any requested analytic rheology is unavailable.
    SUBROUTINE eval_rheology_analytic(config,models, dt, state, speed_ratio, grav_coeff, curvature_acceleration,       &
        use_pore_pressure, use_stochastic, stochastic_value, speed_after, model_supported)

        !> Current layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Ordered rheology law names to integrate sequentially.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Positive source integration interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Ratio of total to horizontal speed used by friction laws.
        REAL(wp), INTENT(IN) :: speed_ratio

        !> Topographic gravitational correction.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Normal acceleration induced by terrain curvature.
        REAL(wp), INTENT(IN) :: curvature_acceleration

        !> Frozen local stochastic coefficient.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Physical state before analytic momentum integration.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Enable effective-stress pore correction.
        LOGICAL, INTENT(IN) :: use_pore_pressure

        !> Enable stochastic rheological coefficients.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Horizontal speed after all supported analytic substeps.
        REAL(wp), INTENT(OUT) :: speed_after

        !> False if any requested analytic rheology is unavailable.
        LOGICAL, INTENT(OUT) :: model_supported
        REAL(wp) :: speed_before
        INTEGER :: i

        speed_after=state%mod_vel_hor
        model_supported=.TRUE.
        DO i=1,SIZE(models)
            speed_before=speed_after
            CALL dispatch_analytic_rheology(config,models(i),dt,state,speed_ratio,grav_coeff, &
                curvature_acceleration,use_pore_pressure,use_stochastic,stochastic_value, &
                speed_before,speed_after,model_supported)
            IF (.NOT.model_supported) RETURN
        END DO
    END SUBROUTINE eval_rheology_analytic

    !> Select the model-specific exact velocity flow for one frozen physical state.
    !> @brief Dispatch one analytic rheology source on the supplied frozen physical state.
    !> @details Select the model-specific velocity integrator by canonical source name.
    !> The disabled law preserves velocity; an unknown model returns false in
    !> the support flag rather than substituting another resistance.
    !> @param[in] config Layer rheology coefficients.
    !> @param[in] model Registered rheology source name to integrate.
    !> @param[in] dt Duration of this analytic Lie substep [s].
    !> @param[in] state Physical state at the start of this selected substep.
    !> @param[in] speed_ratio Ratio of total speed to horizontal speed.
    !> @param[in] grav_coeff Topographic gravitational factor.
    !> @param[in] curvature_acceleration Curvature-induced acceleration for the source law.
    !> @param[in] use_pore_pressure Whether the friction law accounts for pore pressure.
    !> @param[in] use_stochastic Whether stochastic rheology is active.
    !> @param[in] stochastic_value Local stochastic rheology coefficient.
    !> @param[in] speed_before Initial horizontal speed [m/s].
    !> @param[out] speed_after Updated horizontal speed returned by the selected law.
    !> @param[out] model_supported False when this name has no supported analytic treatment.
    SUBROUTINE dispatch_analytic_rheology(config,model,dt,state,speed_ratio,grav_coeff,curvature_acceleration,         &
        use_pore_pressure,use_stochastic,stochastic_value,speed_before,speed_after,model_supported)

        !> Layer rheology coefficients.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Registered rheology source name to integrate.
        CHARACTER(*), INTENT(IN) :: model

        !> Duration of this analytic Lie substep [s].
        REAL(wp), INTENT(IN) :: dt

        !> Ratio of total speed to horizontal speed.
        REAL(wp), INTENT(IN) :: speed_ratio

        !> Topographic gravitational factor.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Curvature-induced acceleration for the source law.
        REAL(wp), INTENT(IN) :: curvature_acceleration

        !> Local stochastic rheology coefficient.
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Physical state at the start of this selected substep.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Whether the friction law accounts for pore pressure.
        LOGICAL, INTENT(IN) :: use_pore_pressure

        !> Whether stochastic rheology is active.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Updated horizontal velocity returned by the selected law.
        REAL(wp), INTENT(IN) :: speed_before

        !> Updated horizontal speed returned by the selected law.
        REAL(wp), INTENT(OUT) :: speed_after

        !> False when this name has no supported analytic treatment.
        LOGICAL, INTENT(OUT) :: model_supported

        speed_after=speed_before
        model_supported=.TRUE.
        SELECT CASE(TRIM(model))
        CASE ('none')
            CONTINUE
        CASE ('rheology_voellmy')
            CALL eval_rheology_voellmy_analytic(config,dt, state, speed_ratio, grav_coeff, curvature_acceleration,     &
                use_pore_pressure, use_stochastic, stochastic_value, speed_before,speed_after)
        CASE ('rheology_plastic')
            CALL eval_rheology_plastic_analytic(config,dt, state, speed_ratio, speed_before,speed_after)
        CASE ('rheology_lava')
            CALL eval_rheology_lava_analytic(config,dt, state, speed_ratio, speed_before,speed_after)
        CASE ('rheology_lahar')
            CALL eval_rheology_lahar_analytic(config,dt, state, speed_ratio, speed_before,speed_after)
        CASE ('rheology_empirical')
            CALL eval_rheology_empirical_analytic(dt, state, speed_ratio, speed_before,speed_after)
        CASE ('rheology_quadratic')
            CALL eval_rheology_quadratic_analytic(config,dt, state, speed_ratio, speed_before,speed_after)
        CASE ('rheology_froude')
            CALL eval_rheology_froude_analytic(config,dt, state, speed_ratio, grav_coeff, curvature_acceleration,      &
                use_stochastic, stochastic_value, speed_before,speed_after)
        CASE ('rheology_lucas')
            CALL eval_rheology_lucas_analytic(config,dt, state, speed_ratio, grav_coeff, curvature_acceleration,       &
                use_stochastic, stochastic_value, speed_before,speed_after)
        CASE ('rheology_mui')
            CALL eval_rheology_mui_analytic(config,dt, state, speed_ratio, grav_coeff, curvature_acceleration,         &
                use_pore_pressure, speed_before,speed_after)
        CASE ('rheology_mui_voellmy')
            CALL eval_rheology_mui_voellmy_analytic(config,dt, state, speed_ratio, grav_coeff,                         &
                curvature_acceleration, use_pore_pressure, use_stochastic, stochastic_value, speed_before,speed_after)
        CASE DEFAULT
            ! Unknown names cannot select an alternative physical resistance.
            model_supported = .FALSE.

        END SELECT
    END SUBROUTINE dispatch_analytic_rheology

        !> \brief Compute curvature-induced normal acceleration.
        !> \details Contract the topographic Hessian with the horizontal velocity twice: Bxx*u**2 +
        !> 2*Bxy*u*v + Byy*v**2.
        !> \param[in] Bsecond_xx Second x derivative of topography [m^-1].
        !> \param[in] Bsecond_xy Mixed derivative of topography [m^-1].
        !> \param[in] Bsecond_yy Second y derivative of topography [m^-1].
        !> \param[in] u x velocity [m s^-1].
        !> \param[in] v y velocity [m s^-1].
        !> \return Computed acceleration for the requested model and inputs.
    PURE FUNCTION curvature_acceleration(Bsecond_xx, Bsecond_xy, Bsecond_yy,                                           &
                u, v) RESULT(acceleration)

            !> Second x derivative of topography [m^-1].
            REAL(wp), INTENT(IN) :: Bsecond_xx

            !> Mixed derivative of topography [m^-1].
            REAL(wp), INTENT(IN) :: Bsecond_xy

            !> Second y derivative of topography [m^-1].
            REAL(wp), INTENT(IN) :: Bsecond_yy

            !> x velocity [m s^-1].
            REAL(wp), INTENT(IN) :: u

            !> y velocity [m s^-1].
            REAL(wp), INTENT(IN) :: v

            !> Terrain Hessian contracted twice with horizontal velocity [m/s2].
            REAL(wp) :: acceleration

            ! The quadratic contraction includes both identical mixed-Hessian contributions.
            acceleration = Bsecond_xx*u**2 +                                                                           &
                        2.0_wp*Bsecond_xy*u*v + Bsecond_yy*v**2

    END FUNCTION curvature_acceleration

END MODULE rheology_2d
