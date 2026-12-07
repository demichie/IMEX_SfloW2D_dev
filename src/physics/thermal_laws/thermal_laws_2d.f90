!> @file thermal_laws_2d.f90
!> @brief Thermal dispatch and Biagioli profile coupling.
!> @details Routes uniform atmospheric rates and profiled lava thermal exchange.
!> The profiled interface obtains surface temperature and contact resistance
!> from the shared Biagioli closure; it does not independently evolve deposits.

!> @brief Dispatch thermal source models through a common four-treatment interface.
!> @details Routes uniform atmospheric rates and profiled lava thermal exchange.
!> The profiled interface obtains surface temperature and contact resistance
!> from the shared Biagioli closure; it does not independently evolve deposits.
!> Add future models in the SELECT CASE statements below.
MODULE thermal_laws_2d
    USE parameters_2d, ONLY : wp
    USE thermal_parameters_2d, ONLY : thermal_config_type, thermal_radiative_coefficient, &
            thermal_convective_coefficient
    USE diagnostics_2d, ONLY : fatal_error
    USE source_catalog_2d, ONLY : SOURCE_ID_THERMAL_COOLING,SOURCE_ID_THERMAL_BASAL_CONDUCTION
    USE biagioli_profiles, ONLY : biagioli_moments,biagioli_contact
    USE table_moments, ONLY : thin_layer_weight,profile_is_finite
    USE substrate_parameters_2d, ONLY : substrate_config_type
    USE thermal_basal_conduction_2d, ONLY : eval_thermal_basal_conduction_analytic
    USE thermal_cooling_2d, ONLY : eval_thermal_cooling_profile_analytic
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE thermal_cooling_2d, ONLY : eval_thermal_cooling_explicit,                                                      &
            eval_thermal_cooling_semi_implicit, eval_thermal_cooling_implicit,                                         &
            eval_thermal_cooling_implicit_real, eval_thermal_cooling_analytic,                                        &
            eval_thermal_cooling_from_temperature_real,eval_thermal_cooling_from_temperature_complex
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_thermal_explicit, eval_thermal_semi_implicit
    PUBLIC :: eval_thermal_implicit, eval_thermal_implicit_real, eval_thermal_analytic
    PUBLIC :: eval_thermal_implicit_temperature,eval_lava_thermal_rate,eval_lava_thermal_analytic_rate

    !> @brief Dispatch the profiled lava thermal sources in REAL or COMPLEX arithmetic.
    INTERFACE eval_lava_thermal_rate
        MODULE PROCEDURE eval_lava_thermal_rate_real,eval_lava_thermal_rate_complex
    END INTERFACE eval_lava_thermal_rate
    INTERFACE eval_thermal_implicit_temperature
        MODULE PROCEDURE eval_thermal_implicit_temperature_real
        MODULE PROCEDURE eval_thermal_implicit_temperature_complex
    END INTERFACE eval_thermal_implicit_temperature
CONTAINS

    !> @brief Evaluate the selected lava thermal sources with frozen local contact.
    !> @details The shared analytic profile supplies the surface temperature and basal flux.
    !> @param[in] h Mobile lava depth [m].
    !> @param[in] temperature Depth-mean lava temperature [K].
    !> @param[in] hd Frozen adjacent deposit thickness [m].
    !> @param[in] td Frozen adjacent deposit temperature [K], unused without deposit.
    !> @param[in] thermal Canonical layer thermal settings.
    !> @param[in] ground Canonical shared substrate configuration.
    !> @param[in] h_min Uniform activation threshold [m].
    !> @param[in] h_max Maximum supported thickness [m].
    !> @param[in] transition_ratio Full-activation depth divided by h_min.
    !> @param[in] ambient Ambient temperature [K].
    !> @param[in] cooling Whether the atmosphere source is selected and exposed.
    !> @param[in] basal Whether the basal source is selected and exposed.
    !> @param[out] rate Total selected thermal energy source [W/m2].
    !> @param[out] accepted True for an admissible local evaluation.
    !> @param[out] basal_rate Optional signed mobile basal energy rate [W/m2], separate from atmosphere.
    !> @param[in] source_cell Optional permanent bottom-source classification.
    SUBROUTINE eval_lava_thermal_rate_real(h,temperature,hd,td,thermal,ground,h_min,h_max,transition_ratio,            &
        ambient,cooling,basal,rate,accepted,basal_rate,source_cell)

        !> Mobile lava depth [m].
        REAL(wp), INTENT(IN) :: h

        !> Depth-mean lava temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Frozen adjacent deposit thickness [m].
        REAL(wp), INTENT(IN) :: hd

        !> Frozen adjacent deposit temperature [K], unused without deposit.
        REAL(wp), INTENT(IN) :: td

        !> Uniform activation threshold [m].
        REAL(wp), INTENT(IN) :: h_min

        !> Maximum supported thickness [m].
        REAL(wp), INTENT(IN) :: h_max

        !> Full-activation depth divided by h_min.
        REAL(wp), INTENT(IN) :: transition_ratio

        !> Ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Canonical layer thermal settings.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Canonical shared substrate configuration.
        TYPE(substrate_config_type), INTENT(IN) :: ground

        !> Whether the atmosphere source is selected and exposed.
        LOGICAL, INTENT(IN) :: cooling

        !> Whether the basal source is selected and exposed.
        LOGICAL, INTENT(IN) :: basal

        !> Total selected thermal energy source [W/m2].
        REAL(wp), INTENT(OUT) :: rate

        !> True for an admissible local evaluation.
        LOGICAL, INTENT(OUT) :: accepted

        !> Optional signed mobile basal energy rate [W/m2], separate from atmosphere.
        REAL(wp), OPTIONAL, INTENT(OUT) :: basal_rate

        !> Optional permanent bottom-source classification.
        LOGICAL, OPTIONAL, INTENT(IN) :: source_cell

        !> True for a permanent bottom-injection cell.
        LOGICAL :: is_source

        !> Thin-layer activation weight of the nonuniform profile [-].
        REAL(wp) :: profile_weight

        !> Normalized bulk moments returned by the Biagioli closure [-].
        REAL(wp) :: bulk_moments(4)

        !> Normalized boundary velocity and temperature factors returned by the closure [-].
        REAL(wp) :: boundary_factors(4)

        !> Signed basal heat flux out of the mobile lava [W/m2].
        REAL(wp) :: flux_basal

        !> Signed atmospheric energy gain of mobile lava [W/m2].
        REAL(wp) :: cooling_rate

        INCLUDE 'lava_thermal_rate.inc'

    END SUBROUTINE eval_lava_thermal_rate_real

    !> @brief Evaluate the selected lava thermal sources with frozen local contact.
    !> @details The shared analytic profile supplies the surface temperature and basal flux.
    !> @param[in] h Mobile lava depth [m].
    !> @param[in] temperature Depth-mean lava temperature [K].
    !> @param[in] hd Frozen adjacent deposit thickness [m].
    !> @param[in] td Frozen adjacent deposit temperature [K], unused without deposit.
    !> @param[in] thermal Canonical layer thermal settings.
    !> @param[in] ground Canonical shared substrate configuration.
    !> @param[in] h_min Uniform activation threshold [m].
    !> @param[in] h_max Maximum supported thickness [m].
    !> @param[in] transition_ratio Full-activation depth divided by h_min.
    !> @param[in] ambient Ambient temperature [K].
    !> @param[in] cooling Whether the atmosphere source is selected and exposed.
    !> @param[in] basal Whether the basal source is selected and exposed.
    !> @param[out] rate Total selected thermal energy source [W/m2].
    !> @param[out] accepted True for an admissible local evaluation.
    !> @param[out] basal_rate Optional signed mobile basal energy rate [W/m2], separate from atmosphere.
    !> @param[in] source_cell Optional permanent bottom-source classification.
    SUBROUTINE eval_lava_thermal_rate_complex(h,temperature,hd,td,thermal,ground,h_min,h_max,transition_ratio,         &
        ambient,cooling,basal,rate,accepted,basal_rate,source_cell)

        !> Mobile lava depth [m].
        COMPLEX(wp), INTENT(IN) :: h

        !> Depth-mean lava temperature [K].
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Frozen adjacent deposit thickness [m].
        REAL(wp), INTENT(IN) :: hd

        !> Frozen adjacent deposit temperature [K], unused without deposit.
        REAL(wp), INTENT(IN) :: td

        !> Uniform activation threshold [m].
        REAL(wp), INTENT(IN) :: h_min

        !> Maximum supported thickness [m].
        REAL(wp), INTENT(IN) :: h_max

        !> Full-activation depth divided by h_min.
        REAL(wp), INTENT(IN) :: transition_ratio

        !> Ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Canonical layer thermal settings.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Canonical shared substrate configuration.
        TYPE(substrate_config_type), INTENT(IN) :: ground

        !> Whether the atmosphere source is selected and exposed.
        LOGICAL, INTENT(IN) :: cooling

        !> Whether the basal source is selected and exposed.
        LOGICAL, INTENT(IN) :: basal

        !> Total selected thermal energy source [W/m2].
        COMPLEX(wp), INTENT(OUT) :: rate

        !> True for an admissible local evaluation.
        LOGICAL, INTENT(OUT) :: accepted

        !> Optional signed mobile basal energy rate [W/m2], separate from atmosphere.
        COMPLEX(wp), OPTIONAL, INTENT(OUT) :: basal_rate

        !> Optional permanent bottom-source classification.
        LOGICAL, OPTIONAL, INTENT(IN) :: source_cell

        !> True for a permanent bottom-injection cell.
        LOGICAL :: is_source

        !> Thin-layer activation weight of the nonuniform profile [-].
        COMPLEX(wp) :: profile_weight

        !> Normalized bulk moments returned by the Biagioli closure [-].
        COMPLEX(wp) :: bulk_moments(4)

        !> Normalized boundary velocity and temperature factors returned by the closure [-].
        COMPLEX(wp) :: boundary_factors(4)

        !> Signed basal heat flux out of the mobile lava [W/m2].
        COMPLEX(wp) :: flux_basal

        !> Signed atmospheric energy gain of mobile lava [W/m2].
        COMPLEX(wp) :: cooling_rate

        INCLUDE 'lava_thermal_rate.inc'

    END SUBROUTINE eval_lava_thermal_rate_complex

    !> @brief Integrate one selected profiled lava thermal source over a frozen-contact interval.
    !> @details With frozen geometry, basal conduction relaxes the mean temperature
    !> toward the external contact temperature. Atmospheric exchange acts on the
    !> affine effective surface temperature of the Biagioli closure. Each source
    !> returns a mean sensible-energy flux over the substep. Permanent bottom
    !> source cells use uniform atmospheric exchange and no basal conduction.
    !> @param[in] model_id Registered atmospheric or basal source ID.
    !> @param[in] h Mobile lava thickness [m].
    !> @param[in] temperature Entry depth-mean lava temperature [K].
    !> @param[in] hd Frozen deposit thickness [m].
    !> @param[in] td Frozen deposit temperature [K], unused without deposit.
    !> @param[in] thermal Canonical layer thermal settings.
    !> @param[in] ground Canonical substrate settings.
    !> @param[in] h_min Uniform activation threshold [m].
    !> @param[in] h_max Maximum supported thickness [m].
    !> @param[in] transition_ratio Full-activation depth divided by h_min.
    !> @param[in] ambient Ambient temperature [K].
    !> @param[in] capacity Mobile areal heat capacity [J/(m2 K)].
    !> @param[in] interval Nonnegative substep duration [s].
    !> @param[in] source_cell Optional permanent bottom-source classification.
    !> @param[out] rate Accepted mean energy gain [W/m2].
    !> @param[out] accepted True for an admissible initial and final profile.
    SUBROUTINE eval_lava_thermal_analytic_rate(model_id,h,temperature,hd,td,thermal,ground,h_min,h_max,                &
        transition_ratio,ambient,capacity,interval,rate,accepted,source_cell)

        !> Registered atmospheric or basal source ID.
        INTEGER, INTENT(IN) :: model_id

        !> Mobile lava thickness [m].
        REAL(wp), INTENT(IN) :: h

        !> Entry depth-mean lava temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Frozen deposit thickness [m].
        REAL(wp), INTENT(IN) :: hd

        !> Frozen deposit temperature [K], unused without deposit.
        REAL(wp), INTENT(IN) :: td

        !> Uniform activation threshold [m].
        REAL(wp), INTENT(IN) :: h_min

        !> Maximum supported thickness [m].
        REAL(wp), INTENT(IN) :: h_max

        !> Full-activation depth divided by h_min.
        REAL(wp), INTENT(IN) :: transition_ratio

        !> Ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Mobile areal heat capacity [J/(m2 K)].
        REAL(wp), INTENT(IN) :: capacity

        !> Nonnegative substep duration [s].
        REAL(wp), INTENT(IN) :: interval

        !> Canonical layer thermal settings.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Canonical substrate settings.
        TYPE(substrate_config_type), INTENT(IN) :: ground

        !> Accepted mean energy gain [W/m2].
        REAL(wp), INTENT(OUT) :: rate

        !> True for an admissible initial and final profile.
        LOGICAL, INTENT(OUT) :: accepted

        !> Optional permanent bottom-source classification.
        LOGICAL, OPTIONAL, INTENT(IN) :: source_cell

        !> True for a permanent bottom-injection cell.
        LOGICAL :: is_source

        !> Total effective thermal resistance [m2 K/W].
        REAL(wp) :: R_thermal

        !> Mobile basal thermal resistance contribution [m2 K/W].
        REAL(wp) :: R_thermal_basal

        !> Mobile upper temperature-response resistance [m2 K/W].
        REAL(wp) :: R_thermal_upper

        !> Frozen adjacent deposit or prescribed ground temperature [K].
        REAL(wp) :: T_contact

        !> Thin-layer activation weight of the nonuniform profile [-].
        REAL(wp) :: profile_weight

        !> Normalized bulk moments returned by the Biagioli closure [-].
        REAL(wp) :: bulk_moments(4)

        !> Normalized boundary velocity and temperature factors returned by the closure [-].
        REAL(wp) :: boundary_factors(4)

        !> Signed basal heat flux out of the mobile lava [W/m2].
        REAL(wp) :: flux_basal

        !> Mean mobile temperature after the selected thermal substep [K].
        REAL(wp) :: T_after

        rate=0.0_wp
        accepted=.FALSE.
        ! Reject nonfinite state or integration scales.
        IF (ANY(.NOT.profile_is_finite([h,temperature,capacity,interval]))) RETURN
        ! The profile is supported only within its depth domain and for nonnegative duration.
        IF (h<0.0_wp .OR. h>h_max .OR. interval<0.0_wp) RETURN

        ! Dry cells or zero-duration substeps have no mobile thermal update.
        IF (h==0.0_wp .OR. interval==0.0_wp) THEN
            accepted=.TRUE.
            RETURN
        END IF

        ! Positive absolute temperature and areal capacity are required for wet-cell integration.
        IF (temperature<=0.0_wp .OR. capacity<=0.0_wp) RETURN
        is_source=.FALSE.
        IF (PRESENT(source_cell)) is_source=source_cell

        ! Permanent bottom-source cells use uniform atmospheric exchange and no basal conduction.
        IF (is_source) THEN
            SELECT CASE (model_id)
            CASE (SOURCE_ID_THERMAL_BASAL_CONDUCTION)
                accepted=.TRUE.
            CASE (SOURCE_ID_THERMAL_COOLING)
                CALL eval_thermal_cooling_analytic(temperature,interval,capacity,                                      &
                    thermal_radiative_coefficient(thermal),thermal_convective_coefficient(thermal),                    &
                    ambient,T_after)
                rate=capacity*(T_after-temperature)/interval
                accepted=profile_is_finite(rate) .AND. T_after>0.0_wp
            END SELECT
            RETURN
        END IF

        ! Evaluate the frozen thin-layer activation weight.
        profile_weight=thin_layer_weight(h,h_min,transition_ratio)
        CALL biagioli_moments(h,temperature,hd,td,ground%T_ground,thermal%enne,thermal%emme,                           &
            thermal%thermal_conductivity,ground%thermal_conductivity,profile_weight,bulk_moments, &
                boundary_factors,flux_basal,accepted)
        ! Propagate a rejected profile, contact or conductive update without accepting the source.
        IF (.NOT.accepted) RETURN
        ! Obtain the frozen resistances and the actual external contact temperature.
        CALL biagioli_contact(h,hd,td,ground%T_ground,thermal%enne,thermal%emme,thermal%thermal_conductivity,          &
            ground%thermal_conductivity,R_thermal,R_thermal_basal,R_thermal_upper, &
                T_contact,accepted)
        ! Propagate a rejected profile, contact or conductive update without accepting the source.
        IF (.NOT.accepted) RETURN

        SELECT CASE (model_id)
        CASE (SOURCE_ID_THERMAL_BASAL_CONDUCTION)
            CALL eval_thermal_basal_conduction_analytic(temperature,R_thermal,T_contact,capacity,          &
                interval,rate,accepted)
            ! Propagate a rejected profile, contact or conductive update without accepting the source.
            IF (.NOT.accepted) RETURN
            ! Recover mean temperature from the integrated basal energy source.
            T_after=temperature+interval*rate/capacity
        CASE (SOURCE_ID_THERMAL_COOLING)
            ! Use the effective affine surface temperature, not the depth mean, for atmospheric exchange.
            CALL eval_thermal_cooling_profile_analytic(temperature,interval,capacity,                                  &
                thermal_radiative_coefficient(thermal),thermal_convective_coefficient(thermal),ambient,                &
                profile_weight*R_thermal_upper/R_thermal,T_contact,T_after)
            rate=capacity*(T_after-temperature)/interval
        ! Unknown thermal source IDs cannot select a fallback physical law.
        CASE DEFAULT
            accepted=.FALSE.
            RETURN
        END SELECT

        ! Validate the final profile before accepting the mean energy source.
        CALL biagioli_moments(h,T_after,hd,td,ground%T_ground,thermal%enne,thermal%emme,                     &
            thermal%thermal_conductivity,ground%thermal_conductivity,profile_weight,bulk_moments, &
                boundary_factors,flux_basal,accepted)
        accepted=accepted .AND. profile_is_finite(rate)

    END SUBROUTINE eval_lava_thermal_analytic_rate

    !> Thermal-only Newton groups use the same cooling formula without a
    !> heavyweight physical state. Full-state interfaces remain supported.
    !> @param[in] thermal Immutable layer thermal configuration.
    !> @brief Dispatch the REAL thermal-only Newton source for a supplied temperature.
    !> @details Dispatch atmospheric exchange by resolved source ID, deriving both
    !> coefficients from the layer configuration. Other IDs are fatal here.
    !> @param[in] model_id Selected thermal source model.
    !> @param[in] t Local mixture temperature [K].
    !> @param[in] ambient Ambient temperature.
    !> @param[out] rate Signed sensible-energy source per horizontal area [W/m2].
    SUBROUTINE eval_thermal_implicit_temperature_real(model_id,T,thermal,ambient,rate)

        !> Selected thermal source model.
        INTEGER, INTENT(IN) :: model_id

        !> Local mixture temperature [K].
        REAL(wp), INTENT(IN) :: T

        !> Ambient temperature.
        REAL(wp), INTENT(IN) :: ambient

        !> Immutable layer thermal configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Signed sensible-energy source per horizontal area [W/m2].
        REAL(wp), INTENT(OUT) :: rate

        SELECT CASE(model_id)
        CASE(SOURCE_ID_THERMAL_COOLING)
            CALL eval_thermal_cooling_from_temperature_real(T,thermal_radiative_coefficient(thermal), &
                thermal_convective_coefficient(thermal),ambient,rate)
        ! Unknown thermal source IDs cannot select a fallback physical law.
        CASE DEFAULT
            CALL fatal_error('Unknown REAL thermal model ID')
        END SELECT
    END SUBROUTINE eval_thermal_implicit_temperature_real

    !> @brief Evaluate COMPLEX thermal-only Newton rate without building a full state.
    !> @details Use the same temperature-only dispatch with complex temperature, supplying
    !> the Jacobian path without constructing a full physical state.
    !> @param[in] thermal Immutable layer thermal configuration.
    !> @param[in] model_id Selected thermal source model.
    !> @param[in] t Local mixture temperature [K].
    !> @param[in] ambient Ambient temperature.
    !> @param[out] rate Signed sensible-energy source per horizontal area [W/m2].
    SUBROUTINE eval_thermal_implicit_temperature_complex(model_id,T,thermal,ambient,rate)

        !> Selected thermal source model.
        INTEGER, INTENT(IN) :: model_id

        !> Local mixture temperature [K].
        COMPLEX(wp), INTENT(IN) :: T

        !> Ambient temperature.
        REAL(wp), INTENT(IN) :: ambient

        !> Immutable layer thermal configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Signed sensible-energy source per horizontal area [W/m2].
        COMPLEX(wp), INTENT(OUT) :: rate

        SELECT CASE(model_id)
        CASE(SOURCE_ID_THERMAL_COOLING)
            CALL eval_thermal_cooling_from_temperature_complex(T,thermal_radiative_coefficient(thermal), &
                thermal_convective_coefficient(thermal),ambient,rate)
        ! Unknown thermal source IDs cannot select a fallback physical law.
        CASE DEFAULT
            CALL fatal_error('Unknown COMPLEX thermal model ID')
        END SELECT
    END SUBROUTINE eval_thermal_implicit_temperature_complex

    !> @brief Dispatch and sum explicit thermal sources.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] model_id Canonical thermal source model identifier.
    !> @param[in] state Real physical cell state.
    !> @param[in] thermal Read-only thermal configuration of this layer.
    !> @param[in] ambient Ambient temperature [K].
    !> @param[out] rate Assembled real thermal source rate.
    SUBROUTINE eval_thermal_explicit(model_id,state,thermal,ambient,rate)

        !> Canonical thermal source model identifier.
        INTEGER, INTENT(IN) :: model_id

        !> Real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Read-only thermal configuration of this layer.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Assembled real thermal source rate.
        REAL(wp), INTENT(OUT) :: rate

        !> Signed energy contribution of one selected thermal source [W/m2].
        REAL(wp) :: process_rate
        rate=0.0_wp

        SELECT CASE (model_id)
        CASE (SOURCE_ID_THERMAL_COOLING)
            CALL eval_thermal_cooling_explicit(state,thermal_radiative_coefficient(thermal), &
                thermal_convective_coefficient(thermal),ambient,process_rate)
        ! Unknown thermal source IDs cannot select a fallback physical law.
        CASE DEFAULT
            CALL fatal_error('Unknown explicit thermal model ID')

        END SELECT
        rate=process_rate
    END SUBROUTINE eval_thermal_explicit

    !> @brief Dispatch and sum semi-implicit thermal contributions.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] models Canonical thermal source names.
    !> @param[in] state Real physical cell state.
    !> @param[out] rate Assembled real thermal source rate.
    SUBROUTINE eval_thermal_semi_implicit(models,state,rate)

        !> Canonical thermal source names.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Assembled real thermal source rate.
        REAL(wp), INTENT(OUT) :: rate

        !> Signed energy contribution of one selected thermal source [W/m2].
        REAL(wp) :: process_rate

        !> Index in the ordered thermal source list.
        INTEGER :: i
        rate=0.0_wp

        ! Evaluate selected rates at one state or compose selected thermal maps in list order, as appropriate.
        DO i=1,SIZE(models)

        SELECT CASE (TRIM(models(i)))
        CASE ('thermal_cooling')
            CALL eval_thermal_cooling_semi_implicit(state,process_rate)
        ! Unknown thermal source IDs cannot select a fallback physical law.
        CASE DEFAULT
            CALL fatal_error('Unknown semi-implicit thermal model: '//TRIM(models(i)))

        END SELECT

        rate=rate+process_rate

        END DO
    END SUBROUTINE eval_thermal_semi_implicit

    ! Complex-step source evaluation is side-effect free with respect to
    ! substrate, topography and other shared integration state.
    !> @brief Dispatch and sum complex thermal contributions for Newton.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] model_id Canonical thermal source model identifier.
    !> @param[in] state Complex physical cell state.
    !> @param[in] thermal Read-only thermal configuration of this layer.
    !> @param[in] ambient Ambient temperature [K].
    !> @param[out] rate Assembled complex thermal source rate.
    SUBROUTINE eval_thermal_implicit(model_id,state,thermal,ambient,rate)

        !> Canonical thermal source model identifier.
        INTEGER, INTENT(IN) :: model_id

        !> Complex physical cell state.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Read-only thermal configuration of this layer.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Assembled complex thermal source rate.
        COMPLEX(wp), INTENT(OUT) :: rate

        !> Signed energy contribution of one selected thermal source [W/m2].
        COMPLEX(wp) :: process_rate
        rate=CMPLX(0.0_wp,0.0_wp,wp)

        SELECT CASE (model_id)
        CASE (SOURCE_ID_THERMAL_COOLING)
            CALL eval_thermal_cooling_implicit(state,thermal_radiative_coefficient(thermal), &
                thermal_convective_coefficient(thermal),ambient,process_rate)
        ! Unknown thermal source IDs cannot select a fallback physical law.
        CASE DEFAULT
            CALL fatal_error('Unknown implicit thermal model ID')

        END SELECT
        rate=process_rate
    END SUBROUTINE eval_thermal_implicit

    !> REAL implicit source for Newton residual evaluation.
    !> @brief Dispatch REAL implicit thermal rates for Newton residuals.
    !> @details Dispatch the REAL implicit atmospheric rate using the same coefficients
    !> as its COMPLEX counterpart. Unknown IDs terminate execution.
    !> @param[in] thermal Immutable layer thermal configuration.
    !> @param[in] model_id Selected thermal source model.
    !> @param[in] state Local physical state.
    !> @param[in] ambient Ambient temperature.
    !> @param[out] rate Signed sensible-energy source per horizontal area [W/m2].
    SUBROUTINE eval_thermal_implicit_real(model_id,state,thermal,ambient,rate)

        !> Selected thermal source model.
        INTEGER, INTENT(IN) :: model_id

        !> Local physical state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Ambient temperature.
        REAL(wp), INTENT(IN) :: ambient

        !> Immutable layer thermal configuration.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Signed sensible-energy source per horizontal area [W/m2].
        REAL(wp), INTENT(OUT) :: rate

        SELECT CASE(model_id)
        CASE(SOURCE_ID_THERMAL_COOLING)
            CALL eval_thermal_cooling_implicit_real(state,thermal_radiative_coefficient(thermal), &
                thermal_convective_coefficient(thermal),ambient,rate)
        ! Unknown thermal source IDs cannot select a fallback physical law.
        CASE DEFAULT
            CALL fatal_error('Unknown REAL implicit thermal model ID')
        END SELECT
    END SUBROUTINE eval_thermal_implicit_real

    !> @brief Advance thermal temperature analytically over the given interval.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] models Canonical thermal source names.
    !> @param[in] initial_temperature Frozen mixture temperature; no full physical state is required.
    !> @param[in] interval Analytic substep duration [s].
    !> @param[in] heat_capacity Thermal capacity of the frozen mixture.
    !> @param[in] thermal Read-only thermal configuration of this layer.
    !> @param[in] ambient Ambient temperature [K].
    !> @param[out] temperature_after Temperature after the thermal substep [K].
    SUBROUTINE eval_thermal_analytic(models,initial_temperature,interval,heat_capacity,                               &
            thermal,ambient,temperature_after)

        !> Canonical thermal source names.
        CHARACTER(*), INTENT(IN) :: models(:)

        !> Frozen mixture temperature; no full physical state is required.
        REAL(wp), INTENT(IN) :: initial_temperature

        !> Analytic substep duration [s].
        REAL(wp), INTENT(IN) :: interval

        !> Thermal capacity of the frozen mixture.
        REAL(wp), INTENT(IN) :: heat_capacity

        !> Ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Read-only thermal configuration of this layer.
        TYPE(thermal_config_type), INTENT(IN) :: thermal

        !> Temperature after the thermal substep [K].
        REAL(wp), INTENT(OUT) :: temperature_after

        !> Mean temperature entering the next selected thermal substep [K].
        REAL(wp) :: T_before

        !> Index in the ordered thermal source list.
        INTEGER :: i
        temperature_after=initial_temperature

        ! Evaluate selected rates at one state or compose selected thermal maps in list order, as appropriate.
        DO i=1,SIZE(models)
            T_before=temperature_after

        SELECT CASE (TRIM(models(i)))
        CASE ('thermal_cooling')
            CALL eval_thermal_cooling_analytic(T_before,interval,heat_capacity,                              &
                thermal_radiative_coefficient(thermal),thermal_convective_coefficient(thermal), &
                ambient,temperature_after)
        ! Unknown thermal source IDs cannot select a fallback physical law.
        CASE DEFAULT
            CALL fatal_error('Unknown analytic thermal model: '//TRIM(models(i)))

        END SELECT

        END DO
    END SUBROUTINE eval_thermal_analytic

END MODULE thermal_laws_2d
