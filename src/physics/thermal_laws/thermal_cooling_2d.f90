!> @file thermal_cooling_2d.f90
!> @brief Atmospheric radiative and convective exchange for lava.
!> @details Implements signed energy flux and frozen-capacity temperature integration.
!> For uniform temperature T, C*dT/dt=-a*(T**4-Ta**4)-b*(T-Ta).
!> The profiled variant transforms the same equation to surface temperature
!> for a frozen affine thermal contact.

!> @brief Radiative and convective cooling source model with exact integration.
!> @details Implements signed energy flux and frozen-capacity temperature integration.
!> For uniform temperature T, C*dT/dt=-a*(T**4-Ta**4)-b*(T-Ta).
!> The profiled variant transforms the same equation to surface temperature
!> for a frozen affine thermal contact.
MODULE thermal_cooling_2d
    USE parameters_2d, ONLY : wp
    USE diagnostics_2d, ONLY : fatal_error
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_thermal_cooling_explicit, eval_thermal_cooling_semi_implicit
    PUBLIC :: eval_thermal_cooling_implicit, eval_thermal_cooling_implicit_real, eval_thermal_cooling_analytic
    PUBLIC :: eval_thermal_cooling_from_temperature_real, eval_thermal_cooling_from_temperature_complex
    PUBLIC :: eval_thermal_cooling_profile_analytic
CONTAINS

    !> @brief Evaluate radiative and convective energy cooling in real arithmetic.
    !> @details Sum the REAL implicit rate and deliberately zero semi-implicit term at
    !> the input state. Return energy source per horizontal area [W/m2], not a
    !> temperature increment.
    !> @param[in] state Local real physical state.
    !> @param[in] radiative Radiative exchange coefficient per horizontal area [W/(m2 K4)].
    !> @param[in] convective Convective exchange coefficient per horizontal area [W/(m2 K)].
    !> @param[in] ambient Ambient temperature [K].
    !> @param[out] rate Thermal source rate.
    SUBROUTINE eval_thermal_cooling_explicit(state,radiative,convective,ambient,rate)

        !> Local real physical state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Radiative exchange coefficient per horizontal area [W/(m2 K4)].
        REAL(wp), INTENT(IN) :: radiative

        !> Convective exchange coefficient per horizontal area [W/(m2 K)].
        REAL(wp), INTENT(IN) :: convective

        !> Ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Thermal source rate.
        REAL(wp), INTENT(OUT) :: rate

        !> Semi-implicit atmospheric energy source, identically zero [W/m2].
        REAL(wp) :: semi_rate

        !> Implicit atmospheric energy source [W/m2].
        REAL(wp) :: implicit_rate
        ! Evaluate both partitions at the same state; this does not advance temperature.
        CALL eval_thermal_cooling_semi_implicit(state,semi_rate)
        CALL eval_thermal_cooling_implicit_real(state,radiative,convective,ambient,implicit_rate)
        rate=semi_rate+implicit_rate
    END SUBROUTINE eval_thermal_cooling_explicit

    !> @brief Return the zero semi-implicit component of the cooling model.
    !> @details Return zero because atmospheric exchange belongs to the implicit part
    !> of the Newton split. Retain the common numerical interface.
    !> @param[in] state Local real physical state.
    !> @param[out] rate Zero thermal semi-implicit rate.
    SUBROUTINE eval_thermal_cooling_semi_implicit(state,rate)

        !> Local real physical state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Zero thermal semi-implicit rate.
        REAL(wp), INTENT(OUT) :: rate

        rate=0.0_wp
    END SUBROUTINE eval_thermal_cooling_semi_implicit

    !> @brief Evaluate differentiable complex radiative and convective cooling.
    !> @details Use the shared fourth-power and linear temperature differences to compute
    !> signed energy flux, retaining complex-step perturbations.
    !> @param[in] state Local complex physical state.
    !> @param[in] radiative Radiative exchange coefficient per horizontal area [W/(m2 K4)].
    !> @param[in] convective Convective exchange coefficient per horizontal area [W/(m2 K)].
    !> @param[in] ambient Ambient temperature [K].
    !> @param[out] rate Complex thermal source rate.
    SUBROUTINE eval_thermal_cooling_implicit(state,radiative,convective,ambient,rate)

        !> Local complex physical state.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Radiative exchange coefficient per horizontal area [W/(m2 K4)].
        REAL(wp), INTENT(IN) :: radiative

        !> Convective exchange coefficient per horizontal area [W/(m2 K)].
        REAL(wp), INTENT(IN) :: convective

        !> Ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Complex thermal source rate.
        COMPLEX(wp), INTENT(OUT) :: rate

        !> Entry or local temperature [K].
        COMPLEX(wp) :: temperature
        ! Use the supplied cell temperature with the common signed exchange expression.
        temperature=state%T
        INCLUDE 'thermal_cooling_rate.inc'
    END SUBROUTINE eval_thermal_cooling_implicit

    !> Evaluate exactly the same implicit contribution in REAL for explicit assembly.
    !> @brief Evaluate the implicit thermal cooling rate in REAL arithmetic.
    !> @details Evaluate the identical flux as the COMPLEX variant using REAL temperature.
    !> The source can heat a state colder than ambient.
    !> @param[in] state Local physical state.
    !> @param[in] radiative Radiative exchange coefficient per horizontal area [W/(m2 K4)].
    !> @param[in] convective Convective exchange coefficient per horizontal area [W/(m2 K)].
    !> @param[in] ambient Ambient temperature.
    !> @param[out] rate Signed sensible-energy source per horizontal area [W/m2].
    SUBROUTINE eval_thermal_cooling_implicit_real(state,radiative,convective,ambient,rate)

        !> Local physical state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Radiative exchange coefficient per horizontal area [W/(m2 K4)].
        REAL(wp), INTENT(IN) :: radiative

        !> Convective exchange coefficient per horizontal area [W/(m2 K)].
        REAL(wp), INTENT(IN) :: convective

        !> Ambient temperature.
        REAL(wp), INTENT(IN) :: ambient

        !> Signed sensible-energy source per horizontal area [W/m2].
        REAL(wp), INTENT(OUT) :: rate

        !> Entry or local temperature [K].
        REAL(wp) :: temperature
        ! Use the supplied cell temperature with the common signed exchange expression.
        temperature=state%T
        INCLUDE 'thermal_cooling_rate.inc'
    END SUBROUTINE eval_thermal_cooling_implicit_real

    !> Evaluate the identical cooling law from temperature alone, so thermal-
    !> only Newton groups do not construct a full REAL or COMPLEX physical state.
    !> @brief Evaluate thermal cooling from a REAL temperature without a full physical state.
    !> @details Evaluate the same signed atmospheric energy flux directly from temperature.
    !> Thermal-only Newton residuals need not construct a full physical state.
    !> @param[in] temperature Flow temperature.
    !> @param[in] radiative Radiative exchange coefficient per horizontal area [W/(m2 K4)].
    !> @param[in] convective Convective exchange coefficient per horizontal area [W/(m2 K)].
    !> @param[in] ambient Ambient temperature.
    !> @param[out] rate Signed sensible-energy source per horizontal area [W/m2].
    SUBROUTINE eval_thermal_cooling_from_temperature_real(temperature,radiative,convective,ambient,rate)

        !> Flow temperature.
        REAL(wp), INTENT(IN) :: temperature

        !> Radiative exchange coefficient per horizontal area [W/(m2 K4)].
        REAL(wp), INTENT(IN) :: radiative

        !> Convective exchange coefficient per horizontal area [W/(m2 K)].
        REAL(wp), INTENT(IN) :: convective

        !> Ambient temperature.
        REAL(wp), INTENT(IN) :: ambient

        !> Signed sensible-energy source per horizontal area [W/m2].
        REAL(wp), INTENT(OUT) :: rate

        INCLUDE 'thermal_cooling_rate.inc'
    END SUBROUTINE eval_thermal_cooling_from_temperature_real

    !> @brief Evaluate thermal cooling from COMPLEX temperature for Newton/complex-step.
    !> @details Evaluate the same flux with complex temperature for thermal-only Newton.
    !> Ambient temperature and transfer coefficients are frozen.
    !> @param[in] temperature Flow temperature.
    !> @param[in] radiative Radiative exchange coefficient per horizontal area [W/(m2 K4)].
    !> @param[in] convective Convective exchange coefficient per horizontal area [W/(m2 K)].
    !> @param[in] ambient Ambient temperature.
    !> @param[out] rate Signed sensible-energy source per horizontal area [W/m2].
    SUBROUTINE eval_thermal_cooling_from_temperature_complex(temperature,radiative,convective,ambient,rate)

        !> Flow temperature.
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Radiative exchange coefficient per horizontal area [W/(m2 K4)].
        REAL(wp), INTENT(IN) :: radiative

        !> Convective exchange coefficient per horizontal area [W/(m2 K)].
        REAL(wp), INTENT(IN) :: convective

        !> Ambient temperature.
        REAL(wp), INTENT(IN) :: ambient

        !> Signed sensible-energy source per horizontal area [W/m2].
        COMPLEX(wp), INTENT(OUT) :: rate

        INCLUDE 'thermal_cooling_rate.inc'
    END SUBROUTINE eval_thermal_cooling_from_temperature_complex

    !> @brief Advance temperature under frozen-coefficient exact cooling.
    !> @details Require finite positive temperatures and areal heat capacity, nonnegative
    !> interval and exchange coefficients. Return entry temperature for zero
    !> forcing or interval. Pure convection uses exponential relaxation. With
    !> radiation, nondimensionalize by ambient temperature, factor the quartic
    !> and invert its separated time primitive by bisection between entry and
    !> ambient temperatures. The signed update cannot cross ambient.
    !> @param[in] initial_temperature Frozen initial mixture temperature [K].
    !> @param[in] interval Nonnegative cooling interval [s].
    !> @param[in] heat_capacity Positive mixture thermal capacity.
    !> @param[in] radiative Nonnegative radiative cooling coefficient.
    !> @param[in] convective Nonnegative convective cooling coefficient.
    !> @param[in] ambient Positive ambient temperature [K].
    !> @param[out] temperature_after Temperature following cooling interval [K].
    SUBROUTINE eval_thermal_cooling_analytic(initial_temperature,interval,heat_capacity, &
            radiative,convective,ambient,temperature_after)

        !> Frozen initial mixture temperature [K].
        REAL(wp), INTENT(IN) :: initial_temperature

        !> Nonnegative cooling interval [s].
        REAL(wp), INTENT(IN) :: interval

        !> Positive mixture thermal capacity.
        REAL(wp), INTENT(IN) :: heat_capacity

        !> Nonnegative radiative cooling coefficient.
        REAL(wp), INTENT(IN) :: radiative

        !> Nonnegative convective cooling coefficient.
        REAL(wp), INTENT(IN) :: convective

        !> Positive ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Temperature following cooling interval [K].
        REAL(wp), INTENT(OUT) :: temperature_after

        !> Entry or local temperature [K].
        REAL(wp) :: temperature

        !> Ratio of convective to radiative exchange scales [-].
        REAL(wp) :: beta

        !> Negative real root of the nondimensional cooling cubic [-].
        REAL(wp) :: cubic_root

        !> Lower nondimensional root-search bracket [-].
        REAL(wp) :: lower

        !> Upper nondimensional root-search bracket [-].
        REAL(wp) :: upper

        !> Trial nondimensional root within the bracket [-].
        REAL(wp) :: midpoint

        !> Separated cooling-time primitive at entry temperature ratio [-].
        REAL(wp) :: initial_primitive

        !> Primitive value after the prescribed elapsed time [-].
        REAL(wp) :: target_primitive

        !> Primitive evaluated at the trial temperature ratio [-].
        REAL(wp) :: midpoint_primitive

        !> Elapsed time scaled by radiative exchange and heat capacity [-].
        REAL(wp) :: scaled_elapsed_time

        !> Arithmetic convergence tolerance for the temperature-ratio bracket [-].
        REAL(wp) :: tolerance

        !> Bisection iteration index.
        INTEGER :: iteration

        ! Initialize the scalar state before validating the cooling law.
        temperature = initial_temperature

        IF (.NOT. ieee_is_finite(temperature) .OR.                                                                     &
            .NOT. ieee_is_finite(interval) .OR.                                                                        &
            .NOT. ieee_is_finite(heat_capacity) .OR.                                                                   &
            .NOT. ieee_is_finite(radiative) .OR.                                                                       &
            .NOT. ieee_is_finite(convective) .OR.                                                                      &
            .NOT. ieee_is_finite(ambient)) THEN
            CALL fatal_error('Nonfinite input to exact lava cooling integrator')

        END IF

        IF (temperature .LE. 0.0_wp .OR. ambient .LE. 0.0_wp) THEN
            CALL fatal_error('Nonpositive temperature in exact lava cooling integrator')

        END IF

        IF (interval .LT. 0.0_wp .OR. heat_capacity .LE. 0.0_wp) THEN
            CALL fatal_error('Invalid time or heat capacity in exact lava cooling integrator')

        END IF

        IF (radiative .LT. 0.0_wp .OR.                                                                                 &
            convective .LT. 0.0_wp) THEN
            CALL fatal_error('Negative cooling coefficient in exact lava cooling integrator')

        END IF

        temperature_after = temperature
        ! Zero duration, zero exchange or equilibrium leaves temperature unchanged.
        IF (interval .EQ. 0.0_wp .OR.                                                                                  &
            (radiative .EQ. 0.0_wp .AND.                                                                               &
            convective .EQ. 0.0_wp) .OR.                                                                               &
            temperature .EQ. ambient) RETURN

        ! Pure convection has a closed exponential relaxation map.
        IF (radiative .EQ. 0.0_wp) THEN
            temperature_after = ambient + (temperature -                                                               &
                ambient) * EXP(-convective *                                                                           &
                interval / heat_capacity)
            RETURN

        END IF

        ! Scale the quartic equation by ambient temperature and the radiative coefficient.
        beta = convective / (radiative *                                                                               &
            ambient**3)

        IF (.NOT. ieee_is_finite(beta)) THEN
            CALL fatal_error('Cooling coefficient ratio overflow in lava integrator')

        END IF

        ! Factor the cubic remaining after extracting the ambient equilibrium root.
        CALL lava_cooling_cubic_root(beta, cubic_root)

        ! Evaluate the separated primitive at the initial temperature ratio.
        initial_primitive = lava_cooling_time_primitive(                                                               &
            temperature / ambient, beta, cubic_root)
        scaled_elapsed_time = radiative * ambient**3 *                                                                 &
            interval / heat_capacity

        ! An unrepresentably large positive elapsed scale is treated as ambient equilibrium.
        IF (.NOT. ieee_is_finite(scaled_elapsed_time)) THEN
            temperature_after = ambient
            RETURN

        END IF

        ! Subtract the scaled elapsed time from the initial primitive.
        target_primitive = initial_primitive - scaled_elapsed_time

        ! Bracket the solution between the initial temperature and ambient equilibrium.
        IF (temperature .GT. ambient) THEN
            lower = 1.0_wp
            upper = temperature / ambient
        ELSE
            lower = temperature / ambient
            upper = 1.0_wp

        END IF

        tolerance = 8.0_wp * EPSILON(1.0_wp) *                                                                         &
            MAX(1.0_wp, ABS(lower), ABS(upper))

        ! Invert the elapsed-time primitive without crossing thermal equilibrium.
        DO iteration = 1, 256
            midpoint = lower + 0.5_wp * (upper - lower)
            ! Terminate when no interior midpoint is representable or the bracket meets tolerance.
            IF (midpoint .EQ. lower .OR. midpoint .EQ. upper .OR.                                                      &
                ABS(upper - lower) .LE. tolerance) EXIT

            ! Avoid the logarithmic singularity of the primitive at exact equilibrium.
            IF (midpoint .EQ. 1.0_wp) THEN

                IF (temperature .GT. ambient) THEN
                    lower = midpoint
                ELSE
                    upper = midpoint

                END IF

                ! Continue with the adjusted bracket without evaluating the singular primitive.
                CYCLE

            END IF

            ! Evaluate the primitive only away from thermal equilibrium.
            midpoint_primitive = lava_cooling_time_primitive(midpoint, beta,                                           &
                cubic_root)

            IF (temperature .GT. ambient) THEN

                ! On the hot branch the primitive increases with temperature ratio.
                IF (midpoint_primitive .LT. target_primitive) THEN
                    lower = midpoint
                ELSE
                    upper = midpoint

                END IF
            ELSE
                ! On the cold branch the primitive decreases with temperature ratio.
                IF (midpoint_primitive .GT. target_primitive) THEN
                    lower = midpoint
                ELSE
                    upper = midpoint

                END IF

            END IF

        END DO

        IF (iteration .GT. 256) THEN
            CALL fatal_error('Exact lava cooling inversion failed to converge')

        END IF

        midpoint = lower + 0.5_wp * (upper - lower)
        ! Recover dimensional temperature and bound it by the entry and equilibrium values.
        temperature_after = ambient * midpoint

        IF (temperature .GT. ambient) THEN
            temperature_after = MAX(ambient,                                                                           &
                MIN(temperature, temperature_after))
        ELSE
            temperature_after = MIN(ambient,                                                                           &
                MAX(temperature, temperature_after))

        END IF

    END SUBROUTINE eval_thermal_cooling_analytic

    !> @brief Integrate atmospheric exchange with an affine effective surface temperature.
    !> @details For frozen contact, Ts=T+a*(T-Text). The existing exact scalar
    !>          integrator advances Ts with capacity C/(1+a), then recovers the mean.
    !> @param[in] initial_temperature Mean mobile temperature [K].
    !> @param[in] interval Nonnegative substep duration [s].
    !> @param[in] heat_capacity Mobile areal heat capacity [J/(m2 K)].
    !> @param[in] radiative Radiative coefficient.
    !> @param[in] convective Convective coefficient.
    !> @param[in] ambient Ambient temperature [K].
    !> @param[in] surface_response Coefficient a=omega*r_top/resistance.
    !> @param[in] external_temperature Frozen ground or deposit temperature [K].
    !> @param[out] temperature_after Mean mobile temperature after atmospheric exchange [K].
    SUBROUTINE eval_thermal_cooling_profile_analytic(initial_temperature,interval,heat_capacity,radiative,             &
        convective,ambient,surface_response,external_temperature,temperature_after)

        !> Mean mobile temperature [K].
        REAL(wp), INTENT(IN) :: initial_temperature

        !> Nonnegative substep duration [s].
        REAL(wp), INTENT(IN) :: interval

        !> Mobile areal heat capacity [J/(m2 K)].
        REAL(wp), INTENT(IN) :: heat_capacity

        !> Radiative coefficient.
        REAL(wp), INTENT(IN) :: radiative

        !> Convective coefficient.
        REAL(wp), INTENT(IN) :: convective

        !> Ambient temperature [K].
        REAL(wp), INTENT(IN) :: ambient

        !> Coefficient a=omega*r_top/resistance.
        REAL(wp), INTENT(IN) :: surface_response

        !> Frozen ground or deposit temperature [K].
        REAL(wp), INTENT(IN) :: external_temperature

        !> Mean mobile temperature after atmospheric exchange [K].
        REAL(wp), INTENT(OUT) :: temperature_after

        !> Effective upper-profile temperature at substep entry [K].
        REAL(wp) :: surface_before

        !> Effective upper-profile temperature after atmospheric exchange [K].
        REAL(wp) :: surface_after

        IF (.NOT.ieee_is_finite(surface_response) .OR. .NOT.ieee_is_finite(external_temperature))                      &
            CALL fatal_error('Nonfinite profiled atmospheric contact')
        IF (surface_response<0.0_wp .OR. external_temperature<=0.0_wp .OR. initial_temperature<=0.0_wp)                &
            CALL fatal_error('Invalid profiled atmospheric contact')

        ! The uniform-profile limit reduces exactly to the original scalar cooling law.
        IF (surface_response==0.0_wp) THEN
            CALL eval_thermal_cooling_analytic(initial_temperature,interval,heat_capacity,radiative,convective,        &
                ambient,temperature_after)
            RETURN
        END IF

        ! Transform the frozen affine surface response into the scalar temperature variable.
        surface_before=initial_temperature+surface_response*(initial_temperature-external_temperature)
        CALL eval_thermal_cooling_analytic(surface_before,interval,heat_capacity/(1.0_wp+surface_response),            &
            radiative,convective,ambient,surface_after)
        ! Recover the mean temperature from the accepted surface-temperature change.
        temperature_after=initial_temperature+(surface_after-surface_before)/(1.0_wp+surface_response)

    END SUBROUTINE eval_thermal_cooling_profile_analytic

    !> @brief Find the negative cubic root needed by the exact cooling integral.
    !> @details The factor remaining after extracting x-1 from the quartic
    !> cooling law is x**3+x**2+x+1+beta. It has a unique negative real root
    !> for beta>=0. This root defines the remaining quadratic factor.
    !> @param[in] beta Nondimensional positive cooling-law ratio.
    !> @param[out] root Selected negative root of the cooling cubic.
    SUBROUTINE lava_cooling_cubic_root(beta, root)

        !> Nondimensional positive cooling-law ratio.
        REAL(wp), INTENT(IN) :: beta

        !> Selected negative root of the cooling cubic.
        REAL(wp), INTENT(OUT) :: root

        !> Lower nondimensional root-search bracket [-].
        REAL(wp) :: lower

        !> Upper nondimensional root-search bracket [-].
        REAL(wp) :: upper

        !> Trial nondimensional root within the bracket [-].
        REAL(wp) :: midpoint

        !> Scaling factor for the negative cubic root [-].
        REAL(wp) :: scale

        !> Scaled cooling cubic evaluated at the trial root [-].
        REAL(wp) :: polynomial

        !> Bisection iteration index.
        INTEGER :: iteration

        ! For pure radiation the negative cubic root is exactly minus one.
        IF (beta .EQ. 0.0_wp) THEN
            root = -1.0_wp
            RETURN

        END IF

        ! Scale the cubic-root bracket before evaluating its polynomial.
        scale = MAX(1.0_wp, (1.0_wp + beta)**(1.0_wp / 3.0_wp))
        lower = -2.0_wp
        upper = -1.0_wp / scale

        DO iteration = 1, 256
            midpoint = lower + 0.5_wp * (upper - lower)
            ! Terminate when no interior midpoint is representable or the bracket meets tolerance.
            IF (midpoint .EQ. lower .OR. midpoint .EQ. upper) EXIT
            ! Evaluate the scaled monotone cubic without forming large unscaled powers.
            polynomial = midpoint**3 + midpoint**2/scale + midpoint/scale**2 +                                         &
                1.0_wp

            IF (polynomial .LT. 0.0_wp) THEN
                lower = midpoint
            ELSE
                upper = midpoint

            END IF

        END DO

        IF (iteration .GT. 256) THEN
            CALL fatal_error('Cooling cubic root calculation failed to converge')

        END IF

        root = scale * (lower + 0.5_wp * (upper - lower))

    END SUBROUTINE lava_cooling_cubic_root

    !> @brief Evaluate the exact cooling-time integral primitive.
    !> @details Integrate 1/((x-1)*(x**3+x**2+x+1+beta)) by partial fractions using
    !> the negative cubic root and remaining quadratic factor. The caller
    !> excludes x=1, where equilibrium has a logarithmic singularity.
    !> @param[in] x Dimensionless temperature ratio.
    !> @param[in] beta Nondimensional coefficient of convective cooling.
    !> @param[in] cubic_root Negative root of the integral cubic.
    !> @return Integral primitive evaluated at the supplied temperature ratio.
    PURE FUNCTION lava_cooling_time_primitive(x, beta, cubic_root) RESULT(value)

        !> Dimensionless temperature ratio.
        REAL(wp), INTENT(IN) :: x

        !> Nondimensional coefficient of convective cooling.
        REAL(wp), INTENT(IN) :: beta

        !> Negative root of the integral cubic.
        REAL(wp), INTENT(IN) :: cubic_root

        !> Dimensionless cooling-time primitive [-].
        REAL(wp) :: value

        !> Linear coefficient of the remaining monic quadratic factor [-].
        REAL(wp) :: quadratic_linear

        !> Constant coefficient of the remaining monic quadratic factor [-].
        REAL(wp) :: quadratic_constant

        !> Quantity 4*c-b**2 for the remaining quadratic factor [-].
        REAL(wp) :: discriminant

        !> Partial-fraction residue at ambient equilibrium x=1 [-].
        REAL(wp) :: ambient_residue

        !> Partial-fraction residue at the negative cubic root [-].
        REAL(wp) :: cubic_root_residue

        !> Linear numerator coefficient over the quadratic factor [-].
        REAL(wp) :: quadratic_numerator_linear

        !> Constant numerator coefficient over the quadratic factor [-].
        REAL(wp) :: quadratic_numerator_constant

        !> Remaining constant numerator after extracting the quadratic derivative [-].
        REAL(wp) :: residual

        ! Divide the cubic by its known negative-root factor.
        quadratic_linear = 1.0_wp + cubic_root
        quadratic_constant = 1.0_wp + cubic_root + cubic_root**2
        discriminant = 4.0_wp * quadratic_constant - quadratic_linear**2

        ! Construct the partial-fraction coefficients at equilibrium, the negative root and the quadratic factor.
        ambient_residue = 1.0_wp / (4.0_wp + beta)
        cubic_root_residue = 1.0_wp / ((cubic_root - 1.0_wp) *                                                         &
            (3.0_wp * cubic_root**2 + 2.0_wp * cubic_root + 1.0_wp))
        quadratic_numerator_linear = -ambient_residue - cubic_root_residue
        quadratic_numerator_constant = -ambient_residue * (cubic_root + 2.0_wp) -                                      &
            cubic_root_residue * (2.0_wp * cubic_root + 1.0_wp)
        ! Separate the numerator proportional to the derivative of the quadratic.
        residual = quadratic_numerator_constant - 0.5_wp * quadratic_numerator_linear * quadratic_linear

        ! Combine logarithmic and arctangent primitives; the caller excludes equilibrium.
        value = ambient_residue * LOG(ABS(x - 1.0_wp)) +                                                               &
            cubic_root_residue * LOG(ABS(x - cubic_root)) +                                                            &
            0.5_wp * quadratic_numerator_linear * LOG(x**2 + quadratic_linear*x +                                      &
            quadratic_constant) + 2.0_wp * residual / SQRT(discriminant) *                                             &
            ATAN((2.0_wp*x + quadratic_linear) / SQRT(discriminant))

    END FUNCTION lava_cooling_time_primitive

    ! All public model treatments take a physical state; scalar calculations are private.

END MODULE thermal_cooling_2d
