!> @file thermal_basal_conduction_2d.f90
!> @brief Conductive heat exchange of mobile and immobile lava.
!> @details Uses signed contact resistance and frozen areal heat capacities.
!> Accepted mobile-to-deposit energy is passed to the deposit update,
!> which accounts separately for ground exchange.

!> @brief Cell-local conductive exchange of mobile lava with ground or deposit.
!> @details Uses signed contact resistance and frozen areal heat capacities.
!> Accepted mobile-to-deposit energy is passed to the deposit update,
!> which accounts separately for ground exchange.
MODULE thermal_basal_conduction_2d
    USE parameters_2d, ONLY : wp
    USE table_moments, ONLY : profile_is_finite
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_thermal_basal_conduction_explicit,eval_thermal_basal_conduction_semi_implicit
    PUBLIC :: eval_thermal_basal_conduction_implicit,eval_thermal_basal_conduction_analytic
    PUBLIC :: advance_deposit_thermal_energy

    !> @brief Explicit evaluation uses the same real source as the Newton residual.
    INTERFACE eval_thermal_basal_conduction_explicit
        MODULE PROCEDURE basal_rate_real
    END INTERFACE eval_thermal_basal_conduction_explicit

    !> @brief Shared REAL/COMPLEX implicit conductive source.
    INTERFACE eval_thermal_basal_conduction_implicit
        MODULE PROCEDURE basal_rate_real,basal_rate_complex
    END INTERFACE eval_thermal_basal_conduction_implicit

CONTAINS

    !> @brief Evaluate the signed basal energy source using the shared contact resistance.
    !> @details Validate positive finite temperatures and resistance, then return
    !> -(T-Text)/R in W/m2. Reject invalid contact with accepted=false.
    !> @param[in] temperature Mean mobile temperature [K].
    !> @param[in] resistance Mobile-to-contact thermal resistance [m2 K/W].
    !> @param[in] external_temperature Frozen ground or deposit temperature [K].
    !> @param[out] rate Energy gain of mobile lava per unit area and time [W/m2].
    !> @param[out] accepted True for an admissible finite source evaluation.
    PURE SUBROUTINE basal_rate_real(temperature,resistance,external_temperature,rate,accepted)
        REAL(wp), INTENT(IN) :: temperature,resistance
        REAL(wp), INTENT(IN) :: external_temperature
        REAL(wp), INTENT(OUT) :: rate
        LOGICAL, INTENT(OUT) :: accepted

        INCLUDE 'thermal_basal_conduction_rate.inc'

    END SUBROUTINE basal_rate_real

    !> @brief Evaluate the signed basal energy source using the shared contact resistance.
    !> @details Apply the identical resistance law with COMPLEX temperature and resistance.
    !> Real parts select admissibility; external temperature remains fixed.
    !> @param[in] temperature Mean mobile temperature [K].
    !> @param[in] resistance Mobile-to-contact thermal resistance [m2 K/W].
    !> @param[in] external_temperature Frozen ground or deposit temperature [K].
    !> @param[out] rate Energy gain of mobile lava per unit area and time [W/m2].
    !> @param[out] accepted True for an admissible finite source evaluation.
    PURE SUBROUTINE basal_rate_complex(temperature,resistance,external_temperature,rate,accepted)
        COMPLEX(wp), INTENT(IN) :: temperature,resistance
        REAL(wp), INTENT(IN) :: external_temperature
        COMPLEX(wp), INTENT(OUT) :: rate
        LOGICAL, INTENT(OUT) :: accepted

        INCLUDE 'thermal_basal_conduction_rate.inc'

    END SUBROUTINE basal_rate_complex

    !> @brief Basal conduction has no separately treated semi-implicit contribution.
    !> @details Return an identically zero source. Basal conduction has no separately
    !> frozen semi-implicit rate in the common source interface.
    !> @param[out] rate Zero semi-implicit energy rate [W/m2].
    PURE SUBROUTINE eval_thermal_basal_conduction_semi_implicit(rate)
        REAL(wp), INTENT(OUT) :: rate

        rate=0.0_wp

    END SUBROUTINE eval_thermal_basal_conduction_semi_implicit

    !> @brief Integrate the frozen-contact basal source exactly over a Lie substep.
    !> @details Return the time-averaged rate without subtracting nearly equal energies.
    !>          The opposite accepted discrete transfer belongs to the deposit if present.
    !> @param[in] temperature Entry mean mobile temperature [K].
    !> @param[in] resistance Frozen mobile-to-contact resistance [m2 K/W].
    !> @param[in] external_temperature Frozen external temperature [K].
    !> @param[in] capacity Mobile areal heat capacity [J/(m2 K)].
    !> @param[in] interval Nonnegative substep duration [s].
    !> @param[out] rate Integrated energy gain divided by interval [W/m2]; zero at zero duration.
    !> @param[out] accepted True for an admissible finite source evaluation.
    PURE SUBROUTINE eval_thermal_basal_conduction_analytic(temperature,resistance,external_temperature,capacity,       &
        interval,rate,accepted)
        REAL(wp), INTENT(IN) :: temperature,resistance,external_temperature,capacity,interval
        REAL(wp), INTENT(OUT) :: rate
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: x,instantaneous,factor

        rate=0.0_wp
        CALL basal_rate_real(temperature,resistance,external_temperature,instantaneous,accepted)
        IF (.NOT.accepted) RETURN
        accepted=.FALSE.
        IF (ANY(.NOT.profile_is_finite([capacity,interval]))) RETURN
        IF (capacity<=0.0_wp .OR. interval<0.0_wp) RETURN

        IF (interval>0.0_wp .AND. instantaneous/=0.0_wp) THEN
            x=(interval/capacity)/resistance
            IF (.NOT.profile_is_finite(x)) RETURN

            factor=exponential_mean_factor(x)

            rate=instantaneous*factor
        END IF

        accepted=profile_is_finite(rate)

    END SUBROUTINE eval_thermal_basal_conduction_analytic

    !> @brief Advance one immobile lava inventory with frozen geometry and signed heat forcing.
    !> @details The input energy is the integrated accepted mobile-to-deposit conduction,
    !> not the energy of newly immobilized material, which is already in the entry inventory.
    !> A rejected update never returns a changed inventory. No clipping is performed.
    !> Use resistance hd/(2*k_l)+m*(h+hd)/k_g and capacity rho_cp*hd.
    !> Integrate constant accepted mobile heat input and exponential relaxation
    !> toward ground equilibrium. Ground loss is input energy minus the observed
    !> inventory change; publish only a finite positive candidate.
    !> @param[in] h Mobile lava depth at the deposit update [m], possibly zero.
    !> @param[in] hd Positive deposited lava depth [m], or zero for an absent deposit.
    !> @param[in] energy Entry sensible-energy inventory after deposition [J/m2].
    !> @param[in] input_energy Signed accepted internal heat transfer during the interval [J/m2].
    !> @param[in] rho_cp Lava volumetric heat capacity [J/(m3 K)].
    !> @param[in] ground_temperature Prescribed ground temperature [K].
    !> @param[in] m Relative ground penetration depth.
    !> @param[in] k_l Lava conductivity [W/(m K)].
    !> @param[in] k_g Ground conductivity [W/(m K)].
    !> @param[in] interval Nonnegative thermal update interval [s].
    !> @param[out] energy_after Accepted deposit sensible-energy inventory [J/m2].
    !> @param[out] ground_loss Signed integrated heat loss to the ground [J/m2].
    !> @param[out] accepted True for a finite admissible update.
    PURE SUBROUTINE advance_deposit_thermal_energy(h,hd,energy,input_energy,rho_cp,ground_temperature,m,k_l,k_g,       &
        interval,energy_after,ground_loss,accepted)
        REAL(wp), INTENT(IN) :: h,hd,energy,input_energy,rho_cp,ground_temperature,m,k_l,k_g,interval
        REAL(wp), INTENT(OUT) :: energy_after,ground_loss
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: resistance,capacity,equilibrium_energy,x,factor,candidate,loss

        accepted=.FALSE.
        energy_after=energy
        ground_loss=0.0_wp
        IF (ANY(.NOT.profile_is_finite([h,hd,energy,input_energy,rho_cp,ground_temperature,m,k_l,k_g,interval]))) RETURN
        IF (MIN(h,hd,interval)<0.0_wp) RETURN
        IF (MIN(rho_cp,ground_temperature,k_l,k_g)<=0.0_wp .OR. m<1.0_wp) RETURN

        IF (hd==0.0_wp) THEN
            accepted=energy==0.0_wp .AND. input_energy==0.0_wp
            RETURN
        END IF

        IF (energy<=0.0_wp) RETURN

        IF (interval==0.0_wp) THEN
            accepted=input_energy==0.0_wp
            RETURN
        END IF

        ! Freeze the thermal path through the deposit and underlying ground.
        resistance=0.5_wp*hd/k_l+m*(h+hd)/k_g
        capacity=rho_cp*hd
        equilibrium_energy=capacity*ground_temperature
        IF (ANY(.NOT.profile_is_finite([resistance,capacity,equilibrium_energy]))) RETURN
        IF (MIN(resistance,capacity,equilibrium_energy)<=0.0_wp) RETURN
        x=(interval/capacity)/resistance
        IF (.NOT.profile_is_finite(x)) RETURN
        factor=exponential_mean_factor(x)

        ! Avoid subtracting nearly equal exponentials at small x and nearly
        ! equal large inventories at large x. Do not construct an unbounded
        ! equivalent forcing temperature when the conductance is small.
        IF (x<1.0E-3_wp) THEN
            candidate=energy+factor*(input_energy+x*(equilibrium_energy-energy))
        ELSE
            candidate=energy*EXP(-x)+equilibrium_energy*(1.0_wp-EXP(-x))+input_energy*factor
        END IF

        IF (.NOT.profile_is_finite(candidate)) RETURN
        IF (candidate<=0.0_wp) RETURN
        ! Attribute the remaining accepted inventory change to ground exchange.
        loss=input_energy-(candidate-energy)
        IF (.NOT.profile_is_finite(loss)) RETURN
        energy_after=candidate
        ground_loss=loss
        accepted=.TRUE.

    END SUBROUTINE advance_deposit_thermal_energy

    !> @brief Evaluate the mean exponential relaxation factor without small-step cancellation.
    !> @details Use a fourth-order Taylor polynomial below x=1e-3, otherwise evaluate
    !> the direct quotient. The caller supplies a nonnegative nondimensional
    !> relaxation interval.
    !> @param[in] x Nonnegative dimensionless conductive relaxation interval.
    !> @return (1-exp(-x))/x, with the removable value one at zero.
    PURE REAL(wp) FUNCTION exponential_mean_factor(x) RESULT(factor)
        REAL(wp), INTENT(IN) :: x

        IF (x<1.0E-3_wp) THEN
            factor=1.0_wp-x*(0.5_wp-x*(1.0_wp/6.0_wp-x*(1.0_wp/24.0_wp-x/120.0_wp)))
        ELSE
            factor=(1.0_wp-EXP(-x))/x
        END IF

    END FUNCTION exponential_mean_factor

END MODULE thermal_basal_conduction_2d
