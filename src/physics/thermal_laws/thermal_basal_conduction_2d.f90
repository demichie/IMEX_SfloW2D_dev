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

        !> Mean mobile temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Mobile-to-contact thermal resistance [m2 K/W].
        REAL(wp), INTENT(IN) :: resistance

        !> Frozen ground or deposit temperature [K].
        REAL(wp), INTENT(IN) :: external_temperature

        !> Energy gain of mobile lava per unit area and time [W/m2].
        REAL(wp), INTENT(OUT) :: rate

        !> True for an admissible finite source evaluation.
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

        !> Mean mobile temperature [K].
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Mobile-to-contact thermal resistance [m2 K/W].
        COMPLEX(wp), INTENT(IN) :: resistance

        !> Frozen ground or deposit temperature [K].
        REAL(wp), INTENT(IN) :: external_temperature

        !> Energy gain of mobile lava per unit area and time [W/m2].
        COMPLEX(wp), INTENT(OUT) :: rate

        !> True for an admissible finite source evaluation.
        LOGICAL, INTENT(OUT) :: accepted

        INCLUDE 'thermal_basal_conduction_rate.inc'

    END SUBROUTINE basal_rate_complex

    !> @brief Basal conduction has no separately treated semi-implicit contribution.
    !> @details Return an identically zero source. Basal conduction has no separately
    !> frozen semi-implicit rate in the common source interface.
    !> @param[out] rate Zero semi-implicit energy rate [W/m2].
    PURE SUBROUTINE eval_thermal_basal_conduction_semi_implicit(rate)

        !> Zero semi-implicit energy rate [W/m2].
        REAL(wp), INTENT(OUT) :: rate

        rate=0.0_wp

    END SUBROUTINE eval_thermal_basal_conduction_semi_implicit

    !> @brief Integrate the frozen-contact basal source exactly over a Lie substep.
    !> @details For frozen contact, C*dT/dt=-(T-Text)/R. The signed integrated
    !> mobile energy gain is C*(Text-T)*(1-exp(-dt/(C*R))). The opposite
    !> accepted transfer belongs to the deposit if present.
    !> @param[in] temperature Entry mean mobile temperature [K].
    !> @param[in] resistance Frozen mobile-to-contact resistance [m2 K/W].
    !> @param[in] external_temperature Frozen external temperature [K].
    !> @param[in] capacity Mobile areal heat capacity [J/(m2 K)].
    !> @param[in] interval Nonnegative substep duration [s].
    !> @param[out] rate Integrated energy gain divided by interval [W/m2]; zero at zero duration.
    !> @param[out] accepted True for an admissible finite source evaluation.
    PURE SUBROUTINE eval_thermal_basal_conduction_analytic(temperature,resistance,external_temperature,capacity,       &
        interval,rate,accepted)

        !> Entry mean mobile temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Frozen mobile-to-contact resistance [m2 K/W].
        REAL(wp), INTENT(IN) :: resistance

        !> Frozen external temperature [K].
        REAL(wp), INTENT(IN) :: external_temperature

        !> Mobile areal heat capacity [J/(m2 K)].
        REAL(wp), INTENT(IN) :: capacity

        !> Nonnegative substep duration [s].
        REAL(wp), INTENT(IN) :: interval

        !> Integrated energy gain divided by interval [W/m2]; zero at zero duration.
        REAL(wp), INTENT(OUT) :: rate

        !> True for an admissible finite source evaluation.
        LOGICAL, INTENT(OUT) :: accepted

        !> Dimensionless conductive relaxation interval dt/(C*R) [-].
        REAL(wp) :: x

        !> Signed mobile energy source at substep entry [W/m2].
        REAL(wp) :: entry_rate

        !> Mean exponential relaxation factor [-].
        REAL(wp) :: factor

        rate=0.0_wp
        ! Evaluate the entry flux before integrating the frozen-contact relaxation.
        CALL basal_rate_real(temperature,resistance,external_temperature,entry_rate,accepted)
        ! Invalid contact cannot supply a conductive source.
        IF (.NOT.accepted) RETURN
        accepted=.FALSE.
        ! Finite capacity and duration are required by the relaxation scale.
        IF (ANY(.NOT.profile_is_finite([capacity,interval]))) RETURN
        ! A nonpositive capacity or negative duration is inadmissible.
        IF (capacity<=0.0_wp .OR. interval<0.0_wp) RETURN

        ! Zero duration or thermal equilibrium leaves the initialized mean rate zero.
        IF (interval>0.0_wp .AND. entry_rate/=0.0_wp) THEN
            x=(interval/capacity)/resistance
            ! Reject a nonrepresentable relaxation interval.
            IF (.NOT.profile_is_finite(x)) RETURN

            factor=exponential_mean_factor(x)

            ! Return the exact integrated heat transfer divided by duration, avoiding energy subtraction.
            rate=entry_rate*factor
        END IF

        accepted=profile_is_finite(rate)

    END SUBROUTINE eval_thermal_basal_conduction_analytic

    !> @brief Advance one immobile lava inventory with frozen geometry and signed heat forcing.
    !> @details The input energy is the integrated accepted mobile-to-deposit conduction,
    !> not the energy of newly immobilized material, which is already in the entry inventory.
    !> The deposit has areal capacity rho_cp*hd and resistance to ground
    !> hd/(2*k_l)+m*(h+hd)/k_g. Its energy obeys a forced linear relaxation.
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

        !> Mobile lava depth at the deposit update [m], possibly zero.
        REAL(wp), INTENT(IN) :: h

        !> Positive deposited lava depth [m], or zero for an absent deposit.
        REAL(wp), INTENT(IN) :: hd

        !> Entry sensible-energy inventory after deposition [J/m2].
        REAL(wp), INTENT(IN) :: energy

        !> Signed accepted internal heat transfer during the interval [J/m2].
        REAL(wp), INTENT(IN) :: input_energy

        !> Lava volumetric heat capacity [J/(m3 K)].
        REAL(wp), INTENT(IN) :: rho_cp

        !> Prescribed ground temperature [K].
        REAL(wp), INTENT(IN) :: ground_temperature

        !> Relative ground penetration depth.
        REAL(wp), INTENT(IN) :: m

        !> Lava conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_l

        !> Ground conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_g

        !> Nonnegative thermal update interval [s].
        REAL(wp), INTENT(IN) :: interval

        !> Accepted deposit sensible-energy inventory [J/m2].
        REAL(wp), INTENT(OUT) :: energy_after

        !> Signed integrated heat loss to the ground [J/m2].
        REAL(wp), INTENT(OUT) :: ground_loss

        !> True for a finite admissible update.
        LOGICAL, INTENT(OUT) :: accepted

        !> Total effective thermal resistance [m2 K/W].
        REAL(wp) :: R_thermal

        !> Areal thermal capacity [J/(m2 K)].
        REAL(wp) :: C_thermal

        !> Deposit energy in equilibrium with the prescribed ground [J/m2].
        REAL(wp) :: equilibrium_energy

        !> Dimensionless conductive relaxation interval dt/(C*R) [-].
        REAL(wp) :: x

        !> Mean exponential relaxation factor [-].
        REAL(wp) :: factor

        !> Proposed final deposit sensible-energy inventory [J/m2].
        REAL(wp) :: candidate_energy

        !> Signed energy transferred from deposit to ground [J/m2].
        REAL(wp) :: ground_energy_loss

        accepted=.FALSE.
        ! Initialize the result to the original inventory so every rejection is non-destructive.
        energy_after=energy
        ground_loss=0.0_wp
        ! Reject nonfinite geometry, energy and thermal inputs.
        IF (ANY(.NOT.profile_is_finite([h,hd,energy,input_energy,rho_cp,ground_temperature,m,k_l,k_g,interval]))) RETURN
        ! Negative thickness or duration is inadmissible.
        IF (MIN(h,hd,interval)<0.0_wp) RETURN
        ! Positive capacities, temperatures and conductivities and the prescribed penetration ratio are required.
        IF (MIN(rho_cp,ground_temperature,k_l,k_g)<=0.0_wp .OR. m<1.0_wp) RETURN

        ! An absent deposit cannot contain or receive sensible energy.
        IF (hd==0.0_wp) THEN
            accepted=energy==0.0_wp .AND. input_energy==0.0_wp
            RETURN
        END IF

        ! A present deposit requires positive sensible energy.
        IF (energy<=0.0_wp) RETURN

        ! A zero-duration update cannot accept a nonzero integrated heat input.
        IF (interval==0.0_wp) THEN
            accepted=input_energy==0.0_wp
            RETURN
        END IF

        ! Freeze the thermal path through the deposit and underlying ground.
        R_thermal=0.5_wp*hd/k_l+m*(h+hd)/k_g
        C_thermal=rho_cp*hd
        equilibrium_energy=C_thermal*ground_temperature
        ! Reject nonfinite derived contact coefficients.
        IF (ANY(.NOT.profile_is_finite([R_thermal,C_thermal,equilibrium_energy]))) RETURN
        ! The thermal relaxation requires positive resistance and capacity.
        IF (MIN(R_thermal,C_thermal,equilibrium_energy)<=0.0_wp) RETURN
        x=(interval/C_thermal)/R_thermal
        ! Reject a nonrepresentable relaxation interval.
        IF (.NOT.profile_is_finite(x)) RETURN
        factor=exponential_mean_factor(x)

        ! Avoid subtracting nearly equal exponentials at small x and nearly
        ! equal large inventories at large x. Do not construct an unbounded
        ! equivalent forcing temperature when the conductance is small.
        ! Use the small-interval expression to avoid cancellation.
        IF (x<1.0E-3_wp) THEN
            candidate_energy=energy+factor*(input_energy+x*(equilibrium_energy-energy))
        ELSE
            candidate_energy=energy*EXP(-x)+equilibrium_energy*(1.0_wp-EXP(-x))+input_energy*factor
        END IF

        ! Do not publish a nonfinite candidate inventory.
        IF (.NOT.profile_is_finite(candidate_energy)) RETURN
        ! Reject nonpositive sensible energy without clipping the candidate.
        IF (candidate_energy<=0.0_wp) RETURN
        ! Attribute the remaining accepted inventory change to ground exchange.
        ground_energy_loss=input_energy-(candidate_energy-energy)
        ! The ground exchange must also be representable before committing the update.
        IF (.NOT.profile_is_finite(ground_energy_loss)) RETURN
        energy_after=candidate_energy
        ground_loss=ground_energy_loss
        accepted=.TRUE.

    END SUBROUTINE advance_deposit_thermal_energy

    !> @brief Evaluate the mean exponential relaxation factor without small-step cancellation.
    !> @details Use a fourth-order Taylor polynomial below x=1e-3, otherwise evaluate
    !> the direct quotient. The caller supplies a nonnegative nondimensional
    !> relaxation interval.
    !> @param[in] x Nonnegative dimensionless conductive relaxation interval.
    !> @return (1-exp(-x))/x, with the removable value one at zero.
    PURE REAL(wp) FUNCTION exponential_mean_factor(x) RESULT(factor)

        !> Nonnegative dimensionless conductive relaxation interval.
        REAL(wp), INTENT(IN) :: x

        ! Use the small-interval expression to avoid cancellation.
        IF (x<1.0E-3_wp) THEN
            factor=1.0_wp-x*(0.5_wp-x*(1.0_wp/6.0_wp-x*(1.0_wp/24.0_wp-x/120.0_wp)))
        ELSE
            factor=(1.0_wp-EXP(-x))/x
        END IF

    END FUNCTION exponential_mean_factor

END MODULE thermal_basal_conduction_2d
