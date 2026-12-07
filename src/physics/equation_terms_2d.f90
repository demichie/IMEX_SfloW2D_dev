!> @file equation_terms_2d.f90
!> @brief Inertial flux and reduced characteristic-wave kernels.
!> @details Supplies cell/trace-level inertial fluxes, signed buoyancy coefficients
!> and directional characteristic estimates to the spatial HP-PCCU operator.
!> Hydrostatic pressure is handled exclusively by nonconservative paths.

!********************************************************************************
!> \brief Inertial transport, buoyancy and directional wave estimates.
!> \details Hydrostatic pressure is represented by the nonconservative spatial path,
!> while the conservative flux contains only advective transport. Nonuniform
!> vertical profiles modify the advective moments and the reduced wave pair;
!> the latter freezes the moments and omits the remaining coupled equations.
!********************************************************************************

MODULE equation_terms_2d

    USE parameters_2d, ONLY : wp,n_eqns,n_vars,n_solid,n_add_gas
    USE parameters_2d, ONLY : idx_h,idx_u,idx_v,idx_T,idx_totMassEqn
    USE parameters_2d, ONLY : idx_solid_first,idx_solid_last,idx_add_gas_first,idx_add_gas_last
    USE constitutive_parameters_2d, ONLY : grav,rho_a_amb
    USE diagnostics_2d, ONLY : fatal_error
    USE state_mixture, ONLY : evaluate_mixture_density
    USE state_composition, ONLY : normalize_face_composition

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: eval_local_speeds_direction,eval_reduced_profile_speeds
    PUBLIC :: eval_inertial_flux, eval_hydrostatic_coefficient

CONTAINS

    !******************************************************************************
    !> \brief Evaluate conservative transport without the hydrostatic pressure term.
    !> @details The inertial flux of conservative component Q_i is C_i*U_n*Q_i,
    !> with C_i the dimensionless advective moment and U_n the normal geometrical
    !> velocity. Uniform profiles have C_i=1. Hydrostatic pressure belongs solely
    !> to the nonconservative spatial path; numerical dry states have zero flux.
    !>
    !> \param[in] qcj Local conservative state vector associated with qpj.
    !> \param[in] qpj Local physical state of length n_vars with component mass fractions.
    !> \param[in] dir Cartesian flux direction: 1 for x, 2 for y.
    !> \param[out] flux Conservative flux vector, one entry per balance equation.
    !******************************************************************************

    !> @param[in] coefficients Optional dimensionless advective corrections from the same direct map.
    SUBROUTINE eval_inertial_flux(qcj,qpj,dir,flux,coefficients)

        !> Local conservative state vector associated with qpj.
        REAL(wp), INTENT(IN) :: qcj(n_vars)

        !> Local physical state of length n_vars with component mass fractions.
        REAL(wp), INTENT(IN) :: qpj(n_vars)

        !> Cartesian flux direction: 1 for x, 2 for y.
        INTEGER, INTENT(IN) :: dir

        !> Conservative flux vector, one entry per balance equation.
        REAL(wp), INTENT(OUT) :: flux(n_eqns)

        !> Optional dimensionless advective corrections from the same direct map.
        REAL(wp), INTENT(IN), OPTIONAL :: coefficients(n_eqns)

        !> Geometrical Cartesian velocity normal to the selected face [m/s].
        REAL(wp) :: vel_normal

        flux = 0.0_wp
        ! A numerically dry trace has no resolved advective transport; retain zero flux.
        IF ( qpj(idx_h) .LE. EPSILON(1.0_wp) ) RETURN

        ! Select the normal velocity component; the transverse momentum still travels with it.
        SELECT CASE ( dir )
        CASE ( 1 )
            vel_normal = qpj(idx_u)
        CASE ( 2 )
            vel_normal = qpj(idx_v)
        CASE DEFAULT
            ERROR STOP 'eval_inertial_flux: invalid direction'

        END SELECT

        ! Apply each component's advective moment, or use the uniform-profile flux when absent.
        IF (PRESENT(coefficients)) THEN
            flux = (vel_normal*coefficients) * qcj(1:n_eqns)
        ELSE
            flux = vel_normal * qcj(1:n_eqns)
        END IF

    END SUBROUTINE eval_inertial_flux

    !******************************************************************************
    !> \brief Derive reduced gravity and the pressure coefficient Gamma from a physical state.
    !> @details The buoyancy coefficient is Gamma=rho_m*gprime=(rho_m-rho_a)*g,
    !> with rho_m given by the mixture EOS and rho_a the ambient density.
    !> The signed coefficient belongs to the hydrostatic pressure closure,
    !> and is derived from the finalized primitive trace rather than reconstructed independently.
    !>
    !> \param[in] qpj Local physical state of length n_vars with component mass fractions.
    !> \param[out] reduced_gravity Buoyancy-reduced gravitational acceleration g prime [m s^-2].
    !> \param[out] gamma Hydrostatic pressure coefficient \f$\Gamma=\rho_mg'\f$
    !>                   [kg m^-2 s^-2].
    !******************************************************************************

    SUBROUTINE eval_hydrostatic_coefficient(qpj,reduced_gravity,gamma)

        !> Local physical state of length n_vars with component mass fractions.
        REAL(wp), INTENT(IN) :: qpj(n_vars)

        !> Buoyancy-reduced gravitational acceleration g prime [m s^-2].
        REAL(wp), INTENT(OUT) :: reduced_gravity

        !> Hydrostatic pressure coefficient \f$\Gamma=\rho_mg'\f$ [kg m^-2 s^-2].
        REAL(wp), INTENT(OUT) :: gamma

        !> Mixture density evaluated from the finalized primitive trace [kg/m3].
        REAL(wp) :: rho_m

        ! Recompute the signed buoyancy from the same finalized primitive trace used by the flux.
        CALL eval_spatial_buoyancy(qpj,rho_m,reduced_gravity)
        ! Keep the density factor in the hydrostatic path coefficient, not in an additional pressure flux.
        gamma = rho_m * reduced_gravity

    END SUBROUTINE eval_hydrostatic_coefficient

    !> \brief Shared characteristic-speed calculation for a Cartesian direction.
    !> \details The uniform path retains the shallow-flow bounds and the existing
    !>          negative-buoyancy treatment. Nonuniform coefficients select the
    !>          provisional frozen-coefficient mass/normal-momentum pair. A negative
    !>          reduced radicand is then an explicit error, not a real eigenvalue.
    !> Uniform bounds use U +/- sqrt(G*gprime*h), or U alone for negative
    !> buoyancy. Nonuniform bounds use actual bulk density and the supplied
    !> frozen mass and momentum factors. This is not the full coupled spectrum.
    !> \param[in] qpj Local physical state of length n_vars: depth, temperature, component
    !>                fractions and appended x/y velocities.
    !> \param[in] grav_coeff Large-slope gravity factor G at the state location.
    !> \param[in] normal_velocity_index Index of the normal velocity in qpj (idx_u for x,
    !>                                  idx_v for y).
    !> \param[out] vel_min Lower characteristic speed [m s^-1].
    !> \param[out] vel_max Upper characteristic speed [m s^-1].
    !> \note normal_velocity_index must identify one of the two Cartesian velocity components.
    !> @param[out] gamma Optional hydrostatic coefficient rho_m*reduced_gravity from the face trace.
    !> @param[in] coefficients Optional mass and momentum advective corrections (C_M,C_P).
    !> @param[in] bulk_density Actual layer mass divided by actual layer depth [kg/m3].
    !> @param[in] clamp_buoyant_pressure Apply the existing nonnegative L2 pressure closure.
    SUBROUTINE eval_local_speeds_direction(qpj,grav_coeff,normal_velocity_index,vel_min,vel_max,gamma,                 &
        coefficients,bulk_density,clamp_buoyant_pressure)

        !> Local physical state of length n_vars: depth, temperature, component fractions and
        !> appended x/y velocities.
        REAL(wp), INTENT(IN) :: qpj(n_vars)

        !> Large-slope gravity factor G at the state location.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Index of the normal velocity in qpj (idx_u for x, idx_v for y).
        INTEGER, INTENT(IN) :: normal_velocity_index

        !> Lower characteristic speed [m s^-1].
        REAL(wp), INTENT(OUT) :: vel_min

        !> Upper characteristic speed [m s^-1].
        REAL(wp), INTENT(OUT) :: vel_max

        !> Optional hydrostatic coefficient rho_m*reduced_gravity from the face trace.
        REAL(wp), INTENT(OUT), OPTIONAL :: gamma

        !> Optional mass and momentum advective corrections (C_M,C_P).
        REAL(wp), INTENT(IN), OPTIONAL :: coefficients(2)

        !> Actual layer mass divided by actual layer depth [kg/m3].
        REAL(wp), INTENT(IN), OPTIONAL :: bulk_density

        !> Apply the existing nonnegative L2 pressure closure.
        LOGICAL, INTENT(IN), OPTIONAL :: clamp_buoyant_pressure

        !> Density used by the selected wave closure [kg/m3].
        REAL(wp) :: rho_m

        !> Signed buoyancy-reduced gravitational acceleration before or after the selected L2 closure [m/s2].
        REAL(wp) :: g_prime

        !> Depth entering the uniform wave estimate [m].
        REAL(wp) :: h

        !> Geometrical Cartesian velocity normal to the selected face [m/s].
        REAL(wp) :: vel_normal

        !> Half-width of the selected real characteristic-speed pair [m/s].
        REAL(wp) :: celerity

        !> True if the reduced characteristic pair is finite and real.
        LOGICAL :: accepted

        !> Diagnostic containing the state and moments of a rejected reduced wave estimate.
        CHARACTER(240) :: message

        ! Keep the exact existing arithmetic for dry and uniform traces.
        IF (PRESENT(coefficients)) THEN
            IF (qpj(idx_h)>EPSILON(1.0_wp) .AND. ANY(coefficients/=1.0_wp)) THEN
                ! Nonuniform advective moments require the actual bulk density from the same profile map.
                IF (.NOT.PRESENT(bulk_density)) CALL fatal_error('Missing profile bulk density')
                IF (bulk_density<=0.0_wp) CALL fatal_error('Invalid profile bulk density')
                rho_m=bulk_density
                g_prime=(rho_m-rho_a_amb)/rho_m*grav

                ! Apply the optional nonnegative upper-layer pressure closure only on this profile branch.
                IF (PRESENT(clamp_buoyant_pressure)) THEN
                    IF (clamp_buoyant_pressure) g_prime=MAX(0.0_wp,g_prime)
                END IF

                ! Use the same buoyancy coefficient for the profile waves and the optional pressure output.
                IF (PRESENT(gamma)) gamma=rho_m*g_prime
                CALL eval_reduced_profile_speeds(qpj(idx_h),qpj(normal_velocity_index),grav_coeff, &
                    g_prime,          &
                    coefficients(1),coefficients(2),vel_min,vel_max,accepted)

                ! A non-real or inadmissible reduced pair is a model-domain failure, not a real wave bound.
                IF (.NOT.accepted) THEN
                    WRITE(message,'(A,6(1X,ES16.8))') 'Invalid reduced profile waves: h,U,G,gprime,CM,CP=',            &
                        qpj(idx_h),qpj(normal_velocity_index),grav_coeff,g_prime,coefficients
                    CALL fatal_error(message)
                END IF

                ! The nonuniform branch has supplied both directional speeds and any requested pressure coefficient.
                RETURN
            END IF
        END IF

        ! The uniform and numerical-dry branches retain the original EOS-based buoyancy arithmetic.
        CALL eval_spatial_buoyancy(qpj,rho_m,g_prime)
        IF (PRESENT(gamma)) gamma=rho_m*g_prime
        h = qpj(idx_h)
        vel_normal = qpj(normal_velocity_index)

        ! For negative buoyancy the existing uniform convention retains only the advective speed.
        ! This convention is not a real spectrum of a negative-radicand gravity-wave system.
        IF ( g_prime * h .LT. 0.0_wp ) THEN
            vel_min = vel_normal
            vel_max = vel_normal
        ELSE
            celerity = SQRT( grav_coeff * g_prime * h )
            vel_min = vel_normal - celerity
            vel_max = vel_normal + celerity

        END IF
    END SUBROUTINE eval_local_speeds_direction

    !> @brief Evaluate the frozen-coefficient mass/normal-momentum eigenvalue pair.
    !> @details This reduced pair is not a bound for the full multispecies or coupled eigensystem.
    !>          Reject negative radicands and inconsistent moments; tolerate only roundoff in CP-CM.
    !> Eigenvalues are CP*U +/- sqrt(CP*(CP-CM)*U**2+G*gprime*h), with
    !> roundoff-scale negative CP-CM set to zero in the radicand. Derivatives
    !> of the moments with respect to state and other equations are omitted.
    !> @param[in] h Effective wave depth [m].
    !> @param[in] vel_normal Geometrical normal velocity [m/s].
    !> @param[in] grav_coeff Large-slope gravity factor.
    !> @param[in] g_prime Reduced gravity used by the pressure closure [m/s2].
    !> @param[in] flux_coeff_m Total mass advective coefficient.
    !> @param[in] flux_coeff_p Momentum advective coefficient.
    !> @param[out] lambda_min Lower reduced eigenvalue [m/s].
    !> @param[out] lambda_max Upper reduced eigenvalue [m/s].
    !> @param[out] accepted True for a finite real reduced pair.
    PURE SUBROUTINE eval_reduced_profile_speeds(h,vel_normal,grav_coeff,g_prime,flux_coeff_m,flux_coeff_p, &
        lambda_min,lambda_max,accepted)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

        !> Effective wave depth [m].
        REAL(wp), INTENT(IN) :: h

        !> Geometrical normal velocity [m/s].
        REAL(wp), INTENT(IN) :: vel_normal

        !> Large-slope gravity factor.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Reduced gravity used by the pressure closure [m/s2].
        REAL(wp), INTENT(IN) :: g_prime

        !> Total mass advective coefficient.
        REAL(wp), INTENT(IN) :: flux_coeff_m

        !> Momentum advective coefficient.
        REAL(wp), INTENT(IN) :: flux_coeff_p

        !> Lower reduced eigenvalue [m/s].
        REAL(wp), INTENT(OUT) :: lambda_min

        !> Upper reduced eigenvalue [m/s].
        REAL(wp), INTENT(OUT) :: lambda_max

        !> True for a finite real reduced pair.
        LOGICAL, INTENT(OUT) :: accepted

        !> Difference between momentum and mass advective coefficients, CP-CM [-].
        REAL(wp) :: moment_difference

        !> Squared half-width of the reduced characteristic pair [m2/s2].
        REAL(wp) :: radicand

        !> Center of the reduced eigenvalue pair, CP*U [m/s].
        REAL(wp) :: wave_center

        !> Half-width of the selected real characteristic-speed pair [m/s].
        REAL(wp) :: celerity

        accepted=.FALSE.
        lambda_min=0.0_wp
        lambda_max=0.0_wp
        ! Reject nonfinite input before computing the characteristic radicand.
        IF (.NOT.ALL(ieee_is_finite([h,vel_normal,grav_coeff,g_prime,flux_coeff_m,flux_coeff_p]))) RETURN
        ! Require nonnegative depth and metric and positive advective moments.
        IF (h<0.0_wp .OR. grav_coeff<0.0_wp .OR. flux_coeff_m<=0.0_wp .OR. flux_coeff_p<=0.0_wp) RETURN
        ! The reduced frozen-moment closure requires CP>=CM up to roundoff.
        moment_difference=flux_coeff_p-flux_coeff_m
        ! A materially negative moment difference is inconsistent with this reduced closure.
        IF (moment_difference < -32.0_wp*EPSILON(1.0_wp)*MAX(flux_coeff_m,flux_coeff_p)) RETURN
        ! Remove only roundoff-scale negative moment differences; retain signed buoyancy in the radicand.
        radicand=flux_coeff_p*MAX(0.0_wp,moment_difference)*vel_normal**2+grav_coeff*g_prime*h
        ! Reject complex or nonrepresentable reduced wave speeds without replacing them by an advective speed.
        IF (radicand<0.0_wp .OR. .NOT.ieee_is_finite(radicand)) RETURN
        ! The momentum moment shifts the pair center; the radicand determines its half-width.
        wave_center=flux_coeff_p*vel_normal
        celerity=SQRT(radicand)
        lambda_min=wave_center-celerity
        lambda_max=wave_center+celerity
        accepted=ALL(ieee_is_finite([lambda_min,lambda_max]))

    END SUBROUTINE eval_reduced_profile_speeds

    !> @brief Compute mixture density and reduced gravity from a reconstructed primitive trace.
    !> @details Reduced gravity is g*(rho_m-rho_a)/rho_m, retaining the sign of
    !> the buoyancy contrast. The mixture EOS supplies rho_m from temperature
    !> and constituent mass fractions. A numerical dry trace has the ambient
    !> density reference and zero reduced gravity.
    !> @param[in] qp Primitive face trace of length n_vars; a dry trace uses ambient density.
    !> @param[out] rho_m Mixture density of the final trace [kg/m3].
    !> @param[out] reduced_gravity Buoyancy-reduced gravitational acceleration [m/s2].
    SUBROUTINE eval_spatial_buoyancy(qp,rho_m,reduced_gravity)

        !> Primitive face trace of length n_vars; a dry trace uses ambient density.
        REAL(wp), INTENT(IN) :: qp(n_vars)

        !> Mixture density of the final trace [kg/m3].
        REAL(wp), INTENT(OUT) :: rho_m

        !> Buoyancy-reduced gravitational acceleration [m/s2].
        REAL(wp), INTENT(OUT) :: reduced_gravity

        !> Specific volume returned by the canonical mixture-density evaluator [m3/kg].
        REAL(wp) :: inv_rho_m

        !> Local copy of solid mass fractions relative to total mixture mass [-].
        REAL(wp) :: x_s(n_solid)

        !> Local copy of additional-gas mass fractions relative to total mixture mass [-].
        REAL(wp) :: x_g(n_add_gas)

        rho_m=rho_a_amb
        reduced_gravity=0.0_wp
        ! Use ambient density and zero buoyancy for a numerically dry trace without evaluating the EOS.
        IF (qp(idx_h)<=EPSILON(1.0_wp)) RETURN
        ! Copy fractions before normalization so the reconstructed trace remains unchanged.
        x_s=qp(idx_solid_first:idx_solid_last)
        x_g=qp(idx_add_gas_first:idx_add_gas_last)
        ! Close the copied composition and reject materially invalid component fractions.
        IF (.NOT.normalize_face_composition(x_s,x_g)) &
            CALL fatal_error('Invalid component fractions in spatial face trace')
        ! Evaluate only the thermodynamic density required by hydrostatic pressure and wave estimates.
        CALL evaluate_mixture_density(qp(idx_T),x_s,x_g,rho_m, &
            inv_rho_m)
        ! Preserve the sign of the density contrast relative to ambient air.
        reduced_gravity=(rho_m-rho_a_amb)/rho_m*grav
    END SUBROUTINE eval_spatial_buoyancy

END MODULE equation_terms_2d
