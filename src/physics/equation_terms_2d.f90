!********************************************************************************
!> \brief Equation partitioning, inertial transport and hydrostatic flux operators.
!> \details Configurable source assembly and injection window coefficients now
!> reside in source_terms_2d and mass_injection_coefficients_2d, respectively.
!********************************************************************************

MODULE equation_terms_2d

    USE parameters_2d, ONLY : wp,n_eqns,n_vars,n_solid,n_add_gas
    USE parameters_2d, ONLY : idx_h,idx_u,idx_v,idx_T,idx_totMassEqn
    USE parameters_2d, ONLY : idx_solid_first,idx_solid_last,idx_add_gas_first,idx_add_gas_last
    USE parameters_2d, ONLY : idx_solidEqn_first,idx_solidEqn_last
    USE parameters_2d, ONLY : idx_addGasEqn_first,idx_addGasEqn_last
    USE constitutive_parameters_2d, ONLY : grav,rho_a_amb
    USE diagnostics_2d, ONLY : fatal_error
    USE state_mixture, ONLY : evaluate_mixture_density
    USE state_composition, ONLY : normalize_face_composition

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: eval_local_speeds_direction
    PUBLIC :: eval_inertial_flux, eval_hydrostatic_coefficient
    PUBLIC :: limit_component_mass_flux

CONTAINS

    !******************************************************************************
    !> \brief Evaluate conservative transport without the hydrostatic pressure term.
    !>
    !> Each conservative component is transported by its corrected normal velocity.
    !> Hydrostatic pressure is represented exclusively by the path contribution.
    !> The flux is zero for a dry state; absent coefficients select uniform transport.
    !>
    !> \param[in] qcj Local conservative state vector associated with qpj.
    !> \param[in] qpj Local physical state of length n_vars with component mass fractions.
    !> \param[in] dir Cartesian flux direction: 1 for x, 2 for y.
    !> \param[out] flux Conservative flux vector, one entry per balance equation.
    !******************************************************************************

    !> @param[in] coefficients Optional dimensionless advective corrections from the same direct map.
    SUBROUTINE eval_inertial_flux(qcj,qpj,dir,flux,coefficients)

        REAL(wp), INTENT(IN) :: qcj(n_vars)
        REAL(wp), INTENT(IN) :: qpj(n_vars)
        INTEGER, INTENT(IN) :: dir
        REAL(wp), INTENT(OUT) :: flux(n_eqns)
        REAL(wp), INTENT(IN), OPTIONAL :: coefficients(n_eqns)

        REAL(wp) :: normal_velocity

        flux = 0.0_wp
        IF ( qpj(idx_h) .LE. EPSILON(1.0_wp) ) RETURN

        SELECT CASE ( dir )
        CASE ( 1 )
            normal_velocity = qpj(idx_u)
        CASE ( 2 )
            normal_velocity = qpj(idx_v)
        CASE DEFAULT
            ERROR STOP 'eval_inertial_flux: invalid direction'

        END SELECT

        IF (PRESENT(coefficients)) THEN
            flux = (normal_velocity*coefficients) * qcj(1:n_eqns)
        ELSE
            flux = normal_velocity * qcj(1:n_eqns)
        END IF

    END SUBROUTINE eval_inertial_flux

    !******************************************************************************
    !> \brief Derive reduced gravity and the pressure coefficient Gamma from a physical state.
    !>
    !> \f$\Gamma=\rho_mg'\f$ is recomputed from the final reconstructed primitive state;
    !> no derived thermodynamic quantity is reconstructed independently.
    !>
    !> \param[in] qpj Local physical state of length n_vars with component mass fractions.
    !> \param[out] reduced_gravity Buoyancy-reduced gravitational acceleration g prime [m s^-2].
    !> \param[out] gamma Hydrostatic pressure coefficient \f$\Gamma=\rho_mg'\f$
    !>                   [kg m^-2 s^-2].
    !******************************************************************************

    SUBROUTINE eval_hydrostatic_coefficient(qpj,reduced_gravity,gamma)

        REAL(wp), INTENT(IN) :: qpj(n_vars)
        REAL(wp), INTENT(OUT) :: reduced_gravity, gamma

        REAL(wp) :: rho_m

        CALL eval_spatial_buoyancy(qpj,rho_m,reduced_gravity)
        gamma = rho_m * reduced_gravity

    END SUBROUTINE eval_hydrostatic_coefficient


    !> \brief Shared characteristic-speed calculation for a Cartesian direction.
    !> \details Uses the shallow-flow eigenvalue bounds
    !>          \f$\lambda_{\min,\max}=u_n\mp\sqrt{Gg'h}\f$. If the radicand is
    !>          negative, both bounds are set to u_n; a zero radicand also gives
    !>          equal bounds.
    !> \param[in] qpj Local physical state of length n_vars: depth, temperature, component
    !>                fractions and appended x/y velocities.
    !> \param[in] grav_coeff Large-slope gravity factor G at the state location.
    !> \param[in] normal_velocity_index Index of the normal velocity in qpj (idx_u for x,
    !>                                  idx_v for y).
    !> \param[out] vel_min Lower characteristic speed [m s^-1].
    !> \param[out] vel_max Upper characteristic speed [m s^-1].
    !> \note normal_velocity_index must identify one of the two Cartesian velocity components.
    !> @param[out] gamma Optional hydrostatic coefficient rho_m*reduced_gravity from the face trace.
    SUBROUTINE eval_local_speeds_direction(qpj, grav_coeff, normal_velocity_index, vel_min, vel_max, gamma)
        REAL(wp), INTENT(IN) :: qpj(n_vars), grav_coeff
        INTEGER, INTENT(IN) :: normal_velocity_index
        REAL(wp), INTENT(OUT) :: vel_min, vel_max
        REAL(wp), INTENT(OUT), OPTIONAL :: gamma
        REAL(wp) :: r_rho_m,r_red_grav,r_h,normal_velocity,celerity

        CALL eval_spatial_buoyancy(qpj,r_rho_m,r_red_grav)
        IF (PRESENT(gamma)) gamma=r_rho_m*r_red_grav
        r_h = qpj(idx_h)
        normal_velocity = qpj(normal_velocity_index)

        IF ( r_red_grav * r_h .LT. 0.0_wp ) THEN
            vel_min = normal_velocity
            vel_max = normal_velocity
        ELSE
            celerity = SQRT( grav_coeff * r_red_grav * r_h )
            vel_min = normal_velocity - celerity
            vel_max = normal_velocity + celerity

        END IF
    END SUBROUTINE eval_local_speeds_direction

    !> Only density and reduced gravity are needed by hydrostatic PCCU.
    !> Evaluate from the finalized trace; no mixture heat capacities or Ri.
    !> @brief Compute mixture density and reduced gravity from a reconstructed primitive trace.
    !> @param[in] qp Primitive face trace of length n_vars; a dry trace uses ambient density.
    !> @param[out] rho_m Mixture density of the final trace [kg/m3].
    !> @param[out] reduced_gravity Buoyancy-reduced gravitational acceleration [m/s2].
    SUBROUTINE eval_spatial_buoyancy(qp,rho_m,reduced_gravity)
        REAL(wp), INTENT(IN) :: qp(n_vars)
        REAL(wp), INTENT(OUT) :: rho_m,reduced_gravity
        REAL(wp) :: inv_rho_m
        REAL(wp) :: xs(n_solid),xg(n_add_gas)

        rho_m=rho_a_amb
        reduced_gravity=0.0_wp
        IF (qp(idx_h)<=EPSILON(1.0_wp)) RETURN
        xs=qp(idx_solid_first:idx_solid_last)
        xg=qp(idx_add_gas_first:idx_add_gas_last)
        IF (.NOT.normalize_face_composition(xs,xg)) &
            CALL fatal_error('Invalid component fractions in spatial face trace')
        CALL evaluate_mixture_density(qp(idx_T),xs,xg,rho_m,inv_rho_m)
        reduced_gravity=(rho_m-rho_a_amb)/rho_m*grav
    END SUBROUTINE eval_spatial_buoyancy

    !> \brief Bound component-mass transport by the signed total-mixture mass flux.
    !>
    !> Bound the signed sum of all independently transported component-mass
    !> fluxes by the signed total-mixture mass flux. A single common factor
    !> preserves the relative component proportions.
    !> If the signed component sum exceeds the total flux in its direction, each
    !> component flux is multiplied by |F_total/F_components|; all other flux
    !> components are left unchanged.
    !>
    !> \param[in,out] flux Conservative flux vector [equation]; its solid, additional-gas and,
    !>                  when both gas and liquid phases are enabled, liquid components may be
    !>                  scaled in place.

    SUBROUTINE limit_component_mass_flux(flux)

        REAL(wp), INTENT(INOUT) :: flux(n_eqns)
        REAL(wp) :: component_flux, scale

        component_flux = SUM(flux(idx_solidEqn_first:idx_solidEqn_last))                                               &
            + SUM(flux(idx_addGasEqn_first:idx_addGasEqn_last))

        IF ((flux(idx_totMassEqn) .GT. 0.0_wp .AND. component_flux .GT. flux(idx_totMassEqn)) .OR.                     &
            (flux(idx_totMassEqn) .LT. 0.0_wp .AND. component_flux .LT. flux(idx_totMassEqn))) THEN
            scale = flux(idx_totMassEqn) / component_flux
            flux(idx_solidEqn_first:idx_solidEqn_last) =                                                               &
                scale * flux(idx_solidEqn_first:idx_solidEqn_last)
            flux(idx_addGasEqn_first:idx_addGasEqn_last) =                                                             &
                scale * flux(idx_addGasEqn_first:idx_addGasEqn_last)

        END IF

    END SUBROUTINE limit_component_mass_flux

END MODULE equation_terms_2d
