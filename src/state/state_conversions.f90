!> @file state_conversions.f90
!> @brief Conservative and primitive state maps, including vertical-profile inversion.
!> @details Provides the canonical cell conversion API used by initialization, spatial
!> operators, constitutive laws and diagnostics.

!> @brief Conversion between conservative and primitive cell-state variables.
!*******************************************************************************
!> @details Uniform wet states use mass-weighted thermodynamics and regularized
!> momentum decoding. Nonuniform states use the canonical table moments and
!> safeguarded inverse, with geometric mean velocity and temperature rather
!> than assuming uniform products. The REAL and COMPLEX variants share the
!> encoding and inverse-target kernels. Failed conversions are reported through
!> the optional acceptance flag; callers must not use a rejected state.
!*******************************************************************************
MODULE state_conversions

    USE parameters_2d, ONLY : wp, n_vars, n_solid, n_add_gas
    USE parameters_2d, ONLY : idx_totMassEqn, idx_uEqn, idx_vEqn, idx_engyEqn
    USE parameters_2d, ONLY : idx_h, idx_T, idx_solid_first, idx_solid_last
    USE parameters_2d, ONLY : idx_add_gas_first, idx_add_gas_last, idx_u, idx_v
    USE parameters_2d, ONLY : idx_stoch, idx_pore
    USE parameters_2d, ONLY : eps_sing, eps_sing4,gas_flag
    USE constitutive_parameters_2d, ONLY : rho_l,sp_heat_l,sp_heat_a,sp_heat_g,sp_gas_const_a,sp_gas_const_g
    USE solid_transport_parameters_2d, ONLY : rho_s,sp_heat_s
    USE state_mixture, ONLY : evaluate_gas_specific_volume
    USE table_interpolation, ONLY : profile_table_type,profile_uniform_at_thickness,evaluate_profile,                  &
        profile_speed_dependent
    USE table_moments, ONLY : assemble_moments,profile_is_finite
    USE table_inversion, ONLY : invert_profile,inversion_stats_type
    USE state_mixture, ONLY : evaluate_mixture, evaluate_mixture_heat_capacity, evaluate_mixture_density
    USE constitutive_parameters_2d, ONLY : T_ambient
    USE state_composition, ONLY : close_composition

    IMPLICIT NONE
    PRIVATE

    PUBLIC :: conservative_to_primitive
    PUBLIC :: primitive_to_conservative
    PUBLIC :: dynamic_pressure_from_synchronized_state
    PUBLIC :: favre_to_geometric_velocity

    INTERFACE conservative_to_primitive
        MODULE PROCEDURE conservative_to_primitive_real
        MODULE PROCEDURE conservative_to_primitive_complex
    END INTERFACE conservative_to_primitive

    INTERFACE primitive_to_conservative
        MODULE PROCEDURE primitive_to_conservative_real
        MODULE PROCEDURE primitive_to_conservative_complex
    END INTERFACE primitive_to_conservative

    INTERFACE profile_norm
        MODULE PROCEDURE profile_norm_real,profile_norm_complex
    END INTERFACE profile_norm

    INTERFACE profile_density
        MODULE PROCEDURE profile_density_real,profile_density_complex
    END INTERFACE profile_density

    INTERFACE profile_coefficients
        MODULE PROCEDURE profile_coefficients_real,profile_coefficients_complex
    END INTERFACE profile_coefficients

CONTAINS

    !> @brief Recover geometrical Cartesian velocity from prescribed mass-weighted velocity.
    !> @details Thickness, temperature and integrated composition remain fixed. The speed-independent
    !>          closure uses the canonical mass coefficient directly. The current speed-dependent
    !>          closure (Keim) is vertically isothermal; its conservative mass and thermal content
    !>          equal the uniform map at fixed thermodynamics. Reuse the safeguarded inverse on
    !>          that exact target and verify the result at the original prescribed thermodynamics.
    !>          No velocity, state or table is clipped on failure. Called only for REAL boundary states.
    !> @param[in,out] qp Primitive vector containing Favre velocity on entry, geometric on success.
    !> @param[in] profile Initialized compatible moment table.
    !> @param[out] accepted True if the requested state is admissible and conversion succeeds.
    SUBROUTINE favre_to_geometric_velocity(qp,profile,accepted)

        !> Primitive vector containing Favre velocity on entry, geometric on success.
        REAL(wp), INTENT(INOUT) :: qp(n_vars)

        !> Initialized compatible moment table.
        TYPE(profile_table_type), INTENT(IN) :: profile

        !> True if the requested state is admissible and conversion succeeds.
        LOGICAL, INTENT(OUT) :: accepted

        !> Conservative vector encoded from the candidate primitive state.
        REAL(wp) :: q(n_vars)

        !> Conservative target of the velocity conversion or scalar inverse, in the local map
        !> order.
        REAL(wp) :: target(n_vars)

        !> Candidate primitive vector; only accepted velocity is published.
        REAL(wp) :: trial(n_vars)

        !> Advective profile corrections in conservative equation order [-].
        REAL(wp) :: coefficients(n_vars)

        !> Componentwise conservative scales used in the consistency check.
        REAL(wp) :: scale(n_vars)

        !> Geometrical Cartesian velocity to be published [m/s].
        REAL(wp) :: desired(2)

        !> Dimensionless relative tolerance for the conservative consistency check.
        REAL(wp), PARAMETER :: tolerance=1.0E-9_wp

        accepted=.FALSE.
        IF (ANY(.NOT.profile_is_finite(qp)) .OR. qp(idx_h)<0.0_wp) RETURN

        IF (profile_uniform_at_thickness(profile,qp(idx_h))) THEN
            accepted=.TRUE.
            RETURN
        END IF

        trial=qp
        desired=qp(idx_u:idx_v)

        IF (profile_speed_dependent(profile)) THEN
            ! The current speed-dependent table is the isothermal Keim gas closure.
            IF (.NOT.gas_flag) RETURN
            CALL primitive_to_conservative_real(qp,target,accepted)
            IF (.NOT.accepted) RETURN
            CALL decode_profile_real(profile,target,trial,accepted)
            IF (.NOT.accepted) RETURN
            ! Use only the recovered velocity: never perturb prescribed scalar data.
            desired=trial(idx_u:idx_v)
            trial=qp
            trial(idx_u:idx_v)=desired
            CALL primitive_to_conservative_real(trial,q,accepted,profile)
            IF (.NOT.accepted) RETURN
            scale=MAX(ABS(target),MAX(TINY(1.0_wp),EPSILON(1.0_wp)*target(idx_totMassEqn)))
            accepted=MAXVAL(ABS((q-target)/scale))<=tolerance
            IF (.NOT.accepted) RETURN
        ELSE
            CALL primitive_to_conservative_real(qp,q,accepted,profile,coefficients)
            IF (.NOT.accepted) RETURN
            accepted=.FALSE.
            IF (coefficients(idx_totMassEqn)<=0.0_wp) RETURN
            desired=desired/coefficients(idx_totMassEqn)
            accepted=ALL(profile_is_finite(desired))
            IF (.NOT.accepted) RETURN
        END IF

        qp(idx_u:idx_v)=desired

    END SUBROUTINE favre_to_geometric_velocity

    !> @brief Decode one REAL conservative state to primitive variables.
    !> @details Dry mass yields ambient temperature; invalid wet states signal accepted=false.
    !> For wet mass, recover fractions, heat capacity, temperature, density and
    !> regularized velocities to construct a uniform seed. If the selected table
    !> is active at that thickness, recover the geometric primitives with the
    !> profile inverse. The optional pressure uses the final mapped velocity.
    !> @param[in] q Conservative cell vector: mass, momenta, thermal content and transported masses.
    !> @param[out] qp Primitive cell vector: thickness, velocity, temperature and fractions.
    !> @param[out] accepted True if state reconstruction was admissible.
    !> @param[out] p_dyn Dynamic pressure per unit volume, computed from synchronized state (Pa).
    !> @param[in] profile Optional validated table; absent selects the original uniform path.
    SUBROUTINE conservative_to_primitive_real(q,qp,accepted,p_dyn,profile)

        !> Conservative cell vector: mass, momenta, thermal content and transported masses.
        REAL(wp), INTENT(IN) :: q(n_vars)

        !> Primitive cell vector: thickness, velocity, temperature and fractions.
        REAL(wp), INTENT(OUT) :: qp(n_vars)

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Dynamic pressure per unit volume, computed from synchronized state (Pa).
        REAL(wp), INTENT(OUT), OPTIONAL :: p_dyn

        !> Optional validated table; absent selects the original uniform path.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> True when the nonuniform-profile conversion is admissible.
        LOGICAL :: profile_ok

        !> Mixture mass per unit horizontal area [kg/m2].
        REAL(wp) :: rho_h

        !> Bulk mixture density [kg/m3].
        REAL(wp) :: rho_m

        !> Reciprocal mixture density [m3/kg].
        REAL(wp) :: inv_rho_m

        !> Mixture mass-specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_m

        !> Carrier mass-specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_c

        !> Mixture temperature [K].
        REAL(wp) :: T

        !> Geometrical horizontal x velocity [m/s].
        REAL(wp) :: u

        !> Geometrical horizontal y velocity [m/s].
        REAL(wp) :: v
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp) :: x_g(n_add_gas)
        qp=0.0_wp
        IF (PRESENT(accepted)) accepted=.FALSE.
        IF (PRESENT(p_dyn)) p_dyn=0.0_wp
        rho_h=q(idx_totMassEqn)
        IF (rho_h<0.0_wp) RETURN

        IF (rho_h<=EPSILON(1.0_wp)) THEN
            qp(idx_T)=T_ambient
            IF (PRESENT(accepted)) accepted=.TRUE.
            RETURN
        END IF

        ! Recover the uniform thermodynamic seed from the conservative inventories.
        IF (REAL(q(idx_engyEqn),wp)<=0.0_wp) RETURN
        x_s=q(idx_solid_first:idx_solid_last)/rho_h
        x_g=q(idx_add_gas_first:idx_add_gas_last)/rho_h
        IF (.NOT.close_composition(x_s,x_g)) RETURN
        CALL evaluate_mixture_heat_capacity(x_s,x_g,cp_m,cp_c)
        IF (REAL(cp_m,wp)<=0.0_wp) RETURN
        INCLUDE 'inc/temperature_from_energy.inc'
        IF (REAL(T,wp)<=0.0_wp) RETURN
        CALL evaluate_mixture_density(T,x_s,x_g,rho_m,inv_rho_m)
        INCLUDE 'inc/velocity_from_momentum.inc'
        qp(idx_h)=rho_h*inv_rho_m
        qp(idx_T)=T
        qp(idx_solid_first:idx_solid_last)=x_s
        qp(idx_add_gas_first:idx_add_gas_last)=x_g
        IF (idx_stoch>0) qp(idx_stoch)=q(idx_stoch)/rho_h
        IF (idx_pore>0) qp(idx_pore)=q(idx_pore)/rho_h
        qp(idx_u)=u
        qp(idx_v)=v
        ! Select the profile map only when its nonuniform closure is active.
        IF (PRESENT(profile)) THEN
            IF (.NOT.profile_uniform_at_thickness(profile,REAL(qp(idx_h),wp))) THEN
                CALL decode_profile_real(profile,q,qp,profile_ok)
                IF (.NOT.profile_ok) RETURN
                rho_m=rho_h/qp(idx_h)
                u=qp(idx_u)
                v=qp(idx_v)
            END IF
        END IF

        IF (PRESENT(p_dyn)) p_dyn=0.5_wp*rho_m*(u*u+v*v)
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE conservative_to_primitive_real

    !> @brief Decode one COMPLEX conservative state to primitive variables.
    !> @details REAL parts select the physical branches; complex perturbations are retained.
    !> The uniform seed uses the shared temperature and regularized momentum kernels.
    !> Active profiles use the differentiated inverse, then pressure is computed
    !> from the mapped density and geometric velocity.
    !> @param[in] q Conservative cell vector: mass, momenta, thermal content and transported masses.
    !> @param[out] qp Primitive cell vector: thickness, velocity, temperature and fractions.
    !> @param[out] accepted True if state reconstruction was admissible.
    !> @param[out] p_dyn Dynamic pressure per unit volume, computed from synchronized state (Pa).
    !> @param[in] profile Optional validated table; absent selects the original uniform path.
    SUBROUTINE conservative_to_primitive_complex(q,qp,accepted,p_dyn,profile)

        !> Conservative cell vector: mass, momenta, thermal content and transported masses.
        COMPLEX(wp), INTENT(IN) :: q(n_vars)

        !> Primitive cell vector: thickness, velocity, temperature and fractions.
        COMPLEX(wp), INTENT(OUT) :: qp(n_vars)

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Dynamic pressure per unit volume, computed from synchronized state (Pa).
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: p_dyn

        !> Optional validated table; absent selects the original uniform path.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> True when the nonuniform-profile conversion is admissible.
        LOGICAL :: profile_ok

        !> Mixture mass per unit horizontal area [kg/m2].
        COMPLEX(wp) :: rho_h

        !> Bulk mixture density [kg/m3].
        COMPLEX(wp) :: rho_m

        !> Reciprocal mixture density [m3/kg].
        COMPLEX(wp) :: inv_rho_m

        !> Mixture mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_m

        !> Carrier mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_c

        !> Mixture temperature [K].
        COMPLEX(wp) :: T

        !> Geometrical horizontal x velocity [m/s].
        COMPLEX(wp) :: u

        !> Geometrical horizontal y velocity [m/s].
        COMPLEX(wp) :: v
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp) :: x_g(n_add_gas)

        qp=(0.0_wp,0.0_wp)
        IF (PRESENT(accepted)) accepted=.FALSE.
        IF (PRESENT(p_dyn)) p_dyn=(0.0_wp,0.0_wp)
        rho_h=q(idx_totMassEqn)
        IF (REAL(rho_h,wp) < 0.0_wp) RETURN

        IF (REAL(rho_h,wp) <= EPSILON(1.0_wp)) THEN
            qp(idx_T)=T_ambient
            IF (PRESENT(accepted)) accepted=.TRUE.
            RETURN
        END IF

        ! Recover the uniform thermodynamic seed from the conservative inventories.
        IF (REAL(q(idx_engyEqn),wp)<=0.0_wp) RETURN
        x_s=q(idx_solid_first:idx_solid_last)/rho_h
        x_g=q(idx_add_gas_first:idx_add_gas_last)/rho_h
        IF (.NOT.close_composition(x_s,x_g)) RETURN
        CALL evaluate_mixture_heat_capacity(x_s,x_g,cp_m,cp_c)
        IF (REAL(cp_m,wp)<=0.0_wp) RETURN
        INCLUDE 'inc/temperature_from_energy.inc'
        IF (REAL(T,wp)<=0.0_wp) RETURN
        CALL evaluate_mixture_density(T,x_s,x_g,rho_m,inv_rho_m)
        INCLUDE 'inc/velocity_from_momentum.inc'
        qp(idx_h)=rho_h*inv_rho_m
        qp(idx_T)=T
        qp(idx_solid_first:idx_solid_last)=x_s
        qp(idx_add_gas_first:idx_add_gas_last)=x_g
        IF (idx_stoch>0) qp(idx_stoch)=q(idx_stoch)/rho_h
        IF (idx_pore>0) qp(idx_pore)=q(idx_pore)/rho_h
        qp(idx_u)=u
        qp(idx_v)=v
        ! Select the profile map only when its nonuniform closure is active.
        IF (PRESENT(profile)) THEN
            IF (.NOT.profile_uniform_at_thickness(profile,REAL(qp(idx_h),wp))) THEN
                CALL decode_profile_complex(profile,q,qp,profile_ok)
                IF (.NOT.profile_ok) RETURN
                rho_m=rho_h/qp(idx_h)
                u=qp(idx_u)
                v=qp(idx_v)
            END IF
        END IF

        IF (PRESENT(p_dyn)) p_dyn=0.5_wp*rho_m*(u*u+v*v)
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE conservative_to_primitive_complex

    !> @brief Encode one REAL primitive state as conservative variables.
    !> @details Zero or machine-epsilon thickness produces the zero conservative state.
    !> Reject negative thickness, invalid composition or nonpositive temperature.
    !> Use the active profile moment map when applicable, otherwise form the
    !> uniform conserved quantities from the mixture EOS.
    !> @param[in] qp Primitive cell vector: thickness, velocity, temperature and fractions.
    !> @param[out] q Encoded conservative variables for one cell.
    !> @param[out] accepted True if state reconstruction was admissible.
    !> @param[in] profile Optional validated table; absent selects the original uniform path.
    !> @param[out] coefficients Optional advective corrections; unity for dry and uniform states.
    SUBROUTINE primitive_to_conservative_real(qp,q,accepted,profile,coefficients)

        !> Primitive cell vector: thickness, velocity, temperature and fractions.
        REAL(wp), INTENT(IN) :: qp(n_vars)

        !> Encoded conservative variables for one cell.
        REAL(wp), INTENT(OUT) :: q(n_vars)

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Optional validated table; absent selects the original uniform path.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Optional advective corrections; unity for dry and uniform states.
        REAL(wp), INTENT(OUT), OPTIONAL :: coefficients(n_vars)

        !> True when the nonuniform-profile conversion is admissible.
        LOGICAL :: profile_ok

        !> Bulk mixture density [kg/m3].
        REAL(wp) :: rho_m

        !> Reciprocal mixture density [m3/kg].
        REAL(wp) :: inv_rho_m

        !> Carrier density [kg/m3].
        REAL(wp) :: rho_c

        !> Reciprocal carrier density [m3/kg].
        REAL(wp) :: inv_rho_c

        !> Mixture mass-specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_m

        !> Carrier mass-specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_c
        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        REAL(wp) :: alpha_s(n_solid)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        REAL(wp) :: alpha_g(n_add_gas)
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp) :: x_g(n_add_gas)

        !> Flow thickness [m].
        REAL(wp) :: h

        !> Mixture mass per horizontal area [kg/m2].
        REAL(wp) :: rho_h
        x_s=qp(idx_solid_first:idx_solid_last)
        x_g=qp(idx_add_gas_first:idx_add_gas_last)
        h=qp(idx_h)
        q=0.0_wp
        IF (PRESENT(accepted)) accepted=.FALSE.
        IF (PRESENT(coefficients)) coefficients=1.0_wp
        IF (h < 0.0_wp) RETURN

        IF (h <= EPSILON(1.0_wp)) THEN
            IF (PRESENT(accepted)) accepted=.TRUE.
            RETURN
        END IF

        IF (.NOT.close_composition(x_s,x_g)) RETURN
        IF (REAL(qp(idx_T),wp)<=0.0_wp) RETURN
        ! Select the profile map only when its nonuniform closure is active.
        IF (PRESENT(profile)) THEN
            IF (.NOT.profile_uniform_at_thickness(profile,REAL(qp(idx_h),wp))) THEN
                CALL encode_profile_real(profile,qp,x_s,x_g,q,profile_ok,coefficients)
                IF (PRESENT(accepted)) accepted=profile_ok
                RETURN
            END IF
        END IF

        INCLUDE 'inc/conservative_from_primitive.inc'
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE primitive_to_conservative_real

    !> @brief Encode one COMPLEX primitive state as conservative variables.
    !> @details The dry branch produces zero conservative variables. The REAL base
    !> selects admissible composition, temperature and profile activation; the
    !> selected shared encoder propagates the complex perturbations.
    !> @param[in] qp Primitive cell vector: thickness, velocity, temperature and fractions.
    !> @param[out] q Encoded conservative variables for one cell.
    !> @param[out] accepted True if state reconstruction was admissible.
    !> @param[in] profile Optional validated table; absent selects the original uniform path.
    !> @param[out] coefficients Optional advective corrections; unity for dry and uniform states.
    SUBROUTINE primitive_to_conservative_complex(qp,q,accepted,profile,coefficients)

        !> Primitive cell vector: thickness, velocity, temperature and fractions.
        COMPLEX(wp), INTENT(IN) :: qp(n_vars)

        !> Encoded conservative variables for one cell.
        COMPLEX(wp), INTENT(OUT) :: q(n_vars)

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Optional validated table; absent selects the original uniform path.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Optional advective corrections; unity for dry and uniform states.
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: coefficients(n_vars)

        !> True when the nonuniform-profile conversion is admissible.
        LOGICAL :: profile_ok

        !> Bulk mixture density [kg/m3].
        COMPLEX(wp) :: rho_m

        !> Reciprocal mixture density [m3/kg].
        COMPLEX(wp) :: inv_rho_m

        !> Carrier density [kg/m3].
        COMPLEX(wp) :: rho_c

        !> Reciprocal carrier density [m3/kg].
        COMPLEX(wp) :: inv_rho_c

        !> Mixture mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_m

        !> Carrier mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_c
        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        COMPLEX(wp) :: alpha_s(n_solid)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        COMPLEX(wp) :: alpha_g(n_add_gas)
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp) :: x_g(n_add_gas)

        !> Mixture mass per horizontal area [kg/m2].
        COMPLEX(wp) :: rho_h
        x_s=qp(idx_solid_first:idx_solid_last)
        x_g=qp(idx_add_gas_first:idx_add_gas_last)
        q=(0.0_wp,0.0_wp)
        IF (PRESENT(accepted)) accepted=.FALSE.
        IF (PRESENT(coefficients)) coefficients=1.0_wp
        IF (REAL(qp(idx_h),wp) < 0.0_wp) RETURN

        IF (REAL(qp(idx_h),wp) <= EPSILON(1.0_wp)) THEN
            IF (PRESENT(accepted)) accepted=.TRUE.
            RETURN
        END IF

        IF (.NOT.close_composition(x_s,x_g)) RETURN
        IF (REAL(qp(idx_T),wp)<=0.0_wp) RETURN
        ! Select the profile map only when its nonuniform closure is active.
        IF (PRESENT(profile)) THEN
            IF (.NOT.profile_uniform_at_thickness(profile,REAL(qp(idx_h),wp))) THEN
                CALL encode_profile_complex(profile,qp,x_s,x_g,q,profile_ok,coefficients)
                IF (PRESENT(accepted)) accepted=profile_ok
                RETURN
            END IF
        END IF

        INCLUDE 'inc/conservative_from_primitive.inc'
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE primitive_to_conservative_complex

    !> @brief Read constituent specific heats from the authoritative material catalog.
    !> @details Collect the constant material heat capacities in the exact order expected
    !> by the profile map, appending ambient air or liquid as the residual carrier.
    !> @return Specific heats of solids, additional gases and residual carrier, in that order.
    FUNCTION profile_specific_heats() RESULT(cp)

        !> Mass-specific heat capacities of all profile constituents [J/(kg K)].
        REAL(wp) :: cp(n_solid+n_add_gas+1)

        IF (n_solid>0) cp(:n_solid)=sp_heat_s
        IF (gas_flag) THEN
            IF (n_add_gas>0) cp(n_solid+1:n_solid+n_add_gas)=sp_heat_g
            cp(SIZE(cp))=sp_heat_a
        ELSE
            cp(SIZE(cp))=sp_heat_l
        END IF

    END FUNCTION profile_specific_heats

    !> @brief Calculate a real horizontal speed or momentum magnitude.
    !> @details Use HYPOT for a scaled Euclidean norm rather than forming the sum of
    !> squares directly, including zero and very large Cartesian components.
    !> @param[in] a First Cartesian component.
    !> @param[in] b Second Cartesian component.
    !> @return Nonnegative magnitude without intermediate squared overflow.
    PURE REAL(wp) FUNCTION profile_norm_real(a,b) RESULT(norm)

        !> First Cartesian component.
        REAL(wp), INTENT(IN) :: a

        !> Second Cartesian component.
        REAL(wp), INTENT(IN) :: b
        norm=HYPOT(a,b)
    END FUNCTION profile_norm_real

    !> @brief Calculate the branch-local complex-step continuation of a horizontal magnitude.
    !> @param[in] a First Cartesian component.
    !> @param[in] b Second Cartesian component.
    !> @return Real magnitude and projected imaginary tangent, or zero at the origin.
    !> @details At the origin the vector momentum is recovered from the finite mass coefficient;
    !>          there is no unique derivative of the scalar Euclidean norm there.
    PURE COMPLEX(wp) FUNCTION profile_norm_complex(a,b) RESULT(norm)

        !> First Cartesian component.
        COMPLEX(wp), INTENT(IN) :: a

        !> Second Cartesian component.
        COMPLEX(wp), INTENT(IN) :: b

        !> Real horizontal velocity norm used to select the complex-step branch [m/s].
        REAL(wp) :: magnitude
        magnitude=HYPOT(REAL(a,wp),REAL(b,wp))
        norm=0.0_wp

        IF (magnitude>0.0_wp) THEN
            norm=CMPLX(magnitude,(REAL(a,wp)/magnitude)*AIMAG(a)+(REAL(b,wp)/magnitude)*AIMAG(b),wp)
        END IF

    END FUNCTION profile_norm_complex

    !> @brief Evaluate REAL constituent densities with the existing ideal-gas law.
    !> @details Validate the borrowed layout and evaluate vertically constant material
    !> densities from canonical solid and carrier properties. This callback is
    !> used for each trial in the wet profile map.
    !> @param[in] context Borrowed canonical solid count; validates the callback layout.
    !> @param[in] temperature Geometrical mean temperature [K].
    !> @param[in] x Integrated mass fractions of solids and all carrier species.
    !> @param[out] rho Individual vertically constant material densities [kg/m3].
    !> @param[out] accepted True for finite positive material densities.
    SUBROUTINE profile_density_real(context,temperature,x,rho,accepted)

        !> Borrowed canonical solid count; validates the callback layout.
        CLASS(*), INTENT(IN) :: context

        !> Geometrical mean temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Integrated mass fractions of solids and all carrier species.
        REAL(wp), INTENT(IN) :: x(:)

        !> Individual vertically constant material densities [kg/m3].
        REAL(wp), INTENT(OUT) :: rho(:)

        !> True for finite positive material densities.
        LOGICAL, INTENT(OUT) :: accepted

        INCLUDE 'inc/profile_constituent_density.inc'

    END SUBROUTINE profile_density_real

    !> @brief Assemble REAL conservative quantities with a unit momentum multiplier.
    !> @details Evaluate material densities and tabulated moments at the actual geometric
    !> speed. Assemble with unit speed to extract the common momentum coefficient
    !> without losing speed-dependent profile effects. Evaluate optional advective
    !> corrections only when requested; reject nonfinite mapped values.
    !> @param[in] profile Validated moment table.
    !> @param[in] w Thickness, geometrical speed and temperature.
    !> @param[in] x Integrated constituent mass fractions, including residual carrier.
    !> @param[in] cp Canonical constituent specific heats.
    !> @param[out] mapped Mass, momentum per unit mean velocity, thermal content and inventories.
    !> @param[out] accepted True when the common direct map accepts the state.
    !> @param[out] coefficients Optional dimensionless scalar advective corrections.
    SUBROUTINE profile_coefficients_real(profile,w,x,cp,mapped,accepted,coefficients)

        !> Validated moment table.
        TYPE(profile_table_type), INTENT(IN) :: profile

        !> Thickness, geometrical speed and temperature.
        REAL(wp), INTENT(IN) :: w(3)

        !> Integrated constituent mass fractions, including residual carrier.
        REAL(wp), INTENT(IN) :: x(:)

        !> Canonical constituent specific heats.
        REAL(wp), INTENT(IN) :: cp(:)

        !> Mass, momentum per unit mean velocity, thermal content and inventories.
        REAL(wp), INTENT(OUT) :: mapped(:)

        !> Optional dimensionless scalar advective corrections.
        REAL(wp), INTENT(OUT), OPTIONAL :: coefficients(:)

        !> True when the common direct map accepts the state.
        LOGICAL, INTENT(OUT) :: accepted

        !> Constituent material densities, solids followed by carrier constituents [kg/m3].
        REAL(wp) :: rho(SIZE(x))

        !> Normalized bulk moments in profile moment order [-].
        REAL(wp) :: bulk(4)

        !> Normalized moments of each solid class [-].
        REAL(wp) :: solid(4,n_solid)

        !> Unit reference speed used to isolate the linear momentum coefficient [m/s].
        REAL(wp) :: unit_speed

        CALL profile_density_real(n_solid,w(3),x,rho,accepted)
        IF (.NOT.accepted) RETURN
        CALL evaluate_profile(profile,w(1),w(2),w(3),x,rho,bulk,solid,accepted,                                        &
            conservative_only=.NOT.PRESENT(coefficients))
        IF (.NOT.accepted) RETURN
        unit_speed=1.0_wp
        CALL assemble_moments(w(1),unit_speed,w(3),x,rho,cp,bulk,solid,mapped,coefficients=coefficients)
        accepted=ALL(profile_is_finite(mapped)) .AND. REAL(mapped(2),wp)>0.0_wp
        IF (PRESENT(coefficients)) accepted=accepted .AND. ALL(profile_is_finite(coefficients))

    END SUBROUTINE profile_coefficients_real

    !> @brief Encode one admissible wet REAL state using the common tabulated conservative map.
    !> @details Close the residual carrier fraction, form the scalar profile coordinates
    !> from the Cartesian primitive state, and evaluate the shared moment map.
    !> Recover both horizontal momenta using the common momentum coefficient.
    !> The included kernel writes the optional flux corrections in equation order.
    !> @param[in] profile Validated moment table.
    !> @param[in] qp Canonical geometric primitive state.
    !> @param[in] x_s Closed integrated solid mass fractions.
    !> @param[in] x_g Closed integrated additional-gas mass fractions.
    !> @param[out] q Canonical conservative vector.
    !> @param[out] accepted True for a valid finite mapped state.
    !> @param[out] coefficients Optional advective corrections in canonical equation order.
    SUBROUTINE encode_profile_real(profile,qp,x_s,x_g,q,accepted,coefficients)

        !> Validated moment table.
        TYPE(profile_table_type), INTENT(IN) :: profile
        !> Primitive state vector with transported component mass fractions.
        REAL(wp), INTENT(IN)  :: qp(n_vars)

        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Canonical conservative vector.
        REAL(wp), INTENT(OUT) :: q(n_vars)

        !> Optional advective corrections in canonical equation order.
        REAL(wp), INTENT(OUT), OPTIONAL :: coefficients(n_vars)

        !> True for a valid finite mapped state.
        LOGICAL, INTENT(OUT) :: accepted

        !> Closed integrated mass fractions of solids and carrier constituents [-].
        REAL(wp) :: x(n_solid+n_add_gas+1)

        !> Scalar profile coordinates: thickness [m], speed [m/s], temperature [K].
        REAL(wp) :: w(3)

        !> Scalar conservative map including the unit-speed momentum coefficient and constituent
        !> inventories.
        REAL(wp) :: mapped(n_solid+n_add_gas+4)

        !> Mixture mass per unit horizontal area [kg/m2].
        REAL(wp) :: rho_h

        !> Scalar advective correction factors before expansion to Cartesian equation order [-].
        REAL(wp) :: advective(n_solid+n_add_gas+4)

        !> Mass-specific heat capacities of all profile constituents [J/(kg K)].
        REAL(wp) :: cp(n_solid+n_add_gas+1)

        !> Number of entries in the integrated constituent composition.
        INTEGER :: n

        INCLUDE 'inc/profile_encode.inc'

    END SUBROUTINE encode_profile_real

    !> @brief Decode one wet REAL state using the safeguarded inverse and Cartesian direction.
    !> @details Form the scalar inverse target from the stored mass, momentum magnitude,
    !> thermal content and species inventories. Use the uniform primitive seed
    !> and the safeguarded inverse, then restore Cartesian direction and the
    !> transported fractions. No separate family-specific inverse is maintained.
    !> @param[in] profile Validated moment table.
    !> @param[in] q Canonical conservative vector.
    !> @param[in,out] qp Uniform seed on entry; recovered geometrical primitive state on success.
    !> @param[out] accepted True for an admissible converged inverse.
    SUBROUTINE decode_profile_real(profile,q,qp,accepted)

        !> Validated moment table.
        TYPE(profile_table_type), INTENT(IN) :: profile

        !> Canonical conservative vector.
        REAL(wp), INTENT(IN) :: q(n_vars)

        !> Uniform seed on entry; recovered geometrical primitive state on success.
        REAL(wp), INTENT(INOUT) :: qp(n_vars)

        !> True for an admissible converged inverse.
        LOGICAL, INTENT(OUT) :: accepted

        !> Closed integrated mass fractions of solids and carrier constituents [-].
        REAL(wp) :: x(n_solid+n_add_gas+1)

        !> Scalar profile coordinates: thickness [m], speed [m/s], temperature [K].
        REAL(wp) :: w(3)

        !> Conservative target of the velocity conversion or scalar inverse, in the local map
        !> order.
        REAL(wp) :: target(n_solid+n_add_gas+4)

        !> Scalar conservative map including the unit-speed momentum coefficient and constituent
        !> inventories.
        REAL(wp) :: mapped(n_solid+n_add_gas+4)

        !> Mixture mass per unit horizontal area [kg/m2].
        REAL(wp) :: rho_h

        !> Mass-specific heat capacities of all profile constituents [J/(kg K)].
        REAL(wp) :: cp(n_solid+n_add_gas+1)

        !> Real uniform-state initial guess: thickness, speed and temperature.
        REAL(wp) :: seed(3)

        !> Number of entries in the integrated constituent composition.
        INTEGER :: n

        !> Diagnostic statistics returned by the scalar profile inverse.
        TYPE(inversion_stats_type) :: stats

        ! Form the scalar conservative target before solving for the geometric means.
        INCLUDE 'inc/profile_inverse_target.inc'
        CALL invert_profile(profile,cp,profile_density_real,n_solid,target,seed,1.0E-10_wp,200,.TRUE.,                 &
            w,x,accepted,stats)
        IF (.NOT.accepted) RETURN
        ! Restore Cartesian velocities only after the scalar inverse is accepted.
        INCLUDE 'inc/profile_inverse_direction.inc'

    END SUBROUTINE decode_profile_real

    !> @brief Evaluate COMPLEX constituent densities with the existing ideal-gas law.
    !> @details Evaluate the same vertically constant constituent densities as the REAL
    !> callback, retaining complex-step derivatives of the gas densities and
    !> selecting physical validity from the real base state.
    !> @param[in] context Borrowed canonical solid count; validates the callback layout.
    !> @param[in] temperature Geometrical mean temperature [K].
    !> @param[in] x Integrated mass fractions of solids and all carrier species.
    !> @param[out] rho Individual vertically constant material densities [kg/m3].
    !> @param[out] accepted True for finite positive material densities.
    SUBROUTINE profile_density_complex(context,temperature,x,rho,accepted)

        !> Borrowed canonical solid count; validates the callback layout.
        CLASS(*), INTENT(IN) :: context

        !> Geometrical mean temperature [K].
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Integrated mass fractions of solids and all carrier species.
        COMPLEX(wp), INTENT(IN) :: x(:)

        !> Individual vertically constant material densities [kg/m3].
        COMPLEX(wp), INTENT(OUT) :: rho(:)

        !> True for finite positive material densities.
        LOGICAL, INTENT(OUT) :: accepted

        INCLUDE 'inc/profile_constituent_density.inc'

    END SUBROUTINE profile_density_complex

    !> @brief Assemble COMPLEX conservative quantities with a unit momentum multiplier.
    !> @details Evaluate the common profile map and optional advective corrections with
    !> complex-step coordinates. The unit momentum multiplier preserves the
    !> branch-local linear coefficient used when mapping Cartesian momentum.
    !> @param[in] profile Validated moment table.
    !> @param[in] w Thickness, geometrical speed and temperature.
    !> @param[in] x Integrated constituent mass fractions, including residual carrier.
    !> @param[in] cp Canonical constituent specific heats.
    !> @param[out] mapped Mass, momentum per unit mean velocity, thermal content and inventories.
    !> @param[out] accepted True when the common direct map accepts the state.
    !> @param[out] coefficients Optional dimensionless scalar advective corrections.
    SUBROUTINE profile_coefficients_complex(profile,w,x,cp,mapped,accepted,coefficients)

        !> Validated moment table.
        TYPE(profile_table_type), INTENT(IN) :: profile

        !> Thickness, geometrical speed and temperature.
        COMPLEX(wp), INTENT(IN) :: w(3)

        !> Integrated constituent mass fractions, including residual carrier.
        COMPLEX(wp), INTENT(IN) :: x(:)

        !> Canonical constituent specific heats.
        REAL(wp), INTENT(IN) :: cp(:)

        !> Mass, momentum per unit mean velocity, thermal content and inventories.
        COMPLEX(wp), INTENT(OUT) :: mapped(:)

        !> Optional dimensionless scalar advective corrections.
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: coefficients(:)

        !> True when the common direct map accepts the state.
        LOGICAL, INTENT(OUT) :: accepted

        !> Constituent material densities, solids followed by carrier constituents [kg/m3].
        COMPLEX(wp) :: rho(SIZE(x))

        !> Normalized bulk moments in profile moment order [-].
        COMPLEX(wp) :: bulk(4)

        !> Normalized moments of each solid class [-].
        COMPLEX(wp) :: solid(4,n_solid)

        !> Unit reference speed used to isolate the linear momentum coefficient [m/s].
        COMPLEX(wp) :: unit_speed

        CALL profile_density_complex(n_solid,w(3),x,rho,accepted)
        IF (.NOT.accepted) RETURN
        CALL evaluate_profile(profile,w(1),w(2),w(3),x,rho,bulk,solid,accepted,                                        &
            conservative_only=.NOT.PRESENT(coefficients))
        IF (.NOT.accepted) RETURN
        unit_speed=1.0_wp
        CALL assemble_moments(w(1),unit_speed,w(3),x,rho,cp,bulk,solid,mapped,coefficients=coefficients)
        accepted=ALL(profile_is_finite(mapped)) .AND. REAL(mapped(2),wp)>0.0_wp
        IF (PRESENT(coefficients)) accepted=accepted .AND. ALL(profile_is_finite(coefficients))

    END SUBROUTINE profile_coefficients_complex

    !> @brief Encode one admissible wet COMPLEX state using the common tabulated conservative map.
    !> @details Use the same included profile encoder as REAL, retaining imaginary
    !> perturbations through material properties, moments and Cartesian momentum.
    !> The real state selects the admissible profile branch.
    !> @param[in] profile Validated moment table.
    !> @param[in] qp Canonical geometric primitive state.
    !> @param[in] x_s Closed integrated solid mass fractions.
    !> @param[in] x_g Closed integrated additional-gas mass fractions.
    !> @param[out] q Canonical conservative vector.
    !> @param[out] accepted True for a valid finite mapped state.
    !> @param[out] coefficients Optional advective corrections in canonical equation order.
    SUBROUTINE encode_profile_complex(profile,qp,x_s,x_g,q,accepted,coefficients)

        !> Validated moment table.
        TYPE(profile_table_type), INTENT(IN) :: profile
        !> Primitive state vector with transported component mass fractions.
        COMPLEX(wp), INTENT(IN)  :: qp(n_vars)

        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Canonical conservative vector.
        COMPLEX(wp), INTENT(OUT) :: q(n_vars)

        !> Optional advective corrections in canonical equation order.
        COMPLEX(wp), INTENT(OUT), OPTIONAL :: coefficients(n_vars)

        !> True for a valid finite mapped state.
        LOGICAL, INTENT(OUT) :: accepted

        !> Closed integrated mass fractions of solids and carrier constituents [-].
        COMPLEX(wp) :: x(n_solid+n_add_gas+1)

        !> Scalar profile coordinates: thickness [m], speed [m/s], temperature [K].
        COMPLEX(wp) :: w(3)

        !> Scalar conservative map including the unit-speed momentum coefficient and constituent
        !> inventories.
        COMPLEX(wp) :: mapped(n_solid+n_add_gas+4)

        !> Mixture mass per unit horizontal area [kg/m2].
        COMPLEX(wp) :: rho_h

        !> Scalar advective correction factors before expansion to Cartesian equation order [-].
        COMPLEX(wp) :: advective(n_solid+n_add_gas+4)

        !> Mass-specific heat capacities of all profile constituents [J/(kg K)].
        REAL(wp) :: cp(n_solid+n_add_gas+1)

        !> Number of entries in the integrated constituent composition.
        INTEGER :: n

        INCLUDE 'inc/profile_encode.inc'

    END SUBROUTINE encode_profile_complex

    !> @brief Decode one wet COMPLEX state using the safeguarded inverse and Cartesian direction.
    !> @details Form the shared conservative target and use implicit differentiation of
    !> the converged REAL profile inverse, not nonlinear iteration in complex
    !> space. Restore both Cartesian velocity derivatives, including the zero
    !> real momentum branch handled by the finite linear coefficient.
    !> @param[in] profile Validated moment table.
    !> @param[in] q Canonical conservative vector.
    !> @param[in,out] qp Uniform seed on entry; recovered geometrical primitive state on success.
    !> @param[out] accepted True for an admissible converged inverse.
    SUBROUTINE decode_profile_complex(profile,q,qp,accepted)

        !> Validated moment table.
        TYPE(profile_table_type), INTENT(IN) :: profile

        !> Canonical conservative vector.
        COMPLEX(wp), INTENT(IN) :: q(n_vars)

        !> Uniform seed on entry; recovered geometrical primitive state on success.
        COMPLEX(wp), INTENT(INOUT) :: qp(n_vars)

        !> True for an admissible converged inverse.
        LOGICAL, INTENT(OUT) :: accepted

        !> Closed integrated mass fractions of solids and carrier constituents [-].
        COMPLEX(wp) :: x(n_solid+n_add_gas+1)

        !> Scalar profile coordinates: thickness [m], speed [m/s], temperature [K].
        COMPLEX(wp) :: w(3)

        !> Conservative target of the velocity conversion or scalar inverse, in the local map
        !> order.
        COMPLEX(wp) :: target(n_solid+n_add_gas+4)

        !> Scalar conservative map including the unit-speed momentum coefficient and constituent
        !> inventories.
        COMPLEX(wp) :: mapped(n_solid+n_add_gas+4)

        !> Mixture mass per unit horizontal area [kg/m2].
        COMPLEX(wp) :: rho_h

        !> Mass-specific heat capacities of all profile constituents [J/(kg K)].
        REAL(wp) :: cp(n_solid+n_add_gas+1)

        !> Real uniform-state initial guess: thickness, speed and temperature.
        REAL(wp) :: seed(3)

        !> Number of entries in the integrated constituent composition.
        INTEGER :: n

        !> Diagnostic statistics returned by the scalar profile inverse.
        TYPE(inversion_stats_type) :: stats

        ! Form the scalar conservative target before solving for the geometric means.
        INCLUDE 'inc/profile_inverse_target.inc'
        CALL invert_profile(profile,cp,profile_density_real,profile_density_complex,n_solid,target,seed,               &
            1.0E-10_wp,200,.TRUE.,w,x,accepted,stats)
        IF (.NOT.accepted) RETURN
        ! Restore Cartesian velocities only after the scalar inverse is accepted.
        INCLUDE 'inc/profile_inverse_direction.inc'

    END SUBROUTINE decode_profile_complex

    !> @brief Evaluate dynamic pressure from synchronized conservative and primitive states.
    !> @details Use bulk density M/h and the geometric horizontal velocity from an already
    !> synchronized conservative/primitive pair to compute @f$ \rho_m(u^2+v^2)/2 @f$.
    !> Return zero for numerical dry mass or nonpositive thickness. Do not repeat
    !> a thermodynamic or profile inversion.
    !> @param[in] q_mass Conservative mixture mass per unit horizontal area (kg/m2).
    !> @param[in] qp Primitive cell vector: thickness, velocity, temperature and fractions.
    !> @return Dynamic pressure (Pa).
    PURE REAL(wp) FUNCTION dynamic_pressure_from_synchronized_state(q_mass,qp) RESULT(p_dyn)

        !> Conservative mixture mass per unit horizontal area (kg/m2).
        REAL(wp), INTENT(IN) :: q_mass

        !> Primitive cell vector: thickness, velocity, temperature and fractions.
        REAL(wp), INTENT(IN) :: qp(n_vars)

        p_dyn=0.0_wp
        IF (q_mass<=EPSILON(1.0_wp) .OR. qp(idx_h)<=0.0_wp) RETURN
        p_dyn=0.5_wp*(q_mass/qp(idx_h))*(qp(idx_u)*qp(idx_u)+qp(idx_v)*qp(idx_v))
    END FUNCTION dynamic_pressure_from_synchronized_state

END MODULE state_conversions
