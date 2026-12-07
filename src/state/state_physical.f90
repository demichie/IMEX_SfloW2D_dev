!> @file state_physical.f90
!> @brief Cell-local physical states for constitutive evaluations.
!> @details Constructs derived thermodynamic and kinematic properties from the canonical
!> conservative or primitive state without owning grid storage.

!> @brief Construct and refresh complete cell-local physical states.
!*******************************************************************************
!> @details Build or refresh reusable physical-state workspaces for REAL source
!> rates and COMPLEX Jacobian evaluations. Wet states use the shared mixture
!> thermodynamics; dry states receive a defined ambient reference. Active
!> nonuniform profiles are decoded by the canonical state conversion before
!> evaluating cell-local properties. Geometry is supplied by the caller and
!> omitted derivatives default to zero.
!*******************************************************************************
MODULE state_physical

    USE parameters_2d, ONLY : wp, n_vars, n_solid, n_add_gas
    USE parameters_2d, ONLY : idx_h, idx_T, idx_solid_first, idx_solid_last
    USE parameters_2d, ONLY : idx_add_gas_first, idx_add_gas_last, idx_u, idx_v
    USE parameters_2d, ONLY : idx_stoch, idx_pore
    USE parameters_2d, ONLY : liquid_flag, lava_flag
    USE parameters_2d, ONLY : slope_correction_flag, curvature_term_flag
    USE parameters_2d, ONLY : eps_sing, eps_sing4, idx_totMassEqn, idx_uEqn, idx_vEqn, idx_engyEqn
    USE constitutive_parameters_2d, ONLY : rho_a_amb, sp_heat_a, sp_heat_l, grav, T_ambient
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE state_types, ONLY : reset_physical_state_real, reset_physical_state_complex
    USE state_composition, ONLY : close_composition
    USE state_conversions, ONLY : conservative_to_primitive
    USE table_interpolation, ONLY : profile_table_type,profile_table_is_uniform,profile_uniform_at_thickness
    USE state_mixture, ONLY : evaluate_mixture, evaluate_mixture_heat_capacity,                                        &
        evaluate_mixture_phase_properties, evaluate_mixture_density, evaluate_reduced_gravity

    IMPLICIT NONE
    PRIVATE

    PUBLIC :: build_physical_state_from_q
    PUBLIC :: build_physical_state_from_qp
    PUBLIC :: update_physical_state_kinematics
    PUBLIC :: refresh_physical_state
    PUBLIC :: evaluate_density_from_qp
    PUBLIC :: evaluate_temperature_from_q

    INTERFACE evaluate_temperature_from_q
        MODULE PROCEDURE evaluate_temperature_from_q_real
        MODULE PROCEDURE evaluate_temperature_from_q_complex
    END INTERFACE evaluate_temperature_from_q

    INTERFACE build_physical_state_from_q
        MODULE PROCEDURE build_physical_state_from_q_real
        MODULE PROCEDURE build_physical_state_from_q_complex
    END INTERFACE build_physical_state_from_q

    INTERFACE build_physical_state_from_qp
        MODULE PROCEDURE build_physical_state_from_qp_real
        MODULE PROCEDURE build_physical_state_from_qp_complex
    END INTERFACE build_physical_state_from_qp

    INTERFACE update_physical_state_kinematics
        MODULE PROCEDURE update_kinematics_real
        MODULE PROCEDURE update_kinematics_complex
    END INTERFACE update_physical_state_kinematics

    INTERFACE refresh_physical_state
        MODULE PROCEDURE refresh_physical_state_real
        MODULE PROCEDURE refresh_physical_state_complex
    END INTERFACE refresh_physical_state

CONTAINS

    !> @brief Construct a REAL physical state from conservative variables.
    !> @details Wet states require positive thermal content and heat capacity; dry is canonical.
    !> Delegate active nonuniform decoding to state_conversions. For a uniform
    !> column, recover composition, temperature and regularized velocity directly,
    !> fill material properties and reduced gravity, then refresh local kinematics.
    !> @param[in] q Conservative cell vector: mass, momenta, thermal content and transported masses.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    !> @param[in] bx Local bed slope in the x direction (dimensionless).
    !> @param[in] by Local bed slope in the y direction (dimensionless).
    !> @param[in] bxx Second bed derivative in x (1/m).
    !> @param[in] bxy Mixed second bed derivative (1/m).
    !> @param[in] byy Second bed derivative in y (1/m).
    !> @param[out] accepted True if state reconstruction was admissible.
    !> @param[in] profile Optional validated table for the conservative decoding.
    SUBROUTINE build_physical_state_from_q_real(q,state,bx,by,bxx,bxy,byy,accepted,profile)

        !> Conservative cell vector: mass, momenta, thermal content and transported masses.
        REAL(wp), INTENT(IN) :: q(n_vars)

        !> Initialized cell-local physical-state workspace; values are updated in place.
        TYPE(physical_state_real), INTENT(INOUT) :: state

        !> Local bed slope in the x direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: bx

        !> Local bed slope in the y direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: by

        !> Second bed derivative in x (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxx

        !> Mixed second bed derivative (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxy

        !> Second bed derivative in y (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: byy

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Optional validated table for the conservative decoding.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Primitive vector recovered by the nonuniform-profile map.
        REAL(wp) :: qp_profile(n_vars)

        !> True when the nonuniform-profile conversion is admissible.
        LOGICAL :: profile_ok

        !> Mixture mass per unit horizontal area [kg/m2].
        REAL(wp) :: rho_h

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
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp) :: x_g(n_add_gas)

        !> Local first and second bed-elevation derivatives in x, y, xx, xy and yy order.
        REAL(wp) :: geometry(5)

        !> Mean mobile temperature [K].
        REAL(wp) :: T

        !> Cartesian horizontal x-velocity [m/s].
        REAL(wp) :: u

        !> Cartesian horizontal y-velocity [m/s].
        REAL(wp) :: v

        ! The profile inverse owns the only nonuniform conservative reconstruction.
        IF (PRESENT(profile)) THEN
            IF (.NOT.profile_table_is_uniform(profile)) THEN
                CALL conservative_to_primitive(q,qp_profile,accepted=profile_ok,profile=profile)

                IF (.NOT.profile_ok) THEN
                    CALL require_real_storage(state)
                    CALL reset_physical_state_real(state)
                    IF (PRESENT(accepted)) accepted=.FALSE.
                    RETURN
                END IF

                IF (.NOT.profile_uniform_at_thickness(profile,REAL(qp_profile(idx_h),wp))) THEN
                    CALL build_physical_state_from_qp_real(qp_profile,state,bx,by,bxx,bxy,byy,accepted)
                    RETURN
                END IF
            END IF
        END IF

        ! Reset reusable scratch before decoding this cell's physical quantities.
        CALL require_real_storage(state)
        CALL reset_physical_state_real(state)
        IF (PRESENT(accepted)) accepted=.FALSE.
        rho_h=q(1)
        IF (rho_h < 0.0_wp) RETURN

        IF (rho_h <= EPSILON(1.0_wp)) THEN
            state%h=0.0_wp; state%u=0.0_wp; state%v=0.0_wp
            state%x_s=0.0_wp; state%x_g=0.0_wp
            state%Zs=0.0_wp; state%p_excess=0.0_wp
            INCLUDE 'inc/dry_thermodynamics.inc'
            geometry=0.0_wp
            IF (PRESENT(bx)) geometry(1)=bx; IF (PRESENT(by)) geometry(2)=by
            IF (PRESENT(bxx)) geometry(3)=bxx; IF (PRESENT(bxy)) geometry(4)=bxy; IF (PRESENT(byy)) geometry(5)=byy
            CALL update_kinematics_real(state,geometry(1),geometry(2),geometry(3),geometry(4),geometry(5))
            IF (PRESENT(accepted)) accepted=.TRUE.
            RETURN
        END IF

        IF (q(idx_engyEqn)<=0.0_wp) RETURN
        x_s=q(idx_solid_first:idx_solid_last)/rho_h
        x_g=q(idx_add_gas_first:idx_add_gas_last)/rho_h
        IF (.NOT.close_composition(x_s,x_g)) RETURN
        CALL evaluate_mixture_heat_capacity(x_s,x_g,cp_m,cp_c)
        IF (REAL(cp_m,wp)<=0.0_wp) RETURN
        INCLUDE 'inc/temperature_from_energy.inc'
        IF (REAL(T,wp)<=0.0_wp) RETURN
        state%T=T
        CALL evaluate_mixture_phase_properties(state%T,x_s,x_g,rho_m,inv_rho_m,rho_c,inv_rho_c,                        &
            state%alpha_s,state%alpha_g)
        state%h=rho_h*inv_rho_m
        INCLUDE 'inc/velocity_from_momentum.inc'
        state%u=u; state%v=v
        state%x_s=x_s; state%x_g=x_g; state%rho_m=rho_m; state%inv_rho_m=inv_rho_m
        state%rho_c=rho_c; state%inv_rho_c=inv_rho_c; state%cp_m=cp_m; state%cp_c=cp_c
        state%Zs=0.0_wp; state%p_excess=0.0_wp
        IF (idx_stoch>0) state%Zs=q(idx_stoch)/rho_h
        IF (idx_pore>0) state%p_excess=q(idx_pore)/rho_h
        state%g_prime=evaluate_reduced_gravity(rho_m,inv_rho_m)
        ! Missing geometry derivatives denote a flat local reference.
        geometry=0.0_wp
        IF (PRESENT(bx)) geometry(1)=bx; IF (PRESENT(by)) geometry(2)=by
        IF (PRESENT(bxx)) geometry(3)=bxx; IF (PRESENT(bxy)) geometry(4)=bxy; IF (PRESENT(byy)) geometry(5)=byy
        CALL update_kinematics_real(state,geometry(1),geometry(2),geometry(3),geometry(4),geometry(5))
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE build_physical_state_from_q_real

    !> @brief Construct a COMPLEX physical state from conservative variables.
    !> @details Wet states require positive real thermal content and heat capacity.
    !> Delegate nonuniform decoding to the profile-aware conversion. In the uniform
    !> branch use shared thermodynamic and momentum kernels with complex arithmetic;
    !> use the dry reference for vanishing real mass.
    !> @param[in] q Conservative cell vector: mass, momenta, thermal content and transported masses.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    !> @param[in] bx Local bed slope in the x direction (dimensionless).
    !> @param[in] by Local bed slope in the y direction (dimensionless).
    !> @param[in] bxx Second bed derivative in x (1/m).
    !> @param[in] bxy Mixed second bed derivative (1/m).
    !> @param[in] byy Second bed derivative in y (1/m).
    !> @param[out] accepted True if state reconstruction was admissible.
    !> @param[in] profile Optional validated table for the conservative decoding.
    SUBROUTINE build_physical_state_from_q_complex(q,state,bx,by,bxx,bxy,byy,accepted,profile)

        !> Conservative cell vector: mass, momenta, thermal content and transported masses.
        COMPLEX(wp), INTENT(IN) :: q(n_vars)

        !> Initialized cell-local physical-state workspace; values are updated in place.
        TYPE(physical_state_complex), INTENT(INOUT) :: state

        !> Local bed slope in the x direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: bx

        !> Local bed slope in the y direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: by

        !> Second bed derivative in x (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxx

        !> Mixed second bed derivative (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxy

        !> Second bed derivative in y (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: byy

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Optional validated table for the conservative decoding.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Primitive vector recovered by the nonuniform-profile map.
        COMPLEX(wp) :: qp_profile(n_vars)

        !> True when the nonuniform-profile conversion is admissible.
        LOGICAL :: profile_ok

        !> Mixture mass per unit horizontal area [kg/m2].
        COMPLEX(wp) :: rho_h

        !> Mixture temperature [K].
        COMPLEX(wp) :: T

        !> Geometrical horizontal x velocity [m/s].
        COMPLEX(wp) :: u

        !> Geometrical horizontal y velocity [m/s].
        COMPLEX(wp) :: v

        !> Mixture mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_m

        !> Carrier mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_c

        !> Bulk mixture density [kg/m3].
        COMPLEX(wp) :: rho_m

        !> Reciprocal mixture density [m3/kg].
        COMPLEX(wp) :: inv_rho_m

        !> Carrier density [kg/m3].
        COMPLEX(wp) :: rho_c

        !> Reciprocal carrier density [m3/kg].
        COMPLEX(wp) :: inv_rho_c
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp) :: x_g(n_add_gas)

        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        COMPLEX(wp) :: alpha_s(n_solid)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        COMPLEX(wp) :: alpha_g(n_add_gas)

        !> Five real bed derivatives in order Bx, By, Bxx, Bxy, Byy.
        REAL(wp) :: geometry(5)

        ! The profile inverse owns the only nonuniform conservative reconstruction.
        IF (PRESENT(profile)) THEN
            IF (.NOT.profile_table_is_uniform(profile)) THEN
                CALL conservative_to_primitive(q,qp_profile,accepted=profile_ok,profile=profile)

                IF (.NOT.profile_ok) THEN
                    CALL require_complex_storage(state)
                    CALL reset_physical_state_complex(state)
                    IF (PRESENT(accepted)) accepted=.FALSE.
                    RETURN
                END IF

                IF (.NOT.profile_uniform_at_thickness(profile,REAL(qp_profile(idx_h),wp))) THEN
                    CALL build_physical_state_from_qp_complex(qp_profile,state,bx,by,bxx,bxy,byy,accepted)
                    RETURN
                END IF
            END IF
        END IF

        ! Clear scratch before decoding the next complex-step state.
        CALL require_complex_storage(state)
        CALL reset_physical_state_complex(state)
        IF (PRESENT(accepted)) accepted=.FALSE.
        rho_h=q(1); state%x_s=0.0_wp; state%x_g=0.0_wp
        state%Zs=0.0_wp; state%p_excess=0.0_wp
        IF (REAL(rho_h,wp) < 0.0_wp) RETURN
        IF (idx_stoch>0 .AND. REAL(rho_h,wp)>EPSILON(1.0_wp)) state%Zs=q(idx_stoch)/rho_h
        IF (idx_pore>0 .AND. REAL(rho_h,wp)>EPSILON(1.0_wp)) state%p_excess=q(idx_pore)/rho_h

        IF (REAL(rho_h,wp)>EPSILON(1.0_wp)) THEN
            IF (REAL(q(idx_engyEqn),wp)<=0.0_wp) RETURN
            x_s=q(idx_solid_first:idx_solid_last)/rho_h; x_g=q(idx_add_gas_first:idx_add_gas_last)/rho_h
            IF (.NOT.close_composition(x_s,x_g)) RETURN
            CALL evaluate_mixture_heat_capacity(x_s,x_g,cp_m,cp_c)
            IF (REAL(cp_m,wp)<=0.0_wp) RETURN
            INCLUDE 'inc/temperature_from_energy.inc'
            IF (REAL(T,wp)<=0.0_wp) RETURN
            CALL evaluate_mixture_phase_properties(T,x_s,x_g,rho_m,inv_rho_m,rho_c,inv_rho_c,                          &
                alpha_s,alpha_g)
            state%h=rho_h*inv_rho_m
            INCLUDE 'inc/velocity_from_momentum.inc'
            state%u=u; state%v=v
            state%T=T
            state%x_s=x_s; state%x_g=x_g; state%alpha_s=alpha_s; state%alpha_g=alpha_g
            state%rho_m=rho_m; state%inv_rho_m=inv_rho_m; state%rho_c=rho_c; state%inv_rho_c=inv_rho_c
            state%cp_m=cp_m; state%cp_c=cp_c; state%g_prime=evaluate_reduced_gravity(rho_m,inv_rho_m)
        ELSE
            state%h=0.0_wp; state%u=0.0_wp; state%v=0.0_wp
            INCLUDE 'inc/dry_thermodynamics.inc'
        END IF

        ! Missing geometry derivatives denote a flat local reference.
        geometry=0.0_wp
        IF (PRESENT(bx)) geometry(1)=bx; IF (PRESENT(by)) geometry(2)=by
        IF (PRESENT(bxx)) geometry(3)=bxx; IF (PRESENT(bxy)) geometry(4)=bxy; IF (PRESENT(byy)) geometry(5)=byy
        CALL update_kinematics_complex(state,geometry(1),geometry(2),geometry(3),geometry(4),geometry(5))
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE build_physical_state_from_q_complex

    !> @brief Construct a REAL physical state from primitive variables.
    !> @details Wet states require positive temperature and heat capacity; dry is canonical.
    !> Copy the primitive components into validated scratch, close its composition,
    !> derive mixture and phase properties and then evaluate geometry-dependent
    !> kinematics. The caller's primitive vector is unchanged.
    !> @param[in] qp Primitive cell vector: thickness, velocity, temperature and fractions.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    !> @param[in] bx Local bed slope in the x direction (dimensionless).
    !> @param[in] by Local bed slope in the y direction (dimensionless).
    !> @param[in] bxx Second bed derivative in x (1/m).
    !> @param[in] bxy Mixed second bed derivative (1/m).
    !> @param[in] byy Second bed derivative in y (1/m).
    !> @param[out] accepted True if state reconstruction was admissible.
    SUBROUTINE build_physical_state_from_qp_real(qp, state, bx, by, bxx, bxy, byy, accepted)

        !> Primitive cell vector: thickness, velocity, temperature and fractions.
        REAL(wp), INTENT(IN) :: qp(n_vars)

        !> Initialized cell-local physical-state workspace; values are updated in place.
        TYPE(physical_state_real), INTENT(INOUT) :: state

        !> Local bed slope in the x direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: bx

        !> Local bed slope in the y direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: by

        !> Second bed derivative in x (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxx

        !> Mixed second bed derivative (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxy

        !> Second bed derivative in y (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: byy

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Five real bed derivatives in order Bx, By, Bxx, Bxy, Byy.
        REAL(wp) :: geometry(5)

        ! Reset reusable scratch before decoding this cell's physical quantities.
        CALL require_real_storage(state)
        CALL reset_physical_state_real(state)
        IF (PRESENT(accepted)) accepted=.FALSE.
        state%h=qp(idx_h); state%u=qp(idx_u); state%v=qp(idx_v); state%T=qp(idx_T)
        state%x_s=qp(idx_solid_first:idx_solid_last)
        state%x_g=qp(idx_add_gas_first:idx_add_gas_last)
        IF (state%h < 0.0_wp) RETURN
        state%Zs=0.0_wp; state%p_excess=0.0_wp
        IF (idx_stoch>0) state%Zs=qp(idx_stoch)
        IF (idx_pore>0) state%p_excess=qp(idx_pore)

        IF (state%h <= EPSILON(1.0_wp)) THEN
            state%h=0.0_wp; state%u=0.0_wp; state%v=0.0_wp
            state%x_s=0.0_wp; state%x_g=0.0_wp
            state%Zs=0.0_wp; state%p_excess=0.0_wp
            INCLUDE 'inc/dry_thermodynamics.inc'
        ELSE
            IF (REAL(state%T,wp)<=0.0_wp) RETURN
            IF (.NOT.close_composition(state%x_s,state%x_g)) RETURN
            CALL evaluate_mixture(state%T,state%x_s,state%x_g,state%rho_m,state%inv_rho_m,                             &
                state%rho_c,state%inv_rho_c,state%cp_m,state%cp_c,state%alpha_s,state%alpha_g)
            IF (REAL(state%cp_m,wp)<=0.0_wp) RETURN
            state%g_prime=evaluate_reduced_gravity(state%rho_m,state%inv_rho_m)
        END IF

        ! Missing geometry derivatives denote a flat local reference.
        geometry=0.0_wp
        IF (PRESENT(bx)) geometry(1)=bx
        IF (PRESENT(by)) geometry(2)=by
        IF (PRESENT(bxx)) geometry(3)=bxx
        IF (PRESENT(bxy)) geometry(4)=bxy
        IF (PRESENT(byy)) geometry(5)=byy
        CALL update_kinematics_real(state,geometry(1),geometry(2),geometry(3),geometry(4),geometry(5))
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE build_physical_state_from_qp_real

    !> @brief Construct a COMPLEX physical state from primitive variables.
    !> @details Wet states require positive REAL temperature and heat capacity.
    !> Copy primitives into scratch, retain complex perturbations through composition
    !> and thermodynamic evaluation, and evaluate kinematics at fixed geometry.
    !> @param[in] qp Primitive cell vector: thickness, velocity, temperature and fractions.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    !> @param[in] bx Local bed slope in the x direction (dimensionless).
    !> @param[in] by Local bed slope in the y direction (dimensionless).
    !> @param[in] bxx Second bed derivative in x (1/m).
    !> @param[in] bxy Mixed second bed derivative (1/m).
    !> @param[in] byy Second bed derivative in y (1/m).
    !> @param[out] accepted True if state reconstruction was admissible.
    SUBROUTINE build_physical_state_from_qp_complex(qp, state, bx, by, bxx, bxy, byy, accepted)

        !> Primitive cell vector: thickness, velocity, temperature and fractions.
        COMPLEX(wp), INTENT(IN) :: qp(n_vars)

        !> Initialized cell-local physical-state workspace; values are updated in place.
        TYPE(physical_state_complex), INTENT(INOUT) :: state

        !> Local bed slope in the x direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: bx

        !> Local bed slope in the y direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: by

        !> Second bed derivative in x (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxx

        !> Mixed second bed derivative (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxy

        !> Second bed derivative in y (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: byy

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Five real bed derivatives in order Bx, By, Bxx, Bxy, Byy.
        REAL(wp) :: geometry(5)

        ! Clear scratch before decoding the next complex-step state.
        CALL require_complex_storage(state)
        CALL reset_physical_state_complex(state)
        IF (PRESENT(accepted)) accepted=.FALSE.
        state%h=qp(idx_h); state%u=qp(idx_u); state%v=qp(idx_v); state%T=qp(idx_T)
        state%x_s=qp(idx_solid_first:idx_solid_last)
        state%x_g=qp(idx_add_gas_first:idx_add_gas_last)
        IF (REAL(state%h,wp) < 0.0_wp) RETURN
        state%Zs=0.0_wp; state%p_excess=0.0_wp
        IF (idx_stoch>0) state%Zs=qp(idx_stoch)
        IF (idx_pore>0) state%p_excess=qp(idx_pore)

        IF (REAL(state%h,wp) <= EPSILON(1.0_wp)) THEN
            state%h=0.0_wp; state%u=0.0_wp; state%v=0.0_wp
            state%x_s=0.0_wp; state%x_g=0.0_wp
            state%Zs=0.0_wp; state%p_excess=0.0_wp
            INCLUDE 'inc/dry_thermodynamics.inc'
        ELSE
            IF (REAL(state%T,wp)<=0.0_wp) RETURN
            IF (.NOT.close_composition(state%x_s,state%x_g)) RETURN
            CALL evaluate_mixture(state%T,state%x_s,state%x_g,state%rho_m,state%inv_rho_m,                             &
                state%rho_c,state%inv_rho_c,state%cp_m,state%cp_c,state%alpha_s,state%alpha_g)
            IF (REAL(state%cp_m,wp)<=0.0_wp) RETURN
            state%g_prime=evaluate_reduced_gravity(state%rho_m,state%inv_rho_m)
        END IF

        ! Missing geometry derivatives denote a flat local reference.
        geometry=0.0_wp
        IF (PRESENT(bx)) geometry(1)=bx; IF (PRESENT(by)) geometry(2)=by
        IF (PRESENT(bxx)) geometry(3)=bxx; IF (PRESENT(bxy)) geometry(4)=bxy; IF (PRESENT(byy)) geometry(5)=byy
        CALL update_kinematics_complex(state,geometry(1),geometry(2),geometry(3),geometry(4),geometry(5))
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE build_physical_state_from_qp_complex

    !> @brief Refresh REAL thermodynamics and kinematics in an existing state.
    !> @details Dry fields are canonicalized; wet thermodynamics and kinematics are refreshed.
    !> Use the existing primitive values in the workspace, close the composition,
    !> recompute derived properties and retain validated allocation. On failure
    !> the partially refreshed workspace must not be used.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    !> @param[in] bx Local bed slope in the x direction (dimensionless).
    !> @param[in] by Local bed slope in the y direction (dimensionless).
    !> @param[in] bxx Second bed derivative in x (1/m).
    !> @param[in] bxy Mixed second bed derivative (1/m).
    !> @param[in] byy Second bed derivative in y (1/m).
    !> @param[out] accepted True if state reconstruction was admissible.
    SUBROUTINE refresh_physical_state_real(state,bx,by,bxx,bxy,byy,accepted)

        !> Initialized cell-local physical-state workspace; values are updated in place.
        TYPE(physical_state_real), INTENT(INOUT) :: state

        !> Local bed slope in the x direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: bx

        !> Local bed slope in the y direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: by

        !> Second bed derivative in x (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxx

        !> Mixed second bed derivative (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxy

        !> Second bed derivative in y (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: byy

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Five real bed derivatives in order Bx, By, Bxx, Bxy, Byy.
        REAL(wp) :: geometry(5)
        CALL require_real_storage(state)
        IF (PRESENT(accepted)) accepted=.FALSE.
        IF (REAL(state%h,wp)<0.0_wp) RETURN

        IF (REAL(state%h,wp)<=EPSILON(1.0_wp)) THEN
            state%h=0.0_wp; state%u=0.0_wp; state%v=0.0_wp
            state%x_s=0.0_wp; state%x_g=0.0_wp
            state%Zs=0.0_wp; state%p_excess=0.0_wp
            INCLUDE 'inc/dry_thermodynamics.inc'
        ELSE
            IF (REAL(state%T,wp)<=0.0_wp) RETURN
            IF (.NOT.close_composition(state%x_s,state%x_g)) RETURN
            CALL evaluate_mixture(state%T,state%x_s,state%x_g,state%rho_m,state%inv_rho_m,                             &
                state%rho_c,state%inv_rho_c,state%cp_m,state%cp_c,state%alpha_s,state%alpha_g)
            IF (REAL(state%cp_m,wp)<=0.0_wp) RETURN
            state%g_prime=evaluate_reduced_gravity(state%rho_m,state%inv_rho_m)
        END IF

        ! Missing geometry derivatives denote a flat local reference.
        geometry=0.0_wp
        IF (PRESENT(bx)) geometry(1)=bx; IF (PRESENT(by)) geometry(2)=by
        IF (PRESENT(bxx)) geometry(3)=bxx; IF (PRESENT(bxy)) geometry(4)=bxy; IF (PRESENT(byy)) geometry(5)=byy
        CALL update_kinematics_real(state,geometry(1),geometry(2),geometry(3),geometry(4),geometry(5))
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE refresh_physical_state_real

    !> @brief Refresh COMPLEX thermodynamics and kinematics in an existing state.
    !> @details Dry fields are canonicalized; wet thermodynamics and kinematics are refreshed.
    !> Use the existing primitive values in the workspace, close the composition,
    !> recompute derived properties and retain validated allocation. On failure
    !> the partially refreshed workspace must not be used.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    !> @param[in] bx Local bed slope in the x direction (dimensionless).
    !> @param[in] by Local bed slope in the y direction (dimensionless).
    !> @param[in] bxx Second bed derivative in x (1/m).
    !> @param[in] bxy Mixed second bed derivative (1/m).
    !> @param[in] byy Second bed derivative in y (1/m).
    !> @param[out] accepted True if state reconstruction was admissible.
    SUBROUTINE refresh_physical_state_complex(state,bx,by,bxx,bxy,byy,accepted)

        !> Initialized cell-local physical-state workspace; values are updated in place.
        TYPE(physical_state_complex), INTENT(INOUT) :: state

        !> Local bed slope in the x direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: bx

        !> Local bed slope in the y direction (dimensionless).
        REAL(wp), INTENT(IN), OPTIONAL :: by

        !> Second bed derivative in x (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxx

        !> Mixed second bed derivative (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: bxy

        !> Second bed derivative in y (1/m).
        REAL(wp), INTENT(IN), OPTIONAL :: byy

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Five real bed derivatives in order Bx, By, Bxx, Bxy, Byy.
        REAL(wp) :: geometry(5)
        CALL require_complex_storage(state)
        IF (PRESENT(accepted)) accepted=.FALSE.
        IF (REAL(state%h,wp)<0.0_wp) RETURN

        IF (REAL(state%h,wp)<=EPSILON(1.0_wp)) THEN
            state%h=0.0_wp; state%u=0.0_wp; state%v=0.0_wp
            state%x_s=0.0_wp; state%x_g=0.0_wp
            state%Zs=0.0_wp; state%p_excess=0.0_wp
            INCLUDE 'inc/dry_thermodynamics.inc'
        ELSE
            IF (REAL(state%T,wp)<=0.0_wp) RETURN
            IF (.NOT.close_composition(state%x_s,state%x_g)) RETURN
            CALL evaluate_mixture(state%T,state%x_s,state%x_g,state%rho_m,state%inv_rho_m,                             &
                state%rho_c,state%inv_rho_c,state%cp_m,state%cp_c,state%alpha_s,state%alpha_g)
            IF (REAL(state%cp_m,wp)<=0.0_wp) RETURN
            state%g_prime=evaluate_reduced_gravity(state%rho_m,state%inv_rho_m)
        END IF

        ! Missing geometry derivatives denote a flat local reference.
        geometry=0.0_wp
        IF (PRESENT(bx)) geometry(1)=bx; IF (PRESENT(by)) geometry(2)=by
        IF (PRESENT(bxx)) geometry(3)=bxx; IF (PRESENT(bxy)) geometry(4)=bxy; IF (PRESENT(byy)) geometry(5)=byy
        CALL update_kinematics_complex(state,geometry(1),geometry(2),geometry(3),geometry(4),geometry(5))
        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE refresh_physical_state_complex

    !> @brief Recover REAL temperature from conservative thermal content.
    !> @details For wet mass, a nonpositive q4, cp_m or recovered temperature is rejected.
    !> Use profile-aware conservative decoding for nonuniform tables. Otherwise
    !> recover the temperature directly from mass-specific sensible thermal content
    !> and mixture heat capacity, without constructing a full physical state.
    !> @param[in] q Conservative cell vector: mass, momenta, thermal content and transported masses.
    !> @param[out] T Mixture temperature (K).
    !> @param[out] accepted True if state reconstruction was admissible.
    !> @param[in] profile Optional validated table for geometric mean temperature recovery.
    SUBROUTINE evaluate_temperature_from_q_real(q,T,accepted,profile)

        !> Conservative cell vector: mass, momenta, thermal content and transported masses.
        REAL(wp), INTENT(IN) :: q(n_vars)

        !> Mixture temperature (K).
        REAL(wp), INTENT(OUT) :: T

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Optional validated table for geometric mean temperature recovery.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Primitive vector recovered by the nonuniform-profile map.
        REAL(wp) :: qp_profile(n_vars)

        !> True when the nonuniform-profile conversion is admissible.
        LOGICAL :: profile_ok

        !> Mixture mass per unit horizontal area [kg/m2].
        REAL(wp) :: rho_h

        !> Mixture mass-specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_m

        !> Carrier mass-specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_c
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp) :: x_g(n_add_gas)

        T=0.0_wp
        IF (PRESENT(accepted)) accepted=.FALSE.
        IF (PRESENT(profile)) THEN
            IF (.NOT.profile_table_is_uniform(profile)) THEN
                CALL conservative_to_primitive(q,qp_profile,accepted=profile_ok,profile=profile)
                IF (profile_ok) T=qp_profile(idx_T)
                IF (PRESENT(accepted)) accepted=profile_ok
                RETURN
            END IF
        END IF

        rho_h=q(1)
        IF (rho_h<0.0_wp) RETURN

        IF (rho_h<=EPSILON(1.0_wp)) THEN
            T=T_ambient
            IF (PRESENT(accepted)) accepted=.TRUE.
            RETURN
        END IF

        IF (q(idx_engyEqn)<=0.0_wp) RETURN
        x_s=q(idx_solid_first:idx_solid_last)/rho_h
        x_g=q(idx_add_gas_first:idx_add_gas_last)/rho_h
        IF (.NOT.close_composition(x_s,x_g)) RETURN
        CALL evaluate_mixture_heat_capacity(x_s,x_g,cp_m,cp_c)
        IF (REAL(cp_m,wp)<=0.0_wp) RETURN
        INCLUDE 'inc/temperature_from_energy.inc'

        IF (REAL(T,wp)<=0.0_wp) THEN
            T=0.0_wp
            RETURN
        END IF

        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE evaluate_temperature_from_q_real

    !> @brief Recover COMPLEX temperature from conservative thermal content.
    !> @details The REAL part determines admissibility; imaginary perturbations are preserved.
    !> Active profile tables use the differentiated conservative decoder. Uniform
    !> states recover temperature directly from the complex thermal content and
    !> heat capacity; the numerical dry branch has zero temperature perturbation.
    !> @param[in] q Conservative cell vector: mass, momenta, thermal content and transported masses.
    !> @param[out] T Mixture temperature (K).
    !> @param[out] accepted True if state reconstruction was admissible.
    !> @param[in] profile Optional validated table for geometric mean temperature recovery.
    SUBROUTINE evaluate_temperature_from_q_complex(q,T,accepted,profile)

        !> Conservative cell vector: mass, momenta, thermal content and transported masses.
        COMPLEX(wp), INTENT(IN) :: q(n_vars)

        !> Mixture temperature (K).
        COMPLEX(wp), INTENT(OUT) :: T

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT), OPTIONAL :: accepted

        !> Optional validated table for geometric mean temperature recovery.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Primitive vector recovered by the nonuniform-profile map.
        COMPLEX(wp) :: qp_profile(n_vars)

        !> True when the nonuniform-profile conversion is admissible.
        LOGICAL :: profile_ok

        !> Mixture mass per unit horizontal area [kg/m2].
        COMPLEX(wp) :: rho_h

        !> Mixture mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_m

        !> Carrier mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_c
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp) :: x_g(n_add_gas)

        T=(0.0_wp,0.0_wp)
        IF (PRESENT(accepted)) accepted=.FALSE.
        IF (PRESENT(profile)) THEN
            IF (.NOT.profile_table_is_uniform(profile)) THEN
                CALL conservative_to_primitive(q,qp_profile,accepted=profile_ok,profile=profile)
                IF (profile_ok) T=qp_profile(idx_T)
                IF (PRESENT(accepted)) accepted=profile_ok
                RETURN
            END IF
        END IF

        rho_h=q(1)
        IF (REAL(rho_h,wp)<0.0_wp) RETURN

        IF (REAL(rho_h,wp)<=EPSILON(1.0_wp)) THEN
            T=CMPLX(T_ambient,0.0_wp,wp)
            IF (PRESENT(accepted)) accepted=.TRUE.
            RETURN
        END IF

        IF (REAL(q(idx_engyEqn),wp)<=0.0_wp) RETURN
        x_s=q(idx_solid_first:idx_solid_last)/rho_h
        x_g=q(idx_add_gas_first:idx_add_gas_last)/rho_h
        IF (.NOT.close_composition(x_s,x_g)) RETURN
        CALL evaluate_mixture_heat_capacity(x_s,x_g,cp_m,cp_c)
        IF (REAL(cp_m,wp)<=0.0_wp) RETURN
        INCLUDE 'inc/temperature_from_energy.inc'

        IF (REAL(T,wp)<=0.0_wp) THEN
            T=(0.0_wp,0.0_wp)
            RETURN
        END IF

        IF (PRESENT(accepted)) accepted=.TRUE.
    END SUBROUTINE evaluate_temperature_from_q_complex

    !> @brief Evaluate mixture density and buoyancy from one REAL primitive cell.
    !> @details Dry cells return ambient density; below_ambient also includes neutral buoyancy.
    !> Evaluate the mixture EOS on the closed local composition for wet states,
    !> then compute signed reduced gravity. This read-only helper reports buoyancy
    !> classification without removing or modifying conservative mass.
    !> @param[in] qp Primitive cell vector: thickness, velocity, temperature and fractions.
    !> @param[out] rho_m Bulk mixture density (kg/m3).
    !> @param[out] g_prime Reduced gravitational acceleration (m/s2).
    !> @param[out] accepted True if state reconstruction was admissible.
    !> @param[out] below_ambient True for an accepted state at or below ambient density.
    SUBROUTINE evaluate_density_from_qp(qp,rho_m,g_prime,accepted,below_ambient)

        !> Primitive cell vector: thickness, velocity, temperature and fractions.
        REAL(wp), INTENT(IN) :: qp(n_vars)
        !> Bulk mixture density [kg/m3].
        REAL(wp), INTENT(OUT)  :: rho_m

        !> Signed reduced gravity relative to ambient air [m/s2].
        REAL(wp), INTENT(OUT)  :: g_prime

        !> True if state reconstruction was admissible.
        LOGICAL, INTENT(OUT) :: accepted

        !> True for an accepted state at or below ambient density.
        LOGICAL, INTENT(OUT), OPTIONAL :: below_ambient
        !> Reciprocal mixture density [m3/kg].
        REAL(wp) :: inv_rho_m

        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp) :: x_g(n_add_gas)

        accepted=.FALSE.
        rho_m=rho_a_amb
        g_prime=0.0_wp
        IF (PRESENT(below_ambient)) below_ambient=.FALSE.
        IF (qp(idx_h)<0.0_wp) RETURN

        IF (qp(idx_h)>EPSILON(1.0_wp)) THEN
            IF (qp(idx_T)<=0.0_wp) RETURN
            x_s=qp(idx_solid_first:idx_solid_last)
            x_g=qp(idx_add_gas_first:idx_add_gas_last)
            IF (.NOT.close_composition(x_s,x_g)) RETURN
            CALL evaluate_mixture_density(qp(idx_T),x_s,x_g,rho_m,inv_rho_m)
            g_prime=evaluate_reduced_gravity(rho_m,inv_rho_m)
        END IF
        ! Neutral-buoyancy cells are removed as well. This includes
        ! numerical near-dry states that return atmospheric density.
        IF (PRESENT(below_ambient)) below_ambient=rho_m<=rho_a_amb
        accepted=.TRUE.
    END SUBROUTINE evaluate_density_from_qp

    !> @brief Refresh REAL kinematic properties from velocity and local geometry.
    !> @details Compute horizontal and total speed, slope-induced vertical velocity and
    !> optional curvature acceleration using the shared geometry kernel. Evaluate
    !> Richardson number from horizontal speed and reduced gravity independently.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    !> @param[in] bx Local bed slope in the x direction (dimensionless).
    !> @param[in] by Local bed slope in the y direction (dimensionless).
    !> @param[in] bxx Second bed derivative in x (1/m).
    !> @param[in] bxy Mixed second bed derivative (1/m).
    !> @param[in] byy Second bed derivative in y (1/m).
    SUBROUTINE update_kinematics_real(state,bx,by,bxx,bxy,byy)

        !> Initialized cell-local physical-state workspace; values are updated in place.
        TYPE(physical_state_real), INTENT(INOUT) :: state

        !> Local bed slope in the x direction (dimensionless).
        REAL(wp), INTENT(IN) :: bx

        !> Local bed slope in the y direction (dimensionless).
        REAL(wp), INTENT(IN) :: by

        !> Second bed derivative in x (1/m).
        REAL(wp), INTENT(IN) :: bxx

        !> Mixed second bed derivative (1/m).
        REAL(wp), INTENT(IN) :: bxy

        !> Second bed derivative in y (1/m).
        REAL(wp), INTENT(IN) :: byy
        INCLUDE 'inc/kinematics.inc'
        state%Ri=richardson_real(state%h,state%u,state%v,state%g_prime)
    END SUBROUTINE update_kinematics_real

    !> @brief Refresh COMPLEX kinematic properties from velocity and local geometry.
    !> @details Use the same kinematic and Richardson kernels with complex velocities
    !> and thermodynamics but fixed real geometry, preserving local derivatives.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    !> @param[in] bx Local bed slope in the x direction (dimensionless).
    !> @param[in] by Local bed slope in the y direction (dimensionless).
    !> @param[in] bxx Second bed derivative in x (1/m).
    !> @param[in] bxy Mixed second bed derivative (1/m).
    !> @param[in] byy Second bed derivative in y (1/m).
    SUBROUTINE update_kinematics_complex(state,bx,by,bxx,bxy,byy)

        !> Initialized cell-local physical-state workspace; values are updated in place.
        TYPE(physical_state_complex), INTENT(INOUT) :: state

        !> Local bed slope in the x direction (dimensionless).
        REAL(wp), INTENT(IN) :: bx

        !> Local bed slope in the y direction (dimensionless).
        REAL(wp), INTENT(IN) :: by

        !> Second bed derivative in x (1/m).
        REAL(wp), INTENT(IN) :: bxx

        !> Mixed second bed derivative (1/m).
        REAL(wp), INTENT(IN) :: bxy

        !> Second bed derivative in y (1/m).
        REAL(wp), INTENT(IN) :: byy
        INCLUDE 'inc/kinematics.inc'
        state%Ri=richardson_complex(state%h,state%u,state%v,state%g_prime)
    END SUBROUTINE update_kinematics_complex

    !> @brief Evaluate the REAL depth-averaged Richardson number.
    !> @details Use reduced gravity times depth divided by horizontal speed squared.
    !> Return zero at exact rest and cap large positive values at 1e15 using
    !> the shared guarded formula.
    !> @param[in] h Flow thickness (m).
    !> @param[in] u Depth-averaged x velocity (m/s).
    !> @param[in] v Depth-averaged y velocity (m/s).
    !> @param[in] g_prime Reduced gravitational acceleration (m/s2).
    !> @return Depth-averaged Richardson number.
    REAL(wp) FUNCTION richardson_real(h,u,v,g_prime)
        !> Flow thickness [m].
        REAL(wp), INTENT(IN)  :: h

        !> Cartesian horizontal x-velocity [m/s].
        REAL(wp), INTENT(IN)  :: u

        !> Cartesian horizontal y-velocity [m/s].
        REAL(wp), INTENT(IN)  :: v

        !> Signed reduced gravity relative to ambient air [m/s2].
        REAL(wp), INTENT(IN)  :: g_prime

        !> Squared horizontal velocity magnitude [m2/s2].
        REAL(wp) :: mod_vel_hor_sq

        !> Signed depth-averaged Richardson number [-].
        REAL(wp) :: ri
        INCLUDE 'inc/richardson.inc'
        richardson_real=ri
    END FUNCTION richardson_real

    !> @brief Evaluate the COMPLEX depth-averaged Richardson number.
    !> @details Apply the common Richardson kernel; the real part selects the zero-speed
    !> and capped branches, while the quotient retains its complex perturbation.
    !> @param[in] h Flow thickness (m).
    !> @param[in] u Depth-averaged x velocity (m/s).
    !> @param[in] v Depth-averaged y velocity (m/s).
    !> @param[in] g_prime Reduced gravitational acceleration (m/s2).
    !> @return Depth-averaged Richardson number.
    COMPLEX(wp) FUNCTION richardson_complex(h,u,v,g_prime)
        !> Flow thickness [m].
        COMPLEX(wp), INTENT(IN)  :: h

        !> Cartesian horizontal x-velocity [m/s].
        COMPLEX(wp), INTENT(IN)  :: u

        !> Cartesian horizontal y-velocity [m/s].
        COMPLEX(wp), INTENT(IN)  :: v

        !> Signed reduced gravity relative to ambient air [m/s2].
        COMPLEX(wp), INTENT(IN)  :: g_prime

        !> Squared horizontal velocity magnitude [m2/s2].
        COMPLEX(wp) :: mod_vel_hor_sq

        !> Signed depth-averaged Richardson number [-].
        COMPLEX(wp) :: ri
        INCLUDE 'inc/richardson.inc'
        richardson_complex=ri
    END FUNCTION richardson_complex

    !> @brief Require an initialized REAL physical-state workspace.
    !> @details Check the setup-time layout validity flag before filling the workspace.
    !> An uninitialized workspace is a programming error and terminates execution;
    !> this guard never allocates memory inside a source-cell evaluation.
    !> @param[in] state Initialized physical-state workspace inspected without modification.
    SUBROUTINE require_real_storage(state)

        !> Initialized physical-state workspace inspected without modification.
        TYPE(physical_state_real), INTENT(IN) :: state
        IF (.NOT.state%layout_valid) ERROR STOP 'state REAL workspace was not validated at setup'
    END SUBROUTINE require_real_storage

    !> @brief Require an initialized COMPLEX physical-state workspace.
    !> @details Require validated complex composition storage before derivative evaluation.
    !> Fail immediately rather than allocating or silently repairing a worker workspace.
    !> @param[in] state Initialized physical-state workspace inspected without modification.
    SUBROUTINE require_complex_storage(state)

        !> Initialized physical-state workspace inspected without modification.
        TYPE(physical_state_complex), INTENT(IN) :: state
        IF (.NOT.state%layout_valid) ERROR STOP 'state COMPLEX workspace was not validated at setup'
    END SUBROUTINE require_complex_storage

END MODULE state_physical
