!> @file state_mixture.f90
!> @brief Mixture thermodynamics and uniform-column packing constraints.
!> @details Implements shared REAL/COMPLEX thermodynamic relations and conservative
!> packing helpers used by state conversion, spatial transport and physical sources.

!> @brief Mixture thermodynamic properties shared by REAL and COMPLEX state paths.
!*******************************************************************************
!> @details Evaluate densities, specific heats and phase volumes from closed mass
!> fractions at the configured reference pressure. Ideal gas and constant-density
!> liquid carriers share the material catalog; the REAL and COMPLEX variants
!> include the same algebra. Packing helpers operate directly on conservative
!> uniform-column inventories, independently of profile-moment inversion.
!*******************************************************************************
MODULE state_mixture

    USE parameters_2d, ONLY : wp, gas_flag
    USE parameters_2d, ONLY : n_eqns,idx_totMassEqn,idx_engyEqn,idx_solidEqn_first,idx_solidEqn_last,                  &
        idx_addGasEqn_first,idx_addGasEqn_last
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : n_solid, n_add_gas, n_vars, idx_h, idx_T,                                                &
        idx_solid_first, idx_solid_last, idx_add_gas_first, idx_add_gas_last
    USE constitutive_parameters_2d, ONLY : sp_heat_a, sp_heat_g, sp_heat_l
    USE solid_transport_parameters_2d, ONLY : sp_heat_s
    USE constitutive_parameters_2d, ONLY : sp_gas_const_a, sp_gas_const_g
    USE constitutive_parameters_2d, ONLY : inv_pres, pres, rho_l, inv_rho_l
    USE constitutive_parameters_2d, ONLY : rho_a_amb, grav
    USE solid_transport_parameters_2d, ONLY : inv_rho_s, diam_s, rho_s
    USE state_composition, ONLY : normalize_face_composition,conservative_mass_admissible

    IMPLICIT NONE
    PRIVATE

    PUBLIC :: evaluate_mixture
    PUBLIC :: evaluate_mixture_heat_capacity
    PUBLIC :: evaluate_mixture_density
    PUBLIC :: evaluate_reduced_gravity
    PUBLIC :: evaluate_gas_specific_volume
    PUBLIC :: evaluate_mixture_phase_properties
    PUBLIC :: sauter_diameter, average_density_solids
    PUBLIC :: evaluate_mixture_from_volume, primitive_to_volume_fractions
    PUBLIC :: conservative_phase_volumes,conservative_packing_bound,volume_packing_bound
    PUBLIC :: conservative_packing_polynomial

    INTERFACE evaluate_mixture
        MODULE PROCEDURE evaluate_mixture_real
        MODULE PROCEDURE evaluate_mixture_complex
    END INTERFACE evaluate_mixture

    !> Complete density and phase-volume properties when heat capacity is
    !> already available or is not consumed. Shares the exact density formula
    !> with evaluate_mixture, without repeating heat-capacity work.
    INTERFACE evaluate_mixture_phase_properties
        MODULE PROCEDURE evaluate_mixture_phase_properties_real
        MODULE PROCEDURE evaluate_mixture_phase_properties_complex
    END INTERFACE evaluate_mixture_phase_properties

    INTERFACE evaluate_mixture_heat_capacity
        MODULE PROCEDURE evaluate_mixture_heat_capacity_real
        MODULE PROCEDURE evaluate_mixture_heat_capacity_complex
    END INTERFACE evaluate_mixture_heat_capacity

    INTERFACE evaluate_mixture_density
        MODULE PROCEDURE evaluate_mixture_density_real
        MODULE PROCEDURE evaluate_mixture_density_complex
    END INTERFACE evaluate_mixture_density

    INTERFACE evaluate_gas_specific_volume
        MODULE PROCEDURE gas_specific_volume_real
        MODULE PROCEDURE gas_specific_volume_complex
        MODULE PROCEDURE gas_specific_volume_complex_real_const
    END INTERFACE evaluate_gas_specific_volume

    INTERFACE evaluate_reduced_gravity
        MODULE PROCEDURE evaluate_reduced_gravity_real
        MODULE PROCEDURE evaluate_reduced_gravity_complex
    END INTERFACE evaluate_reduced_gravity

CONTAINS

    !> @brief Scaled extensive heat capacity and gas constant of a conservative vector.
    !> @details The residual ambient mass is formed before scaling. The same linear
    !>          constituent sums apply to an inventory or to a signed increment.
    !> @param[in] q Conservative vector or conservative increment.
    !> @param[in] scale Positive mass scale for numerical conditioning.
    !> @param[out] heat Extensive heat capacity divided by scale.
    !> @param[out] gas Extensive ideal-gas constant divided by scale.
    PURE SUBROUTINE conservative_thermal_moments(q,scale,heat,gas)

        !> Conservative vector or conservative increment.
        REAL(wp), INTENT(IN) :: q(n_eqns)

        !> Positive mass scale for numerical conditioning.
        REAL(wp), INTENT(IN) :: scale

        !> Extensive heat capacity divided by scale.
        REAL(wp), INTENT(OUT) :: heat

        !> Extensive ideal-gas constant divided by scale.
        REAL(wp), INTENT(OUT) :: gas

        !> Residual ambient-gas inventory divided by the common conditioning mass scale.
        REAL(wp) :: ambient

        ambient=(q(idx_totMassEqn)-(SUM(q(idx_solidEqn_first:idx_solidEqn_last))+                                      &
            SUM(q(idx_addGasEqn_first:idx_addGasEqn_last))))/scale
        heat=SUM((q(idx_solidEqn_first:idx_solidEqn_last)/scale)*sp_heat_s)+ambient*sp_heat_a
        gas=ambient*sp_gas_const_a

        IF (n_add_gas>0) THEN
            heat=heat+SUM((q(idx_addGasEqn_first:idx_addGasEqn_last)/scale)*sp_heat_g)
            gas=gas+SUM((q(idx_addGasEqn_first:idx_addGasEqn_last)/scale)*sp_gas_const_g)
        END IF
    END SUBROUTINE conservative_thermal_moments

    !> @brief Uniform-column packing residual along an affine conservative state.
    !> @details For q(t)=base+t*delta, the gas residual is E*G/p-beta*Vs*C,
    !>          where E, G, Vs and C are affine extensive quantities scaled by
    !>          a common mass. For a liquid the residual is Vc-beta*Vs.
    !>          Roots delimit packing intervals, not complete state admissibility.
    !> @param[in] base Conservative state at t=0.
    !> @param[in] delta Signed conservative increment at t=1.
    !> @param[in] beta Local non-worsening carrier/solid volume ratio.
    !> @param[out] coeff Constant, linear and quadratic residual coefficients.
    PURE SUBROUTINE conservative_packing_polynomial(base,delta,beta,coeff)

        !> Conservative state at t=0.
        REAL(wp), INTENT(IN) :: base(n_eqns)

        !> Signed conservative increment at t=1.
        REAL(wp), INTENT(IN) :: delta(n_eqns)

        !> Local non-worsening carrier/solid volume ratio.
        REAL(wp), INTENT(IN) :: beta

        !> Constant, linear and quadratic residual coefficients.
        REAL(wp), INTENT(OUT) :: coeff(3)

        !> Common positive areal-mass scale used before forming polynomial products [kg/m2].
        REAL(wp) :: scale

        !> Solid volume in the base state divided by the conditioning mass scale [m3/kg].
        REAL(wp) :: solid

        !> Signed solid-volume increment divided by the same conditioning mass scale [m3/kg].
        REAL(wp) :: solid_delta

        !> Scaled heat-capacity moment of the base state [J/(kg K)].
        REAL(wp) :: h0

        !> Scaled heat-capacity moment of the conservative increment [J/(kg K)].
        REAL(wp) :: h1

        !> Scaled gas-constant moment of the base state [J/(kg K)].
        REAL(wp) :: g0

        !> Scaled gas-constant moment of the conservative increment [J/(kg K)].
        REAL(wp) :: g1

        !> Scaled sensible thermal content of the base state [J/kg].
        REAL(wp) :: e0

        !> Scaled sensible thermal-content increment [J/kg].
        REAL(wp) :: e1

        ! Scale the affine inventories before forming polynomial products.
        coeff=0.0_wp
        scale=MAX(ABS(base(idx_totMassEqn)),ABS(delta(idx_totMassEqn)))
        IF (scale<=0.0_wp) RETURN
        solid=SUM((base(idx_solidEqn_first:idx_solidEqn_last)/scale)/rho_s)

        ! The gas EOS produces a quadratic residual; the liquid EOS is linear.
        IF (gas_flag) THEN
            CALL conservative_thermal_moments(base,scale,h0,g0)
            CALL conservative_thermal_moments(delta,scale,h1,g1)
            e0=base(idx_engyEqn)/scale
            e1=delta(idx_engyEqn)/scale
            coeff=[e0*g0*inv_pres-beta*solid*h0,(e0*g1+e1*g0)*inv_pres-beta*solid*h1,e1*g1*inv_pres]
        ELSE
            coeff(1)=((base(idx_totMassEqn)-SUM(base(idx_solidEqn_first:idx_solidEqn_last)))/scale)*                   &
                inv_rho_l-beta*solid
            coeff(2)=(delta(idx_totMassEqn)/scale)*inv_rho_l
        END IF

        ! The carrier-only direction keeps the established evaluation order.
        IF (ANY(delta(idx_solidEqn_first:idx_solidEqn_last)/=0.0_wp)) THEN
            solid_delta=SUM((delta(idx_solidEqn_first:idx_solidEqn_last)/scale)/rho_s)
            IF (gas_flag) THEN
                coeff(2)=coeff(2)-beta*solid_delta*h0
                coeff(3)=coeff(3)-beta*solid_delta*h1
            ELSE
                coeff(2)=((delta(idx_totMassEqn)-SUM(delta(idx_solidEqn_first:idx_solidEqn_last)))/scale)*             &
                    inv_rho_l-beta*solid_delta
            END IF
        END IF
    END SUBROUTINE conservative_packing_polynomial

    !> @brief Evaluate uniform phase volumes per unit mixture mass directly from conserved inventories.
    !> @details Validate finite, nonnegative conservative masses before recovering phase
    !> specific volumes. For a gas carrier, derive temperature from the sensible
    !> thermal content and extensive heat capacity, then apply the ideal-gas law.
    !> For a liquid carrier use its constant specific volume. Return zero volumes
    !> for the accepted dry branch; no volume fractions are clipped.
    !> @param[in] q Conservative vector.
    !> @param[out] vs Solid specific volume [m3/kg].
    !> @param[out] vc Carrier specific volume [m3/kg].
    !> @param[out] valid Whether the uniform thermodynamic state is defined.
    PURE SUBROUTINE conservative_phase_volumes(q,vs,vc,valid)

        !> Conservative vector.
        REAL(wp), INTENT(IN) :: q(n_eqns)

        !> Solid specific volume [m3/kg].
        REAL(wp), INTENT(OUT) :: vs

        !> Carrier specific volume [m3/kg].
        REAL(wp), INTENT(OUT) :: vc

        !> Whether the uniform thermodynamic state is defined.
        LOGICAL, INTENT(OUT) :: valid

        !> Mixture mass per unit horizontal area [kg/m2].
        REAL(wp) :: rho_h

        !> Total carrier mass, including all gas species for a gas carrier [kg/m2].
        REAL(wp) :: rho_h_c

        !> Mixture heat capacity obtained from conservative thermal moments [J/(kg K)].
        REAL(wp) :: heat

        !> Gas-constant contribution per unit mixture mass [J/(kg K)].
        REAL(wp) :: gas

        vs=0.0_wp
        vc=0.0_wp
        valid=.FALSE.
        IF (.NOT.ALL(ieee_is_finite(q))) RETURN
        IF (.NOT.conservative_mass_admissible(q)) RETURN
        rho_h=q(idx_totMassEqn)
        rho_h_c=rho_h-SUM(q(idx_solidEqn_first:idx_solidEqn_last))
        IF (rho_h_c<0.0_wp) RETURN

        IF (rho_h==0.0_wp .OR. (rho_h<=EPSILON(1.0_wp) .AND. q(idx_engyEqn)<=0.0_wp)) THEN
            valid=.TRUE.
            RETURN
        END IF

        ! Recover phase volumes from the stored masses, without a primitive repair.
        IF (q(idx_engyEqn)<=0.0_wp) RETURN
        vs=SUM((q(idx_solidEqn_first:idx_solidEqn_last)/rho_h)/rho_s)

        IF (gas_flag) THEN
            CALL conservative_thermal_moments(q,rho_h,heat,gas)
            IF (heat<=0.0_wp .OR. gas<0.0_wp) RETURN
            vc=((q(idx_engyEqn)/rho_h)/heat)*gas*inv_pres
        ELSE
            vc=(rho_h_c/rho_h)*inv_rho_l
        END IF

        valid=ALL(ieee_is_finite([vs,vc])) .AND. vs>=0.0_wp .AND. vc>=0.0_wp .AND. vs+vc>0.0_wp
    END SUBROUTINE conservative_phase_volumes

    !> @brief Local carrier-to-solid volume bound for non-worsening packing.
    !> @details Cap the actual ratio by the physical packing ratio. A larger returned
    !>          bound indicates a less concentrated state, up to the physical limit.
    !>          No mass or concentration tolerance is added to the state.
    !> @param[in] q Conservative vector with admissible constituent inventories.
    !> @param[in] packing Physical maximum solid volume fraction.
    !> @param[out] beta Minimum carrier volume per solid volume for the next transfer.
    !> @param[out] valid Whether the uniform state is defined.
    PURE SUBROUTINE conservative_packing_bound(q,packing,beta,valid)

        !> Conservative vector with admissible constituent inventories.
        REAL(wp), INTENT(IN) :: q(n_eqns)

        !> Physical maximum solid volume fraction.
        REAL(wp), INTENT(IN) :: packing

        !> Minimum carrier volume per solid volume for the next transfer.
        REAL(wp), INTENT(OUT) :: beta

        !> Whether the uniform state is defined.
        LOGICAL, INTENT(OUT) :: valid

        !> Solid phase volume per unit mixture mass [m3/kg].
        REAL(wp) :: vs

        !> Carrier phase volume per unit mixture mass [m3/kg].
        REAL(wp) :: vc

        beta=0.0_wp
        valid=.FALSE.
        IF (packing<=0.0_wp .OR. packing>=1.0_wp) RETURN
        CALL conservative_phase_volumes(q,vs,vc,valid)
        IF (.NOT.valid) RETURN
        beta=volume_packing_bound(vs,vc,packing)
    END SUBROUTINE conservative_packing_bound

    !> @brief Local non-worsening packing ratio from nonnegative phase volumes.
    !> @details For nonnegative solid and carrier volumes, use the physical ratio
    !> @f$ (1-\alpha_{\max})/\alpha_{\max} @f$ unless the current carrier/solid
    !> ratio is smaller. A pre-existing overpacked state is therefore not made
    !> more concentrated by the subsequent bounded transfer. No division by a
    !> zero solid volume is required.
    !> @param[in] vs Solid volume on any common extensive or specific scale.
    !> @param[in] vc Carrier volume on the same scale.
    !> @param[in] packing Physical maximum solid volume fraction, strictly between zero and one.
    !> @return Smaller of the physical and current carrier/solid volume ratios.
    PURE REAL(wp) FUNCTION volume_packing_bound(vs,vc,packing) RESULT(beta)

        !> Solid volume on any common extensive or specific scale.
        REAL(wp), INTENT(IN) :: vs

        !> Carrier volume on the same scale.
        REAL(wp), INTENT(IN) :: vc

        !> Physical maximum solid volume fraction, strictly between zero and one.
        REAL(wp), INTENT(IN) :: packing

        beta=(1.0_wp-packing)/packing
        IF (vs>0.0_wp) THEN
            IF (vc<beta*vs) beta=vc/vs
        END IF
    END FUNCTION volume_packing_bound


    !> @brief Evaluate all REAL mixture thermodynamic and phase-volume properties.
    !> @details Use the shared mass-weighted heat capacity and additive-specific-volume
    !> kernels to compute density, heat capacities and constituent volume fractions.
    !> Inputs are closed mass fractions, not repaired by this routine. The carrier
    !> includes ambient air and additional gases, or a constant-density liquid.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] x_s Closed solid mass fractions, with n_solid entries.
    !> @param[in] x_g Closed additional-gas mass fractions, with n_add_gas entries.
    !> @param[out] rho_m Bulk mixture density (kg/m3).
    !> @param[out] inv_rho_m Reciprocal bulk mixture density (m3/kg).
    !> @param[out] rho_c Carrier-phase density (kg/m3).
    !> @param[out] inv_rho_c Reciprocal carrier density (m3/kg).
    !> @param[out] cp_m Mass-specific mixture heat capacity (J/kg/K).
    !> @param[out] cp_c Carrier heat capacity (J/kg/K).
    !> @param[out] alpha_s Solid phase volume fractions, with n_solid entries.
    !> @param[out] alpha_g Additional-gas phase volume fractions, with n_add_gas entries.
    SUBROUTINE evaluate_mixture_real(T, x_s, x_g, rho_m, inv_rho_m, rho_c, inv_rho_c,                                  &
            cp_m, cp_c, alpha_s, alpha_g)

        !> Mixture temperature (K).
        REAL(wp), INTENT(IN) :: T
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Bulk mixture density (kg/m3).
        REAL(wp), INTENT(OUT) :: rho_m

        !> Reciprocal bulk mixture density (m3/kg).
        REAL(wp), INTENT(OUT) :: inv_rho_m

        !> Carrier-phase density (kg/m3).
        REAL(wp), INTENT(OUT) :: rho_c

        !> Reciprocal carrier density (m3/kg).
        REAL(wp), INTENT(OUT) :: inv_rho_c

        !> Mass-specific mixture heat capacity (J/kg/K).
        REAL(wp), INTENT(OUT) :: cp_m

        !> Carrier heat capacity (J/kg/K).
        REAL(wp), INTENT(OUT) :: cp_c
        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        REAL(wp), INTENT(OUT)  :: alpha_s(n_solid)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        REAL(wp), INTENT(OUT)  :: alpha_g(n_add_gas)
        !> Total carrier mass fraction, including all additional gases [-].
        REAL(wp) :: x_c

        !> Mass-specific gas constant of the carrier gas mixture [J/(kg K)].
        REAL(wp) :: gas_const_c

        !> Reciprocal density of each additional gas [m3/kg].
        REAL(wp) :: inv_rho_g(n_add_gas)

        !> Carrier heat-capacity contribution per unit bulk mixture mass [J/(kg K)].
        REAL(wp) :: carrier_sp_heat_mass

        INCLUDE 'inc/mixture_heat_capacity.inc'
        INCLUDE 'inc/mixture_from_mass.inc'
    END SUBROUTINE evaluate_mixture_real

    !> @brief Evaluate all COMPLEX mixture thermodynamic and phase-volume properties.
    !> @details Evaluate the identical included thermodynamic kernels with complex-step
    !> arithmetic. The real parts select the carrier fallback branch while the
    !> arithmetic retains the temperature and composition perturbations.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] x_s Closed solid mass fractions, with n_solid entries.
    !> @param[in] x_g Closed additional-gas mass fractions, with n_add_gas entries.
    !> @param[out] rho_m Bulk mixture density (kg/m3).
    !> @param[out] inv_rho_m Reciprocal bulk mixture density (m3/kg).
    !> @param[out] rho_c Carrier-phase density (kg/m3).
    !> @param[out] inv_rho_c Reciprocal carrier density (m3/kg).
    !> @param[out] cp_m Mass-specific mixture heat capacity (J/kg/K).
    !> @param[out] cp_c Carrier heat capacity (J/kg/K).
    !> @param[out] alpha_s Solid phase volume fractions, with n_solid entries.
    !> @param[out] alpha_g Additional-gas phase volume fractions, with n_add_gas entries.
    SUBROUTINE evaluate_mixture_complex(T, x_s, x_g, rho_m, inv_rho_m, rho_c, inv_rho_c,                               &
            cp_m, cp_c, alpha_s, alpha_g)

        !> Mixture temperature (K).
        COMPLEX(wp), INTENT(IN) :: T
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Bulk mixture density (kg/m3).
        COMPLEX(wp), INTENT(OUT) :: rho_m

        !> Reciprocal bulk mixture density (m3/kg).
        COMPLEX(wp), INTENT(OUT) :: inv_rho_m

        !> Carrier-phase density (kg/m3).
        COMPLEX(wp), INTENT(OUT) :: rho_c

        !> Reciprocal carrier density (m3/kg).
        COMPLEX(wp), INTENT(OUT) :: inv_rho_c

        !> Mass-specific mixture heat capacity (J/kg/K).
        COMPLEX(wp), INTENT(OUT) :: cp_m

        !> Carrier heat capacity (J/kg/K).
        COMPLEX(wp), INTENT(OUT) :: cp_c
        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        COMPLEX(wp), INTENT(OUT)  :: alpha_s(n_solid)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        COMPLEX(wp), INTENT(OUT)  :: alpha_g(n_add_gas)
        !> Total carrier mass fraction, including all additional gases [-].
        COMPLEX(wp) :: x_c

        !> Mass-specific gas constant of the carrier gas mixture [J/(kg K)].
        COMPLEX(wp) :: gas_const_c

        !> Reciprocal density of each additional gas [m3/kg].
        COMPLEX(wp) :: inv_rho_g(n_add_gas)

        !> Carrier heat-capacity contribution per unit bulk mixture mass [J/(kg K)].
        COMPLEX(wp) :: carrier_sp_heat_mass

        INCLUDE 'inc/mixture_heat_capacity.inc'
        INCLUDE 'inc/mixture_from_mass.inc'
    END SUBROUTINE evaluate_mixture_complex

    !> @brief Evaluate REAL bulk density from composition and temperature.
    !> @details Use the shared density kernel to compute the reciprocal mixture volume
    !> from constituent mass fractions, without evaluating heat capacities or
    !> phase fractions. Requires closed composition and positive temperature.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] x_s Closed solid mass fractions, with n_solid entries.
    !> @param[in] x_g Closed additional-gas mass fractions, with n_add_gas entries.
    !> @param[out] rho_m Bulk mixture density (kg/m3).
    !> @param[out] inv_rho_m Reciprocal bulk mixture density (m3/kg).
    SUBROUTINE evaluate_mixture_density_real(T,x_s,x_g,rho_m,inv_rho_m)
        !> Mean mobile temperature [K].
        REAL(wp), INTENT(IN)  :: T

        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Bulk mixture density (kg/m3).
        REAL(wp), INTENT(OUT) :: rho_m

        !> Reciprocal bulk mixture density (m3/kg).
        REAL(wp), INTENT(OUT) :: inv_rho_m
        !> Total carrier mass fraction, including all additional gases [-].
        REAL(wp) :: x_c

        !> Mass-specific gas constant of the carrier gas mixture [J/(kg K)].
        REAL(wp) :: gas_const_c

        !> Reciprocal carrier density [m3/kg].
        REAL(wp) :: inv_rho_c
        INCLUDE 'inc/density_from_mass.inc'
    END SUBROUTINE evaluate_mixture_density_real

    !> @brief Evaluate COMPLEX bulk density from composition and temperature.
    !> @details Use the same density expression as the REAL variant, retaining derivative
    !> perturbations in temperature and composition. Physical branches depend on
    !> the real base state; no independent complex equation of state is introduced.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] x_s Closed solid mass fractions, with n_solid entries.
    !> @param[in] x_g Closed additional-gas mass fractions, with n_add_gas entries.
    !> @param[out] rho_m Bulk mixture density (kg/m3).
    !> @param[out] inv_rho_m Reciprocal bulk mixture density (m3/kg).
    SUBROUTINE evaluate_mixture_density_complex(T,x_s,x_g,rho_m,inv_rho_m)
        !> Mean mobile temperature [K].
        COMPLEX(wp), INTENT(IN)  :: T

        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Bulk mixture density (kg/m3).
        COMPLEX(wp), INTENT(OUT) :: rho_m

        !> Reciprocal bulk mixture density (m3/kg).
        COMPLEX(wp), INTENT(OUT) :: inv_rho_m
        !> Total carrier mass fraction, including all additional gases [-].
        COMPLEX(wp) :: x_c

        !> Mass-specific gas constant of the carrier gas mixture [J/(kg K)].
        COMPLEX(wp) :: gas_const_c

        !> Reciprocal carrier density [m3/kg].
        COMPLEX(wp) :: inv_rho_c
        INCLUDE 'inc/density_from_mass.inc'
    END SUBROUTINE evaluate_mixture_density_complex

    !> @brief Evaluate REAL mixture and carrier heat capacities.
    !> @details Sum constituent mass-weighted specific heats. For a gas carrier, divide
    !> its heat-capacity contribution by the carrier fraction when present;
    !> otherwise use the ambient-air specific heat as the carrier fallback.
    !> @param[in] x_s Closed solid mass fractions, with n_solid entries.
    !> @param[in] x_g Closed additional-gas mass fractions, with n_add_gas entries.
    !> @param[out] cp_m Mass-specific mixture heat capacity (J/kg/K).
    !> @param[out] cp_c Carrier heat capacity (J/kg/K).
    SUBROUTINE evaluate_mixture_heat_capacity_real(x_s,x_g,cp_m,cp_c)
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Mass-specific mixture heat capacity (J/kg/K).
        REAL(wp), INTENT(OUT) :: cp_m

        !> Carrier heat capacity (J/kg/K).
        REAL(wp), INTENT(OUT) :: cp_c
        !> Total carrier mass fraction, including all additional gases [-].
        REAL(wp) :: x_c

        !> Carrier contribution to heat capacity per unit bulk mixture mass [J/(kg K)].
        REAL(wp) :: carrier_sp_heat_mass
        INCLUDE 'inc/mixture_heat_capacity.inc'
    END SUBROUTINE evaluate_mixture_heat_capacity_real

    !> @brief Evaluate COMPLEX mixture and carrier heat capacities.
    !> @details Apply the same mass-weighted sums with complex arithmetic. The carrier
    !> fraction test uses its real part, preserving the REAL branch selection.
    !> @param[in] x_s Closed solid mass fractions, with n_solid entries.
    !> @param[in] x_g Closed additional-gas mass fractions, with n_add_gas entries.
    !> @param[out] cp_m Mass-specific mixture heat capacity (J/kg/K).
    !> @param[out] cp_c Carrier heat capacity (J/kg/K).
    SUBROUTINE evaluate_mixture_heat_capacity_complex(x_s,x_g,cp_m,cp_c)
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Mass-specific mixture heat capacity (J/kg/K).
        COMPLEX(wp), INTENT(OUT) :: cp_m

        !> Carrier heat capacity (J/kg/K).
        COMPLEX(wp), INTENT(OUT) :: cp_c
        !> Total carrier mass fraction, including all additional gases [-].
        COMPLEX(wp) :: x_c

        !> Carrier contribution to heat capacity per unit bulk mixture mass [J/(kg K)].
        COMPLEX(wp) :: carrier_sp_heat_mass
        INCLUDE 'inc/mixture_heat_capacity.inc'
    END SUBROUTINE evaluate_mixture_heat_capacity_complex

    !> @brief Evaluate REAL mixture and phase-volume properties.
    !> @details Compute density and phase-volume fractions using the same kernels as the
    !> complete mixture evaluation, without recomputing heat capacities.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] x_s Closed solid mass fractions, with n_solid entries.
    !> @param[in] x_g Closed additional-gas mass fractions, with n_add_gas entries.
    !> @param[out] rho_m Bulk mixture density (kg/m3).
    !> @param[out] inv_rho_m Reciprocal bulk mixture density (m3/kg).
    !> @param[out] rho_c Carrier-phase density (kg/m3).
    !> @param[out] inv_rho_c Reciprocal carrier density (m3/kg).
    !> @param[out] alpha_s Solid phase volume fractions, with n_solid entries.
    !> @param[out] alpha_g Additional-gas phase volume fractions, with n_add_gas entries.
    SUBROUTINE evaluate_mixture_phase_properties_real(T,x_s,x_g,rho_m,inv_rho_m,rho_c,inv_rho_c,alpha_s,alpha_g)
        !> Mean mobile temperature [K].
        REAL(wp), INTENT(IN)  :: T

        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Bulk mixture density (kg/m3).
        REAL(wp), INTENT(OUT) :: rho_m

        !> Reciprocal bulk mixture density (m3/kg).
        REAL(wp), INTENT(OUT) :: inv_rho_m

        !> Carrier-phase density (kg/m3).
        REAL(wp), INTENT(OUT) :: rho_c

        !> Reciprocal carrier density (m3/kg).
        REAL(wp), INTENT(OUT) :: inv_rho_c
        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        REAL(wp), INTENT(OUT)  :: alpha_s(n_solid)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        REAL(wp), INTENT(OUT)  :: alpha_g(n_add_gas)
        !> Total carrier mass fraction, including all additional gases [-].
        REAL(wp) :: x_c

        !> Mass-specific gas constant of the carrier gas mixture [J/(kg K)].
        REAL(wp) :: gas_const_c

        !> Reciprocal additional-gas material densities, by species [m3/kg].
        REAL(wp) :: inv_rho_g(n_add_gas)

        INCLUDE 'inc/mixture_from_mass.inc'
    END SUBROUTINE evaluate_mixture_phase_properties_real

    !> @brief Evaluate COMPLEX mixture and phase-volume properties.
    !> @details Retain complex-step perturbations through the shared density and phase
    !> fraction kernels. Use when the caller already has heat capacities or
    !> requires only phase-volume properties.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] x_s Closed solid mass fractions, with n_solid entries.
    !> @param[in] x_g Closed additional-gas mass fractions, with n_add_gas entries.
    !> @param[out] rho_m Bulk mixture density (kg/m3).
    !> @param[out] inv_rho_m Reciprocal bulk mixture density (m3/kg).
    !> @param[out] rho_c Carrier-phase density (kg/m3).
    !> @param[out] inv_rho_c Reciprocal carrier density (m3/kg).
    !> @param[out] alpha_s Solid phase volume fractions, with n_solid entries.
    !> @param[out] alpha_g Additional-gas phase volume fractions, with n_add_gas entries.
    SUBROUTINE evaluate_mixture_phase_properties_complex(T,x_s,x_g,rho_m,inv_rho_m,rho_c,inv_rho_c,alpha_s,alpha_g)
        !> Mean mobile temperature [K].
        COMPLEX(wp), INTENT(IN)  :: T

        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp), INTENT(IN)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp), INTENT(IN)  :: x_g(n_add_gas)

        !> Bulk mixture density (kg/m3).
        COMPLEX(wp), INTENT(OUT) :: rho_m

        !> Reciprocal bulk mixture density (m3/kg).
        COMPLEX(wp), INTENT(OUT) :: inv_rho_m

        !> Carrier-phase density (kg/m3).
        COMPLEX(wp), INTENT(OUT) :: rho_c

        !> Reciprocal carrier density (m3/kg).
        COMPLEX(wp), INTENT(OUT) :: inv_rho_c
        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        COMPLEX(wp), INTENT(OUT)  :: alpha_s(n_solid)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        COMPLEX(wp), INTENT(OUT)  :: alpha_g(n_add_gas)
        !> Total carrier mass fraction, including all additional gases [-].
        COMPLEX(wp) :: x_c

        !> Mass-specific gas constant of the carrier gas mixture [J/(kg K)].
        COMPLEX(wp) :: gas_const_c

        !> Reciprocal additional-gas material densities, by species [m3/kg].
        COMPLEX(wp) :: inv_rho_g(n_add_gas)

        INCLUDE 'inc/mixture_from_mass.inc'
    END SUBROUTINE evaluate_mixture_phase_properties_complex

    !> @brief Convert prescribed phase volumes to mass-based mixture properties.
    !> @details Normalize the total solid volume fraction if above unity, or reset it
    !> if negative. Compute the volume-weighted mixture density from the chosen
    !> carrier EOS and material densities, then form constituent mass fractions.
    !> Re-evaluate the resulting thermodynamics with the canonical mass-based
    !> kernel. The supplied gas volume fractions must fit the remaining carrier.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] alpha_g Additional-gas phase volume fractions, with n_add_gas entries.
    !> @param[inout] alpha_s Solid phase volume fractions, with n_solid entries.
    !> @param[out] rho_m Bulk mixture density (kg/m3).
    !> @param[out] inv_rho_m Reciprocal mixture density (m3/kg).
    !> @param[out] rho_c Carrier-phase density (kg/m3).
    !> @param[out] x_s Solid mass fractions, with n_solid entries; may be clipped or normalized.
    !> @param[out] x_g Additional-gas mass fractions, with n_add_gas entries; may be normalized.
    !> @param[out] x_c Total carrier mass fraction, including additional gases.
    !> @param[out] cp_c Carrier heat capacity (J/kg/K).
    !> @param[out] cp_m Mass-specific mixture heat capacity (J/kg/K).
    SUBROUTINE evaluate_mixture_from_volume(T,alpha_g,alpha_s,rho_m,inv_rho_m,                                         &
            rho_c,x_s,x_g,x_c,cp_c,cp_m)
        !> Mean mobile temperature [K].
        REAL(wp), INTENT(IN)  :: T

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        REAL(wp), INTENT(IN)  :: alpha_g(n_add_gas)
        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        REAL(wp), INTENT(INOUT)  :: alpha_s(n_solid)

        !> Bulk mixture density (kg/m3).
        REAL(wp), INTENT(OUT) :: rho_m

        !> Reciprocal mixture density (m3/kg).
        REAL(wp), INTENT(OUT) :: inv_rho_m

        !> Carrier-phase density (kg/m3).
        REAL(wp), INTENT(OUT) :: rho_c
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp), INTENT(OUT)  :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp), INTENT(OUT)  :: x_g(n_add_gas)

        !> Total carrier mass fraction, including all additional gases [-].
        REAL(wp), INTENT(OUT)  :: x_c

        !> Carrier mass-specific heat capacity [J/(kg K)].
        REAL(wp), INTENT(OUT)  :: cp_c

        !> Mixture mass-specific heat capacity [J/(kg K)].
        REAL(wp), INTENT(OUT)  :: cp_m
        !> Total solid volume fraction [-].
        REAL(wp) :: alpha_s_tot

        !> Total carrier volume fraction, including all additional gases [-].
        REAL(wp) :: alpha_c

        !> Base-air volume fraction relative to bulk mixture volume [-].
        REAL(wp) :: alpha_air

        !> Base-air material density at the local temperature and reference pressure [kg/m3].
        REAL(wp) :: rho_a

        !> Additional-gas material densities, by species [kg/m3].
        REAL(wp) :: rho_g(n_add_gas)

        !> Mixture density obtained directly from the supplied volume fractions [kg/m3].
        REAL(wp) :: rho_from_volume

        !> Reciprocal carrier density [m3/kg].
        REAL(wp) :: inv_rho_c

        !> Solid volume fractions returned by the canonical mass-based closure [-].
        REAL(wp) :: phase_alphas(n_solid)

        !> Additional-gas volume fractions returned by the canonical mass-based closure [-].
        REAL(wp) :: phase_alphag(n_add_gas)

        ! Only the volume-to-mass conversion belongs here. All resulting
        ! thermodynamic properties come from the canonical mass-based kernel.
        alpha_s_tot=SUM(alpha_s)

        IF (alpha_s_tot>1.0_wp) THEN
            alpha_s=alpha_s/alpha_s_tot
        ELSEIF (alpha_s_tot<0.0_wp) THEN
            alpha_s=0.0_wp
        END IF

        ! Close the carrier volume and use material densities at the specified temperature.
        alpha_c=1.0_wp-SUM(alpha_s)

        IF (gas_flag) THEN
            rho_a=1.0_wp/evaluate_gas_specific_volume(T,sp_gas_const_a)
            rho_g=1.0_wp/evaluate_gas_specific_volume(T,sp_gas_const_g)
            alpha_air=alpha_c-SUM(alpha_g)
            rho_from_volume=SUM(alpha_s*rho_s)+alpha_air*rho_a+SUM(alpha_g*rho_g)
        ELSE
            rho_g=0.0_wp
            rho_from_volume=SUM(alpha_s*rho_s)+alpha_c*rho_l
        END IF

        ! Convert constituent volumes to masses before delegating the EOS.
        x_s=alpha_s*rho_s/rho_from_volume
        x_g=alpha_g*rho_g/rho_from_volume

        CALL evaluate_mixture(T,x_s,x_g,rho_m,inv_rho_m,rho_c,inv_rho_c,                                               &
            cp_m,cp_c,phase_alphas,phase_alphag)
        x_c=1.0_wp-SUM(x_s)
    END SUBROUTINE evaluate_mixture_from_volume

    !> @brief Convert primitive mass fractions to phase-volume fractions.
    !> @details Return zero phase fractions for numerical dry thickness. For wet traces,
    !> copy and normalize the mass fractions locally, reject materially negative
    !> species, then obtain volumes through the canonical mixture EOS. The input
    !> primitive vector is never modified.
    !> @param[in] qp Primitive cell vector: thickness, velocity, temperature and fractions.
    !> @param[out] alpha_s Solid phase volume fractions, with n_solid entries.
    !> @param[out] alpha_g Additional-gas phase volume fractions, with n_add_gas entries.
    SUBROUTINE primitive_to_volume_fractions(qp,alpha_s,alpha_g)

        !> Primitive cell vector: thickness, velocity, temperature and fractions.
        REAL(wp), INTENT(IN) :: qp(n_vars)
        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        REAL(wp), INTENT(OUT)  :: alpha_s(n_solid)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        REAL(wp), INTENT(OUT)  :: alpha_g(n_add_gas)
        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp) :: x_g(n_add_gas)

        !> Bulk mixture density [kg/m3].
        REAL(wp) :: rho_m

        !> Reciprocal mixture density [m3/kg].
        REAL(wp) :: inv_rho_m

        !> Carrier density [kg/m3].
        REAL(wp) :: rho_c

        !> Reciprocal carrier density [m3/kg].
        REAL(wp) :: inv_rho_c

        alpha_s=0.0_wp
        alpha_g=0.0_wp
        IF (qp(idx_h)<=EPSILON(1.0_wp)) RETURN
        x_s=qp(idx_solid_first:idx_solid_last)
        x_g=qp(idx_add_gas_first:idx_add_gas_last)
        IF (.NOT.normalize_face_composition(x_s,x_g))                                                                  &
            ERROR STOP 'Invalid primitive composition in volume conversion'
        CALL evaluate_mixture_phase_properties(qp(idx_T),x_s,x_g,rho_m,inv_rho_m,rho_c,inv_rho_c,                      &
            alpha_s,alpha_g)
    END SUBROUTINE primitive_to_volume_fractions

    !> @brief Evaluate ideal-gas specific volume for REAL temperature.
    !> @details Apply the ideal-gas relation @f$ v=RT/p @f$ at the configured ambient
    !> pressure. The elemental interface supports scalar and array evaluation.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] gas_const Specific ideal-gas constant (J/kg/K).
    !> @return Gas specific volume (m3/kg).
    PURE ELEMENTAL REAL(wp) FUNCTION gas_specific_volume_real(T,gas_const) RESULT(inv_rho)

        !> Mixture temperature (K).
        REAL(wp), INTENT(IN) :: T

        !> Specific ideal-gas constant (J/kg/K).
        REAL(wp), INTENT(IN) :: gas_const
        INCLUDE 'inc/gas_specific_volume.inc'
    END FUNCTION gas_specific_volume_real

    !> @brief Evaluate ideal-gas specific volume for COMPLEX inputs.
    !> @details Evaluate @f$ v=RT/p @f$ using the common kernel with complex temperature
    !> and gas constant, so their perturbations propagate through the product.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] gas_const Specific ideal-gas constant (J/kg/K).
    !> @return Gas specific volume (m3/kg).
    PURE ELEMENTAL COMPLEX(wp) FUNCTION gas_specific_volume_complex(T,gas_const) RESULT(inv_rho)

        !> Mixture temperature (K).
        COMPLEX(wp), INTENT(IN) :: T

        !> Specific ideal-gas constant (J/kg/K).
        COMPLEX(wp), INTENT(IN) :: gas_const
        INCLUDE 'inc/gas_specific_volume.inc'
    END FUNCTION gas_specific_volume_complex

    !> @brief Evaluate COMPLEX ideal-gas specific volume with a REAL gas constant.
    !> @details Use the same ideal-gas law with a fixed REAL gas constant and complex
    !> step in temperature. Pressure remains the configured reference value.
    !> @param[in] T Mixture temperature (K).
    !> @param[in] gas_const Specific ideal-gas constant (J/kg/K).
    !> @return Gas specific volume (m3/kg).
    PURE ELEMENTAL COMPLEX(wp) FUNCTION gas_specific_volume_complex_real_const(T,gas_const) RESULT(inv_rho)

        !> Mixture temperature (K).
        COMPLEX(wp), INTENT(IN) :: T

        !> Specific ideal-gas constant (J/kg/K).
        REAL(wp), INTENT(IN) :: gas_const
        INCLUDE 'inc/gas_specific_volume.inc'
    END FUNCTION gas_specific_volume_complex_real_const

    !> @brief Evaluate REAL reduced gravity relative to ambient air.
    !> @details Evaluate the signed buoyancy acceleration @f$ g'=g(\rho_m-\rho_a)/\rho_m @f$
    !> using the supplied reciprocal density. Do not clamp negative buoyancy.
    !> @param[in] rho_m Bulk mixture density (kg/m3).
    !> @param[in] inv_rho_m Reciprocal bulk mixture density (m3/kg).
    !> @return Reduced gravity (m/s2).
    PURE REAL(wp) FUNCTION evaluate_reduced_gravity_real(rho_m,inv_rho_m) RESULT(g_prime)

        !> Bulk mixture density (kg/m3).
        REAL(wp), INTENT(IN) :: rho_m

        !> Reciprocal bulk mixture density (m3/kg).
        REAL(wp), INTENT(IN) :: inv_rho_m
        INCLUDE 'inc/reduced_gravity.inc'
    END FUNCTION evaluate_reduced_gravity_real

    !> @brief Evaluate COMPLEX reduced gravity relative to ambient air.
    !> @details Use the same signed reduced-gravity formula, retaining the complex-step
    !> perturbation of density and its reciprocal. Ambient density is fixed.
    !> @param[in] rho_m Bulk mixture density (kg/m3).
    !> @param[in] inv_rho_m Reciprocal bulk mixture density (m3/kg).
    !> @return Reduced gravity (m/s2).
    PURE COMPLEX(wp) FUNCTION evaluate_reduced_gravity_complex(rho_m,inv_rho_m) RESULT(g_prime)

        !> Bulk mixture density (kg/m3).
        COMPLEX(wp), INTENT(IN) :: rho_m

        !> Reciprocal bulk mixture density (m3/kg).
        COMPLEX(wp), INTENT(IN) :: inv_rho_m
        INCLUDE 'inc/reduced_gravity.inc'
    END FUNCTION evaluate_reduced_gravity_complex

    !> @brief Evaluate the Sauter mean diameter from solid volume fractions.
    !> @details For nonzero total solid fraction compute the volume-weighted harmonic
    !> mean @f$ d_{32}=\sum_i\alpha_i/\sum_i(\alpha_i/d_i) @f$.
    !> For negligible solid fraction return the arithmetic mean of class diameters.
    !> The caller must configure at least one class with positive diameters.
    !> @param[in] alpha_solids Solid volume fractions used as weights over size or density classes.
    !> @return Effective solid particle diameter (m).
    FUNCTION sauter_diameter(alpha_solids)
        !> Sauter diameter
        REAL(wp) :: sauter_diameter

        ! depth-averaged volumetric fractions of solid phases

        !> Solid volume fractions used as weights over size or density classes.
        REAL(wp), INTENT(IN) :: alpha_solids(n_solid)

        IF ( SUM( alpha_solids ) .LT. EPSILON(1.0_wp) ) THEN
            sauter_diameter = SUM( diam_s ) / n_solid
        ELSE
            sauter_diameter = SUM( alpha_solids ) / SUM( alpha_solids /  diam_s )

        END IF

    END FUNCTION sauter_diameter

    !> @brief Evaluate the volume-weighted density of solid phases.
    !> @details For nonzero solid fraction compute the volume-weighted arithmetic mean
    !> of class densities. For negligible solid content return the unweighted
    !> class mean. Requires at least one configured solid class.
    !> @param[in] alpha_solids Solid volume fractions used as weights over size or density classes.
    !> @return Effective solid density (kg/m3).
    FUNCTION average_density_solids(alpha_solids)
        !> Average density
        REAL(wp) :: average_density_solids

        ! depth-averaged volumetric fractions of solid phases

        !> Solid volume fractions used as weights over size or density classes.
        REAL(wp), INTENT(IN) :: alpha_solids(n_solid)

        IF ( SUM( alpha_solids ) .LT. EPSILON(1.0_wp) ) THEN
            average_density_solids = SUM( rho_s ) / n_solid
        ELSE
            average_density_solids = SUM( alpha_solids * rho_s ) / SUM( alpha_solids )

        END IF

    END FUNCTION average_density_solids

END MODULE state_mixture
