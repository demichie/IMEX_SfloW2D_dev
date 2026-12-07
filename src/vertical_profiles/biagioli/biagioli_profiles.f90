!> @file biagioli_profiles.f90
!> @brief Analytic local Biagioli velocity and temperature closure.
!> @details Computes frozen ground/deposit contact resistances, normalized velocity
!> and thermal moments and the accepted lower-depth temperature integral.
!> The REAL and COMPLEX variants share the same algebra and select physical
!> branches on the real state. Thin-layer blending changes the represented
!> profile but not the signed basal heat flux.

!> @brief Shared analytic velocity and thermal closure for Biagioli lava profiles.
!> @details Computes frozen ground/deposit contact resistances, normalized velocity
!> and thermal moments and the accepted lower-depth temperature integral.
!> The REAL and COMPLEX variants share the same algebra and select physical
!> branches on the real state. Thin-layer blending changes the represented
!> profile but not the signed basal heat flux.
MODULE biagioli_profiles
    USE parameters_2d, ONLY : wp
    USE table_moments, ONLY : profile_is_finite,blend_profile_moments,blend_boundary_factor
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: biagioli_moments,biagioli_temperature_integral,biagioli_contact

    !> @brief Select the REAL or COMPLEX local lava closure.
    INTERFACE biagioli_moments
        MODULE PROCEDURE biagioli_moments_real,biagioli_moments_complex
    END INTERFACE biagioli_moments

    !> @brief Select the REAL or COMPLEX partial-depth integral.
    INTERFACE biagioli_temperature_integral
        MODULE PROCEDURE biagioli_temperature_integral_real,biagioli_temperature_integral_complex
    END INTERFACE biagioli_temperature_integral

    !> @brief Select the REAL or COMPLEX thermal-contact geometry.
    INTERFACE biagioli_contact
        MODULE PROCEDURE biagioli_contact_real,biagioli_contact_complex
    END INTERFACE biagioli_contact

CONTAINS

    !> @brief Evaluate the frozen-contact thermal resistances of the mobile lava.
    !> @details Compute mobile resistances r_l=(h/n)/k_l*(1-0.5/n) and
    !> r_top=(h/n)/k_l*(0.5/n). With deposit use hd/(2*k_l) and its mean
    !> temperature; otherwise use m*h/k_g and ground temperature. Return
    !> r_l plus the external resistance. Reject invalid finite/positive data.
    !> @param[in] h Positive mobile thickness [m].
    !> @param[in] deposit_depth Immobile lava thickness [m].
    !> @param[in] deposit_temperature Mean deposit temperature [K]; unused without deposit.
    !> @param[in] ground_temperature Prescribed ground temperature [K].
    !> @param[in] n Mobile thermal boundary-layer thickness ratio.
    !> @param[in] m Ground penetration thickness ratio.
    !> @param[in] k_l Lava conductivity [W/(m K)].
    !> @param[in] k_g Ground conductivity [W/(m K)].
    !> @param[out] resistance Total mobile-to-contact resistance [m2 K/W].
    !> @param[out] r_l Mean-to-base thermal resistance [m2 K/W].
    !> @param[out] r_top Mean-to-top thermal resistance [m2 K/W].
    !> @param[out] external_temperature Frozen ground or deposit temperature [K].
    !> @param[out] accepted True for admissible local contact geometry.
    PURE SUBROUTINE biagioli_contact_real(h,deposit_depth,deposit_temperature,ground_temperature,n,m,k_l,k_g,          &
        resistance,r_l,r_top,external_temperature,accepted)

        !> Positive mobile thickness [m].
        REAL(wp), INTENT(IN) :: h

        !> Immobile lava thickness [m].
        REAL(wp), INTENT(IN) :: deposit_depth

        !> Mean deposit temperature [K]; unused without deposit.
        REAL(wp), INTENT(IN) :: deposit_temperature

        !> Prescribed ground temperature [K].
        REAL(wp), INTENT(IN) :: ground_temperature

        !> Mobile thermal boundary-layer thickness ratio.
        REAL(wp), INTENT(IN) :: n

        !> Ground penetration thickness ratio.
        REAL(wp), INTENT(IN) :: m

        !> Lava conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_l

        !> Ground conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_g

        !> Total mobile-to-contact resistance [m2 K/W].
        REAL(wp), INTENT(OUT) :: resistance

        !> Mean-to-base thermal resistance [m2 K/W].
        REAL(wp), INTENT(OUT) :: r_l

        !> Mean-to-top thermal resistance [m2 K/W].
        REAL(wp), INTENT(OUT) :: r_top

        !> Frozen ground or deposit temperature [K].
        REAL(wp), INTENT(OUT) :: external_temperature

        !> True for admissible local contact geometry.
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: r_ext

        INCLUDE 'biagioli_contact.inc'

    END SUBROUTINE biagioli_contact_real

    !> @brief Evaluate the frozen-contact thermal resistances of the mobile lava.
    !> @details Evaluate the same contact resistances with complex mobile thickness.
    !> Deposit depth, deposit temperature and material parameters remain REAL.
    !> Use real parts for admissibility and retain the thickness tangent.
    !> @param[in] h Positive mobile thickness [m].
    !> @param[in] deposit_depth Immobile lava thickness [m].
    !> @param[in] deposit_temperature Mean deposit temperature [K]; unused without deposit.
    !> @param[in] ground_temperature Prescribed ground temperature [K].
    !> @param[in] n Mobile thermal boundary-layer thickness ratio.
    !> @param[in] m Ground penetration thickness ratio.
    !> @param[in] k_l Lava conductivity [W/(m K)].
    !> @param[in] k_g Ground conductivity [W/(m K)].
    !> @param[out] resistance Total mobile-to-contact resistance [m2 K/W].
    !> @param[out] r_l Mean-to-base thermal resistance [m2 K/W].
    !> @param[out] r_top Mean-to-top thermal resistance [m2 K/W].
    !> @param[out] external_temperature Frozen ground or deposit temperature [K].
    !> @param[out] accepted True for admissible local contact geometry.
    PURE SUBROUTINE biagioli_contact_complex(h,deposit_depth,deposit_temperature,ground_temperature,n,m,k_l,k_g,       &
        resistance,r_l,r_top,external_temperature,accepted)

        !> Positive mobile thickness [m].
        COMPLEX(wp), INTENT(IN) :: h

        !> Immobile lava thickness [m].
        REAL(wp), INTENT(IN) :: deposit_depth

        !> Mean deposit temperature [K]; unused without deposit.
        REAL(wp), INTENT(IN) :: deposit_temperature

        !> Prescribed ground temperature [K].
        REAL(wp), INTENT(IN) :: ground_temperature

        !> Mobile thermal boundary-layer thickness ratio.
        REAL(wp), INTENT(IN) :: n

        !> Ground penetration thickness ratio.
        REAL(wp), INTENT(IN) :: m

        !> Lava conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_l

        !> Ground conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_g

        !> Total mobile-to-contact resistance [m2 K/W].
        COMPLEX(wp), INTENT(OUT) :: resistance

        !> Mean-to-base thermal resistance [m2 K/W].
        COMPLEX(wp), INTENT(OUT) :: r_l

        !> Mean-to-top thermal resistance [m2 K/W].
        COMPLEX(wp), INTENT(OUT) :: r_top

        !> Frozen ground or deposit temperature [K].
        REAL(wp), INTENT(OUT) :: external_temperature

        !> True for admissible local contact geometry.
        LOGICAL, INTENT(OUT) :: accepted
        COMPLEX(wp) :: r_ext

        INCLUDE 'biagioli_contact.inc'

    END SUBROUTINE biagioli_contact_complex

    !> @brief Evaluate the local Biagioli closure at a wet mobile layer.
    !> @details Deposit geometry and temperature are frozen real contact data. The activation
    !>          weight regularizes the represented profile, not the effective basal heat flux.
    !>          No grid data are accessed; a dry caller must bypass this operation.
    !> @param[in] h Mobile lava depth [m].
    !> @param[in] temperature Geometrical mean mobile temperature [K].
    !> @param[in] deposit_depth Immobile lava depth [m].
    !> @param[in] deposit_temperature Mean deposit temperature [K]; unused without deposit.
    !> @param[in] ground_temperature Undisturbed ground temperature [K].
    !> @param[in] n Ratio of mobile depth to thermal boundary-layer thickness.
    !> @param[in] m Ratio of ground penetration depth to total lava depth.
    !> @param[in] k_l Lava conductivity [W/(m K)].
    !> @param[in] k_g Ground conductivity [W/(m K)].
    !> @param[in] omega Common smooth profile activation weight.
    !> @param[in] uniform_temperature Optional nonconductive isothermal vent column; velocity remains profiled.
    !> @param[out] bulk Effective moments of f, f^2, T/Tmean and f*T/Tmean.
    !> @param[out] ends Effective bottom/top f and bottom/top T/Tmean.
    !> @param[out] basal_flux Signed heat flux out of mobile lava [W/m2].
    !> @param[out] accepted True for a finite, admissible local closure.
    PURE SUBROUTINE biagioli_moments_real(h,temperature,deposit_depth,deposit_temperature,ground_temperature,          &
        n,m,k_l,k_g,omega,bulk,ends,basal_flux,accepted,uniform_temperature)

        !> Mobile lava depth [m].
        REAL(wp), INTENT(IN) :: h

        !> Geometrical mean mobile temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Common smooth profile activation weight.
        REAL(wp), INTENT(IN) :: omega

        !> Immobile lava depth [m].
        REAL(wp), INTENT(IN) :: deposit_depth

        !> Mean deposit temperature [K]; unused without deposit.
        REAL(wp), INTENT(IN) :: deposit_temperature

        !> Undisturbed ground temperature [K].
        REAL(wp), INTENT(IN) :: ground_temperature

        !> Ratio of mobile depth to thermal boundary-layer thickness.
        REAL(wp), INTENT(IN) :: n

        !> Ratio of ground penetration depth to total lava depth.
        REAL(wp), INTENT(IN) :: m

        !> Lava conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_l

        !> Ground conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_g

        !> Effective moments of f, f^2, T/Tmean and f*T/Tmean.
        REAL(wp), INTENT(OUT) :: bulk(4)

        !> Effective bottom/top f and bottom/top T/Tmean.
        REAL(wp), INTENT(OUT) :: ends(4)

        !> Signed heat flux out of mobile lava [W/m2].
        REAL(wp), INTENT(OUT) :: basal_flux

        !> True for a finite, admissible local closure.
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: resistance,r_l,r_top,tb,tt,solid(4,0)

        !> Optional nonconductive isothermal vent column; velocity remains profiled.
        LOGICAL, INTENT(IN), OPTIONAL :: uniform_temperature
        LOGICAL :: contact_ok,isothermal
        REAL(wp) :: external_temperature,gamma

        INCLUDE 'biagioli_moments.inc'

    END SUBROUTINE biagioli_moments_real

    !> @brief Evaluate the local Biagioli closure at a wet mobile layer.
    !> @details Deposit geometry and temperature are frozen real contact data. The activation
    !>          weight regularizes the represented profile, not the effective basal heat flux.
    !>          No grid data are accessed; a dry caller must bypass this operation.
    !> @param[in] h Mobile lava depth [m].
    !> @param[in] temperature Geometrical mean mobile temperature [K].
    !> @param[in] deposit_depth Immobile lava depth [m].
    !> @param[in] deposit_temperature Mean deposit temperature [K]; unused without deposit.
    !> @param[in] ground_temperature Undisturbed ground temperature [K].
    !> @param[in] n Ratio of mobile depth to thermal boundary-layer thickness.
    !> @param[in] m Ratio of ground penetration depth to total lava depth.
    !> @param[in] k_l Lava conductivity [W/(m K)].
    !> @param[in] k_g Ground conductivity [W/(m K)].
    !> @param[in] omega Common smooth profile activation weight.
    !> @param[in] uniform_temperature Optional nonconductive isothermal vent column; velocity remains profiled.
    !> @param[out] bulk Effective moments of f, f^2, T/Tmean and f*T/Tmean.
    !> @param[out] ends Effective bottom/top f and bottom/top T/Tmean.
    !> @param[out] basal_flux Signed heat flux out of mobile lava [W/m2].
    !> @param[out] accepted True for a finite, admissible local closure.
    PURE SUBROUTINE biagioli_moments_complex(h,temperature,deposit_depth,deposit_temperature,ground_temperature,       &
        n,m,k_l,k_g,omega,bulk,ends,basal_flux,accepted,uniform_temperature)

        !> Mobile lava depth [m].
        COMPLEX(wp), INTENT(IN) :: h

        !> Geometrical mean mobile temperature [K].
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Common smooth profile activation weight.
        COMPLEX(wp), INTENT(IN) :: omega

        !> Immobile lava depth [m].
        REAL(wp), INTENT(IN) :: deposit_depth

        !> Mean deposit temperature [K]; unused without deposit.
        REAL(wp), INTENT(IN) :: deposit_temperature

        !> Undisturbed ground temperature [K].
        REAL(wp), INTENT(IN) :: ground_temperature

        !> Ratio of mobile depth to thermal boundary-layer thickness.
        REAL(wp), INTENT(IN) :: n

        !> Ratio of ground penetration depth to total lava depth.
        REAL(wp), INTENT(IN) :: m

        !> Lava conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_l

        !> Ground conductivity [W/(m K)].
        REAL(wp), INTENT(IN) :: k_g

        !> Effective moments of f, f^2, T/Tmean and f*T/Tmean.
        COMPLEX(wp), INTENT(OUT) :: bulk(4)

        !> Effective bottom/top f and bottom/top T/Tmean.
        COMPLEX(wp), INTENT(OUT) :: ends(4)

        !> Signed heat flux out of mobile lava [W/m2].
        COMPLEX(wp), INTENT(OUT) :: basal_flux

        !> True for a finite, admissible local closure.
        LOGICAL, INTENT(OUT) :: accepted
        COMPLEX(wp) :: resistance,r_l,r_top,tb,tt,solid(4,0)

        !> Optional nonconductive isothermal vent column; velocity remains profiled.
        LOGICAL, INTENT(IN), OPTIONAL :: uniform_temperature
        LOGICAL :: contact_ok,isothermal
        REAL(wp) :: external_temperature,gamma

        INCLUDE 'biagioli_moments.inc'

    END SUBROUTINE biagioli_moments_complex

    !> @brief Integrate the effective temperature through the accepted lower lava portion.
    !> @details Use the endpoints from the same local moment evaluation; no second contact solve.
    !> @param[in] h Mobile lava depth [m].
    !> @param[in] depth Accepted immobilized depth [m], between zero and h.
    !> @param[in] temperature Geometrical mean mobile temperature [K].
    !> @param[in] n Ratio of mobile depth to thermal boundary-layer thickness.
    !> @param[in] ends Effective normalized endpoints returned by biagioli_moments.
    !> @param[out] integral Temperature integral [K m], before multiplication by rho and cp.
    !> @param[out] accepted True for finite admissible input and result.
    PURE SUBROUTINE biagioli_temperature_integral_real(h,depth,temperature,n,ends,integral,accepted)

        !> Mobile lava depth [m].
        REAL(wp), INTENT(IN) :: h

        !> Accepted immobilized depth [m], between zero and h.
        REAL(wp), INTENT(IN) :: depth

        !> Geometrical mean mobile temperature [K].
        REAL(wp), INTENT(IN) :: temperature

        !> Effective normalized endpoints returned by biagioli_moments.
        REAL(wp), INTENT(IN) :: ends(4)

        !> Ratio of mobile depth to thermal boundary-layer thickness.
        REAL(wp), INTENT(IN) :: n

        !> Temperature integral [K m], before multiplication by rho and cp.
        REAL(wp), INTENT(OUT) :: integral

        !> True for finite admissible input and result.
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: delta,tb,tt

        INCLUDE 'biagioli_temperature_integral.inc'

    END SUBROUTINE biagioli_temperature_integral_real

    !> @brief Integrate the effective temperature through the accepted lower lava portion.
    !> @details Use the endpoints from the same local moment evaluation; no second contact solve.
    !> @param[in] h Mobile lava depth [m].
    !> @param[in] depth Accepted immobilized depth [m], between zero and h.
    !> @param[in] temperature Geometrical mean mobile temperature [K].
    !> @param[in] n Ratio of mobile depth to thermal boundary-layer thickness.
    !> @param[in] ends Effective normalized endpoints returned by biagioli_moments.
    !> @param[out] integral Temperature integral [K m], before multiplication by rho and cp.
    !> @param[out] accepted True for finite admissible input and result.
    PURE SUBROUTINE biagioli_temperature_integral_complex(h,depth,temperature,n,ends,integral,accepted)

        !> Mobile lava depth [m].
        COMPLEX(wp), INTENT(IN) :: h

        !> Accepted immobilized depth [m], between zero and h.
        COMPLEX(wp), INTENT(IN) :: depth

        !> Geometrical mean mobile temperature [K].
        COMPLEX(wp), INTENT(IN) :: temperature

        !> Effective normalized endpoints returned by biagioli_moments.
        COMPLEX(wp), INTENT(IN) :: ends(4)

        !> Ratio of mobile depth to thermal boundary-layer thickness.
        REAL(wp), INTENT(IN) :: n

        !> Temperature integral [K m], before multiplication by rho and cp.
        COMPLEX(wp), INTENT(OUT) :: integral

        !> True for finite admissible input and result.
        LOGICAL, INTENT(OUT) :: accepted
        COMPLEX(wp) :: delta,tb,tt

        INCLUDE 'biagioli_temperature_integral.inc'

    END SUBROUTINE biagioli_temperature_integral_complex

END MODULE biagioli_profiles
