!> @brief Shared analytic velocity and thermal closure for Biagioli lava profiles.
MODULE biagioli_profiles
    USE parameters_2d, ONLY : wp
    USE table_moments, ONLY : profile_is_finite,blend_profile_moments,blend_boundary_factor
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: biagioli_moments,biagioli_temperature_integral

    !> @brief Select the REAL or COMPLEX local lava closure.
    INTERFACE biagioli_moments
        MODULE PROCEDURE biagioli_moments_real,biagioli_moments_complex
    END INTERFACE biagioli_moments

    !> @brief Select the REAL or COMPLEX partial-depth integral.
    INTERFACE biagioli_temperature_integral
        MODULE PROCEDURE biagioli_temperature_integral_real,biagioli_temperature_integral_complex
    END INTERFACE biagioli_temperature_integral

CONTAINS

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
    !> @param[out] bulk Effective moments of f, f^2, T/Tmean and f*T/Tmean.
    !> @param[out] ends Effective bottom/top f and bottom/top T/Tmean.
    !> @param[out] basal_flux Signed heat flux out of mobile lava [W/m2].
    !> @param[out] accepted True for a finite, admissible local closure.
    PURE SUBROUTINE biagioli_moments_real(h,temperature,deposit_depth,deposit_temperature,ground_temperature,          &
        n,m,k_l,k_g,omega,bulk,ends,basal_flux,accepted)
        REAL(wp), INTENT(IN) :: h,temperature,omega
        REAL(wp), INTENT(IN) :: deposit_depth,deposit_temperature,ground_temperature,n,m,k_l,k_g
        REAL(wp), INTENT(OUT) :: bulk(4),ends(4),basal_flux
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp) :: r_l,r_ext,tb,tt,solid(4,0)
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
    !> @param[out] bulk Effective moments of f, f^2, T/Tmean and f*T/Tmean.
    !> @param[out] ends Effective bottom/top f and bottom/top T/Tmean.
    !> @param[out] basal_flux Signed heat flux out of mobile lava [W/m2].
    !> @param[out] accepted True for a finite, admissible local closure.
    PURE SUBROUTINE biagioli_moments_complex(h,temperature,deposit_depth,deposit_temperature,ground_temperature,       &
        n,m,k_l,k_g,omega,bulk,ends,basal_flux,accepted)
        COMPLEX(wp), INTENT(IN) :: h,temperature,omega
        REAL(wp), INTENT(IN) :: deposit_depth,deposit_temperature,ground_temperature,n,m,k_l,k_g
        COMPLEX(wp), INTENT(OUT) :: bulk(4),ends(4),basal_flux
        LOGICAL, INTENT(OUT) :: accepted
        COMPLEX(wp) :: r_l,r_ext,tb,tt,solid(4,0)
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
        REAL(wp), INTENT(IN) :: h,depth,temperature,ends(4)
        REAL(wp), INTENT(IN) :: n
        REAL(wp), INTENT(OUT) :: integral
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
        COMPLEX(wp), INTENT(IN) :: h,depth,temperature,ends(4)
        REAL(wp), INTENT(IN) :: n
        COMPLEX(wp), INTENT(OUT) :: integral
        LOGICAL, INTENT(OUT) :: accepted
        COMPLEX(wp) :: delta,tb,tt

        INCLUDE 'biagioli_temperature_integral.inc'

    END SUBROUTINE biagioli_temperature_integral_complex

END MODULE biagioli_profiles
