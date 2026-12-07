!> @file pore_pressure_parameters_2d.f90
!> @brief Darcy configuration and inhibition-coefficient cache.
!> @details Keeps layer-local input parameters separate from the derived Pascal cache.
!> The cache is populated during setup and borrowed read-only by cell kernels.

!> @brief Canonical layer-local Darcy configuration and independently owned derived cache.
!> @details NAMELIST configuration contains scalar data only. Pascal coefficients
!>          are derived once during input parsing and passed read-only to cell kernels.
MODULE pore_pressure_parameters_2d
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: pore_pressure_config_type, pore_pressure_l1, pore_pressure_l2
    PUBLIC :: pore_pressure_cache_type, pore_pressure_cache_l1, pore_pressure_cache_l2
    PUBLIC :: precompute_pascal_coefficient

    !> @brief Darcy material closure and source scheduling for one layer.
    TYPE :: pore_pressure_config_type
        !> Enable pore-pressure equation for this layer.
        LOGICAL :: pore_pressure_flag=.FALSE.

        !> Fixed hydraulic permeability [m2].
        REAL(wp) :: hydraulic_permeability=0.0_wp

        !> Solid volume fraction for inhibition onset.
        REAL(wp) :: alpha_trans=0.0_wp

        !> Smoothstep polynomial half order.
        INTEGER :: N_inh=2

        !> OFF, STEP, STATIC, DYNAMIC.
        CHARACTER(LEN=8) :: f_inhibit_mode='OFF'

        !> Enable state-dependent permeability in the Darcy dissipation law.
        LOGICAL :: dynamic_permeability_flag=.FALSE.

        !> Optional Darcy interstitial gas loss.
        LOGICAL :: gas_loss_flag=.FALSE.

        !> Selected time-integration treatment of pore-pressure dissipation.
        CHARACTER(LEN=16) :: pore_pressure_method=''

        !> Ordered Lie source-group identifier for pore-pressure evolution.
        INTEGER :: pore_pressure_group=3
    END TYPE pore_pressure_config_type

    !> @brief Derived Pascal coefficients, never a second copy of physical parameters.
    TYPE :: pore_pressure_cache_type
        !> Binomial products indexed 0:N_inh.
        REAL(wp), ALLOCATABLE :: pascal_coeff(:)
    END TYPE pore_pressure_cache_type

    !> Authoritative lower-layer Darcy input configuration.
    TYPE(pore_pressure_config_type), TARGET :: pore_pressure_l1

    !> Upper-layer configuration slot; the dilute L2 cannot enable excess pore pressure.
    TYPE(pore_pressure_config_type), TARGET :: pore_pressure_l2

    !> Derived lower-layer smoothstep coefficients, read-only during cell evaluation.
    TYPE(pore_pressure_cache_type), TARGET :: pore_pressure_cache_l1

    !> Derived upper-layer coefficient storage associated with the configuration slot.
    TYPE(pore_pressure_cache_type), TARGET :: pore_pressure_cache_l2
CONTAINS
    !> @brief Precompute the historical Pascal products without changing their evaluation order.
    !> @details Require nonnegative N_inh and allocate coefficient indices 0:N_inh.
    !> Compute both generalized binomial products in their historical order for
    !> each coefficient of the degree-2*N_inh+1 smoothstep polynomial. Reuse
    !> correctly sized storage; cell evaluations do not rebuild the cache.
    !> @param[in] config Canonical layer Darcy configuration.
    !> @param[in,out] cache Derived coefficient storage owned by the same layer.
    SUBROUTINE precompute_pascal_coefficient(config,cache)

        !> Canonical layer Darcy configuration.
        TYPE(pore_pressure_config_type), INTENT(IN) :: config

        !> Derived coefficient storage owned by the same layer.
        TYPE(pore_pressure_cache_type), INTENT(INOUT) :: cache

        !> Smoothstep half order; the polynomial degree is 2*N_inh+1.
        INTEGER :: polynomial_order

        !> Index of the current smoothstep coefficient.
        INTEGER :: i_coefficient

        !> Index of the current factor in a generalized binomial product.
        INTEGER :: i_factor

        !> Generalized binomial coefficient with negative upper argument [-].
        REAL(wp) :: binomial_negative

        !> Binomial coefficient with positive upper argument [-].
        REAL(wp) :: binomial_positive

        polynomial_order=config%N_inh
        ! A negative polynomial order cannot define the configured inhibition function.
        IF (polynomial_order<0) THEN
            WRITE(*,*) 'ERROR: N must be >= 0. N =',polynomial_order
            STOP
        END IF

        ! Reuse correctly indexed storage or resize it to match the layer configuration.
        IF (ALLOCATED(cache%pascal_coeff)) THEN
            IF (LBOUND(cache%pascal_coeff,1)/=0 .OR. UBOUND(cache%pascal_coeff,1)/=polynomial_order) THEN
                DEALLOCATE(cache%pascal_coeff)
                ALLOCATE(cache%pascal_coeff(0:polynomial_order))
            END IF
        ELSE
            ALLOCATE(cache%pascal_coeff(0:polynomial_order))
        END IF

        ! Form each polynomial coefficient from the two binomial products.
        DO i_coefficient=0,polynomial_order
            ! Form the generalized binomial coefficient with negative upper argument.
            binomial_negative=1.0_wp
            IF (i_coefficient>0) THEN
                DO i_factor=0,i_coefficient-1
                    binomial_negative=binomial_negative*(-REAL(polynomial_order,kind=wp)-1.0_wp-REAL(i_factor,kind=    &
                        wp))/REAL(i_factor+1,kind=wp)
                END DO
            END IF

            ! Form the second binomial coefficient, retaining the existing multiplication order.
            binomial_positive=1.0_wp
            IF (polynomial_order-i_coefficient>0) THEN
                DO i_factor=0,polynomial_order-i_coefficient-1
                    binomial_positive=binomial_positive*(2.0_wp*REAL(polynomial_order,kind=wp)+1.0_wp-                 &
                        REAL(i_factor,kind=wp))/REAL(i_factor+1,kind=wp)
                END DO
            END IF

            ! Their product is the coefficient of concentration power N_inh+n+1.
            cache%pascal_coeff(i_coefficient)=binomial_negative*binomial_positive
        END DO

    END SUBROUTINE precompute_pascal_coefficient
END MODULE pore_pressure_parameters_2d
