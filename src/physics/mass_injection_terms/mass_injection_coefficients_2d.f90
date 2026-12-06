!> @file mass_injection_coefficients_2d.f90
!> @brief Material-property preparation and physical-interval injection coefficients.
!> @details Prepares read-only source material properties before each Lie cell sweep.
!> Integrates periodic or tabulated injection windows over the physical step;
!> geometry and the evolving state are external.

!> @brief Time-averaged source-window coefficients shared by injection laws.
!> @details Evaluates injection availability over the requested physical interval.
!>          The coefficients are independent of retired Runge-Kutta stages.
MODULE mass_injection_coefficients_2d
    USE parameters_2d, ONLY : wp,n_solid,n_add_gas,n_fissures
    USE parameters_2d, ONLY : radial_source_flag,bottom_radial_source_flag,bottom_fissural_source_flag
    USE parameters_2d, ONLY : xs_source,xg_source,T_source,xs_fissures,xg_fissures,T_fissures
    USE constitutive_parameters_2d, ONLY : rho_a_amb,grav
    USE state_mixture, ONLY : evaluate_mixture_density,evaluate_mixture_heat_capacity
    USE state_composition, ONLY : close_composition
    USE diagnostics_2d, ONLY : fatal_error
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: set_source_time_coefficients
    PUBLIC :: bottom_coeff_step, bottom_vel_step, lateral_coeff_step, fissure_coeff_step
    PUBLIC :: injection_material_type,injection_material_set_type,prepare_injection_materials
    !> Time-averaged bottom circular injection window coefficient.
    REAL(wp) :: bottom_coeff_step = -1.0_wp
    !> Time-averaged bottom injection velocity over configured intervals.
    REAL(wp) :: bottom_vel_step = -1.0_wp
    !> Time-averaged radial lateral injection window coefficient.
    REAL(wp) :: lateral_coeff_step = -1.0_wp
    !> Time-averaged injection window for each configured fissure.
    REAL(wp), ALLOCATABLE :: fissure_coeff_step(:)
    !> @brief Prepared material properties shared by cells with an injection composition.
    !> @details Evaluated before the OpenMP cell sweep; immutable during cell-local source evaluation.
    TYPE :: injection_material_type
        !> Solid and additional-gas mass fractions for one injected material.
        REAL(wp), ALLOCATABLE :: xs(:),xg(:)
        !> Injected mixture density, heat capacity and reduced gravity.
        REAL(wp) :: rho_m=0.0_wp,cp_m=0.0_wp,red_grav=0.0_wp
    END TYPE injection_material_type

    !> @brief Prepared injection compositions for common and per-fissure sources.
    TYPE :: injection_material_set_type
        !> Prepared material for radial or circular injection.
        TYPE(injection_material_type) :: common
        !> Separate prepared material records for each fissure.
        TYPE(injection_material_type), ALLOCATABLE :: fissure(:)
    END TYPE injection_material_set_type

CONTAINS

    !> Recompute material-only properties once per Lie sweep (also detects
    !> changed source parameters). Temporal windows and geometry remain dynamic.
    !> @brief Refresh read-only injected material properties outside the cell sweep.
    !> @details Prepare the common circular/radial material and each enabled fissure
    !> material independently. Resize fissure storage when the configured count
    !> changes. Only temperature and composition determine these cached material
    !> properties; time-window and spatial factors are applied by rate kernels.
    !> @param[in,out] materials Injection material collection.
    SUBROUTINE prepare_injection_materials(materials)
        TYPE(injection_material_set_type), INTENT(INOUT) :: materials
        INTEGER :: i

        IF (radial_source_flag .OR. bottom_radial_source_flag) THEN
            CALL prepare_material(materials%common,T_source,xs_source(1:n_solid),xg_source(1:n_add_gas))
        END IF
        IF (bottom_fissural_source_flag) THEN
            IF (ALLOCATED(materials%fissure)) THEN
                IF (SIZE(materials%fissure)/=n_fissures) DEALLOCATE(materials%fissure)
            END IF
            IF (.NOT.ALLOCATED(materials%fissure)) ALLOCATE(materials%fissure(n_fissures))
            ! Prepare one thermodynamic payload per fissure before parallel cell evaluation.
            DO i=1,n_fissures
                CALL prepare_material(materials%fissure(i),T_fissures(i),                                               &
                    xs_fissures(1:n_solid,i),xg_fissures(1:n_add_gas,i))
            END DO
        END IF
    END SUBROUTINE prepare_injection_materials

    !> @brief Build a physical injection mixture from temperature and species fractions.
    !> @details Allocate the species arrays, copy the supplied fractions and close the
    !> residual carrier. Reject invalid composition before evaluating density,
    !> heat capacity and signed reduced gravity with the canonical mixture EOS.
    !> @param[in,out] material Material properties of injected fluid.
    !> @param[in] t Injection temperature [K].
    !> @param[in] xs Mass fractions of the n_solid transported solid classes.
    !> @param[in] xg Mass fractions of the n_add_gas additional gas species.
    SUBROUTINE prepare_material(material,T,xs,xg)
        TYPE(injection_material_type), INTENT(INOUT) :: material
        REAL(wp), INTENT(IN) :: T,xs(n_solid),xg(n_add_gas)
        REAL(wp) :: inv_rho_m,cp_c

        IF (.NOT.ALLOCATED(material%xs)) ALLOCATE(material%xs(n_solid))
        IF (.NOT.ALLOCATED(material%xg)) ALLOCATE(material%xg(n_add_gas))
        material%xs=xs
        material%xg=xg
        IF (.NOT.close_composition(material%xs,material%xg)) &
            CALL fatal_error('Invalid injection material composition')
        CALL evaluate_mixture_density(T,material%xs,material%xg,material%rho_m,inv_rho_m)
        CALL evaluate_mixture_heat_capacity(material%xs,material%xg,material%cp_m,cp_c)
        material%red_grav=(material%rho_m-rho_a_amb)*inv_rho_m*grav
    END SUBROUTINE prepare_material

    !> @brief Compute average injection-window coefficients over one physical interval.
    !> @details Reuses configured periodic, fissural, radial and tabulated
    !>          injection windows; returns unchanged for nonpositive durations.
    !> @param[in] time Beginning of the integration interval [s].
    !> @param[in] dt Integration interval duration [s].
    SUBROUTINE set_source_time_coefficients( time , dt )

    USE parameters_2d, ONLY : time_param , bottom_radial_source_flag ,                                                 &
            radial_source_flag , n_intervals , bottom_fissural_source_flag ,                                           &
            n_fissures , time_param_fissures

        REAL(wp), INTENT(IN) :: time
        REAL(wp), INTENT(IN) :: dt

        INTEGER :: i_fissure

        IF ( dt .LE. 0.0_wp ) RETURN

        IF ( bottom_radial_source_flag ) THEN

            IF ( n_intervals .GT. 0 ) THEN

                bottom_vel_step = interval_mean_velocity( time , dt )

            ELSE

                bottom_coeff_step = window_mean( time + time_param(4) , dt ,                                           &
                    time_param(1) , time_param(2) , time_param(3) , .FALSE. ,                                          &
                    HUGE(1.0_wp) )

            END IF

        END IF

        IF ( bottom_fissural_source_flag ) THEN

            IF ( .NOT. ALLOCATED( fissure_coeff_step ) )                                                               &
                ALLOCATE( fissure_coeff_step(n_fissures) )

            ! Integrate the independent phase-shifted fissure windows.
            DO i_fissure = 1, n_fissures

                fissure_coeff_step(i_fissure) = window_mean( time +                                                    &
                    time_param_fissures(4,i_fissure) , dt ,                                                            &
                    time_param_fissures(1,i_fissure) ,                                                                 &
                    time_param_fissures(2,i_fissure) ,                                                                 &
                    time_param_fissures(3,i_fissure) , .FALSE. , HUGE(1.0_wp) )

            END DO

        END IF

        ! The lateral radial source has cosine ramps and stops at TIME_PARAM(4)
        IF ( radial_source_flag ) lateral_coeff_step = window_mean( time , dt ,                                        &
            time_param(1) , time_param(2) , time_param(3) , .TRUE. ,                                                   &
            time_param(4) )

    END SUBROUTINE set_source_time_coefficients

    !******************************************************************************
    !> @brief Mean of a periodic source window over [v0, v0+dt].
    !> @details Truncate the integration interval at the cutoff, but normalize by the
    !> entire requested dt. Integrate the first and last partial periods and
    !> add act-ramp for each intervening full period. Exact full-activity
    !> branches avoid unnecessary floating-point integration.
    !>
    !> In each period the coefficient rises over the ramp (linearly, or as a half
    !> cosine), is 1 until act-ramp, falls to 0 at act and stays 0 to the end of
    !> the period; it is 0 from cutoff on. With ramp = 0 the window is on for
    !> 0 <= u <= act, as in the point evaluation.
    !>
    !> \param[in] v0 Start of the step, phase included [s].
    !> \param[in] dt Length of the step [s].
    !> \param[in] per Period [s].
    !> \param[in] act Active time in each period [s].
    !> \param[in] ramp Ramp time [s].
    !> \param[in] cosine Cosine ramps when true, linear ramps otherwise.
    !> \param[in] cutoff Time from which the window is 0 [s].
    !> \return Mean coefficient over the step.
    !> \note Assumes per > 0 and dt > 0; the result is clipped to [0,1].
    !******************************************************************************

    REAL(wp) FUNCTION window_mean( v0 , dt , per , act , ramp , cosine , cutoff )

        REAL(wp), INTENT(IN) :: v0 , dt , per , act , ramp , cutoff
        LOGICAL, INTENT(IN) :: cosine

        REAL(wp) :: v1 , n0 , n1 , u0 , u1 , total

        v1 = MIN( v0 + dt , cutoff )

        IF ( v1 .LE. v0 ) THEN

            window_mean = 0.0_wp
            RETURN

        END IF

        ! A window with no ramp that is active over the whole period is always on
        IF ( ( ramp .LE. 0.0_wp ) .AND. ( act .GE. per ) .AND.                                                         &
            ( v0 + dt .LE. cutoff ) ) THEN

            window_mean = 1.0_wp
            RETURN

        END IF

        n0 = AINT( v0 / per )
        n1 = AINT( v1 / per )
        u0 = v0 - n0 * per
        u1 = v1 - n1 * per

        IF ( n1 .EQ. n0 ) THEN

            ! A step that stays on the plateau gets exactly 1
            IF ( ( u0 .GE. ramp ) .AND. ( u1 .LE. act - ramp ) .AND.                                                   &
                ( v0 + dt .LE. cutoff ) ) THEN

                window_mean = 1.0_wp
                RETURN

            END IF

            total = window_integral( u0 , u1 , act , ramp , cosine )

        ELSE

            total = window_integral( u0 , per , act , ramp , cosine )                                                  &
                + ( n1 - n0 - 1.0_wp ) * ( act - ramp )                                                                &
                + window_integral( 0.0_wp , u1 , act , ramp , cosine )

        END IF

        window_mean = MIN( MAX( total / dt , 0.0_wp ) , 1.0_wp )

    END FUNCTION window_mean

    !******************************************************************************
    !> @brief Integral of one period of a source window between a and b.
    !> @details Integrate only the overlap with the rising ramp, active plateau and
    !> falling ramp. A rectangular pulse is the zero-ramp limit. Linear ramps
    !> use factored polynomial increments; cosine ramps use trigonometric
    !> products to avoid cancellation for short intervals.
    !>
    !> Each segment is integrated in closed form, with the cosine ramps written as
    !> sin/cos products so that short intervals lose no precision.
    !>
    !> \param[in] a Lower limit, 0 <= a <= b <= period [s].
    !> \param[in] b Upper limit [s].
    !> \param[in] act Active time [s].
    !> \param[in] ramp Ramp time [s].
    !> \param[in] cosine Cosine ramps when true, linear ramps otherwise.
    !> \return Integral of the coefficient [s].
    !> \note The limits are expected to satisfy 0 <= a <= b. A nonpositive ramp selects
    !>       a rectangular window.
    !******************************************************************************

    REAL(wp) FUNCTION window_integral( a , b , act , ramp , cosine )

    USE geometry_2d, ONLY : pi_g

        REAL(wp), INTENT(IN) :: a , b , act , ramp
        LOGICAL, INTENT(IN) :: cosine

        REAL(wp) :: x0 , x1

        window_integral = 0.0_wp

        IF ( ramp .LE. 0.0_wp ) THEN

            x1 = MIN( b , act )
            IF ( x1 .GT. a ) window_integral = x1 - a
            RETURN

        END IF

        ! ramp up
        x0 = MAX( a , 0.0_wp )
        x1 = MIN( b , ramp )

        IF ( x1 .GT. x0 ) THEN

            IF ( cosine ) THEN
                window_integral = window_integral + 0.5_wp * ( x1 - x0 )                                               &
                    - ramp / pi_g * COS( 0.5_wp * pi_g * ( x0 + x1 ) / ramp )                                          &
                    * SIN( 0.5_wp * pi_g * ( x1 - x0 ) / ramp )
            ELSE
                window_integral = window_integral                                                                      &
                    + 0.5_wp * ( x1 - x0 ) * ( x1 + x0 ) / ramp

            END IF

        END IF

        ! plateau
        x0 = MAX( a , ramp )
        x1 = MIN( b , act - ramp )
        IF ( x1 .GT. x0 ) window_integral = window_integral + ( x1 - x0 )

        ! ramp down
        x0 = MAX( a , act - ramp )
        x1 = MIN( b , act )

        IF ( x1 .GT. x0 ) THEN

            IF ( cosine ) THEN
                window_integral = window_integral + 0.5_wp * ( x1 - x0 )                                               &
                    + ramp / pi_g * COS( 0.5_wp * pi_g * ( x0 + x1 - 2.0_wp *                                          &
                    ( act - ramp ) ) / ramp ) * SIN( 0.5_wp * pi_g * ( x1 - x0 )                                       &
                    / ramp )
            ELSE
                window_integral = window_integral                                                                      &
                    + 0.5_wp * ( x1 - x0 ) * ( 2.0_wp * act - x0 - x1 ) / ramp

            END IF

        END IF

    END FUNCTION window_integral

    !******************************************************************************
    !> @brief Mean velocity of the bottom radial source intervals over a step.
    !> @details Accumulate the overlap duration of each configured constant-velocity
    !> interval times its velocity, including the unbounded last interval.
    !> The time before the first interval contributes zero. Divide by dt.
    !>
    !> Interval i holds VEL_INTERVALS(i) from T_INTERVALS(i) to T_INTERVALS(i+1),
    !> the last one to the end of the run; before T_INTERVALS(1) the source is
    !> off. A step inside one interval gets its velocity exactly.
    !>
    !> \param[in] t0 Start of the step [s].
    !> \param[in] dt Length of the step [s].
    !> \return Mean velocity over the step [m s^-1].
    !> \note Uses the configured interval start times and velocities; a positive dt is required.
    !******************************************************************************

    REAL(wp) FUNCTION interval_mean_velocity( t0 , dt )

    USE parameters_2d, ONLY : n_intervals , t_intervals , vel_intervals

        REAL(wp), INTENT(IN) :: t0 , dt

        REAL(wp) :: t1 , x0 , x1 , total
        INTEGER :: i_int

        t1 = t0 + dt
        total = 0.0_wp

        ! Integrate only the overlap with each prescribed velocity interval.
        DO i_int = 1, n_intervals

            x0 = MAX( t0 , t_intervals(i_int) )

            IF ( i_int .LT. n_intervals ) THEN
                x1 = MIN( t1 , t_intervals(i_int+1) )
            ELSE
                x1 = t1

            END IF

            IF ( x1 .GT. x0 ) THEN

                IF ( ( x0 .EQ. t0 ) .AND. ( x1 .EQ. t1 ) ) THEN
                    interval_mean_velocity = vel_intervals(i_int)
                    RETURN

                END IF

                total = total + vel_intervals(i_int) * ( x1 - x0 )

            END IF

        END DO

        interval_mean_velocity = total / dt

    END FUNCTION interval_mean_velocity
END MODULE mass_injection_coefficients_2d
