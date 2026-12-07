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
    !> Mean bottom circular pulse activation [-]; negative means not prepared.
    REAL(wp) :: bottom_coeff_step = -1.0_wp
    !> Mean tabulated bottom velocity [m/s]; negative means not prepared.
    REAL(wp) :: bottom_vel_step = -1.0_wp
    !> Mean radial lateral pulse activation [-]; negative means not prepared.
    REAL(wp) :: lateral_coeff_step = -1.0_wp
    !> Mean pulse activation by fissure [-]; unallocated before preparation.
    REAL(wp), ALLOCATABLE :: fissure_coeff_step(:)
    !> @brief Prepared material properties shared by cells with an injection composition.
    !> @details Evaluated before the OpenMP cell sweep; immutable during cell-local source evaluation.
    TYPE :: injection_material_type
        !> Injected solid mass fractions by class [-].
        REAL(wp), ALLOCATABLE :: x_s(:)

        !> Injected additional-gas mass fractions by species [-].
        REAL(wp), ALLOCATABLE :: x_g(:)

        !> Injected mixture density [kg/m3].
        REAL(wp) :: rho_m=0.0_wp

        !> Injected mixture specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_m=0.0_wp

        !> Signed reduced gravity relative to ambient air [m/s2].
        REAL(wp) :: g_prime=0.0_wp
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

        !> Injection material collection.
        TYPE(injection_material_set_type), INTENT(INOUT) :: materials

        !> Index of the current fissure.
        INTEGER :: i_fissure

        ! Prepare one common material for radial and circular sources before the parallel cell sweep.
        IF (radial_source_flag .OR. bottom_radial_source_flag) THEN
            CALL prepare_material(materials%common,T_source,xs_source(1:n_solid),xg_source(1:n_add_gas))
        END IF
        IF (bottom_fissural_source_flag) THEN
            ! Match the material collection to the current fissure catalog; each fissure owns its
            ! composition.
            IF (ALLOCATED(materials%fissure)) THEN
                IF (SIZE(materials%fissure)/=n_fissures) DEALLOCATE(materials%fissure)
            END IF
            IF (.NOT.ALLOCATED(materials%fissure)) ALLOCATE(materials%fissure(n_fissures))
            ! Prepare one thermodynamic payload per fissure before parallel cell evaluation.
            DO i_fissure=1,n_fissures
                CALL prepare_material(materials%fissure(i_fissure),T_fissures(i_fissure),                              &
                    xs_fissures(1:n_solid,i_fissure),xg_fissures(1:n_add_gas,i_fissure))
            END DO
        END IF
    END SUBROUTINE prepare_injection_materials

    !> @brief Build a physical injection mixture from temperature and species fractions.
    !> @details Allocate the species arrays, copy the supplied fractions and close the
    !> residual carrier. Reject invalid composition before evaluating density,
    !> heat capacity and signed reduced gravity with the canonical mixture EOS.
    !> @param[in,out] material Material properties of injected fluid.
    !> @param[in] T Injection temperature [K].
    !> @param[in] x_s Mass fractions of the n_solid transported solid classes.
    !> @param[in] x_g Mass fractions of the n_add_gas additional gas species.
    SUBROUTINE prepare_material(material,T,x_s,x_g)

        !> Material properties of injected fluid.
        TYPE(injection_material_type), INTENT(INOUT) :: material

        !> Injection temperature [K].
        REAL(wp), INTENT(IN) :: T

        !> Mass fractions of the n_solid transported solid classes.
        REAL(wp), INTENT(IN) :: x_s(n_solid)

        !> Mass fractions of the n_add_gas additional gas species.
        REAL(wp), INTENT(IN) :: x_g(n_add_gas)

        !> Reciprocal injected mixture density [m3/kg].
        REAL(wp) :: inv_rho_m

        !> Carrier specific heat capacity returned by the shared mixture law [J/(kg K)].
        REAL(wp) :: cp_c

        ! Allocate the transported species arrays and close the residual carrier fraction.
        IF (.NOT.ALLOCATED(material%x_s)) ALLOCATE(material%x_s(n_solid))
        IF (.NOT.ALLOCATED(material%x_g)) ALLOCATE(material%x_g(n_add_gas))
        material%x_s=x_s
        material%x_g=x_g
        ! Invalid source composition cannot define thermodynamic mixture properties.
        IF (.NOT.close_composition(material%x_s,material%x_g))                                                         &
            CALL fatal_error('Invalid injection material composition')
        ! Use the canonical mixture EOS and heat capacity rather than duplicating thermodynamic
        ! formulas.
        CALL evaluate_mixture_density(T,material%x_s,material%x_g,material%rho_m,inv_rho_m)
        CALL evaluate_mixture_heat_capacity(material%x_s,material%x_g,material%cp_m,cp_c)
        ! Compute signed reduced gravity using injected mixture density as the denominator.
        material%g_prime=(material%rho_m-rho_a_amb)*inv_rho_m*grav
    END SUBROUTINE prepare_material

    !> @brief Compute average injection-window coefficients over one physical interval.
    !> @details Reuses configured periodic, fissural, radial and tabulated
    !>          injection windows; returns unchanged for nonpositive durations.
    !> @param[in] t Beginning of the integration interval [s].
    !> @param[in] dt Integration interval duration [s].
    SUBROUTINE set_source_time_coefficients( t , dt )

    USE parameters_2d, ONLY : time_param , bottom_radial_source_flag ,                                                 &
            radial_source_flag , n_intervals , bottom_fissural_source_flag ,                                           &
            n_fissures , time_param_fissures

        !> Beginning of the integration interval [s].
        REAL(wp), INTENT(IN) :: t

        !> Integration interval duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Index of the current fissure.
        INTEGER :: i_fissure

        ! A nonpositive physical interval has no mean forcing to prepare; keep existing coefficients.
        IF ( dt .LE. 0.0_wp ) RETURN

        IF ( bottom_radial_source_flag ) THEN

            ! Select either tabulated velocity integration or a phase-shifted linear pulse for the
            ! bottom source.
            IF ( n_intervals .GT. 0 ) THEN

                bottom_vel_step = interval_mean_velocity( t , dt )

            ELSE

                bottom_coeff_step = window_mean( t + time_param(4) , dt ,                                              &
                    time_param(1) , time_param(2) , time_param(3) , .FALSE. ,                                          &
                    HUGE(1.0_wp) )

            END IF

        END IF

        IF ( bottom_fissural_source_flag ) THEN

            IF ( .NOT. ALLOCATED( fissure_coeff_step ) )                                                               &
                ALLOCATE( fissure_coeff_step(n_fissures) )

            ! Integrate the independent phase-shifted fissure windows.
            DO i_fissure = 1, n_fissures

                fissure_coeff_step(i_fissure) = window_mean( t +                                                       &
                    time_param_fissures(4,i_fissure) , dt ,                                                            &
                    time_param_fissures(1,i_fissure) ,                                                                 &
                    time_param_fissures(2,i_fissure) ,                                                                 &
                    time_param_fissures(3,i_fissure) , .FALSE. , HUGE(1.0_wp) )

            END DO

        END IF

        ! The lateral radial source has cosine ramps and stops at TIME_PARAM(4)
        IF ( radial_source_flag ) lateral_coeff_step = window_mean( t , dt ,                                           &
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

        !> Start of the step, phase included [s].
        REAL(wp), INTENT(IN) :: v0

        !> Length of the step [s].
        REAL(wp), INTENT(IN) :: dt

        !> Period [s].
        REAL(wp), INTENT(IN) :: per

        !> Active time in each period [s].
        REAL(wp), INTENT(IN) :: act

        !> Ramp time [s].
        REAL(wp), INTENT(IN) :: ramp

        !> Time from which the window is 0 [s].
        REAL(wp), INTENT(IN) :: cutoff

        !> Cosine ramps when true, linear ramps otherwise.
        LOGICAL, INTENT(IN) :: cosine

        !> End of the integration interval truncated at the cutoff [s].
        REAL(wp) :: interval_end

        !> Index of the period containing the interval start, stored as a real number.
        REAL(wp) :: first_period

        !> Index of the period containing the truncated interval end, stored as a real number.
        REAL(wp) :: last_period

        !> Local time within the first period [s].
        REAL(wp) :: first_phase

        !> Local time within the last period [s].
        REAL(wp) :: last_phase

        !> Integrated source activation over the truncated interval [s].
        REAL(wp) :: integrated_weight

        ! Truncate at the absolute cutoff but retain the full requested duration as the averaging
        ! denominator.
        interval_end = MIN( v0 + dt , cutoff )

        ! No overlap with the pre-cutoff interval means zero average injection.
        IF ( interval_end .LE. v0 ) THEN

            window_mean = 0.0_wp
            RETURN

        END IF

        ! A window with no ramp that is active over the whole period is always on
        IF ( ( ramp .LE. 0.0_wp ) .AND. ( act .GE. per ) .AND.                                                         &
            ( v0 + dt .LE. cutoff ) ) THEN

            window_mean = 1.0_wp
            RETURN

        END IF

        ! Identify the endpoint periods and their local phases.
        first_period = AINT( v0 / per )
        last_period = AINT( interval_end / per )
        first_phase = v0 - first_period * per
        last_phase = interval_end - last_period * per

        IF ( last_period .EQ. first_period ) THEN

            ! A step that stays on the plateau gets exactly 1
            IF ( ( first_phase .GE. ramp ) .AND. ( last_phase .LE. act - ramp ) .AND.                                  &
                ( v0 + dt .LE. cutoff ) ) THEN

                window_mean = 1.0_wp
                RETURN

            END IF

            integrated_weight = window_integral( first_phase , last_phase , act , ramp , cosine )

        ELSE

            ! Sum the first and last partial periods and the exact area act-ramp of every intervening
            ! full period.
            integrated_weight = window_integral( first_phase , per , act , ramp , cosine )                             &
                + ( last_period - first_period - 1.0_wp ) * ( act - ramp )                                             &
                + window_integral( 0.0_wp , last_phase , act , ramp , cosine )

        END IF

        ! Normalize by the full step duration and bound the activation against roundoff.
        window_mean = MIN( MAX( integrated_weight / dt , 0.0_wp ) , 1.0_wp )

    END FUNCTION window_mean

    !******************************************************************************
    !> @brief Integral of one period of a source window between a and b.
    !> @details Integrate only the overlap with the rising ramp, active plateau and
    !> falling ramp. A rectangular pulse is the zero-ramp limit. Linear ramps
    !> use factored polynomial increments; cosine ramps use trigonometric
    !> products to avoid cancellation for short intervals.
    !>
    !> Each segment is integrated in closed form, with the cosine ramps written as
    !> sin/cos products to reduce cancellation for short intervals.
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

        !> Lower limit, 0 <= a <= b <= period [s].
        REAL(wp), INTENT(IN) :: a

        !> Upper limit [s].
        REAL(wp), INTENT(IN) :: b

        !> Active time [s].
        REAL(wp), INTENT(IN) :: act

        !> Ramp time [s].
        REAL(wp), INTENT(IN) :: ramp

        !> Cosine ramps when true, linear ramps otherwise.
        LOGICAL, INTENT(IN) :: cosine

        !> Lower endpoint of the overlap with a pulse segment [s].
        REAL(wp) :: overlap_start

        !> Upper endpoint of the overlap with a pulse segment [s].
        REAL(wp) :: overlap_end

        window_integral = 0.0_wp

        ! A rectangular pulse needs only the overlap with its active interval.
        IF ( ramp .LE. 0.0_wp ) THEN

            overlap_end = MIN( b , act )
            IF ( overlap_end .GT. a ) window_integral = overlap_end - a
            RETURN

        END IF

        ! Intersect the integration interval with the rising ramp.
        overlap_start = MAX( a , 0.0_wp )
        overlap_end = MIN( b , ramp )

        IF ( overlap_end .GT. overlap_start ) THEN

            ! Integrate the half-cosine using a difference identity to reduce cancellation on short
            ! overlaps.
            IF ( cosine ) THEN
                window_integral = window_integral + 0.5_wp * ( overlap_end - overlap_start )                           &
                    - ramp / pi_g * COS( 0.5_wp * pi_g * ( overlap_start + overlap_end ) / ramp )                      &
                    * SIN( 0.5_wp * pi_g * ( overlap_end - overlap_start ) / ramp )
            ELSE
                window_integral = window_integral                                                                      &
                    + 0.5_wp * ( overlap_end - overlap_start ) * ( overlap_end + overlap_start ) / ramp

            END IF

        END IF

        ! Integrate the constant unit plateau over its overlap.
        overlap_start = MAX( a , ramp )
        overlap_end = MIN( b , act - ramp )
        IF ( overlap_end .GT. overlap_start ) window_integral = window_integral + ( overlap_end - overlap_start )

        ! Intersect with the falling ramp and integrate its decreasing activation.
        overlap_start = MAX( a , act - ramp )
        overlap_end = MIN( b , act )

        IF ( overlap_end .GT. overlap_start ) THEN

            IF ( cosine ) THEN
                window_integral = window_integral + 0.5_wp * ( overlap_end - overlap_start )                           &
                    + ramp / pi_g * COS( 0.5_wp * pi_g * ( overlap_start + overlap_end - 2.0_wp *                      &
                    ( act - ramp ) ) / ramp ) * SIN( 0.5_wp * pi_g * ( overlap_end - overlap_start )                   &
                    / ramp )
            ELSE
                window_integral = window_integral                                                                      &
                    + 0.5_wp * ( overlap_end - overlap_start ) * ( 2.0_wp * act - overlap_start - overlap_end ) / ramp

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

        !> Start of the step [s].
        REAL(wp), INTENT(IN) :: t0

        !> Length of the step [s].
        REAL(wp), INTENT(IN) :: dt

        !> End of the physical integration interval [s].
        REAL(wp) :: step_end

        !> Start of overlap with the current velocity interval [s].
        REAL(wp) :: overlap_start

        !> End of overlap with the current velocity interval [s].
        REAL(wp) :: overlap_end

        !> Time integral of the tabulated bottom injection velocity [m].
        REAL(wp) :: integrated_velocity

        !> Index of a prescribed constant-velocity interval.
        INTEGER :: i_interval

        step_end = t0 + dt
        integrated_velocity = 0.0_wp

        ! Integrate only the overlap with each prescribed velocity interval.
        DO i_interval = 1, n_intervals

            overlap_start = MAX( t0 , t_intervals(i_interval) )

            IF ( i_interval .LT. n_intervals ) THEN
                overlap_end = MIN( step_end , t_intervals(i_interval+1) )
            ELSE
                overlap_end = step_end

            END IF

            IF ( overlap_end .GT. overlap_start ) THEN

                IF ( ( overlap_start .EQ. t0 ) .AND. ( overlap_end .EQ. step_end ) ) THEN
                    interval_mean_velocity = vel_intervals(i_interval)
                    RETURN

                END IF

                ! Accumulate the overlap duration times its prescribed constant velocity.
                integrated_velocity = integrated_velocity + vel_intervals(i_interval) * ( overlap_end -                &
                    overlap_start )

            END IF

        END DO

        ! Divide by the entire physical interval; time before the first tabulated start contributes
        ! zero.
        interval_mean_velocity = integrated_velocity / dt

    END FUNCTION interval_mean_velocity
END MODULE mass_injection_coefficients_2d
