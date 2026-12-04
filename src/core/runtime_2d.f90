!********************************************************************************
!> \brief Runtime state ownership
!
!> This module owns the mutable time state of a simulation.
!>
!> Groups the current simulation time and timestep history independently of physical state arrays.
!> Binary restarts preserve this history together with the output schedule.
!********************************************************************************

MODULE runtime_2d

    USE parameters_2d, ONLY : wp

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: runtime_state_type
    PUBLIC :: runout_state_type
    PUBLIC :: conservation_budget_type

    !> \brief Restartable runout history, independent of formatted output files.
    !> Origins and initial extents refer to the original initial condition, not
    !> the wet footprint at the restart time. CSV tails guard append operations.
    TYPE :: runout_state_type
        !> True after runout reference geometry and history are initialized.
        LOGICAL :: initialized = .FALSE.
        !> Original runout-reference center coordinates [m] in x and y.
        REAL(wp) :: origin_x = 0.0_wp, origin_y = 0.0_wp
        !> Initial radial extent relative to the runout reference [m].
        REAL(wp) :: initial_distance = 0.0_wp
        !> Initial extents in the x and y directions [m].
        REAL(wp) :: initial_distance_x = 0.0_wp, initial_distance_y = 0.0_wp
        !> Previous center-of-mass position in x and y [m].
        REAL(wp) :: previous_center_x = 0.0_wp, previous_center_y = 0.0_wp
        !> Time of the last written runout record [s].
        REAL(wp) :: last_time = 0.0_wp
        !> Last and maximum recorded runout distances [m].
        REAL(wp) :: last_distance = -1.0_wp, maximum_distance = 0.0_wp
        !> Previous formatted runout and mass-center rows for restart-safe appending.
        CHARACTER(LEN=128) :: runout_row = '', mass_center_row = ''
    END TYPE runout_state_type

    !> @brief Restartable ledger of mass [kg] and sensible thermal content [J].
    !> @details First index selects mass or heat, second selects the layer slot.
    !> Boundary transfer is positive inwards; sea removal is positive outwards.
    !> Net Lie increments are observations, not independent source-rate integrals.
    TYPE :: conservation_budget_type
        !> Initial mobile inventories and cumulative inward boundary transfer.
        REAL(wp) :: initial_mobile(2,2)=0.0_wp,boundary_in(2,2)=0.0_wp
        !> Integral of the assembled spatial residual with its update sign.
        REAL(wp) :: spatial_rate_change(2,2)=0.0_wp
        !> Absorbing sea removal and actual accepted spatial increment.
        REAL(wp) :: sea_removed(2,2)=0.0_wp,spatial_change(2,2)=0.0_wp
        !> Accepted net increment of the complete post-spatial Lie phase.
        REAL(wp) :: lie_change(2,2)=0.0_wp
        !> Initial lava-deposit mass/heat and net granular mass exchange.
        REAL(wp) :: initial_lava_deposit(2)=0.0_wp,initial_solid_exchange=0.0_wp
        !> Last formatted output row for checkpoint-safe continuation.
        CHARACTER(LEN=4096) :: last_row=''
    END TYPE conservation_budget_type

    !> \brief Mutable clock, output schedule, timestep history and runout state for one run.
    TYPE :: runtime_state_type

        !> Current simulation time
        REAL(wp) :: t = 0.0_wp

        !> Current time step
        REAL(wp) :: dt = 0.0_wp

        !> Time steps used by the temporal smoothing limiter
        REAL(wp) :: dt_old = 0.0_wp
        !> Second-previous accepted timestep for temporal smoothing [s].
        REAL(wp) :: dt_old_old = 0.0_wp

        !> Next output times, restored with the binary restart state.
        REAL(wp) :: t_output = 0.0_wp
        !> Next scheduled runout-record time [s].
        REAL(wp) :: t_runout = 0.0_wp
        !> Next scheduled probe-output time [s].
        REAL(wp) :: t_probes = 0.0_wp

        !> Runout/steady-stop state saved even when no CSV files are available.
        TYPE(runout_state_type) :: runout
        !> Allocated only for the enabled conservation diagnostic.
        TYPE(conservation_budget_type), ALLOCATABLE :: conservation_budget
        !> Whether runout-based stopping has been requested.
        LOGICAL :: stop_requested = .FALSE.
        !> Latest simulation time permitted by the steady-stop criterion [s].
        REAL(wp) :: steady_deadline = 0.0_wp

    END TYPE runtime_state_type

END MODULE runtime_2d
