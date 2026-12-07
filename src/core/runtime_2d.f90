!> @file runtime_2d.f90
!> @brief Restartable simulation clock and diagnostic histories.
!> @details Defines the runtime data stored with an accepted simulation state, independently
!> of the fluid grid and numerical workspaces.

!********************************************************************************
!> @brief Define mutable simulation-time and diagnostic history types.
!> @details Groups the current simulation time and timestep history independently of physical state arrays.
!> Binary restarts preserve this history together with the output schedule.
!********************************************************************************

MODULE runtime_2d

    USE parameters_2d, ONLY : wp

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: runtime_state_type
    PUBLIC :: runout_state_type
    PUBLIC :: conservation_budget_type

    ! Mobile source categories, with signed mass and sensible heat input to the layer.

    !> Budget category for mobile injection.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_INJECTION=1

    !> Budget category for mass exchange with the substrate.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_EXCHANGE=2

    !> Budget category for atmospheric heat exchange.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_ATMOSPHERE=3

    !> Budget category for heat exchange with the ground.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_GROUND=4

    !> Budget category for mobile/deposit thermal contact.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_DEPOSIT_CONTACT=5

    !> Budget category for transfers between mobile layers.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_INTERLAYER=6

    !> Budget category for Darcy pore-pressure gas transfer.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_DARCY=7

    !> Budget category for buoyancy removal.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_BUOYANCY=8

    !> Budget category for immobilization of lava.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_LAVA_DEPOSITION=9
    INTEGER, PARAMETER, PUBLIC :: BUDGET_SOURCE_COUNT=9
    !> Capacity of a checkpointed conservation CSV record.
    INTEGER, PARAMETER, PUBLIC :: BUDGET_CSV_LENGTH=8192

    !> \brief Restartable runout history, independent of formatted output files.
    !> @details Origins and initial extents refer to the original initial condition, not
    !> the wet footprint at the restart time. CSV tails guard append operations.
    TYPE :: runout_state_type
        !> True after runout reference geometry and history are initialized.
        LOGICAL :: initialized = .FALSE.
        ! Original runout-reference center coordinates [m] in x and y.

        !> Original runout reference x coordinate [m].
        REAL(wp) :: origin_x = 0.0_wp

        !> Original runout reference y coordinate [m].
        REAL(wp) :: origin_y = 0.0_wp
        !> Initial radial extent relative to the runout reference [m].
        REAL(wp) :: initial_distance = 0.0_wp
        ! Initial extents in the x and y directions [m].

        !> Initial x extent relative to the runout reference [m].
        REAL(wp) :: initial_distance_x = 0.0_wp

        !> Initial y extent relative to the runout reference [m].
        REAL(wp) :: initial_distance_y = 0.0_wp
        ! Previous center-of-mass position in x and y [m].

        !> Previous center-of-mass x position [m].
        REAL(wp) :: previous_center_x = 0.0_wp

        !> Previous center-of-mass y position [m].
        REAL(wp) :: previous_center_y = 0.0_wp
        !> Time of the last written runout record [s].
        REAL(wp) :: last_time = 0.0_wp
        ! Last and maximum recorded runout distances [m].

        !> Most recent recorded runout distance [m].
        REAL(wp) :: last_distance = -1.0_wp

        !> Maximum recorded runout distance [m].
        REAL(wp) :: maximum_distance = 0.0_wp
        ! Previous formatted runout and mass-center rows for restart-safe appending.

        !> Previous formatted runout row for restart-safe continuation.
        CHARACTER(LEN=128) :: runout_row = ''

        !> Previous formatted mass-center row for restart-safe continuation.
        CHARACTER(LEN=128) :: mass_center_row = ''
    END TYPE runout_state_type

    !> @brief Restartable ledger of mass [kg] and sensible thermal content [J].
    !> @details First index selects mass or heat, second selects the layer slot.
    !> Boundary transfer is positive inwards; sea removal is positive outwards.
    !> Net Lie increments are observations, not independent source-rate integrals.
    TYPE :: conservation_budget_type
        ! Initial mobile inventories and cumulative inward boundary transfer.

        !> Initial mobile mass and sensible heat, by layer [kg,J].
        REAL(wp) :: initial_mobile(2,2)=0.0_wp

        !> Cumulative inward boundary mass and sensible heat, by layer [kg,J].
        REAL(wp) :: boundary_in(2,2)=0.0_wp
        !> Integral of the assembled spatial residual with its update sign.
        REAL(wp) :: spatial_rate_change(2,2)=0.0_wp
        ! Absorbing sea removal and actual accepted spatial increment.

        !> Cumulative mass and sensible heat removed at the sea, by layer [kg,J].
        REAL(wp) :: sea_removed(2,2)=0.0_wp

        !> Cumulative actual accepted spatial increment, by layer [kg,J].
        REAL(wp) :: spatial_change(2,2)=0.0_wp
        !> Accepted net increment of the complete post-spatial Lie phase.
        REAL(wp) :: lie_change(2,2)=0.0_wp
        ! Initial lava-deposit mass/heat and net granular mass exchange.

        !> Initial immobile lava mass and sensible heat [kg,J].
        REAL(wp) :: initial_lava_deposit(2)=0.0_wp

        !> Initial net granular exchange inventory [kg].
        REAL(wp) :: initial_solid_exchange=0.0_wp
        !> Integrated physical source contributions [kg,J], by category and layer.
        REAL(wp) :: source_change(2,BUDGET_SOURCE_COUNT,2)=0.0_wp
        !> Positive solid deposition and erosion transfers [kg], by layer.
        REAL(wp) :: solid_transfer(2,2)=0.0_wp
        !> Signed integrated heat input from ground to the immobile lava deposit [J].
        REAL(wp) :: deposit_ground_heat=0.0_wp
        !> Last formatted output row for checkpoint-safe continuation.
        CHARACTER(LEN=BUDGET_CSV_LENGTH) :: last_row=''
    END TYPE conservation_budget_type

    !> \brief Mutable clock, output schedule, timestep history and runout state for one run.
    !> @details Keep accepted temporal history and diagnostic schedules together so
    !> the driver can resume a checkpoint without reconstructing the original release
    !> or discarding accumulated conservation and runout information.
    TYPE :: runtime_state_type

        !> Current simulation time [s].
        REAL(wp) :: t = 0.0_wp
        !> Rounding error carried by the compensated clock sum [s].
        REAL(wp) :: time_compensation = 0.0_wp

        !> Current time step [s].
        REAL(wp) :: dt = 0.0_wp

        !> Previous accepted timestep used by the temporal smoothing limiter [s].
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
