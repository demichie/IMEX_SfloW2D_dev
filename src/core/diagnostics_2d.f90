!> @file diagnostics_2d.f90
!> @brief Shared diagnostic output and controlled termination.
!> @details Centralizes solver error reporting and optional interactive debugging
!> using Fortran I/O units and OpenMP-aware guards.

!********************************************************************************
!> @brief Provide fatal diagnostics and optional controlled debug pauses.
!> @details Diagnostic pauses are disabled in OpenMP regions to avoid blocking
!>          worker threads; fatal errors terminate batch runs noninteractively.
!>
!> Verbosity only controls diagnostic output elsewhere in the solver. Optional
!> interactive pauses are enabled independently and are never attempted from
!> an OpenMP parallel region. Fatal conditions always terminate with a nonzero
!> status so batch executions cannot remain blocked on standard input.
!********************************************************************************

MODULE diagnostics_2d

    USE, INTRINSIC :: iso_fortran_env, ONLY : input_unit, output_unit, error_unit
    USE omp_lib, ONLY : omp_in_parallel

    IMPLICIT NONE

    PRIVATE

    !> Enable optional interactive diagnostic pauses outside OpenMP regions.
    LOGICAL, PUBLIC :: interactive_debug_flag = .FALSE.

    PUBLIC :: debug_pause
    PUBLIC :: fatal_error

CONTAINS

    !******************************************************************************
    !> \brief Optionally pause execution for interactive debugging.
    !>
    !> @details Pauses requested from an OpenMP parallel region are skipped because stdin
    !> access from worker threads is unsafe and can deadlock a batch execution.
    !>
    !> \param[in] message Diagnostic text describing the operation or failure.
    !******************************************************************************

    SUBROUTINE debug_pause(message)

        !> Diagnostic text describing the operation or failure.
        CHARACTER(LEN=*), INTENT(IN) :: message

        !> Single-character response read from standard input.
        CHARACTER(LEN=1) :: response

        !> Fortran I/O status of the attempted interactive read.
        INTEGER :: io_status

        ! With interactive debugging disabled there is no standard-input operation.
        IF (.NOT. interactive_debug_flag) RETURN

        ! Never read shared standard input from a worker thread.
        IF (omp_in_parallel()) THEN
            !$OMP CRITICAL(diagnostics_output)
            WRITE(error_unit,*) 'DEBUG PAUSE SKIPPED inside OpenMP region: ',                                          &
                TRIM(message)
            CALL FLUSH(error_unit)
            !$OMP END CRITICAL(diagnostics_output)
            RETURN

        END IF

        WRITE(output_unit,*) 'DEBUG PAUSE: ', TRIM(message)
        WRITE(output_unit,*) 'Press ENTER to continue.'
        CALL FLUSH(output_unit)
        READ(input_unit,'(A)',IOSTAT=io_status) response

        IF (io_status /= 0) THEN
            WRITE(error_unit,*) 'WARNING: Unable to read interactive debug input.'
            CALL FLUSH(error_unit)

        END IF

    END SUBROUTINE debug_pause

    !******************************************************************************
    !> \brief Report an unrecoverable error and terminate with nonzero status.
    !> @details Serialize diagnostic output and flush both streams before termination.
    !> An interactive pause is permitted only when explicitly enabled outside OpenMP;
    !> otherwise termination is immediate and does not depend on standard input.
    !> \param[in] message Diagnostic text describing the operation or failure.
    !******************************************************************************

    SUBROUTINE fatal_error(message)

        !> Diagnostic text describing the operation or failure.
        CHARACTER(LEN=*), INTENT(IN) :: message

        ! Keep the fatal diagnostic coherent with messages from other workers.
        !$OMP CRITICAL(diagnostics_output)
        CALL FLUSH(output_unit)
        WRITE(error_unit,*) 'FATAL ERROR: ', TRIM(message)
        CALL FLUSH(error_unit)
        !$OMP END CRITICAL(diagnostics_output)

        IF (interactive_debug_flag .AND. (.NOT. omp_in_parallel()))                                                    &
            CALL debug_pause('fatal condition: '//TRIM(message))

        ERROR STOP 1

    END SUBROUTINE fatal_error

END MODULE diagnostics_2d
