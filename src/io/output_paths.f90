!> @file output_paths.f90
!> @brief Run-scoped output paths and restart snapshot protection.
!> @details Owns the initialized run root and active snapshot directory. Uses POSIX
!> C helpers via ISO_C_BINDING to reject unsafe path components and disallowed
!> existing output. Fortran path constructors return category-relative names;
!> callers supply the solver's known category and filename components.

!> @brief Centralize per-run output paths and safe directory initialization.
!> @details All generated files remain below the validated run directory;
!>          snapshot paths are checked against existing index prefixes.
!
!> The module keeps all solver-generated files below the configured run directory.
MODULE output_paths

    USE, INTRINSIC :: iso_c_binding, ONLY: c_char, c_int, c_loc, c_null_char, c_ptr, c_size_t
    USE parameters_2d, ONLY: wp

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: initialize_output_paths, output_file_path, begin_snapshot, snapshot_file_path
    PUBLIC :: snapshot_index_label, validate_snapshot_index
    PUBLIC :: ensure_output_directory

    !> Absolute or configured run output root after safety validation.
    CHARACTER(LEN=1024), SAVE :: run_output_directory = ''
    !> Currently selected snapshot destination, allocated during snapshot setup.
    CHARACTER(LEN=:), ALLOCATABLE, SAVE :: active_snapshot_directory

    INTERFACE
        !> \brief Prepare the run directory through the POSIX path-safety helper.
        !> @details Pass NUL-terminated strings and bounded error storage to the POSIX
        !> helper; integer flags control existing-run policy.
        !> \param[in] base Parent directory for run outputs.
        !> \param[in] run Validated run identifier.
        !> \param[in] overwrite Whether to permit reuse of the run directory.
        !> \param[in] allow_existing Whether an in-place restart may reuse it.
        !> \param[out] error_message Buffer receiving a diagnostic on failure.
        !> \param[in] error_size Size of the diagnostic buffer.
        !> \return Zero on success, nonzero on failure.
    FUNCTION c_prepare_run_directory(base, run, overwrite, allow_existing,                                         &
                                                    error_message, error_size)                                         &
            BIND(C, NAME='imex_prepare_run_directory') RESULT(status)
        IMPORT :: c_char, c_int, c_ptr, c_size_t

        !> Parent directory for run outputs.
        TYPE(c_ptr), VALUE :: base

        !> Validated run identifier.
        TYPE(c_ptr), VALUE :: run

        !> Buffer receiving a diagnostic on failure.
        TYPE(c_ptr), VALUE :: error_message

        !> Whether to permit reuse of the run directory.
        INTEGER(c_int), VALUE :: overwrite

        !> Whether an in-place restart may reuse it.
        INTEGER(c_int), VALUE :: allow_existing

        !> Size of the diagnostic buffer.
        INTEGER(c_size_t), VALUE :: error_size

        !> Return status of the C filesystem operation.
        INTEGER(c_int) :: status
    END FUNCTION c_prepare_run_directory

        !> \brief Ensure a directory exists without following unsafe paths.
        !> @details Pass a NUL-terminated directory path to the POSIX helper. The optional
        !> policy is converted by the Fortran caller to an integer flag.
        !> \param[in] path Directory to create or validate.
        !> \param[in] reject_existing Whether an existing final directory is an error.
        !> \param[out] error_message Buffer receiving a diagnostic on failure.
        !> \param[in] error_size Size of the diagnostic buffer.
        !> \return Zero on success, nonzero on failure.
    FUNCTION c_ensure_directory(path, reject_existing, error_message, error_size)                                  &
            BIND(C, NAME='imex_ensure_directory') RESULT(status)
        IMPORT :: c_int, c_ptr, c_size_t

        !> Directory to create or validate.
        TYPE(c_ptr), VALUE :: path

        !> Buffer receiving a diagnostic on failure.
        TYPE(c_ptr), VALUE :: error_message

        !> Whether an existing final directory is an error.
        INTEGER(c_int), VALUE :: reject_existing

        !> Size of the diagnostic buffer.
        INTEGER(c_size_t), VALUE :: error_size

        !> Return status of the C filesystem operation.
        INTEGER(c_int) :: status
    END FUNCTION c_ensure_directory

        !> \brief Detect a directory entry beginning with a snapshot index prefix.
        !> @details Ask the C helper to scan entries for the supplied NUL-terminated prefix.
        !> A negative return carries a bounded error message.
        !> \param[in] directory Directory to scan.
        !> \param[in] prefix Snapshot index and time-label prefix.
        !> \param[out] error_message Buffer receiving a diagnostic on failure.
        !> \param[in] error_size Size of the diagnostic buffer.
        !> \return One if a match exists, zero if not, negative on error.
    FUNCTION c_snapshot_prefix_exists(directory, prefix, error_message, error_size)                                &
            BIND(C, NAME='imex_snapshot_prefix_exists') RESULT(status)
        IMPORT :: c_char, c_int, c_ptr, c_size_t

        !> Directory to scan.
        TYPE(c_ptr), VALUE :: directory

        !> Snapshot index and time-label prefix.
        TYPE(c_ptr), VALUE :: prefix

        !> Buffer receiving a diagnostic on failure.
        TYPE(c_ptr), VALUE :: error_message

        !> Size of the diagnostic buffer.
        INTEGER(c_size_t), VALUE :: error_size

        !> Return status of the C filesystem operation.
        INTEGER(c_int) :: status
    END FUNCTION c_snapshot_prefix_exists
    END INTERFACE

CONTAINS

    !> \brief Create and validate the run output directory tree.
    !> @details Validate nonempty paths, length and NUL exclusion, then marshal base
    !> and run name to the C helper. The helper validates the directory tree
    !> and creates the standard categories. Publish the joined Fortran root
    !> only after success; propagate the C error otherwise.
    !> \param[in] base_directory Parent output directory.
    !> \param[in] run_name Validated run identifier.
    !> \param[in] overwrite Whether an existing run directory may be reused.
    !> \param[in] allow_existing Whether a binary restart may resume in place.
    SUBROUTINE initialize_output_paths(base_directory, run_name, overwrite, allow_existing)

        !> Parent output directory.
        CHARACTER(LEN=*), INTENT(IN) :: base_directory

        !> Validated run identifier.
        CHARACTER(LEN=*), INTENT(IN) :: run_name

        !> Whether an existing run directory may be reused.
        LOGICAL, INTENT(IN) :: overwrite

        !> Whether a binary restart may resume in place.
        LOGICAL, INTENT(IN) :: allow_existing

        !> NUL-terminated base-directory string for the C interface.
        CHARACTER(KIND=c_char), ALLOCATABLE, TARGET :: c_base(:)

        !> NUL-terminated run name for the C interface.
        CHARACTER(KIND=c_char), ALLOCATABLE, TARGET :: c_run(:)

        !> Writable C diagnostic buffer.
        CHARACTER(KIND=c_char), ALLOCATABLE, TARGET :: c_error(:)

        !> Diagnostic returned by the filesystem helper.
        CHARACTER(LEN=1024) :: error_message

        !> Return status of the C filesystem operation.
        INTEGER(c_int) :: status

        !> Character-copy index.
        INTEGER :: i

        IF (LEN_TRIM(base_directory) == 0 .OR. LEN_TRIM(run_name) == 0)                                                &
            CALL fail('OUTPUT_BASE_DIRECTORY and RUN_NAME must not be empty')

        IF (LEN_TRIM(base_directory) + LEN_TRIM(run_name) + 1 >                                                        &
            LEN(run_output_directory)) CALL fail('Output run path is too long')

        IF (INDEX(base_directory, ACHAR(0)) /= 0 .OR. INDEX(run_name, ACHAR(0)) /= 0)                                  &
            CALL fail('NUL characters are not allowed in output paths')

        ALLOCATE(c_base(LEN_TRIM(base_directory) + 1),                                                                 &
                    c_run(LEN_TRIM(run_name) + 1), c_error(LEN(error_message)))

        DO i = 1, LEN_TRIM(base_directory)
        c_base(i) = base_directory(i:i)

        END DO

        c_base(SIZE(c_base)) = c_null_char

        DO i = 1, LEN_TRIM(run_name)
        c_run(i) = run_name(i:i)

        END DO

        c_run(SIZE(c_run)) = c_null_char
        c_error = c_null_char

        status = c_prepare_run_directory(c_loc(c_base(1)), c_loc(c_run(1)),                                            &
            MERGE(1_c_int, 0_c_int, overwrite),                                                                        &
            MERGE(1_c_int, 0_c_int, allow_existing), c_loc(c_error(1)),                                                &
            INT(SIZE(c_error), c_size_t))

        IF (status /= 0_c_int) THEN
        error_message = ''

        DO i = 1, SIZE(c_error)
            IF (c_error(i) == c_null_char) EXIT
            error_message(i:i) = c_error(i)

        END DO

        CALL fail(TRIM(error_message))

        END IF

        run_output_directory = TRIM(base_directory)
        IF (run_output_directory(LEN_TRIM(run_output_directory):LEN_TRIM(run_output_directory))                        &
            /= '/') run_output_directory = TRIM(run_output_directory)//'/'
        run_output_directory = TRIM(run_output_directory)//TRIM(run_name)
    END SUBROUTINE initialize_output_paths

    !> \brief Construct a path inside a named run-output category.
    !> @details Require an initialized run root and enforce its configured path length
    !> limit. Join the supplied category and filename without creating files.
    !> Callers supply the known output category and leaf name.
    !> \param[in] category One of the predefined output subdirectories.
    !> \param[in] filename Basename of the output file.
    !> \return Path to the requested output file.
    FUNCTION output_file_path(category, filename) RESULT(path)

        !> One of the predefined output subdirectories.
        CHARACTER(LEN=*), INTENT(IN) :: category

        !> Basename of the output file.
        CHARACTER(LEN=*), INTENT(IN) :: filename

        !> Constructed output path.
        CHARACTER(LEN=:), ALLOCATABLE :: path

        IF (LEN_TRIM(run_output_directory) == 0) CALL fail('Output paths are not initialized')
        IF (LEN_TRIM(run_output_directory) + LEN_TRIM(category) + LEN_TRIM(filename) + 2                               &
            > LEN(run_output_directory)) CALL fail('Output file path is too long')
        path = TRIM(run_output_directory)//'/'//TRIM(category)//'/'//TRIM(filename)
    END FUNCTION output_file_path

    !> \brief Create the directory for a scheduled snapshot.
    !> @details Format the zero-padded index and a high-precision scientific time label,
    !> replacing spaces and sign/decimal punctuation for directory naming.
    !> Create the snapshot directory using the requested existing-path policy.
    !> \param[in] index Zero-based snapshot index.
    !> \param[in] time Exact scheduled snapshot time [s].
    !> \param[in] reject_existing Whether an existing snapshot directory is an error.
    SUBROUTINE begin_snapshot(index, time, reject_existing)

        !> Zero-based snapshot index.
        INTEGER, INTENT(IN) :: index

        !> Exact scheduled snapshot time [s].
        REAL(wp), INTENT(IN) :: time

        !> Whether an existing snapshot directory is an error.
        LOGICAL, INTENT(IN), OPTIONAL :: reject_existing

        !> Formatted snapshot index.
        CHARACTER(LEN=:), ALLOCATABLE :: index_string

        !> Formatted snapshot time.
        CHARACTER(LEN=32) :: time_label

        !> True when an existing output target must be rejected.
        LOGICAL :: refuse_existing

        !> Character-copy index.
        INTEGER :: i

        index_string = snapshot_index_label(index)
        WRITE(time_label, '(ES24.16E3)') time
        time_label = ADJUSTL(time_label)

        DO i = 1, LEN_TRIM(time_label)

        SELECT CASE (time_label(i:i))
        CASE (' ')
            time_label(i:i) = '_'
        CASE ('+')
            time_label(i:i) = 'p'
        CASE ('-')
            time_label(i:i) = 'm'
        CASE ('.')
            time_label(i:i) = 'd'

        END SELECT

        END DO

        IF (LEN_TRIM(run_output_directory) + LEN('/snapshots/') + LEN_TRIM(index_string) +                             &
            LEN('_t_') + LEN_TRIM(time_label) > LEN(run_output_directory))                                             &
            CALL fail('Snapshot directory path is too long')
        active_snapshot_directory = TRIM(run_output_directory)//'/snapshots/'//                                        &
            TRIM(index_string)//'_t_'//TRIM(time_label)
        refuse_existing = .FALSE.
        IF (PRESENT(reject_existing)) refuse_existing = reject_existing
        CALL ensure_output_directory(active_snapshot_directory, refuse_existing)
    END SUBROUTINE begin_snapshot

    !> \brief Format a zero-based snapshot index with at least four digits.
    !> @details Reject negative indices. Format the integer with no leading blanks and
    !> pad with zeros to at least four digits, preserving larger indices.
    !> \param[in] index Nonnegative snapshot index.
    !> \return Zero-padded legacy label, extended naturally beyond 9999.
    FUNCTION snapshot_index_label(index) RESULT(label)

        !> Nonnegative snapshot index.
        INTEGER, INTENT(IN) :: index

        !> Formatted snapshot index label.
        CHARACTER(LEN=:), ALLOCATABLE :: label

        !> Temporary decimal representation of the snapshot index.
        CHARACTER(LEN=32) :: integer_text

        !> Number of digits in the formatted index.
        INTEGER :: digit_count

        IF (index < 0) CALL fail('Snapshot index must be nonnegative')
        WRITE(integer_text, '(I0)') index
        digit_count = LEN_TRIM(integer_text)

        IF (digit_count < 4) THEN
        label = REPEAT('0', 4 - digit_count)//TRIM(integer_text)
        ELSE
        label = TRIM(integer_text)

        END IF
    END FUNCTION snapshot_index_label

    !> \brief Reject an unmanifested snapshot directory at the next restart index.
    !> @details Scan the existing snapshot directory for any entry beginning with the
    !> next index prefix, independent of the encoded time. Refuse an orphaned
    !> snapshot and propagate inspection failures without modifying history.
    !> \param[in] index Next zero-based snapshot index to be written.
    SUBROUTINE validate_snapshot_index(index)

        !> Next zero-based snapshot index to be written.
        INTEGER, INTENT(IN) :: index

        !> Snapshot filename prefix.
        CHARACTER(LEN=:), ALLOCATABLE :: prefix

        !> NUL-terminated directory path for the C interface.
        CHARACTER(KIND=c_char), ALLOCATABLE, TARGET :: c_directory(:)

        !> NUL-terminated snapshot prefix for the C interface.
        CHARACTER(KIND=c_char), ALLOCATABLE, TARGET :: c_prefix(:)

        !> Writable C diagnostic buffer.
        CHARACTER(KIND=c_char), ALLOCATABLE, TARGET :: c_error(:)

        !> Diagnostic returned by the filesystem helper.
        CHARACTER(LEN=1024) :: error_message

        !> Directory path containing the requested output.
        CHARACTER(LEN=:), ALLOCATABLE :: directory

        !> Return status of the C filesystem operation.
        INTEGER(c_int) :: status

        !> Character-copy index.
        INTEGER :: i

        directory = TRIM(run_output_directory)//'/snapshots'
        prefix = snapshot_index_label(index)//'_t_'
        ALLOCATE(c_directory(LEN_TRIM(directory) + 1),                                                                 &
                    c_prefix(LEN_TRIM(prefix) + 1), c_error(LEN(error_message)))

        DO i = 1, LEN_TRIM(directory)
        c_directory(i) = directory(i:i)

        END DO

        c_directory(SIZE(c_directory)) = c_null_char

        DO i = 1, LEN_TRIM(prefix)
        c_prefix(i) = prefix(i:i)

        END DO

        c_prefix(SIZE(c_prefix)) = c_null_char
        c_error = c_null_char

        status = c_snapshot_prefix_exists(c_loc(c_directory(1)), c_loc(c_prefix(1)),                                   &
            c_loc(c_error(1)), INT(SIZE(c_error), c_size_t))

        IF (status < 0_c_int) THEN
        error_message = ''

        DO i = 1, SIZE(c_error)
            IF (c_error(i) == c_null_char) EXIT
            error_message(i:i) = c_error(i)

        END DO

        CALL fail(TRIM(error_message))

        END IF

        IF (status > 0_c_int)                                                                                          &
            CALL fail('uncommitted snapshot directory exists for restart index: '// TRIM(prefix))
    END SUBROUTINE validate_snapshot_index

    !> \brief Construct a path inside the active snapshot directory.
    !> @details Require an active snapshot directory and enforce the path-length bound.
    !> Return its joined leaf filename; no file is opened here.
    !> \param[in] filename Basename of the snapshot file.
    !> \return Path to the requested snapshot file.
    FUNCTION snapshot_file_path(filename) RESULT(path)

        !> Basename of the snapshot file.
        CHARACTER(LEN=*), INTENT(IN) :: filename

        !> Constructed output path.
        CHARACTER(LEN=:), ALLOCATABLE :: path

        IF (.NOT. ALLOCATED(active_snapshot_directory))                                                                &
            CALL fail('Snapshot output path is not initialized')
        IF (LEN_TRIM(active_snapshot_directory) + 1 + LEN_TRIM(filename) >                                             &
            LEN(run_output_directory)) CALL fail('Snapshot file path is too long')
        path = TRIM(active_snapshot_directory)//'/'//TRIM(filename)
    END FUNCTION snapshot_file_path

    !> \brief Ensure a directory exists without following symlink components.
    !> @details Validate the Fortran path, marshal it to a NUL-terminated C array,
    !> and invoke the directory helper with the requested existing-path policy.
    !> Convert nonzero status and bounded error text to the fatal diagnostic.
    !> \param[in] directory Directory path to create or validate.
    !> \param[in] reject_existing Whether an existing final directory is an error.
    SUBROUTINE ensure_output_directory(directory, reject_existing)

        !> Directory path to create or validate.
        CHARACTER(LEN=*), INTENT(IN) :: directory

        !> Whether an existing final directory is an error.
        LOGICAL, INTENT(IN), OPTIONAL :: reject_existing

        !> NUL-terminated filesystem path for the C interface.
        CHARACTER(KIND=c_char), ALLOCATABLE, TARGET :: c_path(:)

        !> Writable C diagnostic buffer.
        CHARACTER(KIND=c_char), ALLOCATABLE, TARGET :: c_error(:)

        !> Diagnostic returned by the filesystem helper.
        CHARACTER(LEN=1024) :: error_message

        !> Return status of the C filesystem operation.
        INTEGER(c_int) :: status

        !> Integer representation of the reject-existing flag for the C interface.
        INTEGER(c_int) :: reject_existing_c

        !> Character-copy index.
        INTEGER :: i

        IF (LEN_TRIM(directory) == 0 .OR. LEN_TRIM(directory) > LEN(run_output_directory) .OR.                         &
            INDEX(directory, ACHAR(0)) /= 0)                                                                           &
            CALL fail('Invalid output directory path')

        ALLOCATE(c_path(LEN_TRIM(directory) + 1), c_error(LEN(error_message)))

        DO i = 1, LEN_TRIM(directory)
        c_path(i) = directory(i:i)

        END DO

        c_path(SIZE(c_path)) = c_null_char
        c_error = c_null_char
        reject_existing_c = 0_c_int
        IF (PRESENT(reject_existing))                                                                                  &
            reject_existing_c = MERGE(1_c_int, 0_c_int, reject_existing)
        status = c_ensure_directory(c_loc(c_path(1)), reject_existing_c,                                               &
            c_loc(c_error(1)), INT(SIZE(c_error), c_size_t))

        IF (status /= 0_c_int) THEN
        error_message = ''

        DO i = 1, SIZE(c_error)
            IF (c_error(i) == c_null_char) EXIT
            error_message(i:i) = c_error(i)

        END DO

        CALL fail(TRIM(error_message))

        END IF
    END SUBROUTINE ensure_output_directory

    !> \brief Report an output path error using the solver's standard fatal diagnostic.
    !> @details Attach the output-path context to the shared fatal diagnostic. This
    !> routine is used for validation and C interoperability failures.
    !> \param[in] message Description of the invalid path or failed operation.
    SUBROUTINE fail(message)
    USE diagnostics_2d, ONLY: fatal_error

        !> Description of the invalid path or failed operation.
        CHARACTER(LEN=*), INTENT(IN) :: message
        CALL fatal_error('Output path error: '//TRIM(message))
    END SUBROUTINE fail

END MODULE output_paths
