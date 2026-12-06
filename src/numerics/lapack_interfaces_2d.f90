!> @file lapack_interfaces_2d.f90
!> @brief Typed interface to dense LAPACK linear solves.
!> @details Adapts the cell-local Newton solver's vector right-hand side to the external
!> single- or double-precision LU solver without exposing its raw ABI to callers.

!********************************************************************************
!> @brief Provide type-safe interfaces to LAPACK dense linear solvers.
!>
!> @details The generic solve_dense_system interface selects SGESV or DGESV from the
!> kind of the matrix. The wrappers adapt the solver's rank-one right-hand side
!> to LAPACK's rank-two B argument and keep raw LAPACK interfaces out of the
!> nonlinear solver.
!********************************************************************************

MODULE lapack_interfaces_2d

    USE parameters_2d, ONLY : sp, dp

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: solve_dense_system

    !> @brief Select the single/double-precision dense solver from the argument kinds.
    !> @details Both overloads overwrite the matrix with LU factors and the right-hand
    !>          side with the solution; their individual headers document all arguments.
    INTERFACE solve_dense_system
        MODULE PROCEDURE solve_dense_system_sp
        MODULE PROCEDURE solve_dense_system_dp
    END INTERFACE solve_dense_system

    INTERFACE

        !> @brief Declare the single-precision LAPACK LU solver ABI.
        !> @details External SGESV performs pivoted LU factorization and triangular solves
        !> for nrhs columns. The caller provides valid leading dimensions and pivot storage.
        !>
        !> @param[in] n Order of the square coefficient matrix.
        !> @param[in] nrhs Number of right-hand-side columns.
        !> @param[in,out] a Coefficient matrix on entry; overwritten by its LU factors.
        !> @param[in] lda Leading dimension of the coefficient matrix storage.
        !> @param[out] ipiv Pivot indices returned by LU factorization.
        !> @param[in,out] b Right-hand-side columns on entry; solution columns on successful exit.
        !> @param[in] ldb Leading dimension of the right-hand-side storage.
        !> @param[out] info Zero on success; positive for a singular pivot, negative for invalid
        !>                  arguments/shapes.

    SUBROUTINE SGESV(n, nrhs, a, lda, ipiv, b, ldb, info)
            IMPORT :: sp
            INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
            INTEGER, INTENT(OUT) :: ipiv(*)
            REAL(sp), INTENT(INOUT) :: a(lda,*), b(ldb,*)
            INTEGER, INTENT(OUT) :: info
    END SUBROUTINE SGESV

        !> @brief Declare the double-precision LAPACK LU solver ABI.
        !> @details External DGESV performs the same pivoted LU solve in double precision.
        !> Its in-place array and status conventions match the single-precision interface.
        !>
        !> @param[in] n Order of the square coefficient matrix.
        !> @param[in] nrhs Number of right-hand-side columns.
        !> @param[in,out] a Coefficient matrix on entry; overwritten by its LU factors.
        !> @param[in] lda Leading dimension of the coefficient matrix storage.
        !> @param[out] ipiv Pivot indices returned by LU factorization.
        !> @param[in,out] b Right-hand-side columns on entry; solution columns on successful exit.
        !> @param[in] ldb Leading dimension of the right-hand-side storage.
        !> @param[out] info Zero on success; positive for a singular pivot, negative for invalid
        !>                  arguments/shapes.

    SUBROUTINE DGESV(n, nrhs, a, lda, ipiv, b, ldb, info)
            IMPORT :: dp
            INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
            INTEGER, INTENT(OUT) :: ipiv(*)
            REAL(dp), INTENT(INOUT) :: a(lda,*), b(ldb,*)
            INTEGER, INTENT(OUT) :: info
    END SUBROUTINE DGESV

    END INTERFACE

CONTAINS

    !******************************************************************************
    !> @brief Solve a dense single-precision linear system with pivoted LU factorization.
    !> @details Infer the order from the vector length, reject incompatible matrix
    !> or pivot dimensions with info=-1, and adapt the vector to one RHS column.
    !> Return LAPACK's status unchanged; the solution is usable only on success.
    !>
    !> @param[in,out] a Square coefficient matrix on entry; overwritten by its LU factors.
    !> @param[in,out] b Right-hand side on entry; solution vector on successful exit.
    !> @param[out] ipiv Pivot indices returned by LU factorization.
    !> @param[out] info Zero on success; positive for a singular pivot, negative for invalid
    !>                  arguments/shapes.
    !******************************************************************************

    SUBROUTINE solve_dense_system_sp(a, b, ipiv, info)

        REAL(sp), CONTIGUOUS, INTENT(INOUT) :: a(:,:)
        REAL(sp), CONTIGUOUS, INTENT(INOUT) :: b(:)
        INTEGER, INTENT(OUT) :: ipiv(:)
        INTEGER, INTENT(OUT) :: info

        REAL(sp) :: rhs(SIZE(b),1)
        INTEGER :: n

        n = SIZE(b)

        IF ((SIZE(a,1) /= n) .OR. (SIZE(a,2) /= n) .OR. (SIZE(ipiv) < n)) THEN
            info = -1
            RETURN

        END IF

        ! Adapt the rank-one caller storage to the LAPACK RHS convention.
        rhs(:,1) = b
        CALL SGESV(n, 1, a, n, ipiv, rhs, n, info)
        b = rhs(:,1)

    END SUBROUTINE solve_dense_system_sp

    !******************************************************************************
    !> @brief Solve a dense double-precision linear system with pivoted LU factorization.
    !> @details Check the square matrix and pivot storage against the vector length,
    !> then use a local one-column RHS for DGESV. Both arrays are overwritten;
    !> callers must check info before accepting a Newton correction.
    !>
    !> @param[in,out] a Square coefficient matrix on entry; overwritten by its LU factors.
    !> @param[in,out] b Right-hand side on entry; solution vector on successful exit.
    !> @param[out] ipiv Pivot indices returned by LU factorization.
    !> @param[out] info Zero on success; positive for a singular pivot, negative for invalid
    !>                  arguments/shapes.
    !******************************************************************************

    SUBROUTINE solve_dense_system_dp(a, b, ipiv, info)

        REAL(dp), CONTIGUOUS, INTENT(INOUT) :: a(:,:)
        REAL(dp), CONTIGUOUS, INTENT(INOUT) :: b(:)
        INTEGER, INTENT(OUT) :: ipiv(:)
        INTEGER, INTENT(OUT) :: info

        REAL(dp) :: rhs(SIZE(b),1)
        INTEGER :: n

        n = SIZE(b)

        IF ((SIZE(a,1) /= n) .OR. (SIZE(a,2) /= n) .OR. (SIZE(ipiv) < n)) THEN
            info = -1
            RETURN

        END IF

        ! Adapt the rank-one caller storage to the LAPACK RHS convention.
        rhs(:,1) = b
        CALL DGESV(n, 1, a, n, ipiv, rhs, n, info)
        b = rhs(:,1)

    END SUBROUTINE solve_dense_system_dp

END MODULE lapack_interfaces_2d
