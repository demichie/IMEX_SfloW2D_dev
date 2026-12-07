!> @file composition_mesh.f90
!> @brief Packed gas-composition simplex and barycentric interpolation.
!> @details Represents zero, one or two additional gas-phase mass fractions with
!> an implicit residual ambient fraction. The point, segment or triangular
!> lattice has a common vertex and cell ordering for offline generation
!> and REAL/COMPLEX runtime interpolation.

!> @brief Packed regular gas-composition simplex and its shared interpolation stencil.
!> @details Represents zero, one or two additional gas-phase mass fractions with
!> an implicit residual ambient fraction. The point, segment or triangular
!> lattice has a common vertex and cell ordering for offline generation
!> and REAL/COMPLEX runtime interpolation.
MODULE composition_mesh
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: simplex_vertex_count,simplex_cell_count,simplex_vertex,simplex_cell,simplex_stencil

    !> @brief Select real or complex barycentric coordinates on the same simplex cells.
    INTERFACE simplex_stencil
        MODULE PROCEDURE simplex_stencil_real,simplex_stencil_complex
    END INTERFACE simplex_stencil

CONTAINS

    !> @brief Number of packed vertices for zero, one or two additional gases.
    !> @details Validate the number of subdivisions (at most 32766) and gas dimensions.
    !> Return 1 for the zero-dimensional mesh, N+1 for one additional gas, or
    !> (N+1)*(N+2)/2 for two additional gases.
    !> @param[in] ng Number of additional gases (0--2).
    !> @param[in] subdivisions Number of intervals along each simplex edge (zero for ng=0).
    !> @return Number of vertices, or zero for an invalid configuration.
    PURE INTEGER FUNCTION simplex_vertex_count(ng,subdivisions) RESULT(nv)

        !> Number of additional gases (0--2).
        INTEGER, INTENT(IN) :: ng

        !> Number of intervals along each simplex edge (zero for ng=0).
        INTEGER, INTENT(IN) :: subdivisions

        nv=0
        IF (subdivisions<0 .OR. subdivisions>32766) RETURN
        SELECT CASE (ng)
        CASE (0)
            IF (subdivisions==0) nv=1
        CASE (1)
            IF (subdivisions>0) nv=subdivisions+1
        CASE (2)
            IF (subdivisions>0) nv=(subdivisions+1)*(subdivisions+2)/2
        END SELECT
    END FUNCTION simplex_vertex_count

    !> @brief Number of cells in the packed composition mesh.
    !> @details Reject configurations with no valid vertices. Count one point,
    !> N segments or N**2 triangles according to the simplex dimension.
    !> @param[in] ng Number of additional gases.
    !> @param[in] subdivisions Number of edge intervals.
    !> @return Number of cells (one point, segments or triangles); zero if invalid.
    PURE INTEGER FUNCTION simplex_cell_count(ng,subdivisions) RESULT(ncell)

        !> Number of additional gases.
        INTEGER, INTENT(IN) :: ng

        !> Number of edge intervals.
        INTEGER, INTENT(IN) :: subdivisions

        ncell=0
        IF (simplex_vertex_count(ng,subdivisions)==0) RETURN
        ncell=MAX(1,subdivisions)**ng
    END FUNCTION simplex_cell_count

    !> @brief Packed index of one lattice vertex; first additional coordinate varies by row.
    !> @details Pack a two-dimensional lattice row of decreasing length into a one-based
    !> index; in one dimension use the first coordinate alone. Caller supplies
    !> valid lattice coordinates.
    !> @param[in] ng Number of additional gases.
    !> @param[in] subdivisions Number of edge intervals.
    !> @param[in] a Integer first additional coordinate.
    !> @param[in] b Integer second additional coordinate (zero if ng<2).
    !> @return One-based vertex index.
    PURE INTEGER FUNCTION vertex_index(ng,subdivisions,a,b) RESULT(index)

        !> Number of additional gases.
        INTEGER, INTENT(IN) :: ng

        !> Number of edge intervals.
        INTEGER, INTENT(IN) :: subdivisions

        !> Integer first additional coordinate.
        INTEGER, INTENT(IN) :: a

        !> Integer second additional coordinate (zero if ng<2).
        INTEGER, INTENT(IN) :: b

        IF (ng==2) THEN
            index=1+a*(subdivisions+1)-a*(a-1)/2+b
        ELSE
            index=1+a
        END IF
    END FUNCTION vertex_index

    !> @brief Decode the packed vertex into its gas-phase additional mass fractions.
    !> @details Reject an out-of-range packed vertex. Recover the row and within-row
    !> integer coordinates by subtracting successive triangular row lengths,
    !> then divide by the subdivision count. The zero-gas vertex is the origin.
    !> @param[in] ng Number of additional gases.
    !> @param[in] subdivisions Number of edge intervals.
    !> @param[in] index One-based packed vertex index.
    !> @param[out] y Additional mass fractions; absent entries are exactly zero.
    PURE SUBROUTINE simplex_vertex(ng,subdivisions,index,y)

        !> Number of additional gases.
        INTEGER, INTENT(IN) :: ng

        !> Number of edge intervals.
        INTEGER, INTENT(IN) :: subdivisions

        !> One-based packed vertex index.
        INTEGER, INTENT(IN) :: index

        !> Additional mass fractions; absent entries are exactly zero.
        REAL(wp), INTENT(OUT) :: y(2)
        INTEGER :: a,b

        IF (index<1 .OR. index>simplex_vertex_count(ng,subdivisions)) ERROR STOP 'invalid simplex vertex'
        y=0.0_wp
        IF (ng==0) RETURN
        a=index-1
        b=0

        IF (ng==2) THEN
            a=0
            b=index-1

            ! Decode the packed vertex by walking the decreasing row lengths.
            DO WHILE (b>subdivisions-a)
                b=b-(subdivisions-a+1)
                a=a+1
            END DO
        END IF

        y=REAL([a,b],wp)/REAL(subdivisions,wp)
    END SUBROUTINE simplex_vertex

    !> @brief Vertex indices of a lower or upper lattice cell.
    !> @details Use the segment endpoints or the three oriented triangular vertices.
    !> For a lower triangle use (a,b), (a+1,b), (a,b+1); for the upper triangle
    !> use (a+1,b+1), (a,b+1), (a+1,b). Unused slots contain vertex one.
    !> @param[in] ng Number of additional gases.
    !> @param[in] subdivisions Number of edge intervals.
    !> @param[in] a Lower integer first coordinate.
    !> @param[in] b Lower integer second coordinate.
    !> @param[in] upper Select the upper triangle (only for ng=2).
    !> @param[out] vertices Packed indices; only the first ng+1 entries are active.
    PURE SUBROUTINE cell_vertices(ng,subdivisions,a,b,upper,vertices)

        !> Number of additional gases.
        INTEGER, INTENT(IN) :: ng

        !> Number of edge intervals.
        INTEGER, INTENT(IN) :: subdivisions

        !> Lower integer first coordinate.
        INTEGER, INTENT(IN) :: a

        !> Lower integer second coordinate.
        INTEGER, INTENT(IN) :: b

        !> Select the upper triangle (only for ng=2).
        LOGICAL, INTENT(IN) :: upper

        !> Packed indices; only the first ng+1 entries are active.
        INTEGER, INTENT(OUT) :: vertices(3)

        vertices=1
        SELECT CASE (ng)
        CASE (1)
            vertices(:2)=[a+1,a+2]
        CASE (2)
            IF (upper) THEN
                vertices=[vertex_index(ng,subdivisions,a+1,b+1),vertex_index(ng,subdivisions,a,b+1),                   &
                    vertex_index(ng,subdivisions,a+1,b)]
            ELSE
                vertices=[vertex_index(ng,subdivisions,a,b),vertex_index(ng,subdivisions,a+1,b),                       &
                    vertex_index(ng,subdivisions,a,b+1)]
            END IF
        END SELECT
    END SUBROUTINE cell_vertices

    !> @brief Enumerate cells exactly once, sharing the runtime's vertex ordering.
    !> @details Validate the cell index. For a triangular mesh subtract row cell counts
    !> 2*(N-a)-1, then recover the within-row coordinate and orientation from
    !> integer division and parity. Delegate the vertex order to cell_vertices.
    !> @param[in] ng Number of additional gases.
    !> @param[in] subdivisions Number of edge intervals.
    !> @param[in] index One-based cell index.
    !> @param[out] vertices Packed vertex indices (first ng+1 active).
    PURE SUBROUTINE simplex_cell(ng,subdivisions,index,vertices)

        !> Number of additional gases.
        INTEGER, INTENT(IN) :: ng

        !> Number of edge intervals.
        INTEGER, INTENT(IN) :: subdivisions

        !> One-based cell index.
        INTEGER, INTENT(IN) :: index

        !> Packed vertex indices (first ng+1 active).
        INTEGER, INTENT(OUT) :: vertices(3)
        INTEGER :: a,b,k
        LOGICAL :: upper

        IF (index<1 .OR. index>simplex_cell_count(ng,subdivisions)) ERROR STOP 'invalid simplex cell'
        a=MAX(0,index-1)
        b=0
        upper=.FALSE.

        IF (ng==2) THEN
            a=0
            k=index-1

            ! Each triangular strip contains alternating lower and upper cells.
            DO WHILE (k>=2*(subdivisions-a)-1)
                k=k-(2*(subdivisions-a)-1)
                a=a+1
            END DO

            b=k/2
            upper=MOD(k,2)==1
        END IF

        CALL cell_vertices(ng,subdivisions,a,b,upper,vertices)
    END SUBROUTINE simplex_cell

    !> @brief Locate a composition cell and return its barycentric weights.
    !> @details Inputs are gas-phase additional mass fractions, not bulk fractions.
    !>          Choose a one-sided cell on knots; tolerate only closure roundoff, not extrapolation.
    !> @param[in] subdivisions Number of edge intervals (zero for pure air).
    !> @param[in] y Additional gas mass fractions (length 0--2).
    !> @param[out] vertices Packed indices; first SIZE(y)+1 are active.
    !> @param[out] weight Barycentric weights, with inactive entries zero.
    !> @param[out] accepted True for a valid finite composition and mesh.
    PURE SUBROUTINE simplex_stencil_real(subdivisions,y,vertices,weight,accepted)

        !> Number of edge intervals (zero for pure air).
        INTEGER, INTENT(IN) :: subdivisions

        !> Additional gas mass fractions (length 0--2).
        REAL(wp), INTENT(IN) :: y(:)

        !> Packed indices; first SIZE(y)+1 are active.
        INTEGER, INTENT(OUT) :: vertices(3)

        !> Barycentric weights, with inactive entries zero.
        REAL(wp), INTENT(OUT) :: weight(3)

        !> True for a valid finite composition and mesh.
        LOGICAL, INTENT(OUT) :: accepted
        INTEGER :: ng,a,b
        REAL(wp) :: u,v
        LOGICAL :: upper

        INCLUDE 'composition_stencil.inc'
    END SUBROUTINE simplex_stencil_real

    !> @brief Select the real composition cell and retain complex barycentric perturbations.
    !> @details Reject nonfinite imaginary coordinates, then select the simplex cell
    !> from the real gas-phase fractions and evaluate its shared barycentric
    !> weights in complex arithmetic. Knots use the selected one-sided cell.
    !> @param[in] subdivisions Number of edge intervals (zero for pure air).
    !> @param[in] y Additional gas mass fractions (length 0--2), with imaginary perturbations.
    !> @param[out] vertices Packed indices; first SIZE(y)+1 are active.
    !> @param[out] weight Complex barycentric weights, with inactive entries zero.
    !> @param[out] accepted True for a finite perturbation of a valid real composition.
    PURE SUBROUTINE simplex_stencil_complex(subdivisions,y,vertices,weight,accepted)

        !> Number of edge intervals (zero for pure air).
        INTEGER, INTENT(IN) :: subdivisions

        !> Additional gas mass fractions (length 0--2), with imaginary perturbations.
        COMPLEX(wp), INTENT(IN) :: y(:)

        !> Packed indices; first SIZE(y)+1 are active.
        INTEGER, INTENT(OUT) :: vertices(3)

        !> Complex barycentric weights, with inactive entries zero.
        COMPLEX(wp), INTENT(OUT) :: weight(3)

        !> True for a finite perturbation of a valid real composition.
        LOGICAL, INTENT(OUT) :: accepted
        INTEGER :: ng,a,b
        COMPLEX(wp) :: u,v
        LOGICAL :: upper

        IF (ANY(.NOT.ieee_is_finite(AIMAG(y)))) THEN
            vertices=1
            weight=0.0_wp
            accepted=.FALSE.
            RETURN
        END IF

        INCLUDE 'composition_stencil.inc'
    END SUBROUTINE simplex_stencil_complex

END MODULE composition_mesh
