PROGRAM test_topography_faces

  USE parameters_2d, ONLY : wp, slope_correction_flag
  USE geometry_2d, ONLY : B_vertex, B_face_x, B_face_y, B_cent
  USE geometry_2d, ONLY : comp_cells_x, comp_cells_y
  USE geometry_2d, ONLY : comp_interfaces_x, comp_interfaces_y
  USE geometry_2d, ONLY : dx, dy, dx2, dy2
   USE geometry_2d, ONLY : x_stag, y_stag, compute_cell_fissure_fraction
  USE geometry_2d, ONLY : derive_topography_from_vertices
  USE geometry_2d, ONLY : project_cell_field_to_vertices, refresh_topography_geometry
  USE geometry_2d, ONLY : B_prime_x_geom, B_prime_y_geom, B_second_xx_geom, &
       B_second_xy_geom, B_second_yy_geom, grav_coeff, grav_coeff_stag_x, &
       grav_coeff_stag_y, begin_geometry_transaction, rollback_geometry_transaction, &
       apply_local_bed_rate

  IMPLICIT NONE

  REAL(wp), ALLOCATABLE :: cell_field(:,:), vertex_field(:,:)
  REAL(wp) :: tolerance
   INTEGER :: coordinate_index

  comp_cells_x = 8
  comp_cells_y = 7
  comp_interfaces_x = comp_cells_x + 1
  comp_interfaces_y = comp_cells_y + 1
  dx = 0.75_wp
  dy = 1.25_wp
  dx2 = 0.5_wp * dx
  dy2 = 0.5_wp * dy

  tolerance = 512.0_wp * EPSILON(1.0_wp) * 20.0_wp

  ALLOCATE( B_vertex(comp_interfaces_x,comp_interfaces_y) )
  ALLOCATE( B_face_x(comp_interfaces_x,comp_cells_y) )
  ALLOCATE( B_face_y(comp_cells_x,comp_interfaces_y) )
  ALLOCATE( B_cent(comp_cells_x,comp_cells_y) )
  ALLOCATE( x_stag(comp_interfaces_x), y_stag(comp_interfaces_y) )
  ALLOCATE( cell_field(comp_cells_x,comp_cells_y) )
  ALLOCATE( vertex_field(comp_interfaces_x,comp_interfaces_y) )

  DO coordinate_index = 1, comp_interfaces_x
     x_stag(coordinate_index) = REAL(coordinate_index-1,wp) * dx
  END DO
  DO coordinate_index = 1, comp_interfaces_y
     y_stag(coordinate_index) = REAL(coordinate_index-1,wp) * dy
  END DO

  CALL check_fissure_intersections
  CALL check_analytic_bed(.FALSE.)
  CALL check_analytic_bed(.TRUE.)
  CALL check_one_cell_excavation
  CALL check_cell_to_vertex_projection
  CALL check_sparse_geometry
  WRITE(*,*) 'PASS: continuous shared Q1 topography verified'

CONTAINS

  SUBROUTINE check_sparse_geometry
    REAL(wp), ALLOCATABLE :: rate(:,:), projected(:,:)
    REAL(wp), ALLOCATABLE :: local_b(:,:), local_c(:,:),local_fx(:,:),local_fy(:,:)
    REAL(wp), ALLOCATABLE :: local_sx(:,:),local_sy(:,:),local_xx(:,:),local_yy(:,:),local_xy(:,:)
    REAL(wp), ALLOCATABLE :: local_g(:,:),local_gx(:,:),local_gy(:,:)
    INTEGER :: j,k,case_id,j0,k0
    LOGICAL :: accepted

    ALLOCATE(B_prime_x_geom(comp_cells_x,comp_cells_y),B_prime_y_geom(comp_cells_x,comp_cells_y))
    ALLOCATE(B_second_xx_geom(comp_cells_x,comp_cells_y),B_second_yy_geom(comp_cells_x,comp_cells_y))
    ALLOCATE(B_second_xy_geom(comp_cells_x,comp_cells_y),grav_coeff(comp_cells_x,comp_cells_y))
    ALLOCATE(grav_coeff_stag_x(comp_interfaces_x,comp_cells_y))
    ALLOCATE(grav_coeff_stag_y(comp_cells_x,comp_interfaces_y))
    ALLOCATE(rate(comp_cells_x,comp_cells_y),projected(comp_interfaces_x,comp_interfaces_y))
    slope_correction_flag=.TRUE.
    DO case_id=1,4
        SELECT CASE(case_id)
        CASE(1)
            j0=4; k0=4
        CASE(2)
            j0=1; k0=1
        CASE(3)
            j0=comp_cells_x; k0=comp_cells_y
        CASE DEFAULT
            j0=3; k0=comp_cells_y-2
        END SELECT
        DO k=1,comp_interfaces_y
            DO j=1,comp_interfaces_x
                B_vertex(j,k)=4.0_wp+0.017_wp*REAL(j*j,wp)+0.011_wp*REAL(k*k,wp)+ &
                    0.003_wp*REAL(j*k,wp)
            END DO
        END DO
        CALL refresh_topography_geometry()
        rate=0.0_wp
        rate(j0,k0)=0.13_wp
        CALL begin_geometry_transaction()
        CALL apply_local_bed_rate(rate,0.2_wp,j0,j0,k0,k0,accepted)
        IF (.NOT.accepted) ERROR STOP 'Sparse geometry candidate rejected'
        local_b=B_vertex; local_c=B_cent; local_fx=B_face_x; local_fy=B_face_y
        local_sx=B_prime_x_geom; local_sy=B_prime_y_geom
        local_xx=B_second_xx_geom; local_yy=B_second_yy_geom
        local_xy=B_second_xy_geom; local_g=grav_coeff
        local_gx=grav_coeff_stag_x; local_gy=grav_coeff_stag_y
        ! Rebuild from exactly the same vertices as a binary restart.
        ! Check before rollback to exclude rounding in the independent projection below.
        CALL refresh_topography_geometry()
        CALL assert_small('restart vertices',MAXVAL(ABS(B_vertex-local_b)),0.0_wp)
        CALL assert_small('restart centers',MAXVAL(ABS(B_cent-local_c)),0.0_wp)
        CALL assert_small('restart face x',MAXVAL(ABS(B_face_x-local_fx)),0.0_wp)
        CALL assert_small('restart face y',MAXVAL(ABS(B_face_y-local_fy)),0.0_wp)
        CALL assert_small('restart first x',MAXVAL(ABS(B_prime_x_geom-local_sx)),0.0_wp)
        CALL assert_small('restart first y',MAXVAL(ABS(B_prime_y_geom-local_sy)),0.0_wp)
        CALL assert_small('restart second xx',MAXVAL(ABS(B_second_xx_geom-local_xx)),0.0_wp)
        CALL assert_small('restart second yy',MAXVAL(ABS(B_second_yy_geom-local_yy)),0.0_wp)
        CALL assert_small('restart second xy',MAXVAL(ABS(B_second_xy_geom-local_xy)),0.0_wp)
        CALL assert_small('restart gravity',MAXVAL(ABS(grav_coeff-local_g)),0.0_wp)
        CALL assert_small('restart gravity x face',MAXVAL(ABS(grav_coeff_stag_x-local_gx)),0.0_wp)
        CALL assert_small('restart gravity y face',MAXVAL(ABS(grav_coeff_stag_y-local_gy)),0.0_wp)
        CALL rollback_geometry_transaction()
        CALL project_cell_field_to_vertices(rate,projected)
        B_vertex=B_vertex+0.2_wp*projected
        CALL refresh_topography_geometry()
        CALL assert_small('sparse vertices',MAXVAL(ABS(B_vertex-local_b)),tolerance)
        CALL assert_small('sparse centers',MAXVAL(ABS(B_cent-local_c)),tolerance)
        CALL assert_small('sparse face x',MAXVAL(ABS(B_face_x-local_fx)),tolerance)
        CALL assert_small('sparse face y',MAXVAL(ABS(B_face_y-local_fy)),tolerance)
        CALL assert_small('sparse first x',MAXVAL(ABS(B_prime_x_geom-local_sx)),tolerance)
        CALL assert_small('sparse first y',MAXVAL(ABS(B_prime_y_geom-local_sy)),tolerance)
        CALL assert_small('sparse second xx',MAXVAL(ABS(B_second_xx_geom-local_xx)),tolerance)
        CALL assert_small('sparse second yy',MAXVAL(ABS(B_second_yy_geom-local_yy)),tolerance)
        CALL assert_small('sparse second xy',MAXVAL(ABS(B_second_xy_geom-local_xy)),tolerance)
        CALL assert_small('sparse gravity',MAXVAL(ABS(grav_coeff-local_g)),tolerance)
        CALL assert_small('sparse gravity x face',MAXVAL(ABS(grav_coeff_stag_x-local_gx)),tolerance)
        CALL assert_small('sparse gravity y face',MAXVAL(ABS(grav_coeff_stag_y-local_gy)),tolerance)
    END DO
  END SUBROUTINE check_sparse_geometry

  SUBROUTINE check_analytic_bed(curved)

    LOGICAL, INTENT(IN) :: curved
    REAL(wp) :: x, y, expected, max_error
    INTEGER :: j, k

    DO k = 1, comp_interfaces_y
       y = REAL(k-1,wp) * dy
       DO j = 1, comp_interfaces_x
          x = REAL(j-1,wp) * dx
          B_vertex(j,k) = analytic_bed(x,y,curved)
       END DO
    END DO

    CALL derive_topography_from_vertices
    CALL check_q1_identities

    max_error = 0.0_wp
    DO k = 1, comp_cells_y
       y = (REAL(k,wp)-0.5_wp) * dy
       DO j = 1, comp_cells_x
          x = (REAL(j,wp)-0.5_wp) * dx
          expected = analytic_bed(x,y,curved)
          IF (curved) expected = expected + 0.25_wp *                         &
               (0.013_wp*dx**2 - 0.009_wp*dy**2)
          max_error = MAX(max_error,ABS(B_cent(j,k)-expected))
       END DO
    END DO

    CALL assert_small('analytic Q1 center values',max_error,tolerance)

  END SUBROUTINE check_analytic_bed

  SUBROUTINE check_fissure_intersections

    REAL(wp) :: cell_fraction(comp_cells_x,comp_cells_y)
    REAL(wp) :: expected(comp_cells_x,comp_cells_y)
    REAL(wp) :: area_error, expected_area

    CALL compute_cell_fissure_fraction(                                       &
       [0.75_wp,3.0_wp], [3.125_wp,3.125_wp], 1.25_wp, cell_fraction)
    expected = 0.0_wp
    expected(2:4,3) = 1.0_wp
    CALL assert_small('axis-aligned fissure cell coverage',                   &
       MAXVAL(ABS(cell_fraction-expected)),tolerance)
    expected_area = 2.25_wp * 1.25_wp
    area_error = ABS(SUM(cell_fraction)*dx*dy-expected_area)
    CALL assert_small('axis-aligned fissure area conservation',               &
       area_error,tolerance)

    CALL compute_cell_fissure_fraction(                                       &
       [1.5_wp,3.0_wp], [1.5_wp,3.0_wp], 0.5_wp, cell_fraction)
    expected_area = SQRT(4.5_wp) * 0.5_wp
    area_error = ABS(SUM(cell_fraction)*dx*dy-expected_area)
    CALL assert_small('diagonal fissure area conservation',                   &
       area_error,tolerance)

  END SUBROUTINE check_fissure_intersections

  PURE FUNCTION analytic_bed(x,y,curved) RESULT(value)

    REAL(wp), INTENT(IN) :: x, y
    LOGICAL, INTENT(IN) :: curved
    REAL(wp) :: value

    value = 2.0_wp + 0.17_wp*x - 0.11_wp*y
    IF (curved) value = value + 0.013_wp*x*x + 0.007_wp*x*y - 0.009_wp*y*y

  END FUNCTION analytic_bed

  SUBROUTINE check_one_cell_excavation

    REAL(wp) :: x, y
    INTEGER :: j, k

    DO k = 1, comp_interfaces_y
       y = REAL(k-1,wp) * dy
       DO j = 1, comp_interfaces_x
          x = REAL(j-1,wp) * dx
          B_vertex(j,k) = 8.0_wp + 0.08_wp*x - 0.04_wp*y
          IF ((j .GE. 4) .AND. (j .LE. 6) .AND.                              &
              (k .GE. 3) .AND. (k .LE. 5)) B_vertex(j,k) = B_vertex(j,k)     &
               - 3.0_wp
       END DO
    END DO

    CALL derive_topography_from_vertices
    CALL check_q1_identities

    IF (.NOT. (MINVAL(B_cent(4:5,3:4)) .LT. MINVAL(B_cent(1:2,1:2)))) THEN
       WRITE(*,*) 'FAIL: Q1 excavation was not represented'
       ERROR STOP 1
    END IF

  END SUBROUTINE check_one_cell_excavation

  SUBROUTINE check_cell_to_vertex_projection

    REAL(wp) :: projection_error
    INTEGER :: j, k

    DO k = 1, comp_cells_y
       DO j = 1, comp_cells_x
          cell_field(j,k) = 0.2_wp + 0.03_wp*REAL(j,wp)                       &
               + 0.05_wp*REAL(k,wp) + 0.01_wp*REAL(j*k,wp)
       END DO
    END DO

    CALL project_cell_field_to_vertices(cell_field,vertex_field)
    B_vertex = vertex_field
    CALL derive_topography_from_vertices

    projection_error = ABS(SUM(B_cent)-SUM(cell_field))
    CALL assert_small('mass-lumped cell-to-node integral',projection_error,   &
         tolerance*REAL(comp_cells_x*comp_cells_y,wp))

    CALL assert_small('cell-to-node southwest boundary',                     &
         ABS(vertex_field(1,1)-cell_field(1,1)),tolerance)
    CALL assert_small('cell-to-node interior average',                        &
         ABS(vertex_field(3,3)-0.25_wp*SUM(cell_field(2:3,2:3))),tolerance)

    ! A compact wet/inactive pattern checks that zero-proposal cells remain in
    ! the geometric stencil rather than being removed by wet-only weighting.
    cell_field = 0.0_wp
    cell_field(4,4) = 3.0_wp
    cell_field(5,4) = -1.0_wp
    cell_field(4,5) = 2.0_wp

    CALL project_cell_field_to_vertices(cell_field,vertex_field)
    B_vertex = vertex_field
    CALL derive_topography_from_vertices

    projection_error = ABS(SUM(B_cent)-SUM(cell_field))
    CALL assert_small('wet/dry mass-lumped integral',projection_error,       &
         tolerance*REAL(comp_cells_x*comp_cells_y,wp))
    CALL assert_small('inactive cells retained in vertex stencil',           &
         ABS(vertex_field(4,4)-0.75_wp),tolerance)
    CALL assert_small('all-inactive vertex proposal',ABS(vertex_field(1,1)), &
         tolerance)

    ! A deterministic rough field exercises cancellations between positive
    ! and negative proposals while retaining a nonzero local mismatch.
    DO k = 1, comp_cells_y
       DO j = 1, comp_cells_x
          cell_field(j,k) = REAL(MOD(37*j+101*k+17*j*k,211),wp)              &
               / 211.0_wp - 0.5_wp
       END DO
    END DO

    CALL project_cell_field_to_vertices(cell_field,vertex_field)
    B_vertex = vertex_field
    CALL derive_topography_from_vertices

    projection_error = ABS(SUM(B_cent-cell_field))
    CALL assert_small('rough-field signed mismatch integral',projection_error,&
         tolerance*REAL(comp_cells_x*comp_cells_y,wp))
    IF (MAXVAL(ABS(B_cent-cell_field)) .LE. 1.0e-3_wp) THEN
       WRITE(*,*) 'FAIL: rough-field local mismatch was not resolved'
       ERROR STOP 1
    END IF

  END SUBROUTINE check_cell_to_vertex_projection

  SUBROUTINE check_q1_identities

    REAL(wp) :: center_error, face_error

    face_error = MAX(                                                          &
         MAXVAL(ABS(B_face_x-0.5_wp*(B_vertex(:,1:comp_cells_y)              &
              + B_vertex(:,2:comp_interfaces_y)))),                           &
         MAXVAL(ABS(B_face_y-0.5_wp*(B_vertex(1:comp_cells_x,:)              &
              + B_vertex(2:comp_interfaces_x,:)))) )

    center_error = MAX(                                                        &
         MAXVAL(ABS(B_cent-0.5_wp*(B_face_x(1:comp_cells_x,:)                &
              + B_face_x(2:comp_interfaces_x,:)))),                           &
         MAXVAL(ABS(B_cent-0.5_wp*(B_face_y(:,1:comp_cells_y)                &
              + B_face_y(:,2:comp_interfaces_y)))) )

    CALL assert_small('Q1 shared-face identities',face_error,tolerance)
    CALL assert_small('Q1 center/face identities',center_error,tolerance)

  END SUBROUTINE check_q1_identities

  SUBROUTINE assert_small(label,value,limit_value)

    CHARACTER(LEN=*), INTENT(IN) :: label
    REAL(wp), INTENT(IN) :: value, limit_value

    IF (value .GT. limit_value) THEN
       WRITE(*,*) 'FAIL: ',TRIM(label),value,limit_value
       ERROR STOP 1
    END IF

  END SUBROUTINE assert_small

END PROGRAM test_topography_faces
