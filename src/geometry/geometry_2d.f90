!> @file geometry_2d.f90
!> @brief Cartesian mesh, source footprint geometry and authoritative nodal terrain.
!> @details Constructs the shared Q1 terrain, derivative and slope-metric caches,
!> source coverage and boundary geometry; also provides raster and slope helpers.

!*********************************************************************
!> @brief Cartesian mesh, source footprint geometry and authoritative nodal terrain.
!> @details Owns Cartesian coordinates, source geometry and the authoritative nodal bed
!> B_vertex. Shared Q1 face and centre elevations enter HP-PCCU; filtered
!> derivatives enter geometric and rheological corrections. Bed updates refresh
!> only dependent geometry where possible. Source footprints are computed during
!> setup independently of the evolving material inventories.
!*********************************************************************

MODULE geometry_2d

    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE parameters_2d, ONLY : wp , sp, xinf
    USE parameters_2d, ONLY : verbose_level

    IMPLICIT NONE

    PRIVATE :: reconstruct_short_1d_line
    PRIVATE :: copy_derivative_halo_x, copy_derivative_halo_y

    PUBLIC :: begin_geometry_transaction, commit_geometry_transaction
    PUBLIC :: rollback_geometry_transaction
    PUBLIC :: project_cell_field_to_vertices,assign_topography_vertices,apply_local_bed_rate

    ! Geometry-only snapshots retain the exact nodal and derived fields.
    ! Production Lie sources share frozen geometry; a failed step terminates.
    LOGICAL, PRIVATE :: geometry_transaction_active=.FALSE.
    LOGICAL, PRIVATE :: geometry_transaction_sparse=.FALSE.,geometry_sparse_patch_saved=.FALSE.
    INTEGER, PRIVATE :: patch_j0,patch_j1,patch_k0,patch_k1
    INTEGER, PRIVATE :: patch_cj0,patch_cj1,patch_ck0,patch_ck1
    INTEGER, PRIVATE :: patch_dj0,patch_dj1,patch_dk0,patch_dk1
    REAL(wp), ALLOCATABLE, PRIVATE :: lie_bed_before(:,:)
    REAL(wp), ALLOCATABLE, PRIVATE :: lie_cent_before(:,:),lie_face_x_before(:,:),lie_face_y_before(:,:)
    REAL(wp), ALLOCATABLE, PRIVATE :: lie_slope_x_before(:,:),lie_slope_y_before(:,:)
    REAL(wp), ALLOCATABLE, PRIVATE :: lie_curvature_xx_before(:,:),lie_curvature_yy_before(:,:)
    REAL(wp), ALLOCATABLE, PRIVATE :: lie_curvature_xy_before(:,:)
    REAL(wp), ALLOCATABLE, PRIVATE :: lie_gravity_before(:,:),lie_gravity_x_before(:,:),lie_gravity_y_before(:,:)

    !> Location of the centers (x) of the control volume of the domain
    REAL(wp), ALLOCATABLE :: x_comp(:)

    !> Location of the boundaries (x) of the control volumes of the domain
    REAL(wp), ALLOCATABLE :: x_stag(:)

    !> Location of the centers (y) of the control volume of the domain
    REAL(wp), ALLOCATABLE :: y_comp(:)

    !> Location of the boundaries (y) of the control volumes of the domain
    REAL(wp), ALLOCATABLE :: y_stag(:)

    !> Authoritative continuous topography at Cartesian grid vertices.
    REAL(wp), ALLOCATABLE :: B_vertex(:,:)

    !> Cell proposals and their mass-lumped projection for the current bed update.

    !> Unique Q1 bed elevation at x-normal and y-normal Cartesian faces.
    REAL(wp), ALLOCATABLE :: B_face_x(:,:)
    REAL(wp), ALLOCATABLE :: B_face_y(:,:)

    !> Topography at cell centers, derived from B_vertex.
    REAL(wp), ALLOCATABLE :: B_cent(:,:)

    INTEGER, ALLOCATABLE :: B_zone(:,:)


    ! TERMS FOR SLOPE AND AND CURVATURE CORRECTIONS

    !> Topography slope (x direction) at the centers of the control volumes
    REAL(wp), ALLOCATABLE :: B_prime_x_geom(:,:)

    !> Topography 2nd x-derivative at the centers of the control volumes
    REAL(wp), ALLOCATABLE :: B_second_xx_geom(:,:)

    !> Topography slope (y direction) at the centers of the control volumes
    REAL(wp), ALLOCATABLE :: B_prime_y_geom(:,:)

    !> Topography 2nd y-derivative at the centers of the control volumes
    REAL(wp), ALLOCATABLE :: B_second_yy_geom(:,:)

    !> Topography 2nd xy-derivative at the centers of the control volumes
    REAL(wp), ALLOCATABLE :: B_second_xy_geom(:,:)


    !> Solution in ascii grid format (ESRI)
    REAL(wp), ALLOCATABLE :: grid_output(:,:)

    !> Integer solution in ascii grid format (ESRI)
    INTEGER, ALLOCATABLE :: grid_output_int(:,:)

    !> gravity coefficient (accounting for slope) at cell centers
    REAL(wp), ALLOCATABLE :: grav_coeff(:,:)

    !> modified gravity at cell x-faces
    REAL(wp), ALLOCATABLE :: grav_coeff_stag_x(:,:)

    !> modified gravity at cell y-faces
    REAL(wp), ALLOCATABLE :: grav_coeff_stag_y(:,:)

    !> deposit for the different classes

    !> total deposit
    !> Accumulated immobile lava deposit [m], distinct from granular classes.

    !> erosion for the different classes

    !> total erosion

    !> erosdible substrate for the different classes

    REAL(wp), ALLOCATABLE :: topography_profile(:,:,:)

    REAL(wp) :: nodata_topo

    INTEGER, ALLOCATABLE :: source_cell(:,:)
    LOGICAL, ALLOCATABLE :: sourceE(:,:)
    LOGICAL, ALLOCATABLE :: sourceW(:,:)
    LOGICAL, ALLOCATABLE :: sourceS(:,:)
    LOGICAL, ALLOCATABLE :: sourceN(:,:)


    REAL(wp), ALLOCATABLE :: sourceE_vect_x(:,:)
    REAL(wp), ALLOCATABLE :: sourceE_vect_y(:,:)

    REAL(wp), ALLOCATABLE :: sourceW_vect_x(:,:)
    REAL(wp), ALLOCATABLE :: sourceW_vect_y(:,:)

    REAL(wp), ALLOCATABLE :: sourceS_vect_x(:,:)
    REAL(wp), ALLOCATABLE :: sourceS_vect_y(:,:)

    REAL(wp), ALLOCATABLE :: sourceN_vect_x(:,:)
    REAL(wp), ALLOCATABLE :: sourceN_vect_y(:,:)

    REAL(wp), ALLOCATABLE :: cell_source_fractions(:,:)

    ! Exact area of the bottom radial source over its sampled cell coverage;
    ! the injection is scaled by it so that VEL_SOURCE acts on the exact area.
    REAL(wp) :: bottom_source_area_ratio = 1.0_wp

    ! Cell-coverage fractions kept separate for each fissure.
    REAL(wp), ALLOCATABLE :: cell_fissure_fractions(:,:,:)

    !> Per-cell effective source-arc length used by the conservative lateral
    !> radial-source volume injection. Zero outside active source-boundary cells.
    REAL(wp), ALLOCATABLE :: cell_arc_perim(:,:)

    !> Outward unit normal associated with the active source arc in each cell.
    REAL(wp), ALLOCATABLE :: cell_arc_n_x(:,:)
    REAL(wp), ALLOCATABLE :: cell_arc_n_y(:,:)

    REAL(wp) :: pi_g

    INTEGER :: n_topography_profile_x, n_topography_profile_y

    !> Control volumes size
    REAL(wp) :: dx

    !> Left of the physical domain
    REAL(wp) :: x0

    !> Control volumes size
    REAL(wp) :: dy

    !> Bottom of the physical domain
    REAL(wp) :: y0

    !> Half x Control volumes size
    REAL(wp) :: dx2

    !> Half y Control volumes size
    REAL(wp) :: dy2

    REAL(wp) :: one_by_dx
    REAL(wp) :: one_by_dy

    !> Number of control volumes x in the comp. domain
    INTEGER :: comp_cells_x

    !> Number of interfaces (comp_cells_x+1)
    INTEGER :: comp_interfaces_x

    !> Number of control volumes y in the comp. domain
    INTEGER :: comp_cells_y

    !> Number of interfaces (comp_cells_y+1)
    INTEGER :: comp_interfaces_y
    REAL(wp) :: cell_size
    INTEGER :: comp_cells_xy

CONTAINS

    !> @brief Test whether the shared source-cell geometry overrides this layer's boundary.
    !> @details Lateral injection belongs to one configured layer; radial wall semantics are unchanged.
    !> @param[in] j Cell x index.
    !> @param[in] k Cell y index.
    !> @param[in] layer Layer whose boundary is evaluated.
    !> @return True when the cell has the source-boundary treatment in this layer.
    PURE LOGICAL FUNCTION is_source_boundary_cell(j,k,layer) RESULT(is_source)
        USE parameters_2d, ONLY : lateral_source_flag,source_layer

        !> Cell x index.
        INTEGER, INTENT(IN) :: j

        !> Cell y index.
        INTEGER, INTENT(IN) :: k

        !> Layer whose boundary is evaluated.
        INTEGER, INTENT(IN) :: layer

        is_source=source_cell(j,k)==2
        IF (lateral_source_flag) is_source=is_source .AND. layer==source_layer
    END FUNCTION is_source_boundary_cell

    !******************************************************************************
    !> \brief Allocate grid geometry and interpolate the input DEM to the authoritative nodal bed.
    !> @details Construct uniform cell-centre and staggered coordinates from the configured
    !> domain, interpolate the DEM at shared vertices and derive Q1 elevations and
    !> filtered slope metrics. Initialize source geometry and coverage where enabled.
    !> Release the input DEM after interpolation; subsequent updates use B_vertex.
    !
    !> This subroutine initialize the grids for the finite volume solver.
    !> \date 16/08/2011
    !>
    !> \note Reads the configured domain and input topography_profile. Writes grid/bed/source
    !>       geometry, refreshes derived elevations and frees the input DEM after interpolation.
    !******************************************************************************

    SUBROUTINE init_grid

    USE parameters_2d, ONLY: radial_source_flag, lateral_source_flag
    USE parameters_2d, ONLY: eps_sing , eps_sing4
    USE parameters_2d, ONLY : bottom_radial_source_flag
    USE parameters_2d, ONLY : bottom_fissural_source_flag, n_fissures
    USE parameters_2d, ONLY : x_source , y_source , r_source , r2_source ,                                             &
            angle_source
    USE parameters_2d, ONLY : x_fissures_end_points, y_fissures_end_points,                                            &
                width_fissures
    USE parameters_2d, ONLY : sea_mass_removal_flag
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_l1

    IMPLICIT none

        INTEGER j,k      !> loop counter

        comp_interfaces_x = comp_cells_x+1
        comp_interfaces_y = comp_cells_y+1

        ALLOCATE( x_comp(comp_cells_x) )
        ALLOCATE( x_stag(comp_interfaces_x) )
        ALLOCATE( y_comp(comp_cells_y) )
        ALLOCATE( y_stag(comp_interfaces_y) )

        ALLOCATE( source_cell(comp_cells_x,comp_cells_y) )

        ! cell where are equations are solved
        source_cell(1:comp_cells_x,1:comp_cells_y) = 0


        ALLOCATE( sourceE(comp_cells_x,comp_cells_y) )
        ALLOCATE( sourceW(comp_cells_x,comp_cells_y) )
        ALLOCATE( sourceN(comp_cells_x,comp_cells_y) )
        ALLOCATE( sourceS(comp_cells_x,comp_cells_y) )


        ! These vectors are consumed only by radial/lateral inlet boundaries.
        IF (radial_source_flag .OR. lateral_source_flag) THEN
            ALLOCATE( sourceE_vect_x(comp_cells_x,comp_cells_y) )
            ALLOCATE( sourceE_vect_y(comp_cells_x,comp_cells_y) )
            ALLOCATE( sourceW_vect_x(comp_cells_x,comp_cells_y) )
            ALLOCATE( sourceW_vect_y(comp_cells_x,comp_cells_y) )
            ALLOCATE( sourceS_vect_x(comp_cells_x,comp_cells_y) )
            ALLOCATE( sourceS_vect_y(comp_cells_x,comp_cells_y) )
            ALLOCATE( sourceN_vect_x(comp_cells_x,comp_cells_y) )
            ALLOCATE( sourceN_vect_y(comp_cells_x,comp_cells_y) )

        END IF

        ALLOCATE( B_vertex(comp_interfaces_x,comp_interfaces_y) )
        ALLOCATE( B_face_x(comp_interfaces_x,comp_cells_y) )
        ALLOCATE( B_face_y(comp_cells_x,comp_interfaces_y) )
        ALLOCATE( B_cent(comp_cells_x,comp_cells_y) )

        ALLOCATE( B_prime_x_geom(comp_cells_x,comp_cells_y) )
        ALLOCATE( B_prime_y_geom(comp_cells_x,comp_cells_y) )

        ALLOCATE( B_second_xx_geom(comp_cells_x,comp_cells_y) )
        ALLOCATE( B_second_yy_geom(comp_cells_x,comp_cells_y) )
        ALLOCATE( B_second_xy_geom(comp_cells_x,comp_cells_y) )


        ALLOCATE( grid_output(comp_cells_x,comp_cells_y) )
        ALLOCATE( grid_output_int(comp_cells_x,comp_cells_y) )

        ALLOCATE( grav_coeff(comp_cells_x,comp_cells_y) )

        ALLOCATE( grav_coeff_stag_x(comp_interfaces_x,comp_cells_y) )
        ALLOCATE( grav_coeff_stag_y(comp_cells_x,comp_interfaces_y) )

        ALLOCATE( cell_source_fractions(comp_cells_x,comp_cells_y) )
        ALLOCATE( cell_fissure_fractions(comp_cells_x,comp_cells_y,n_fissures) )
        cell_source_fractions = 0.0_wp
        cell_fissure_fractions = 0.0_wp

        ALLOCATE( cell_arc_perim(comp_cells_x,comp_cells_y) )
        ALLOCATE( cell_arc_n_x(comp_cells_x,comp_cells_y) )
        ALLOCATE( cell_arc_n_y(comp_cells_x,comp_cells_y) )
        cell_arc_perim(:,:) = 0.0_wp
        cell_arc_n_x(:,:)   = 0.0_wp
        cell_arc_n_y(:,:)   = 0.0_wp

        IF ( comp_cells_x .GT. 1 ) THEN

            dx = cell_size

        ELSE

            dx = 1.0_wp

        END IF

        IF ( comp_cells_y .GT. 1 ) THEN

            dy = cell_size

        ELSE

            dy = 1.0_wp

        END IF


        dx2 = dx / 2.0_wp
        dy2 = dy / 2.0_wp

        one_by_dx = 1.0_wp / dx
        one_by_dy = 1.0_wp / dy


        IF ( wp .EQ. sp ) THEN

            eps_sing=MIN(MIN( dx ** 4.0_wp,dy ** 4.0_wp ),1.0E-6_wp)

        ELSE

            eps_sing=MIN(MIN( dx ** 4.0_wp,dy ** 4.0_wp ),1.0E-10_wp)

        END IF

        eps_sing4 = eps_sing**4

        IF ( verbose_level .GE. 1 ) WRITE(*,*) 'eps_sing = ',eps_sing

        DO j=1,comp_interfaces_x

            x_stag(j) = x0 + (j-1) * dx

        END DO

        DO k=1,comp_interfaces_y

            y_stag(k) = y0 + (k-1) * dy

        END DO

        DO j=1,comp_cells_x

            x_comp(j) = 0.5_wp * ( x_stag(j) + x_stag(j+1) )

        END DO

        DO k=1,comp_cells_y

            y_comp(k) = 0.5_wp * ( y_stag(k) + y_stag(k+1) )

        END DO

topography_profile(3,:,:) = MAX(0.0_wp,topography_profile(3,:,:))

        ! Sample the input topography directly at computational vertices. All
        ! center and face elevations are derived from this continuous Q1 field.
        DO k=1,comp_interfaces_y

            DO j=1,comp_interfaces_x

                CALL interp_2d_scalar(topography_profile(1,:,:) , topography_profile(2,:,:),                           &
                    topography_profile(3,:,:) , x_stag(j), y_stag(k) , B_vertex(j,k))

            END DO

        ENDDO

        CALL refresh_topography_geometry

        ALLOCATE(  B_zone(comp_cells_x,comp_cells_y) )

        B_zone = 0

        IF ( mass_exchange_l1%vaporization%liquid_vaporization_flag .OR. sea_mass_removal_flag ) CALL topography_zones

        pi_g = 4.0_wp * ATAN(1.0_wp)

        IF ( bottom_radial_source_flag ) THEN

            CALL compute_cell_fract(x_source,y_source,r_source,r2_source, angle_source,cell_source_fractions)

            ! The sub-cell sampling misses the ellipse area by up to a few parts in
            ! 1e5. Inject over the exact area pi*R_SOURCE*R2_SOURCE instead.
            IF ( SUM( cell_source_fractions ) .GT. 0.0_wp )                                                            &
                bottom_source_area_ratio = pi_g * r_source * r2_source /                                               &
                ( dx * dy * SUM( cell_source_fractions ) )

        END IF

        IF ( bottom_fissural_source_flag ) THEN

            DO j = 1, n_fissures
                CALL compute_cell_fissure_fraction(x_fissures_end_points(:,j), y_fissures_end_points(:,j),             &
                    width_fissures(j), cell_fissure_fractions(:,:,j))
                cell_source_fractions = MAX(cell_source_fractions,                                                     &
                    cell_fissure_fractions(:,:,j))

            END DO

        END IF

        ! The input DEM is used only above. Subsequent geometry refreshes and
        ! restarts use the authoritative nodal bed B_vertex.
        DEALLOCATE(topography_profile)

    END SUBROUTINE init_grid

    !-----------------------------------------------------------------------------
    !> \brief Bilinearly interpolate a scalar on a grid supplied as coordinate matrices.
    !> @details Locate the containing interval in each uniformly spaced coordinate direction,
    !> then use the tensor product of the linear weights. A singleton axis reduces
    !> the interpolation to the other direction. The caller must provide valid
    !> coordinates and at least two points along an interpolated axis.
    !>
    !> Scalar interpolation (2D)
    !
    !> This subroutine interpolate the values of the  array f1, defined on the
    !> grid points (x1,y1), at the point (x2,y2). The value are saved in f2
    !> \date OCTOBER 2016
    !>
    !> \param[in] x1 X coordinates of the original interpolation grid.
    !> \param[in] y1 Y coordinates of the original interpolation grid.
    !> \param[in] f1 Scalar values on the original grid.
    !> \param[in] x2 X coordinate of the requested interpolation point [m].
    !> \param[in] y2 Y coordinate of the requested interpolation point [m].
    !> \param[out] f2 Interpolated scalar value at (x2,y2).
    !-----------------------------------------------------------------------------

    SUBROUTINE interp_2d_scalar(x1, y1, f1, x2, y2, f2)
    IMPLICIT NONE

        !> X coordinates of the original interpolation grid.
        REAL(wp), INTENT(IN), DIMENSION(:,:) :: x1

        !> Y coordinates of the original interpolation grid.
        REAL(wp), INTENT(IN), DIMENSION(:,:) :: y1

        !> Scalar values on the original grid.
        REAL(wp), INTENT(IN), DIMENSION(:,:) :: f1

        !> X coordinate of the requested interpolation point [m].
        REAL(wp), INTENT(IN) :: x2

        !> Y coordinate of the requested interpolation point [m].
        REAL(wp), INTENT(IN) :: y2

        !> Interpolated scalar value at (x2,y2).
        REAL(wp), INTENT(OUT) :: f2

        !> Source raster x index.
        INTEGER :: ix

        !> Source raster y index.
        INTEGER :: iy

        !> Dimensionless interpolation or cell-overlap weight in x.
        REAL(wp) :: alfa_x

        !> Dimensionless interpolation or cell-overlap weight in y.
        REAL(wp) :: alfa_y

        IF ( size(x1,1) .GT. 1 ) THEN

            ix = FLOOR( ( x2 - x1(1,1) ) / ( x1(2,1) - x1(1,1) ) ) + 1
            ix = MIN( ix , SIZE(x1,1)-1 )
            alfa_x = ( x1(ix+1,1) - x2 ) / (  x1(ix+1,1) - x1(ix,1) )

        ELSE

            ix = 1
            alfa_x = 0.0_wp

        END IF

        IF ( size(x1,2) .GT. 1 ) THEN

            iy = FLOOR( ( y2 - y1(1,1) ) / ( y1(1,2) - y1(1,1) ) ) + 1
            iy = MIN( iy , SIZE(x1,2)-1 )
            alfa_y = ( y1(1,iy+1) - y2 ) / (  y1(1,iy+1) - y1(1,iy) )

        ELSE

            iy = 1
            alfa_y = 0.0_wp

        END IF

        IF ( size(x1,1) .EQ. 1 ) THEN

            f2 = alfa_y * f1(ix,iy) + ( 1.0_wp - alfa_y ) * f1(ix,iy+1)

        ELSEIF ( size(x1,2) .EQ. 1 ) THEN

            f2 = alfa_x * f1(ix,iy)  + ( 1.0_wp - alfa_x ) * f1(ix+1,iy)

        ELSE

            f2 = alfa_x * ( alfa_y * f1(ix,iy) + ( 1.0_wp - alfa_y ) * f1(ix,iy+1) )                                   &
                + ( 1.0_wp - alfa_x ) * ( alfa_y * f1(ix+1,iy) + ( 1.0_wp - alfa_y )                                   &
                * f1(ix+1,iy+1) )

        END IF

    END SUBROUTINE interp_2d_scalar


    ! Fissural rectangle/cell intersections follow the segment-and-width source
    ! geometry introduced by Elisa Biagioli in BiElisa/IMEX_LavaFlow.
    !> \brief Compute each cell overlap fraction with a finite-width fissure rectangle.
    !> @details Construct the rectangle from the segment and its transverse half-width.
    !> Skip cells outside its bounding box, clip the polygon against the four cell
    !> edges and compute its area by the shoelace formula in cell-local coordinates.
    !> Divide by the horizontal cell area. A degenerate segment yields zero coverage.
    !>
    !> \param[in] endpoints_x X coordinates of the two fissure segment endpoints [m].
    !> \param[in] endpoints_y Y coordinates of the two fissure segment endpoints [m].
    !> \param[in] width Full width of the fissure rectangle [m].
    !> \param[out] cell_fraction Rectangle overlap divided by cell area, one value per cell.

    SUBROUTINE compute_cell_fissure_fraction(endpoints_x, endpoints_y, width, cell_fraction)

    IMPLICIT NONE

        !> X coordinates of the two fissure segment endpoints [m].
        REAL(wp), INTENT(IN) :: endpoints_x(2)

        !> Y coordinates of the two fissure segment endpoints [m].
        REAL(wp), INTENT(IN) :: endpoints_y(2)

        !> Full width of the fissure rectangle [m].
        REAL(wp), INTENT(IN) :: width

        !> Rectangle overlap divided by cell area, one value per cell.
        REAL(wp), INTENT(OUT) :: cell_fraction(comp_cells_x,comp_cells_y)

        !> X coordinates of the current fissure polygon vertices [m].
        REAL(wp) :: polygon_x(16)

        !> Y coordinates of the current fissure polygon vertices [m].
        REAL(wp) :: polygon_y(16)

        !> X coordinates of the polygon after clipping against a cell edge [m].
        REAL(wp) :: clipped_x(16)

        !> Y coordinates of the polygon after clipping against a cell edge [m].
        REAL(wp) :: clipped_y(16)

        !> X component of the fissure centerline displacement [m].
        REAL(wp) :: segment_x

        !> Y component of the fissure centerline displacement [m].
        REAL(wp) :: segment_y

        !> Length of the fissure centerline [m].
        REAL(wp) :: segment_length

        !> X component of the unit normal to the fissure centerline [-].
        REAL(wp) :: normal_x

        !> Y component of the unit normal to the fissure centerline [-].
        REAL(wp) :: normal_y

        !> Half the prescribed fissure width [m].
        REAL(wp) :: half_width

        !> Minimum x coordinate of the fissure bounding box [m].
        REAL(wp) :: min_x

        !> Maximum x coordinate of the fissure bounding box [m].
        REAL(wp) :: max_x

        !> Minimum y coordinate of the fissure bounding box [m].
        REAL(wp) :: min_y

        !> Maximum y coordinate of the fissure bounding box [m].
        REAL(wp) :: max_y

        !> Coordinate of the current clipping edge [m].
        REAL(wp) :: boundary

        !> Previous polygon vertex coordinate along the clipping axis [m].
        REAL(wp) :: previous_coordinate

        !> Current polygon vertex coordinate along the clipping axis [m].
        REAL(wp) :: current_coordinate

        !> Parametric distance along a polygon segment to the clipping intersection [-].
        REAL(wp) :: fraction

        !> X coordinate of the polygon-edge intersection [m].
        REAL(wp) :: intersection_x

        !> Y coordinate of the polygon-edge intersection [m].
        REAL(wp) :: intersection_y

        !> Twice the oriented area of the clipped polygon before taking its absolute value [m2].
        REAL(wp) :: area_twice

        !> Polygon-segment coordinate difference along the clipping axis [m].
        REAL(wp) :: denominator

        !> Candidate computational cell x index.
        INTEGER :: cell_x

        !> Candidate computational cell y index.
        INTEGER :: cell_y

        !> Current polygon vertex index.
        INTEGER :: vertex

        !> Successor vertex index for the polygon area sum.
        INTEGER :: next_vertex

        !> Current edge of the axis-aligned cell used for clipping.
        INTEGER :: edge

        !> Number of vertices in the current polygon.
        INTEGER :: vertex_count

        !> Number of retained vertices and intersections after clipping.
        INTEGER :: clipped_count

        !> Previous polygon vertex index, including the closing edge.
        INTEGER :: previous_vertex

        !> Coordinate normal to the clipping edge: 1 for x or 2 for y.
        INTEGER :: axis

        !> True when clipping retains the greater-coordinate half-plane.
        LOGICAL :: keep_greater

        !> True when the previous polygon vertex lies in the retained half-plane.
        LOGICAL :: previous_inside

        !> True when the current polygon vertex lies in the retained half-plane.
        LOGICAL :: current_inside

        cell_fraction = 0.0_wp
        segment_x = endpoints_x(2) - endpoints_x(1)
        segment_y = endpoints_y(2) - endpoints_y(1)
        segment_length = SQRT(segment_x**2 + segment_y**2)
        ! A degenerate centerline has no rectangular source area; keep all fractions zero.
        IF (segment_length .LE. EPSILON(1.0_wp)) RETURN

        normal_x = -segment_y / segment_length
        normal_y = segment_x / segment_length
        half_width = 0.5_wp * width

        min_x = MINVAL(endpoints_x) - half_width * ABS(normal_x)
        max_x = MAXVAL(endpoints_x) + half_width * ABS(normal_x)
        min_y = MINVAL(endpoints_y) - half_width * ABS(normal_y)
        max_y = MAXVAL(endpoints_y) + half_width * ABS(normal_y)

        ! Restrict clipping to cells intersecting the fissure bounding box.
        DO cell_y = 1, comp_cells_y
            IF (y_stag(cell_y+1) .LT. min_y .OR. y_stag(cell_y) .GT. max_y) CYCLE

            DO cell_x = 1, comp_cells_x
                IF (x_stag(cell_x+1) .LT. min_x .OR. x_stag(cell_x) .GT. max_x) CYCLE

                vertex_count = 4
                polygon_x(1) = endpoints_x(1) + normal_x * half_width
                polygon_y(1) = endpoints_y(1) + normal_y * half_width
                polygon_x(2) = endpoints_x(2) + normal_x * half_width
                polygon_y(2) = endpoints_y(2) + normal_y * half_width
                polygon_x(3) = endpoints_x(2) - normal_x * half_width
                polygon_y(3) = endpoints_y(2) - normal_y * half_width
                polygon_x(4) = endpoints_x(1) - normal_x * half_width
                polygon_y(4) = endpoints_y(1) - normal_y * half_width

                ! Clip the fissure polygon against the cell's four axis-aligned edges.
                DO edge = 1, 4

                    SELECT CASE (edge)
                    CASE (1)
                        axis = 1
                        boundary = x_stag(cell_x)
                        keep_greater = .TRUE.
                    CASE (2)
                        axis = 1
                        boundary = x_stag(cell_x+1)
                        keep_greater = .FALSE.
                    CASE (3)
                        axis = 2
                        boundary = y_stag(cell_y)
                        keep_greater = .TRUE.
                    CASE (4)
                        axis = 2
                        boundary = y_stag(cell_y+1)
                        keep_greater = .FALSE.

                    END SELECT

                    clipped_count = 0
                    previous_vertex = vertex_count

                    IF (axis .EQ. 1) THEN
                        previous_coordinate = polygon_x(previous_vertex)
                    ELSE
                        previous_coordinate = polygon_y(previous_vertex)

                    END IF

                    IF (keep_greater) THEN
                        previous_inside = previous_coordinate .GE. boundary
                    ELSE
                        previous_inside = previous_coordinate .LE. boundary

                    END IF

                    DO vertex = 1, vertex_count

                        IF (axis .EQ. 1) THEN
                            current_coordinate = polygon_x(vertex)
                        ELSE
                            current_coordinate = polygon_y(vertex)

                        END IF

                        IF (keep_greater) THEN
                            current_inside = current_coordinate .GE. boundary
                        ELSE
                            current_inside = current_coordinate .LE. boundary

                        END IF

                        IF (current_inside .NEQV. previous_inside) THEN

                            IF (axis .EQ. 1) THEN
                                denominator = polygon_x(vertex) - polygon_x(previous_vertex)
                                fraction = (boundary - polygon_x(previous_vertex)) / denominator
                                intersection_x = boundary
                                intersection_y = polygon_y(previous_vertex) + fraction *                               &
                                    (polygon_y(vertex) - polygon_y(previous_vertex))
                            ELSE
                                denominator = polygon_y(vertex) - polygon_y(previous_vertex)
                                fraction = (boundary - polygon_y(previous_vertex)) / denominator
                                intersection_x = polygon_x(previous_vertex) + fraction *                               &
                                    (polygon_x(vertex) - polygon_x(previous_vertex))
                                intersection_y = boundary

                            END IF

                            clipped_count = clipped_count + 1
                            clipped_x(clipped_count) = intersection_x
                            clipped_y(clipped_count) = intersection_y

                        END IF

                        IF (current_inside) THEN
                            clipped_count = clipped_count + 1
                            clipped_x(clipped_count) = polygon_x(vertex)
                            clipped_y(clipped_count) = polygon_y(vertex)

                        END IF

                        previous_vertex = vertex
                        previous_inside = current_inside

                    END DO

                    vertex_count = clipped_count
                    IF (vertex_count .EQ. 0) EXIT
                    polygon_x(1:vertex_count) = clipped_x(1:vertex_count)
                    polygon_y(1:vertex_count) = clipped_y(1:vertex_count)

                END DO

                IF (vertex_count .LT. 3) CYCLE

                ! Shoelace formula about the cell corner: with map coordinates of
                ! order 1e6 m the products of absolute coordinates lose about 1e-3 m2
                ! per cell, a few parts in 1e6 of the coverage of an oblique fissure.
                area_twice = 0.0_wp

                DO vertex = 1, vertex_count
                    next_vertex = MOD(vertex, vertex_count) + 1
                    area_twice = area_twice                                                                            &
                        + ( polygon_x(vertex) - x_stag(cell_x) )                                                       &
                        * ( polygon_y(next_vertex) - y_stag(cell_y) )                                                  &
                        - ( polygon_x(next_vertex) - x_stag(cell_x) )                                                  &
                        * ( polygon_y(vertex) - y_stag(cell_y) )

                END DO

                cell_fraction(cell_x,cell_y) = MIN(1.0_wp,                                                             &
                    0.5_wp * ABS(area_twice) / (dx * dy))

            END DO

        END DO

    END SUBROUTINE compute_cell_fissure_fraction

    !> \brief Estimate cell coverage by an elliptical source using subcell sampling.
    !> @details Rotate cell-local sampling points into ellipse coordinates and test the
    !> normalized squared radius against unity. Each intersecting cell uses a
    !> 200-by-200 midpoint grid, so its coverage is approximate. Skip cells outside
    !> a conservative bounding box; the caller handles any exact-area normalization.
    !>
    !> \param[in] xs X coordinate of the ellipse centre [m].
    !> \param[in] ys Y coordinate of the ellipse centre [m].
    !> \param[in] rs First semi-axis of the elliptical source [m].
    !> \param[in] r2s Second semi-axis of the elliptical source [m].
    !> \param[in] angles Clockwise angle of the ellipse relative to the x axis [degrees].
    !> \param[out] cell_fract Source-covered fraction of each computational cell.

    SUBROUTINE compute_cell_fract(xs,ys,rs,r2s,angles,cell_fract)

    IMPLICIT NONE

        !> X coordinate of the ellipse centre [m].
        REAL(wp), INTENT(IN) :: xs

        !> Y coordinate of the ellipse centre [m].
        REAL(wp), INTENT(IN) :: ys

        !> First semi-axis of the elliptical source [m].
        REAL(wp), INTENT(IN) :: rs

        !> Second semi-axis of the elliptical source [m].
        REAL(wp), INTENT(IN) :: r2s

        !> Clockwise angle of the ellipse relative to the x axis [degrees].
        REAL(wp), INTENT(IN) :: angles

        !> Source-covered fraction of each computational cell.
        REAL(wp), INTENT(OUT) :: cell_fract(comp_cells_x,comp_cells_y)

        !> Cell-local x offsets of the midpoint quadrature points [m].
        REAL(wp), ALLOCATABLE :: x_subgrid(:)

        !> Cell-local y offsets of the midpoint quadrature points [m].
        REAL(wp), ALLOCATABLE :: y_subgrid(:)

        !> Indicator of membership in the elliptical source footprint at each midpoint.
        INTEGER, ALLOCATABLE :: check_subgrid(:)

        INTEGER n_points , n_points2

        !> Integrated source footprint area on the computational grid [m2].
        REAL(wp) :: source_area

        !> Index of a midpoint-grid coordinate when constructing the tensor-product quadrature.
        INTEGER :: h

        !> Horizontal x-cell or vertex index in the current grid traversal.
        INTEGER :: j

        !> Horizontal y-cell or vertex index in the current grid traversal.
        INTEGER :: k

        !> Elliptical footprint orientation converted to radians.
        REAL(wp) :: ang_rad

        ang_rad = angles / 180.0_wp * ATAN(1.0_wp)*4.0_wp

        WRITE(*,*) 'ang_rad',ang_rad

        n_points = 200
        n_points2 = n_points**2

        ALLOCATE( x_subgrid(n_points2) )
        ALLOCATE( y_subgrid(n_points2) )
        ALLOCATE( check_subgrid(n_points2) )

        x_subgrid = 0.0_wp
        y_subgrid = 0.0_wp

        ! Build a reusable tensor-product midpoint grid in cell-local coordinates.
        DO h = 1,n_points

            x_subgrid(h:n_points2:n_points) = DBLE(h)
            y_subgrid((h-1)*n_points+1:h*n_points) = DBLE(h)

        END DO

        x_subgrid = ( 2.0_wp * x_subgrid - 1.0_wp ) / ( 2.0_wp * DBLE(n_points) )
        y_subgrid = ( 2.0_wp * y_subgrid - 1.0_wp ) / ( 2.0_wp * DBLE(n_points) )

        x_subgrid = ( x_subgrid - 0.5_wp ) * dx
        y_subgrid = ( y_subgrid - 0.5_wp ) * dy

        DO j=1,comp_cells_x

            DO k=1,comp_cells_y

                IF ( ( x_stag(j+1) .LT. ( xs - MAX(rs,r2s) ) ) .OR.                                                    &
                    ( x_stag(j) .GT. ( xs + MAX(rs,r2s) ) ) .OR.                                                       &
                    ( y_stag(k+1) .LT. ( ys - MAX(rs,r2s) ) ) .OR.                                                     &
                    ( y_stag(k) .GT. ( ys + MAX(rs,r2s) ) ) ) THEN

                    cell_fract(j,k) = 0.0_wp

                ELSE

                    check_subgrid = 0

                    WHERE ( ( ( ( x_comp(j) + x_subgrid - xs )*COS(ang_rad) +                                          &
                        ( y_comp(k) + y_subgrid - ys )*SIN(ang_rad) )**2 / rs**2 +                                     &
                        ( - ( x_comp(j) + x_subgrid - xs )*SIN(ang_rad) +                                              &
                        ( y_comp(k) + y_subgrid - ys )*COS(ang_rad) )**2 / r2s**2 )                                    &
                        .LE. 1.0_wp )

                        check_subgrid = 1

                    END WHERE

                    cell_fract(j,k) = REAL(SUM(check_subgrid),wp) /                                                    &
                        REAL(n_points2,wp)

                END IF

            ENDDO

        ENDDO

        source_area = dx*dy*SUM(cell_fract)

        IF ( VERBOSE_LEVEL .GE. 0 ) THEN

            WRITE(*,*) 'Source area =',source_area,' Error =',ABS( 1.0_wp -                                            &
                dx*dy*SUM(cell_fract) / ( 4.0_wp*ATAN(1.0_wp)*rs*r2s ) )

        END IF

        DEALLOCATE( x_subgrid )
        DEALLOCATE( y_subgrid )
        DEALLOCATE( check_subgrid )

        RETURN

    END SUBROUTINE compute_cell_fract

    !******************************************************************************
    !> @brief Assign an already time-integrated bed and refresh derived geometry.
    !> @details Require an allocated bed of matching shape and finite candidate elevations.
    !> Save both nodal and derived fields, replace B_vertex and refresh geometry.
    !> Accept only if every dependent field is finite; otherwise restore the exact
    !> prior fields without attempting a second reconstruction.
    !> @param[in] bed_candidate Candidate bed elevation.
    !> @param[out] accepted True if the proposed update was accepted.
    SUBROUTINE assign_topography_vertices(bed_candidate,accepted)

        !> Candidate bed elevation.
        REAL(wp), INTENT(IN) :: bed_candidate(:,:)

        !> True if the proposed update was accepted.
        LOGICAL, INTENT(OUT) :: accepted
        REAL(wp), ALLOCATABLE :: old_bed(:,:),old_cent(:,:),old_face_x(:,:),old_face_y(:,:)
        REAL(wp), ALLOCATABLE :: old_slope_x(:,:),old_slope_y(:,:)
        REAL(wp), ALLOCATABLE :: old_xx(:,:),old_xy(:,:),old_yy(:,:)
        REAL(wp), ALLOCATABLE :: old_gravity(:,:),old_gravity_x(:,:),old_gravity_y(:,:)
        accepted=.FALSE.
        IF (.NOT.ALLOCATED(B_vertex)) RETURN
        IF (ANY(SHAPE(bed_candidate)/=SHAPE(B_vertex))) RETURN
        IF (.NOT.ALL(ieee_is_finite(bed_candidate))) RETURN
        ! A rejected refresh must not expose a partial bed or derivative update.
        old_bed=B_vertex
        old_cent=B_cent
        old_face_x=B_face_x
        old_face_y=B_face_y
        old_slope_x=B_prime_x_geom
        old_slope_y=B_prime_y_geom
        old_xx=B_second_xx_geom
        old_xy=B_second_xy_geom
        old_yy=B_second_yy_geom
        old_gravity=grav_coeff
        old_gravity_x=grav_coeff_stag_x
        old_gravity_y=grav_coeff_stag_y
        B_vertex=bed_candidate
        CALL refresh_topography_geometry

        IF (topography_geometry_is_finite()) THEN
            accepted=.TRUE.
            RETURN

        END IF

        B_vertex=old_bed
        B_cent=old_cent
        B_face_x=old_face_x
        B_face_y=old_face_y
        B_prime_x_geom=old_slope_x
        B_prime_y_geom=old_slope_y
        B_second_xx_geom=old_xx
        B_second_xy_geom=old_xy
        B_second_yy_geom=old_yy
        grav_coeff=old_gravity
        grav_coeff_stag_x=old_gravity_x
        grav_coeff_stag_y=old_gravity_y
    END SUBROUTINE assign_topography_vertices

    !> Validate every geometry field used by subsequent Lie groups.
    !> @brief Check that terrain vertices, derived geometry and face metrics are finite.
    !> @details Check all nodal, face and centre elevations, first/second derivatives and
    !> centre/face gravity coefficients. Requires initialized geometry; this read-only
    !> check does not establish any additional physical slope bound.
    !> @return True only if all geometry fields needed by the Lie sources are finite.
    LOGICAL FUNCTION topography_geometry_is_finite()
        topography_geometry_is_finite=.FALSE.
        IF (.NOT.ALL(ieee_is_finite(B_vertex))) RETURN
        IF (.NOT.ALL(ieee_is_finite(B_cent))) RETURN
        IF (.NOT.ALL(ieee_is_finite(B_face_x))) RETURN
        IF (.NOT.ALL(ieee_is_finite(B_face_y))) RETURN
        IF (.NOT.ALL(ieee_is_finite(B_prime_x_geom))) RETURN
        IF (.NOT.ALL(ieee_is_finite(B_prime_y_geom))) RETURN
        IF (.NOT.ALL(ieee_is_finite(B_second_xx_geom))) RETURN
        IF (.NOT.ALL(ieee_is_finite(B_second_yy_geom))) RETURN
        IF (.NOT.ALL(ieee_is_finite(B_second_xy_geom))) RETURN
        IF (.NOT.ALL(ieee_is_finite(grav_coeff))) RETURN
        IF (.NOT.ALL(ieee_is_finite(grav_coeff_stag_x))) RETURN
        IF (.NOT.ALL(ieee_is_finite(grav_coeff_stag_y))) RETURN
        topography_geometry_is_finite=.TRUE.
    END FUNCTION topography_geometry_is_finite

    !******************************************************************************
    !> \brief Identify the largest connected region at the configured water elevation.
    !> @details Label cells at the configured water elevation using four-neighbour connectivity.
    !> Merge equivalent labels, relabel the connected components and identify the
    !> largest region for B_zone. This geometry indicator is used by optional sea
    !> removal; the routine does not modify fluid mass.
    !
    !> This subroutine search for the connected zones where topography elevation
    !> corresponds to a fixed value assigned in the input file (water_level).
    !> A value 1 to is assigned to variable B_zone in the cells belonging to the
    !> largest connected area.
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 2021/07/21
    !>
    !> \note Reads B_cent and water_level; writes the connected-region indicator B_zone.
    !******************************************************************************

    SUBROUTINE topography_zones

    USE parameters_2D, ONLY: water_level

    IMPLICIT NONE

        INTEGER :: i,j,k

        INTEGER :: zone_counter
        INTEGER :: equi_list(0:1000)
        INTEGER :: equi_list_new(0:1000)
        INTEGER :: zone , zone_max
        INTEGER :: zone_cells(1:1000)

        WHERE ( ABS( B_cent - water_level ) .LE. 1.0E-1_wp )

            B_zone = -1

        END WHERE

        DO i=0,1000

            equi_list(i) = i

        END DO

        zone_counter = 0

        ! Label the water-elevation components and record equivalent labels.
        y_loop:DO k = 1,comp_cells_y

            x_loop:DO j = 1,comp_cells_x

                IF ( B_zone(j,k) .EQ. -1 ) THEN

                    IF ( ( k .GT. 1 ) .AND. ( j.GT.1) ) THEN

                        B_zone(j,k) = MAX( B_zone(j-1,k) , B_zone(j,k-1) )

                        IF ( ( B_zone(j-1,k) .NE. B_zone(j,k-1) ) .AND.                                                &
                            (MIN( B_zone(j-1,k) , B_zone(j,k-1) ) .GT. 0 ) ) THEN

                            B_zone(j,k) = MIN( B_zone(j-1,k) , B_zone(j,k-1) )

                            equi_list(MAX( B_zone(j-1,k) , B_zone(j,k-1) )) =                                          &
                                MIN( B_zone(j-1,k) , B_zone(j,k-1) )

                        END IF

                    ELSEIF ( j .GT. 1 ) THEN

                        B_zone(j,k) = B_zone(j-1,k)

                    ELSEIF ( k .GT. 1 ) THEN

                        B_zone(j,k) = B_zone(j,k-1)

                    END IF

                    IF ( B_zone(j,k) .LE. 0 ) THEN

                        zone_counter = zone_counter + 1
                        B_zone(j,k) = zone_counter

                    END IF

                END IF

            END DO x_loop

        END DO y_loop

        ! Search for smallest value in the equivalence list
        DO i=zone_counter,1,-1

            DO WHILE ( equi_list(equi_list(i)) .NE. equi_list(i) )

                equi_list(i) = equi_list(equi_list(i))

            END DO

        END DO

        equi_list_new(0:zone_counter) = 0
        i = 0

        DO zone = 1, zone_counter

            IF ( equi_list(zone) == zone ) THEN

                i = i + 1
                equi_list_new(zone) = i

            END IF

        END DO

        zone_counter = i

        zone_cells = 0

        !  Replace the labels by consecutive labels.
        y_loop2:DO k = 1,comp_cells_y

            x_loop2:DO j = 1,comp_cells_x

                B_zone(j,k) = equi_list_new(equi_list(B_zone(j,k)))

                IF ( B_zone(j,k) .GT. 0 ) THEN

                    zone_cells( B_zone(j,k) ) = zone_cells( B_zone(j,k) ) + 1

                END IF

            END DO x_loop2

        END DO y_loop2

        WRITE(*,*) 'Number of cells of each conneceted area:'
        WRITE(*,*) zone_cells(1:zone_counter)

        zone_max = MAXLOC(zone_cells,1)

        y_loop3:DO k = 1,comp_cells_y

            x_loop3:DO j = 1,comp_cells_x

                IF ( B_zone(j,k) .NE. zone_max ) THEN

                    B_zone(j,k) = 0

                ELSE

                    B_zone(j,k) = 1

                END IF

            END DO x_loop3

        END DO y_loop3

        RETURN

    END SUBROUTINE topography_zones

    !******************************************************************************
    !> \brief Identify inlet cells and build their radial/lateral emission directions.
    !> @details Mark excluded radial interior cells and source-facing cells or the selected
    !> lateral boundary. Construct orientation data from adjacent faces. For radial
    !> injection, accumulate in-arc face lengths and weighted outward normals,
    !> then rescale the perimeter weights to the prescribed analytical arc length.
    !
    !> In this subroutine the source of mass is initialized. The cells belonging
    !> to the source are are identified ( source_cell(j,k) = 2 ).
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 2021/04/30
    !>
    !> \note Reads radial/lateral source parameters and coordinates. Writes source masks, inlet
    !>       direction vectors and the integrated source perimeter.
    !******************************************************************************

    SUBROUTINE init_source

    USE parameters_2d, ONLY : x_source , y_source , r_source

    USE parameters_2d, ONLY : source_side
    USE parameters_2d, ONLY : x1_source , x2_source
    USE parameters_2d, ONLY : y1_source , y2_source
    USE parameters_2d, ONLY : lateral_source_flag
    USE parameters_2d, ONLY : radial_source_flag
    USE parameters_2d, ONLY : azimuth_source , arc_width_source
    USE parameters_2d, ONLY : r2_source

    IMPLICIT NONE

        !> Distance from the radial-source center to the current face point [m].
        REAL(wp) :: source_distance

        !> Horizontal x-cell or vertex index in the current grid traversal.
        INTEGER :: j

        !> Horizontal y-cell or vertex index in the current grid traversal.
        INTEGER :: k

        !> Fraction of a boundary face covered by the lateral source [-].
        REAL(wp) :: side_fract

        !> Accumulated length of the source along grid faces [m].
        REAL(wp) :: total_source

        !> Length of the grid face contributing to the inlet [m].
        REAL(wp) :: face_len
        REAL(wp) :: vx, vy, vmag, nx, ny

        !> Compass angle of the candidate radial source direction.
        REAL(wp) :: ang_compass

        !> Angular difference from the configured source azimuth.
        REAL(wp) :: ang_diff

        !> Half the angular width of the configured source arc.
        REAL(wp) :: half_arc

        !> True when the candidate direction belongs to the selected source arc.
        LOGICAL :: in_arc

        !> Accumulated discretized active source perimeter [m].
        REAL(wp) :: arc_perim_total

        !> Analytical source length used to normalize the discrete perimeter [m].
        REAL(wp) :: source_length_analytical
        REAL(wp) :: h_ell, rescale

        ! cells where are equations are solved
        source_cell(1:comp_cells_x,1:comp_cells_y) = 0

        cell_arc_perim(1:comp_cells_x,1:comp_cells_y) = 0.0_wp
        cell_arc_n_x(1:comp_cells_x,1:comp_cells_y)   = 0.0_wp
        cell_arc_n_y(1:comp_cells_x,1:comp_cells_y)   = 0.0_wp

        sourceE(1:comp_cells_x,1:comp_cells_y) = .FALSE.
        sourceW(1:comp_cells_x,1:comp_cells_y) = .FALSE.
        sourceN(1:comp_cells_x,1:comp_cells_y) = .FALSE.
        sourceS(1:comp_cells_x,1:comp_cells_y) = .FALSE.


        total_source = 0.0_wp

        IF ( lateral_source_flag ) THEN

            IF ( source_side .EQ. 'W' ) THEN

                DO k = 2,comp_cells_y-1

                    IF ( ( y_stag(k) .LE. y2_source ) .AND. ( y_stag(k+1) .GE.                                         &
                        y1_source ) ) THEN

                        source_cell(1,k) = 2
                        sourceW(1,k) = .TRUE.

                        side_fract = MIN ( MIN( (y_stag(k+1) - y1_source) , ( y2_source -                              &
                            y_stag(k) ) ) , ( y2_source - y1_source ) , dy ) / dy

                        WRITE(*,*) 'side_fract',side_fract

                        sourceW_vect_x(1,k) = side_fract
                        sourceW_vect_y(1,k) = 0.0_wp

                        total_source = total_source + dy * side_fract

                    END IF

                END DO

            END IF

            IF ( source_side .EQ. 'E' ) THEN

                DO k = 2,comp_cells_y-1

                    IF ( ( y_stag(k) .LE. y2_source ) .AND. ( y_stag(k+1) .GE.                                         &
                        y1_source ) ) THEN

                        source_cell(comp_cells_x,k) = 2
                        sourceE(comp_cells_x,k) = .TRUE.

                        side_fract = MIN ( MIN( (y_stag(k+1) - y1_source) , ( y2_source -                              &
                            y_stag(k) ) ) , ( y2_source - y1_source ) , dy ) / dy

                        sourceE_vect_x(comp_cells_x,k) = -side_fract
                        sourceE_vect_y(comp_cells_x,k) = 0.0_wp

                        total_source = total_source + dy * side_fract

                    END IF

                END DO

            END IF

            IF ( source_side .EQ. 'S' ) THEN

                DO j = 2,comp_cells_x-1

                    IF ( ( x_stag(j) .LE. x2_source ) .AND. ( x_stag(j+1) .GE.                                         &
                        x1_source ) ) THEN

                        source_cell(j,1) = 2
                        sourceS(j,1) = .TRUE.

                        side_fract = MIN ( MIN( (x_stag(j+1) - x1_source) , ( x2_source -                              &
                            x_stag(j) ) ) , ( x2_source - x1_source ) , dx ) / dx

                        sourceS_vect_x(j,1) = 0.0_wp
                        sourceS_vect_y(j,1) = side_fract

                        total_source = total_source + dx * side_fract

                    END IF

                END DO

            END IF

            IF ( source_side .EQ. 'N' ) THEN

                DO j = 2,comp_cells_x-1

                    IF ( ( x_stag(j) .LE. x2_source ) .AND. ( x_stag(j+1) .GE.                                         &
                        x1_source ) ) THEN

                        source_cell(j,comp_cells_y) = 2
                        sourceN(j,comp_cells_y) = .TRUE.

                        side_fract = MIN ( MIN( (x_stag(j+1) - x1_source) , ( x2_source -                              &
                            x_stag(j) ) ) , ( x2_source - x1_source ) , dx ) / dx

                        sourceN_vect_x(j,comp_cells_y) = 0.0_wp
                        sourceN_vect_y(j,comp_cells_y) = - side_fract

                    total_source = total_source + dx * side_fract

                    END IF

                END DO

            END IF

            WRITE(*,*) 'Total source length (m) = ',total_source

            RETURN

        END IF

        DO k = 2,comp_cells_y-1

            DO j = 2,comp_cells_x-1

                IF ( ( x_comp(j) - x_source )**2 + ( y_comp(k) - y_source )**2 .LE.                                    &
                    r_source**2 ) THEN

                    ! cells where equations are not solved
                    source_cell(j,k) = 1

                    ! check on west cell
                    IF ( ( x_comp(j-1) - x_source )**2 + ( y_comp(k) - y_source )**2                                   &
                        .GE. r_source**2 ) THEN

                        ! cells where radial source boundary condition are applied
                        source_cell(j-1,k) = 2
                        sourceE(j-1,k) = .TRUE.
                        source_distance = SQRT( ( x_stag(j) - x_source )**2                                            &
                            + ( y_comp(k) - y_source )**2 )

                        sourceE_vect_x(j-1,k) = ( x_stag(j) - x_source ) * r_source                                    &
                            / source_distance**2

                        sourceE_vect_y(j-1,k) = ( y_comp(k) - y_source ) * r_source                                    &
                            / source_distance**2

                        total_source = total_source + dx * ABS( sourceE_vect_x(j-1,k) )

                    ELSEIF ( ( x_comp(j+1) - x_source )**2 + ( y_comp(k)-y_source )**2                                 &
                        .GE. r_source**2 ) THEN
                        ! check on east cell

                        ! cells where radial source boundary condition are applied
                        source_cell(j+1,k) = 2
                        sourceW(j+1,k) = .TRUE.
                        source_distance = SQRT( ( x_stag(j+1) - x_source )**2                                          &
                            + ( y_comp(k) - y_source )**2 )

                        sourceW_vect_x(j+1,k) = ( x_stag(j+1) - x_source ) * r_source                                  &
                            / source_distance**2

                        sourceW_vect_y(j+1,k) = ( y_comp(k) - y_source ) * r_source                                    &
                            / source_distance**2

                        total_source = total_source + dx * ABS( sourceW_vect_x(j+1,k) )

                    END IF

                    ! check on south cell
                    IF ( ( x_comp(j) - x_source )**2 + ( y_comp(k-1) - y_source )**2                                   &
                        .GE. r_source**2 ) THEN

                        ! cells where radial source boundary condition are applied
                        source_cell(j,k-1) = 2
                        sourceN(j,k-1) = .TRUE.
                        source_distance = SQRT( ( x_comp(j) - x_source )**2                                            &
                            + ( y_stag(k) - y_source )**2 )

                        sourceN_vect_x(j,k-1) = ( x_comp(j) - x_source ) * r_source                                    &
                            / source_distance**2

                        sourceN_vect_y(j,k-1) = ( y_stag(k) - y_source ) * r_source                                    &
                            / source_distance**2

                        total_source = total_source + dy * ABS( sourceN_vect_y(j,k-1) )

                    ELSEIF ( ( x_comp(j)-x_source )**2 + ( y_comp(k+1) - y_source )**2                                 &
                        .GE. r_source**2 ) THEN

                        ! cells where radial source boundary condition are applied
                        source_cell(j,k+1) = 2
                        sourceS(j,k+1) = .TRUE.
                        source_distance = SQRT( ( x_comp(j) - x_source )**2                                            &
                            + ( y_stag(k+1) - y_source )**2 )

                        sourceS_vect_x(j,k+1) = ( x_comp(j) - x_source ) * r_source                                    &
                            / source_distance**2

                        sourceS_vect_y(j,k+1) = ( y_stag(k+1) - y_source ) * r_source                                  &
                            / source_distance**2

                        total_source = total_source + dy * ABS( sourceS_vect_y(j,k+1) )

                    END IF

                END IF

            END DO

        END DO

        ! ----------------------------------------------------------------------
        ! Volume-source weights for the lateral directed RADIAL_SOURCE.
        !
        ! The lateral source is reformulated as a volume source term in
        ! eval_expl_terms to guarantee that the integrated MFR equals what the
        ! user prescribes. For each ring-boundary cell (source_cell == 2),
        ! accumulate the in-arc face-length contribution and a face-length-
        ! weighted outward unit normal. cell_arc_perim is then rescaled to match
        ! the analytical arc length so that the per-cell injection rate
        ! rho_m * h * v * cell_arc_perim / cell_area integrates to MFR exactly.
        ! ----------------------------------------------------------------------
        IF ( radial_source_flag ) THEN

            half_arc = 0.5_wp * arc_width_source

            DO k = 1,comp_cells_y

                DO j = 1,comp_cells_x

                    IF ( source_cell(j,k) .NE. 2 ) CYCLE

                    ! East face
                    IF ( sourceE(j,k) ) THEN
                        vx = sourceE_vect_x(j,k)
                        vy = sourceE_vect_y(j,k)
                        vmag = SQRT( vx*vx + vy*vy )

                        IF ( vmag .GT. 0.0_wp ) THEN
                            nx = vx / vmag
                            ny = vy / vmag

                            IF ( arc_width_source .GE. 360.0_wp ) THEN
                                in_arc = .TRUE.
                            ELSE
                                ang_compass = 90.0_wp - ATAN2(vy,vx) * 180.0_wp / pi_g
                                ang_compass = MOD(ang_compass + 360.0_wp, 360.0_wp)
                                ang_diff = MOD(ABS(ang_compass - azimuth_source)                                       &
                                    + 360.0_wp, 360.0_wp)
                                IF ( ang_diff .GT. 180.0_wp ) ang_diff = 360.0_wp - ang_diff
                                in_arc = ( ang_diff .LE. half_arc )

                            END IF

                            IF ( in_arc ) THEN
                                face_len = dy
                                cell_arc_perim(j,k) = cell_arc_perim(j,k) + face_len
                                cell_arc_n_x(j,k)   = cell_arc_n_x(j,k)   + face_len * nx
                                cell_arc_n_y(j,k)   = cell_arc_n_y(j,k)   + face_len * ny

                            END IF

                        END IF

                    END IF

                    ! West face
                    IF ( sourceW(j,k) ) THEN
                        vx = sourceW_vect_x(j,k)
                        vy = sourceW_vect_y(j,k)
                        vmag = SQRT( vx*vx + vy*vy )

                        IF ( vmag .GT. 0.0_wp ) THEN
                            nx = vx / vmag
                            ny = vy / vmag

                            IF ( arc_width_source .GE. 360.0_wp ) THEN
                                in_arc = .TRUE.
                            ELSE
                                ang_compass = 90.0_wp - ATAN2(vy,vx) * 180.0_wp / pi_g
                                ang_compass = MOD(ang_compass + 360.0_wp, 360.0_wp)
                                ang_diff = MOD(ABS(ang_compass - azimuth_source)                                       &
                                    + 360.0_wp, 360.0_wp)
                                IF ( ang_diff .GT. 180.0_wp ) ang_diff = 360.0_wp - ang_diff
                                in_arc = ( ang_diff .LE. half_arc )

                            END IF

                            IF ( in_arc ) THEN
                                face_len = dy
                                cell_arc_perim(j,k) = cell_arc_perim(j,k) + face_len
                                cell_arc_n_x(j,k)   = cell_arc_n_x(j,k)   + face_len * nx
                                cell_arc_n_y(j,k)   = cell_arc_n_y(j,k)   + face_len * ny

                            END IF

                        END IF

                    END IF

                    ! North face
                    IF ( sourceN(j,k) ) THEN
                        vx = sourceN_vect_x(j,k)
                        vy = sourceN_vect_y(j,k)
                        vmag = SQRT( vx*vx + vy*vy )

                        IF ( vmag .GT. 0.0_wp ) THEN
                            nx = vx / vmag
                            ny = vy / vmag

                            IF ( arc_width_source .GE. 360.0_wp ) THEN
                                in_arc = .TRUE.
                            ELSE
                                ang_compass = 90.0_wp - ATAN2(vy,vx) * 180.0_wp / pi_g
                                ang_compass = MOD(ang_compass + 360.0_wp, 360.0_wp)
                                ang_diff = MOD(ABS(ang_compass - azimuth_source)                                       &
                                    + 360.0_wp, 360.0_wp)
                                IF ( ang_diff .GT. 180.0_wp ) ang_diff = 360.0_wp - ang_diff
                                in_arc = ( ang_diff .LE. half_arc )

                            END IF

                            IF ( in_arc ) THEN
                                face_len = dx
                                cell_arc_perim(j,k) = cell_arc_perim(j,k) + face_len
                                cell_arc_n_x(j,k)   = cell_arc_n_x(j,k)   + face_len * nx
                                cell_arc_n_y(j,k)   = cell_arc_n_y(j,k)   + face_len * ny

                            END IF

                        END IF

                    END IF

                    ! South face
                    IF ( sourceS(j,k) ) THEN
                        vx = sourceS_vect_x(j,k)
                        vy = sourceS_vect_y(j,k)
                        vmag = SQRT( vx*vx + vy*vy )

                        IF ( vmag .GT. 0.0_wp ) THEN
                            nx = vx / vmag
                            ny = vy / vmag

                            IF ( arc_width_source .GE. 360.0_wp ) THEN
                                in_arc = .TRUE.
                            ELSE
                                ang_compass = 90.0_wp - ATAN2(vy,vx) * 180.0_wp / pi_g
                                ang_compass = MOD(ang_compass + 360.0_wp, 360.0_wp)
                                ang_diff = MOD(ABS(ang_compass - azimuth_source)                                       &
                                    + 360.0_wp, 360.0_wp)
                                IF ( ang_diff .GT. 180.0_wp ) ang_diff = 360.0_wp - ang_diff
                                in_arc = ( ang_diff .LE. half_arc )

                            END IF

                            IF ( in_arc ) THEN
                                face_len = dx
                                cell_arc_perim(j,k) = cell_arc_perim(j,k) + face_len
                                cell_arc_n_x(j,k)   = cell_arc_n_x(j,k)   + face_len * nx
                                cell_arc_n_y(j,k)   = cell_arc_n_y(j,k)   + face_len * ny

                            END IF

                        END IF

                    END IF

                    ! Normalize the cell-aggregate outward unit normal.
                    IF ( cell_arc_perim(j,k) .GT. 0.0_wp ) THEN
                        cell_arc_n_x(j,k) = cell_arc_n_x(j,k) / cell_arc_perim(j,k)
                        cell_arc_n_y(j,k) = cell_arc_n_y(j,k) / cell_arc_perim(j,k)
                        vmag = SQRT( cell_arc_n_x(j,k)**2 + cell_arc_n_y(j,k)**2 )

                        IF ( vmag .GT. 0.0_wp ) THEN
                            cell_arc_n_x(j,k) = cell_arc_n_x(j,k) / vmag
                            cell_arc_n_y(j,k) = cell_arc_n_y(j,k) / vmag

                        END IF

                    END IF

                END DO

            END DO

            arc_perim_total = SUM( cell_arc_perim(1:comp_cells_x,1:comp_cells_y) )
            WRITE(*,*) 'Radial source arc perimeter (discretized, m) = ',                                              &
                arc_perim_total

            ! Rescale cell_arc_perim so that its sum equals the analytical source
            ! length used by inpout to derive h_source and vel_source. This makes
            ! the per-cell injection rho_m * h * v * cell_arc_perim / cell_area
            ! integrate to the user-prescribed MFR exactly.
            h_ell = (r_source - r2_source)**2 / (r_source + r2_source)**2
            source_length_analytical = pi_g * (r_source + r2_source) *                                                 &
                ( 1.0_wp + 0.25_wp * h_ell + h_ell**2 / 64.0_wp                                                        &
                    + h_ell**3 / 256.0_wp + h_ell**4 * 25.0_wp / 16384.0_wp                                            &
                    + h_ell**5 * 49.0_wp / 65536.0_wp )

            IF ( arc_width_source .LT. 360.0_wp ) THEN
                source_length_analytical = source_length_analytical                                                    &
                    * ( arc_width_source / 360.0_wp )

            END IF

            IF ( arc_perim_total .GT. 0.0_wp ) THEN
                rescale = source_length_analytical / arc_perim_total
                cell_arc_perim(:,:) = cell_arc_perim(:,:) * rescale
                WRITE(*,*) 'Radial source analytical arc length (m) = ',                                               &
                    source_length_analytical
                WRITE(*,*) 'Volume-source rescale factor              = ', rescale

            END IF

        END IF

        RETURN

    END SUBROUTINE init_source

    !******************************************************************************
    !> @brief Apply a sparse cell-centred bed rate and refresh dependent geometry.
    !> @details Project cell-centred rates to shared vertices by gathering adjacent values,
    !> advance the nodal bed by dt and refresh the affected Q1 and derivative caches.
    !> Expand the affected boxes for the five-point stencil and copied boundary halos;
    !> short and one-dimensional grids use the global derivative reconstruction.
    !> Check the changed fields for finiteness. Geometry is frozen during Lie source
    !> evaluation; the production caller treats failure as fatal, not as a retry.
    !> @param[in] cell_rate Cell-centred bed elevation rate [m/s].
    !> @param[in] dt Integration time increment.
    !> @param[in] jmin First changed x-cell index.
    !> @param[in] jmax Last changed x-cell index.
    !> @param[in] kmin First changed y-cell index.
    !> @param[in] kmax Last changed y-cell index.
    !> @param[out] accepted True if the proposed update was accepted.
    SUBROUTINE apply_local_bed_rate(cell_rate,dt,jmin,jmax,kmin,kmax,accepted)
        USE parameters_2d, ONLY : slope_correction_flag

        !> Cell-centred bed elevation rate [m/s].
        REAL(wp), INTENT(IN) :: cell_rate(comp_cells_x,comp_cells_y)

        !> Integration time increment.
        REAL(wp), INTENT(IN) :: dt

        !> First changed x-cell index.
        INTEGER, INTENT(IN) :: jmin

        !> Last changed x-cell index.
        INTEGER, INTENT(IN) :: jmax

        !> First changed y-cell index.
        INTEGER, INTENT(IN) :: kmin

        !> Last changed y-cell index.
        INTEGER, INTENT(IN) :: kmax

        !> True if the proposed update was accepted.
        LOGICAL, INTENT(OUT) :: accepted

        !> Horizontal x-cell or vertex index in the current grid traversal.
        INTEGER :: j

        !> Horizontal y-cell or vertex index in the current grid traversal.
        INTEGER :: k

        !> First adjacent x-cell index for a vertex or face.
        INTEGER :: jf

        !> Last adjacent x-cell index for a vertex or face.
        INTEGER :: jl

        !> First adjacent y-cell index for a vertex or face.
        INTEGER :: kf

        !> Last adjacent y-cell index for a vertex or face.
        INTEGER :: kl

        !> Number of cells contributing to the local vertex average.
        INTEGER :: nadj

        !> Interior stencil-center x index, clamped for boundary copies.
        INTEGER :: sj

        !> Interior stencil-center y index, clamped for boundary copies.
        INTEGER :: sk

        !> Five-point stencil index in the x direction.
        INTEGER :: kj

        !> Five-point stencil index in the y direction.
        INTEGER :: kk

        !> First x-cell index affected by the changed vertices.
        INTEGER :: cj0

        !> Last x-cell index affected by the changed vertices.
        INTEGER :: cj1

        !> First y-cell index affected by the changed vertices.
        INTEGER :: ck0

        !> Last y-cell index affected by the changed vertices.
        INTEGER :: ck1

        !> First x-cell index in the affected derivative patch.
        INTEGER :: dj0

        !> Last x-cell index in the affected derivative patch.
        INTEGER :: dj1

        !> First y-cell index in the affected derivative patch.
        INTEGER :: dk0

        !> Last y-cell index in the affected derivative patch.
        INTEGER :: dk1

        !> Cell-averaged bed-elevation rate projected to the current vertex [m/s].
        REAL(wp) :: delta

        !> Unnormalized first x-derivative stencil sum [m].
        REAL(wp) :: firstx

        !> Unnormalized first y-derivative stencil sum [m].
        REAL(wp) :: firsty

        !> Unnormalized second x-derivative stencil sum [m].
        REAL(wp) :: secondx

        !> Unnormalized second y-derivative stencil sum [m].
        REAL(wp) :: secondy

        !> Unnormalized mixed-derivative tensor-product stencil sum [m].
        REAL(wp) :: mixed

        !> Five-point first-derivative polynomial-fit stencil numerator weights [-].
        REAL(wp), PARAMETER :: c1(5)=[-2.0_wp,-1.0_wp,0.0_wp,1.0_wp,2.0_wp]

        !> Five-point second-derivative polynomial-fit stencil numerator weights [-].
        REAL(wp), PARAMETER :: c2(5)=[2.0_wp,-1.0_wp,-2.0_wp,-1.0_wp,2.0_wp]

        accepted=.FALSE.
        IF (.NOT.geometry_transaction_active) ERROR STOP 'local bed update requires Lie transaction'
        IF (jmin>jmax .OR. kmin>kmax) THEN
            accepted=.TRUE.
            RETURN
        END IF
        ! Reject nonfinite rates before modifying the authoritative bed vertices.
        IF (.NOT.ALL(ieee_is_finite(cell_rate(jmin:jmax,kmin:kmax)))) RETURN

        cj0=MAX(1,jmin-1); cj1=MIN(comp_cells_x,jmax+1)
        ck0=MAX(1,kmin-1); ck1=MIN(comp_cells_y,kmax+1)
        dj0=MAX(1,cj0-2); dj1=MIN(comp_cells_x,cj1+2)
        dk0=MAX(1,ck0-2); dk1=MIN(comp_cells_y,ck1+2)
        IF (dj0<=3) dj0=1
        IF (dj1>=comp_cells_x-2) dj1=comp_cells_x
        IF (dk0<=3) dk0=1
        IF (dk1>=comp_cells_y-2) dk1=comp_cells_y
        ! Short 2D and 1D grids use a global derivative reconstruction.
        IF (comp_cells_x<5 .OR. comp_cells_y<5) THEN
            dj0=1; dj1=comp_cells_x; dk0=1; dk1=comp_cells_y
        END IF
        IF (geometry_transaction_sparse) CALL capture_local_geometry( &
            jmin,jmax,kmin,kmax,cj0,cj1,ck0,ck1,dj0,dj1,dk0,dk1)

        ! Each vertex is owned by one iteration: no scatter, atomics or races.
        !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(jf,jl,kf,kl,nadj,delta)
        DO k=kmin,kmax+1
            DO j=jmin,jmax+1
                jf=MAX(1,j-1); jl=MIN(comp_cells_x,j)
                kf=MAX(1,k-1); kl=MIN(comp_cells_y,k)
                nadj=(jl-jf+1)*(kl-kf+1)
                delta=SUM(cell_rate(jf:jl,kf:kl))/REAL(nadj,wp)
                B_vertex(j,k)=B_vertex(j,k)+dt*delta
            END DO
        END DO
        !$OMP END PARALLEL DO

        ! Recompute the Q1 elevations that depend on touched vertices.
        cj0=MAX(1,jmin-1); cj1=MIN(comp_cells_x,jmax+1)
        ck0=MAX(1,kmin-1); ck1=MIN(comp_cells_y,kmax+1)
        !$OMP PARALLEL DO COLLAPSE(2)
        DO k=ck0,ck1
            DO j=cj0,cj1
                B_cent(j,k)=0.25_wp*(B_vertex(j,k)+B_vertex(j+1,k)+ &
                    B_vertex(j,k+1)+B_vertex(j+1,k+1))
            END DO
        END DO
        !$OMP END PARALLEL DO
        !$OMP PARALLEL DO COLLAPSE(2)
        DO k=ck0,ck1
            DO j=jmin,jmax+1
                B_face_x(j,k)=0.5_wp*(B_vertex(j,k)+B_vertex(j,k+1))
            END DO
        END DO
        !$OMP END PARALLEL DO
        !$OMP PARALLEL DO COLLAPSE(2)
        DO k=kmin,kmax+1
            DO j=cj0,cj1
                B_face_y(j,k)=0.5_wp*(B_vertex(j,k)+B_vertex(j+1,k))
            END DO
        END DO
        !$OMP END PARALLEL DO

        ! Short and 1D grids use the established special stencils.
        IF (comp_cells_x<5 .OR. comp_cells_y<5) THEN
            CALL topography_reconstruction
            accepted=topography_geometry_is_finite()
            RETURN
        END IF

        ! A changed Q1 cell can affect LS derivatives two cells away.
        ! Boundary halo values are copies of the nearest interior stencil;
        ! clamp source indices exactly as copy_derivative_halo_x/y do.
        dj0=MAX(1,cj0-2); dj1=MIN(comp_cells_x,cj1+2)
        dk0=MAX(1,ck0-2); dk1=MIN(comp_cells_y,ck1+2)
        ! Boundary extrapolation can extend an affected interior derivative to
        ! both halo rows/columns. Include those copies in the local workset.
        IF (dj0<=3) dj0=1
        IF (dj1>=comp_cells_x-2) dj1=comp_cells_x
        IF (dk0<=3) dk0=1
        IF (dk1>=comp_cells_y-2) dk1=comp_cells_y
        !$OMP PARALLEL DO COLLAPSE(2) &
        !$OMP& PRIVATE(sj,sk,kj,kk,firstx,firsty,secondx,secondy,mixed)
        DO k=dk0,dk1
            DO j=dj0,dj1
                sj=MAX(3,MIN(comp_cells_x-2,j))
                sk=MAX(3,MIN(comp_cells_y-2,k))
                firstx=0.0_wp; secondx=0.0_wp
                firsty=0.0_wp; secondy=0.0_wp; mixed=0.0_wp
                DO kj=1,5
                    firstx=firstx+c1(kj)*B_cent(sj+kj-3,sk)
                    secondx=secondx+c2(kj)*B_cent(sj+kj-3,sk)
                END DO
                DO kk=1,5
                    firsty=firsty+c1(kk)*B_cent(sj,sk+kk-3)
                    secondy=secondy+c2(kk)*B_cent(sj,sk+kk-3)
                END DO
                DO kk=1,5
                    DO kj=1,5
                        mixed=mixed+c1(kj)*c1(kk)*B_cent(sj+kj-3,sk+kk-3)
                    END DO
                END DO
                B_prime_x_geom(j,k)=firstx/(10.0_wp*dx)
                B_prime_y_geom(j,k)=firsty/(10.0_wp*dy)
                B_second_xx_geom(j,k)=secondx/(7.0_wp*dx**2)
                B_second_yy_geom(j,k)=secondy/(7.0_wp*dy**2)
                B_second_xy_geom(j,k)=mixed/((10.0_wp*dx)*(10.0_wp*dy))
            END DO
        END DO
        !$OMP END PARALLEL DO

        IF (slope_correction_flag) THEN
            !$OMP PARALLEL DO COLLAPSE(2)
            DO k=dk0,dk1
                DO j=dj0,dj1
                    grav_coeff(j,k)=1.0_wp/(1.0_wp+B_prime_x_geom(j,k)**2+ &
                        B_prime_y_geom(j,k)**2)
                END DO
            END DO
            !$OMP END PARALLEL DO
            !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(jf,jl)
            DO k=dk0,dk1
                DO j=dj0,MIN(comp_interfaces_x,dj1+1)
                    jf=MAX(1,j-1); jl=MIN(comp_cells_x,j)
                    IF (jf==jl) THEN
                        grav_coeff_stag_x(j,k)=grav_coeff(jf,k)
                    ELSE
                        grav_coeff_stag_x(j,k)=0.5_wp*(grav_coeff(jf,k)+grav_coeff(jl,k))
                    END IF
                END DO
            END DO
            !$OMP END PARALLEL DO
            !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(kf,kl)
            DO k=dk0,MIN(comp_interfaces_y,dk1+1)
                DO j=dj0,dj1
                    kf=MAX(1,k-1); kl=MIN(comp_cells_y,k)
                    IF (kf==kl) THEN
                        grav_coeff_stag_y(j,k)=grav_coeff(j,kf)
                    ELSE
                        grav_coeff_stag_y(j,k)=0.5_wp*(grav_coeff(j,kf)+grav_coeff(j,kl))
                    END IF
                END DO
            END DO
            !$OMP END PARALLEL DO
        END IF

        ! Verify all changed fields, not just the nodal bed. No global scan.
        accepted=ALL(ieee_is_finite(B_vertex(jmin:jmax+1,kmin:kmax+1))) .AND. &
            ALL(ieee_is_finite(B_cent(cj0:cj1,ck0:ck1))) .AND. &
            ALL(ieee_is_finite(B_face_x(jmin:jmax+1,ck0:ck1))) .AND. &
            ALL(ieee_is_finite(B_face_y(cj0:cj1,kmin:kmax+1))) .AND. &
            ALL(ieee_is_finite(B_prime_x_geom(dj0:dj1,dk0:dk1))) .AND. &
            ALL(ieee_is_finite(B_prime_y_geom(dj0:dj1,dk0:dk1))) .AND. &
            ALL(ieee_is_finite(B_second_xx_geom(dj0:dj1,dk0:dk1))) .AND. &
            ALL(ieee_is_finite(B_second_yy_geom(dj0:dj1,dk0:dk1))) .AND. &
            ALL(ieee_is_finite(B_second_xy_geom(dj0:dj1,dk0:dk1))) .AND. &
            ALL(ieee_is_finite(grav_coeff(dj0:dj1,dk0:dk1))) .AND. &
            ALL(ieee_is_finite(grav_coeff_stag_x(dj0:MIN(comp_interfaces_x,dj1+1),dk0:dk1))) .AND. &
            ALL(ieee_is_finite(grav_coeff_stag_y(dj0:dj1,dk0:MIN(comp_interfaces_y,dk1+1))))
    END SUBROUTINE apply_local_bed_rate

    !> @brief Derive face/cell elevations and geometric derivatives from B_vertex.
    !> @details Average the two bounding vertices at each face and the four vertices at
    !> each cell centre. Internal faces have one shared stored elevation; no
    !> smoothing or independent cell-side terrain representation is introduced.
    SUBROUTINE derive_topography_from_vertices

    IMPLICIT NONE

        B_face_x(:,:) = 0.5_wp * ( B_vertex(:,1:comp_cells_y)                                                          &
            + B_vertex(:,2:comp_interfaces_y) )
        B_face_y(:,:) = 0.5_wp * ( B_vertex(1:comp_cells_x,:)                                                          &
            + B_vertex(2:comp_interfaces_x,:) )

        B_cent(:,:) = 0.25_wp * ( B_vertex(1:comp_cells_x,1:comp_cells_y)                                              &
            + B_vertex(2:comp_interfaces_x,1:comp_cells_y)                                                             &
            + B_vertex(1:comp_cells_x,2:comp_interfaces_y)                                                             &
            + B_vertex(2:comp_interfaces_x,2:comp_interfaces_y) )

    END SUBROUTINE derive_topography_from_vertices

    !******************************************************************************
    !> \brief Average adjacent cell values onto the shared vertex grid.
    !> @details Gather adjacent cell values at each vertex, including fewer cells on domain
    !> boundaries. On a uniform grid this mass-lumped Q1 projection preserves the
    !> domain integral when averaged back to cell centres. Each vertex has one writer.
    !>
    !> Each vertex receives the arithmetic mean of all adjacent physical cells.
    !> This is the uniform-grid Q1 mass-lumped projection. It preserves the
    !> domain integral when the projected nodal field is averaged back to cells.
    !>
    !> \param[in] cell_field Cell-centered scalar proposal to be projected to the nodal grid.
    !> \param[out] vertex_field Vertex values obtained from the adjacent cells, including one-sided
    !>                          boundaries.
    !******************************************************************************

    SUBROUTINE project_cell_field_to_vertices( cell_field, vertex_field )

    IMPLICIT NONE

        !> Cell-centered scalar proposal to be projected to the nodal grid.
        REAL(wp), INTENT(IN) :: cell_field(comp_cells_x,comp_cells_y)

        !> Vertex values obtained from the adjacent cells, including one-sided boundaries.
        REAL(wp), INTENT(OUT) :: vertex_field(comp_interfaces_x,comp_interfaces_y)

        !> Horizontal x-cell or vertex index in the current grid traversal.
        INTEGER :: j

        !> Horizontal y-cell or vertex index in the current grid traversal.
        INTEGER :: k

        !> First x index of cells adjacent to the current vertex.
        INTEGER :: j_first

        !> Last x index of cells adjacent to the current vertex.
        INTEGER :: j_last

        !> First y index of cells adjacent to the current vertex.
        INTEGER :: k_first

        !> Last y index of cells adjacent to the current vertex.
        INTEGER :: k_last

        !> Number of cells participating in the vertex average.
        INTEGER :: adjacent_cells

        ! Gather at vertices instead of scattering from cells. This is race-free,
        ! needs no temporary weights, and gives bitwise-identical results for any
        ! OpenMP thread count because each vertex is evaluated by one iteration.
        !$OMP PARALLEL DO COLLAPSE(2)                                             &
        !$OMP & PRIVATE(j_first,j_last,k_first,k_last,adjacent_cells)
        DO k = 1, comp_interfaces_y

            DO j = 1, comp_interfaces_x
                j_first = MAX(1,j-1)
                j_last = MIN(comp_cells_x,j)
                k_first = MAX(1,k-1)
                k_last = MIN(comp_cells_y,k)
                adjacent_cells = (j_last-j_first+1) * (k_last-k_first+1)
                vertex_field(j,k) = SUM(cell_field(j_first:j_last,k_first:k_last))                                     &
                    / REAL(adjacent_cells,wp)

            END DO

        END DO
        !$OMP END PARALLEL DO

    END SUBROUTINE project_cell_field_to_vertices

    !******************************************************************************
    !> @brief Start a full or sparse geometry-only transaction.
    !> @details Reject nested or uninitialized transactions. Full mode saves the nodal and
    !> derived fields immediately; sparse mode defers the snapshot until a local
    !> update identifies its affected patch. This API supports geometry-only rollback,
    !> not recoverable production Lie timestepping.
    !> @param[in] sparse Optional flag to defer snapshotting until a local update.
    SUBROUTINE begin_geometry_transaction(sparse)

        !> Optional flag to defer snapshotting until a local update.
        LOGICAL, OPTIONAL, INTENT(IN) :: sparse
        IF (geometry_transaction_active)                                                                               &
            ERROR STOP 'nested geometry transaction'
        IF (.NOT.ALLOCATED(B_vertex))                                                                                  &
            ERROR STOP 'geometry transaction started before initialization'
        geometry_transaction_sparse=.FALSE.
        IF (PRESENT(sparse)) geometry_transaction_sparse=sparse
        geometry_sparse_patch_saved=.FALSE.
        IF (geometry_transaction_sparse) THEN
            geometry_transaction_active=.TRUE.
            RETURN
        END IF
        lie_bed_before=B_vertex
        lie_cent_before=B_cent
        lie_face_x_before=B_face_x
        lie_face_y_before=B_face_y
        lie_slope_x_before=B_prime_x_geom
        lie_slope_y_before=B_prime_y_geom
        lie_curvature_xx_before=B_second_xx_geom
        lie_curvature_yy_before=B_second_yy_geom
        lie_curvature_xy_before=B_second_xy_geom
        lie_gravity_before=grav_coeff
        lie_gravity_x_before=grav_coeff_stag_x
        lie_gravity_y_before=grav_coeff_stag_y
        geometry_transaction_active=.TRUE.
    END SUBROUTINE begin_geometry_transaction

    !> Preserve only the fields potentially changed by the local Q1/LS update.
    !> Fields are captured before the first write, once per Lie transaction.
    !> @brief Save the geometry patch before a candidate local bed update.
    !> @details Capture the nodal, Q1 centre/face and derivative/metric patches before the
    !> first sparse update. The three boxes differ because the derivative stencil
    !> extends beyond the cells sharing changed vertices. Reject a second capture.
    !> @param[in] j0 First x-cell index of the geometry patch.
    !> @param[in] j1 Last x-cell index of the geometry patch.
    !> @param[in] k0 First y-cell index of the geometry patch.
    !> @param[in] k1 Last y-cell index of the geometry patch.
    !> @param[in] cj0 cj0 argument of capture_local_geometry.
    !> @param[in] cj1 cj1 argument of capture_local_geometry.
    !> @param[in] ck0 ck0 argument of capture_local_geometry.
    !> @param[in] ck1 ck1 argument of capture_local_geometry.
    !> @param[in] dj0 dj0 argument of capture_local_geometry.
    !> @param[in] dj1 dj1 argument of capture_local_geometry.
    !> @param[in] dk0 dk0 argument of capture_local_geometry.
    !> @param[in] dk1 dk1 argument of capture_local_geometry.
    SUBROUTINE capture_local_geometry(j0,j1,k0,k1,cj0,cj1,ck0,ck1,dj0,dj1,dk0,dk1)

        !> First x-cell index of the geometry patch.
        INTEGER, INTENT(IN) :: j0

        !> Last x-cell index of the geometry patch.
        INTEGER, INTENT(IN) :: j1

        !> First y-cell index of the geometry patch.
        INTEGER, INTENT(IN) :: k0

        !> Last y-cell index of the geometry patch.
        INTEGER, INTENT(IN) :: k1

        !> cj0 argument of capture_local_geometry.
        INTEGER, INTENT(IN) :: cj0

        !> cj1 argument of capture_local_geometry.
        INTEGER, INTENT(IN) :: cj1

        !> ck0 argument of capture_local_geometry.
        INTEGER, INTENT(IN) :: ck0

        !> ck1 argument of capture_local_geometry.
        INTEGER, INTENT(IN) :: ck1

        !> dj0 argument of capture_local_geometry.
        INTEGER, INTENT(IN) :: dj0

        !> dj1 argument of capture_local_geometry.
        INTEGER, INTENT(IN) :: dj1

        !> dk0 argument of capture_local_geometry.
        INTEGER, INTENT(IN) :: dk0

        !> dk1 argument of capture_local_geometry.
        INTEGER, INTENT(IN) :: dk1
        IF (geometry_sparse_patch_saved) ERROR STOP 'nested local geometry update'
        patch_j0=j0; patch_j1=j1; patch_k0=k0; patch_k1=k1
        patch_cj0=cj0; patch_cj1=cj1; patch_ck0=ck0; patch_ck1=ck1
        patch_dj0=dj0; patch_dj1=dj1; patch_dk0=dk0; patch_dk1=dk1
        lie_bed_before=B_vertex(j0:j1+1,k0:k1+1)
        lie_cent_before=B_cent(cj0:cj1,ck0:ck1)
        lie_face_x_before=B_face_x(j0:j1+1,ck0:ck1)
        lie_face_y_before=B_face_y(cj0:cj1,k0:k1+1)
        lie_slope_x_before=B_prime_x_geom(dj0:dj1,dk0:dk1)
        lie_slope_y_before=B_prime_y_geom(dj0:dj1,dk0:dk1)
        lie_curvature_xx_before=B_second_xx_geom(dj0:dj1,dk0:dk1)
        lie_curvature_yy_before=B_second_yy_geom(dj0:dj1,dk0:dk1)
        lie_curvature_xy_before=B_second_xy_geom(dj0:dj1,dk0:dk1)
        lie_gravity_before=grav_coeff(dj0:dj1,dk0:dk1)
        lie_gravity_x_before=grav_coeff_stag_x(dj0:MIN(comp_interfaces_x,dj1+1),dk0:dk1)
        lie_gravity_y_before=grav_coeff_stag_y(dj0:dj1,dk0:MIN(comp_interfaces_y,dk1+1))
        geometry_sparse_patch_saved=.TRUE.
    END SUBROUTINE capture_local_geometry

    !> Accept geometric changes and discard the pre-transaction snapshot.
    !> @brief Accept updated geometry and release the saved transaction snapshot.
    !> @details Require an active transaction and discard its saved fields, retaining the
    !> current nodal bed and derived caches. Does not advance the fluid state.
    SUBROUTINE commit_geometry_transaction
        IF (.NOT.geometry_transaction_active)                                                                          &
            ERROR STOP 'no geometry transaction to commit'
        CALL clear_geometry_transaction
    END SUBROUTINE commit_geometry_transaction

    !> Restore the original bed and derived geometric fields on rejection.
    !> @brief Restore geometry saved before the rejected bed transaction.
    !> @details Restore the saved full geometry or sparse patch exactly, including cached
    !> metrics, then clear the transaction. An inactive transaction is a no-op.
    !> This helper does not restore fluid, substrate or stochastic inventories.
    SUBROUTINE rollback_geometry_transaction
        IF (.NOT.geometry_transaction_active) RETURN
        IF (geometry_transaction_sparse) THEN
            IF (geometry_sparse_patch_saved) THEN
                B_vertex(patch_j0:patch_j1+1,patch_k0:patch_k1+1)=lie_bed_before
                B_cent(patch_cj0:patch_cj1,patch_ck0:patch_ck1)=lie_cent_before
                B_face_x(patch_j0:patch_j1+1,patch_ck0:patch_ck1)=lie_face_x_before
                B_face_y(patch_cj0:patch_cj1,patch_k0:patch_k1+1)=lie_face_y_before
                B_prime_x_geom(patch_dj0:patch_dj1,patch_dk0:patch_dk1)=lie_slope_x_before
                B_prime_y_geom(patch_dj0:patch_dj1,patch_dk0:patch_dk1)=lie_slope_y_before
                B_second_xx_geom(patch_dj0:patch_dj1,patch_dk0:patch_dk1)=lie_curvature_xx_before
                B_second_yy_geom(patch_dj0:patch_dj1,patch_dk0:patch_dk1)=lie_curvature_yy_before
                B_second_xy_geom(patch_dj0:patch_dj1,patch_dk0:patch_dk1)=lie_curvature_xy_before
                grav_coeff(patch_dj0:patch_dj1,patch_dk0:patch_dk1)=lie_gravity_before
                grav_coeff_stag_x(patch_dj0:MIN(comp_interfaces_x,patch_dj1+1), &
                    patch_dk0:patch_dk1)=lie_gravity_x_before
                grav_coeff_stag_y(patch_dj0:patch_dj1, &
                    patch_dk0:MIN(comp_interfaces_y,patch_dk1+1))=lie_gravity_y_before
            END IF
            CALL clear_geometry_transaction
            RETURN
        END IF
        B_vertex=lie_bed_before
        ! Restore the exact pre-step caches: reconstruction itself may have failed.
        B_cent=lie_cent_before
        B_face_x=lie_face_x_before
        B_face_y=lie_face_y_before
        B_prime_x_geom=lie_slope_x_before
        B_prime_y_geom=lie_slope_y_before
        B_second_xx_geom=lie_curvature_xx_before
        B_second_yy_geom=lie_curvature_yy_before
        B_second_xy_geom=lie_curvature_xy_before
        grav_coeff=lie_gravity_before
        grav_coeff_stag_x=lie_gravity_x_before
        grav_coeff_stag_y=lie_gravity_y_before
        CALL clear_geometry_transaction
    END SUBROUTINE rollback_geometry_transaction

    !> @brief Release saved geometry patches and reset transaction flags.
    !> @details Deallocate allocated snapshot arrays and reset transaction flags without
    !> changing the current bed or its derived fields.
    SUBROUTINE clear_geometry_transaction
        IF (ALLOCATED(lie_bed_before)) DEALLOCATE(lie_bed_before)
        IF (ALLOCATED(lie_cent_before)) DEALLOCATE(lie_cent_before)
        IF (ALLOCATED(lie_face_x_before)) DEALLOCATE(lie_face_x_before)
        IF (ALLOCATED(lie_face_y_before)) DEALLOCATE(lie_face_y_before)
        IF (ALLOCATED(lie_slope_x_before)) DEALLOCATE(lie_slope_x_before)
        IF (ALLOCATED(lie_slope_y_before)) DEALLOCATE(lie_slope_y_before)
        IF (ALLOCATED(lie_curvature_xx_before)) DEALLOCATE(lie_curvature_xx_before)
        IF (ALLOCATED(lie_curvature_yy_before)) DEALLOCATE(lie_curvature_yy_before)
        IF (ALLOCATED(lie_curvature_xy_before)) DEALLOCATE(lie_curvature_xy_before)
        IF (ALLOCATED(lie_gravity_before)) DEALLOCATE(lie_gravity_before)
        IF (ALLOCATED(lie_gravity_x_before)) DEALLOCATE(lie_gravity_x_before)
        IF (ALLOCATED(lie_gravity_y_before)) DEALLOCATE(lie_gravity_y_before)
        geometry_transaction_active=.FALSE.
        geometry_transaction_sparse=.FALSE.
        geometry_sparse_patch_saved=.FALSE.
    END SUBROUTINE clear_geometry_transaction

    !> @brief Recompute cell/face geometry from the accepted terrain vertices.
    !> @details Derive shared Q1 elevations first, then reconstruct filtered derivatives and
    !> large-slope gravity factors. The accepted nodal bed is read-only throughout.
    SUBROUTINE refresh_topography_geometry

    IMPLICIT NONE

        ! Refresh shared Q1 elevations first. The derivative filter acts on the
        ! derived bed only; it must never overwrite the authoritative B_vertex.
        CALL derive_topography_from_vertices
        CALL topography_reconstruction

    END SUBROUTINE refresh_topography_geometry

    !******************************************************************************
    !> \brief Compute filtered bed slopes, curvatures and large-slope gravity coefficients.
    !> @details Use the five-point least-squares first- and second-derivative stencils on
    !> cell-centre elevations, with the mixed derivative from their tensor product.
    !> Copy the nearest resolved derivatives into the boundary halo. Degenerate axes
    !> have zero derivatives; short 1D grids use the reduced polynomial fit. Update
    !> centre and face slope metrics without modifying the Q1 terrain.
    !
    !> A five-point polynomial least-squares filter computes the first and
    !> second bed derivatives at cell centers. The two-cell boundary band uses
    !> zero-order extrapolation from the nearest filtered interior value. The
    !> resulting slopes define the large-slope gravity correction at centers
    !> and shared Cartesian faces.
    !> In 1D the inactive and mixed derivatives are zero. Lines shorter than
    !> five cells use a degree min(2,n-1) least-squares fit over their available
    !> centers; a single cell has no resolved slope or curvature.
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 2019/11/08
    !>
    !> \note Reads B_cent, grid spacing and slope_correction_flag. Writes filtered derivative arrays
    !>       and G at cell centres/shared faces; it does not change B_vertex.
    !******************************************************************************

    SUBROUTINE topography_reconstruction

    USE parameters_2d, ONLY : slope_correction_flag

    IMPLICIT NONE

        !> Horizontal x-cell or vertex index in the current grid traversal.
        INTEGER :: j

        !> Horizontal y-cell or vertex index in the current grid traversal.
        INTEGER :: k

        !> Five-point stencil index in the y direction.
        INTEGER :: kk

        !> Five-point stencil index in the x direction.
        INTEGER :: kj

        !> Mixed-derivative stencil numerator accumulated at the current cell [m].
        REAL(wp) :: weighted_sum
        ! Thread-private scalar stores preserve the 1D stencil accumulation
        ! sequence even when -Ofast would vectorize/reassociate OpenMP chunks.

        !> Thread-private one-dimensional first-derivative numerator [m].
        REAL(wp), VOLATILE :: first_derivative_sum

        !> Thread-private one-dimensional second-derivative numerator [m].
        REAL(wp), VOLATILE :: second_derivative_sum

        ! Five-point polynomial-fit coefficients differentiate the bed without
        ! changing the Q1 elevations used by HP-PCCU. These filtered derivatives
        ! enter large-slope/curvature corrections and local rheology instead.
        ! 1D Coefficients for 1st derivative: [-2, -1, 0, 1, 2]

        !> Five-point first-derivative polynomial-fit stencil numerator weights [-].
        REAL(wp), PARAMETER :: c1(5) = [ -2.0_wp, -1.0_wp, 0.0_wp, 1.0_wp, 2.0_wp ]

        !> First x-derivative stencil denominator [m].
        REAL(wp) :: norm1_x

        !> First y-derivative stencil denominator [m].
        REAL(wp) :: norm1_y

        ! 1D Coefficients for 2nd derivative: [2, -1, -2, -1, 2]

        !> Five-point second-derivative polynomial-fit stencil numerator weights [-].
        REAL(wp), PARAMETER :: c2(5) = [ 2.0_wp, -1.0_wp, -2.0_wp, -1.0_wp, 2.0_wp ]

        !> Second x-derivative stencil denominator [m2].
        REAL(wp) :: norm2_x

        !> Second y-derivative stencil denominator [m2].
        REAL(wp) :: norm2_y

        !> Mixed-derivative stencil denominator [m2].
        REAL(wp) :: norm_xy

        norm1_x = 10.0_wp * dx
        norm1_y = 10.0_wp * dy
        norm2_x = 7.0_wp * dx**2
        norm2_y = 7.0_wp * dy**2
        norm_xy = (10.0_wp * dx) * (10.0_wp * dy)

        ! Degenerate grids have no derivative in the inactive direction. Clear
        ! every cache explicitly so repeated bed refreshes cannot retain old data.
        IF ( MIN(comp_cells_x,comp_cells_y) .EQ. 1 ) THEN
            B_prime_x_geom = 0.0_wp
            B_prime_y_geom = 0.0_wp
            B_second_xx_geom = 0.0_wp
            B_second_yy_geom = 0.0_wp
            B_second_xy_geom = 0.0_wp

        END IF

        IF ( comp_cells_y .EQ. 1 ) THEN

            k = 1

            IF (comp_cells_x .LT. 5) CALL reconstruct_short_1d_line(                                                   &
                B_cent(:,k),dx,B_prime_x_geom(:,k),B_second_xx_geom(:,k))

            ! Keep scalar stencil accumulation independent of OpenMP chunk sizes.
            ! Only the 1D accumulators are volatile; 2D kernels are unchanged.
            !$OMP PARALLEL DO PRIVATE(j,kj,first_derivative_sum,second_derivative_sum)
            DO j = 3, comp_cells_x - 2

                first_derivative_sum = 0.0_wp
                second_derivative_sum = 0.0_wp
                B_prime_y_geom(j,k)   = 0.0_wp
                B_second_yy_geom(j,k) = 0.0_wp

                DO kj = 1, 5 ! Stencil in x-direction

                    first_derivative_sum = first_derivative_sum + c1(kj) * B_cent(j + kj - 3, k)
                    second_derivative_sum = second_derivative_sum + c2(kj) * B_cent(j + kj - 3, k)

                END DO

                B_prime_x_geom(j,k)   = first_derivative_sum / norm1_x
                B_prime_y_geom(j,k)   = B_prime_y_geom(j,k)   / norm1_y
                B_second_xx_geom(j,k) = second_derivative_sum / norm2_x
                B_second_yy_geom(j,k) = B_second_yy_geom(j,k) / norm2_y

                B_second_xy_geom(j,k) = 0.0_wp

            END DO
            !$OMP END PARALLEL DO

        ELSEIF ( comp_cells_x .EQ. 1 ) THEN

            j = 1
            IF (comp_cells_y .LT. 5) CALL reconstruct_short_1d_line(                                                   &
                B_cent(j,:),dy,B_prime_y_geom(j,:),B_second_yy_geom(j,:))
            ! The rotated 1D kernel uses the same coefficients and accumulation
            ! order as x. Do not read a nonexistent third x column on this grid.
            !$OMP PARALLEL DO PRIVATE(k,kk,first_derivative_sum,second_derivative_sum)
            DO k = 3, comp_cells_y - 2
                first_derivative_sum = 0.0_wp
                second_derivative_sum = 0.0_wp

                DO kk = 1, 5
                    first_derivative_sum = first_derivative_sum + c1(kk) * B_cent(j,k+kk-3)
                    second_derivative_sum = second_derivative_sum + c2(kk) * B_cent(j,k+kk-3)

                END DO

                B_prime_y_geom(j,k) = first_derivative_sum / norm1_y
                B_second_yy_geom(j,k) = second_derivative_sum / norm2_y

            END DO
            !$OMP END PARALLEL DO

        END IF

        !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(j,k,kj,kk,weighted_sum)
        DO k = 3, comp_cells_y - 2

            DO j = 3, comp_cells_x - 2

                ! --- Pure derivatives (xx and yy) ---
                B_prime_x_geom(j,k)   = 0.0_wp
                B_prime_y_geom(j,k)   = 0.0_wp
                B_second_xx_geom(j,k) = 0.0_wp
                B_second_yy_geom(j,k) = 0.0_wp

                DO kj = 1, 5 ! Stencil in x-direction
                    B_prime_x_geom(j,k)   = B_prime_x_geom(j,k)   + c1(kj) * B_cent(j + kj - 3, k)
                    B_second_xx_geom(j,k) = B_second_xx_geom(j,k) + c2(kj) * B_cent(j + kj - 3, k)

                END DO

                DO kk = 1, 5 ! Stencil in y-direction
                    B_prime_y_geom(j,k)   = B_prime_y_geom(j,k)   + c1(kk) * B_cent(j, k + kk - 3)
                    B_second_yy_geom(j,k) = B_second_yy_geom(j,k) + c2(kk) * B_cent(j, k + kk - 3)

                END DO

                B_prime_x_geom(j,k)   = B_prime_x_geom(j,k)   / norm1_x
                B_prime_y_geom(j,k)   = B_prime_y_geom(j,k)   / norm1_y
                B_second_xx_geom(j,k) = B_second_xx_geom(j,k) / norm2_x
                B_second_yy_geom(j,k) = B_second_yy_geom(j,k) / norm2_y

                ! --- Mixed derivative (xy) using a 2D kernel ---
                ! The kernel is the outer product of the 1D first derivative kernels.
                weighted_sum = 0.0_wp

                DO kk = 1, 5 ! Stencil in y-direction

                    DO kj = 1, 5 ! Stencil in x-direction
                        weighted_sum = weighted_sum + c1(kj) * c1(kk) * B_cent(j + kj - 3, k + kk - 3)

                    END DO

                END DO

                B_second_xy_geom(j,k) = weighted_sum / norm_xy

            END DO

        END DO
        !$OMP END PARALLEL DO

        !=======================================================================
        !  2. HANDLE BOUNDARY CELLS
        !     The derivatives in the 2-cell-wide border cannot be computed with
        !     the full 5-point stencil. A simple and robust strategy is to
        !     extrapolate the values from the nearest valid interior cell.
        !     This is a zero-order extrapolation (copying).
        !=======================================================================

        ! --- Handle left and right boundaries (columns j=1, 2, comp_cells_x-1, comp_cells_x) ---
        IF (comp_cells_x .GE. 5) THEN
            CALL copy_derivative_halo_x

        END IF

        IF ( comp_cells_y .GE. 5 ) THEN

            CALL copy_derivative_halo_y

        END IF

        IF ( slope_correction_flag ) THEN

            ! Calculate grav_coeff using the retained LS first derivatives.
            grav_coeff = 1.0_wp / ( 1.0_wp + B_prime_x_geom**2 + B_prime_y_geom**2 )

            ! Interpolate the cell coefficient to the shared Cartesian faces.
            grav_coeff_stag_x(1,:) = grav_coeff(1,:)
            grav_coeff_stag_x(2:comp_interfaces_x-1,:) = 0.5_wp *                                                      &
                ( grav_coeff(1:comp_cells_x-1,:) + grav_coeff(2:comp_cells_x,:) )
            grav_coeff_stag_x(comp_interfaces_x,:) = grav_coeff(comp_cells_x,:)

            grav_coeff_stag_y(:,1) = grav_coeff(:,1)
            grav_coeff_stag_y(:,2:comp_interfaces_y-1) = 0.5_wp *                                                      &
                ( grav_coeff(:,1:comp_cells_y-1) + grav_coeff(:,2:comp_cells_y) )
            grav_coeff_stag_y(:,comp_interfaces_y) = grav_coeff(:,comp_cells_y)

        ELSE

            grav_coeff = 1.0_wp

            grav_coeff_stag_x = 1.0_wp
            grav_coeff_stag_y = 1.0_wp

        END IF

        RETURN

    END SUBROUTINE topography_reconstruction

    !> \brief Fit a resolved polynomial on a one-dimensional line shorter than five cells.
    !> \details Symmetric centered coordinates separate the linear term from the
    !> quadratic term. One cell returns zero, two resolve a line, and three/four
    !> resolve a quadratic. This fallback does not replace the five-point filter.
    !> \param[in] bed Cell-center bed elevations [m], with one through four entries.
    !> \param[in] spacing Uniform positive cell spacing [m].
    !> \param[out] first Filtered first derivative at each available center.
    !> \param[out] second Filtered second derivative at each available center [m^-1].
    PURE SUBROUTINE reconstruct_short_1d_line(bed,spacing,first,second)

        !> Cell-center bed elevations [m], with one through four entries.
        REAL(wp), INTENT(IN) :: bed(:)

        !> Uniform positive cell spacing [m].
        REAL(wp), INTENT(IN) :: spacing

        !> Filtered first derivative at each available center.
        REAL(wp), INTENT(OUT) :: first(:)

        !> Filtered second derivative at each available center [m^-1].
        REAL(wp), INTENT(OUT) :: second(:)

        !> Centered coordinate of each bed sample [m].
        REAL(wp) :: coordinate(SIZE(bed))

        !> Centered quadratic polynomial basis orthogonal to the constant [m2].
        REAL(wp) :: quadratic_basis(SIZE(bed))

        !> Linear coefficient of the local bed fit [-].
        REAL(wp) :: linear

        !> Quadratic coefficient of the local bed fit [1/m].
        REAL(wp) :: quadratic

        !> Local index of a bed sample or traversal item.
        INTEGER :: i

        !> Number of samples in the short one-dimensional bed line.
        INTEGER :: n

        n = SIZE(bed)
        first = 0.0_wp; second = 0.0_wp
        ! A single bed sample defines neither a slope nor a curvature.
        IF (n .LE. 1) RETURN

        DO i=1,n
            coordinate(i) = (REAL(i-1,wp)-0.5_wp*REAL(n-1,wp))*spacing

        END DO

        linear = SUM(coordinate*bed)/SUM(coordinate**2)
        first = linear

        IF (n .GE. 3) THEN
            quadratic_basis = coordinate**2-SUM(coordinate**2)/REAL(n,wp)
            quadratic = SUM(quadratic_basis*bed)/SUM(quadratic_basis**2)
            first = linear+2.0_wp*quadratic*coordinate
            second = 2.0_wp*quadratic

        END IF
    END SUBROUTINE reconstruct_short_1d_line

    !> \brief Copy the nearest valid x-interior derivative values into both halos.
    !> @details Copy derivatives from the nearest valid x-interior column into the two
    !> boundary columns on either side. Use only on grids with resolved interior stencils.
    SUBROUTINE copy_derivative_halo_x

        !> Horizontal y-cell or vertex index in the current grid traversal.
        INTEGER :: k

        !$OMP PARALLEL DO PRIVATE(k)
        DO k = 1, comp_cells_y
            B_prime_x_geom(1,k)   = B_prime_x_geom(3,k)
            B_prime_x_geom(2,k)   = B_prime_x_geom(3,k)
            B_prime_y_geom(1,k)   = B_prime_y_geom(3,k)
            B_prime_y_geom(2,k)   = B_prime_y_geom(3,k)
            B_second_xx_geom(1,k) = B_second_xx_geom(3,k)
            B_second_xx_geom(2,k) = B_second_xx_geom(3,k)
            B_second_yy_geom(1,k) = B_second_yy_geom(3,k)
            B_second_yy_geom(2,k) = B_second_yy_geom(3,k)
            B_second_xy_geom(1,k) = B_second_xy_geom(3,k)
            B_second_xy_geom(2,k) = B_second_xy_geom(3,k)

            B_prime_x_geom(comp_cells_x-1,k) = B_prime_x_geom(comp_cells_x-2,k)
            B_prime_x_geom(comp_cells_x,k)   = B_prime_x_geom(comp_cells_x-2,k)
            B_prime_y_geom(comp_cells_x-1,k) = B_prime_y_geom(comp_cells_x-2,k)
            B_prime_y_geom(comp_cells_x,k)   = B_prime_y_geom(comp_cells_x-2,k)
            B_second_xx_geom(comp_cells_x-1,k) = B_second_xx_geom(comp_cells_x-2,k)
            B_second_xx_geom(comp_cells_x,k)   = B_second_xx_geom(comp_cells_x-2,k)
            B_second_yy_geom(comp_cells_x-1,k) = B_second_yy_geom(comp_cells_x-2,k)
            B_second_yy_geom(comp_cells_x,k)   = B_second_yy_geom(comp_cells_x-2,k)
            B_second_xy_geom(comp_cells_x-1,k) = B_second_xy_geom(comp_cells_x-2,k)
            B_second_xy_geom(comp_cells_x,k)   = B_second_xy_geom(comp_cells_x-2,k)

        END DO
        !$OMP END PARALLEL DO
    END SUBROUTINE copy_derivative_halo_x

    !> \brief Copy the nearest valid y-interior derivative values into both halos.
    !> @details Apply the corresponding zero-order y-boundary extrapolation using the
    !> nearest resolved derivative row; this does not change elevations.
    SUBROUTINE copy_derivative_halo_y

        !> Horizontal x-cell or vertex index in the current grid traversal.
        INTEGER :: j

        !$OMP PARALLEL DO PRIVATE(j)
        DO j = 1, comp_cells_x
            B_prime_x_geom(j,1)   = B_prime_x_geom(j,3)
            B_prime_x_geom(j,2)   = B_prime_x_geom(j,3)
            B_prime_y_geom(j,1)   = B_prime_y_geom(j,3)
            B_prime_y_geom(j,2)   = B_prime_y_geom(j,3)
            B_second_xx_geom(j,1) = B_second_xx_geom(j,3)
            B_second_xx_geom(j,2) = B_second_xx_geom(j,3)
            B_second_yy_geom(j,1) = B_second_yy_geom(j,3)
            B_second_yy_geom(j,2) = B_second_yy_geom(j,3)
            B_second_xy_geom(j,1) = B_second_xy_geom(j,3)
            B_second_xy_geom(j,2) = B_second_xy_geom(j,3)

            B_prime_x_geom(j,comp_cells_y-1) = B_prime_x_geom(j,comp_cells_y-2)
            B_prime_x_geom(j,comp_cells_y)   = B_prime_x_geom(j,comp_cells_y-2)
            B_prime_y_geom(j,comp_cells_y-1) = B_prime_y_geom(j,comp_cells_y-2)
            B_prime_y_geom(j,comp_cells_y)   = B_prime_y_geom(j,comp_cells_y-2)
            B_second_xx_geom(j,comp_cells_y-1) = B_second_xx_geom(j,comp_cells_y-2)
            B_second_xx_geom(j,comp_cells_y)   = B_second_xx_geom(j,comp_cells_y-2)
            B_second_yy_geom(j,comp_cells_y-1) = B_second_yy_geom(j,comp_cells_y-2)
            B_second_yy_geom(j,comp_cells_y)   = B_second_yy_geom(j,comp_cells_y-2)
            B_second_xy_geom(j,comp_cells_y-1) = B_second_xy_geom(j,comp_cells_y-2)
            B_second_xy_geom(j,comp_cells_y)   = B_second_xy_geom(j,comp_cells_y-2)

        END DO
        !$OMP END PARALLEL DO
    END SUBROUTINE copy_derivative_halo_y


    !-----------------------------------------------------------------------------
    !> \brief Bilinearly interpolate a scalar using one-dimensional coordinate arrays.
    !> @details Compute linear interpolation weights on uniformly spaced coordinate vectors,
    !> returning zero when either computed weight lies outside the unit interval.
    !> The caller must supply valid lower-side coordinates and at least two points
    !> along each interpolated axis; a singleton axis reduces to linear interpolation.
    !>
    !> Scalar interpolation (2D)
    !
    !> This subroutine interpolate the values of the  array f1, defined on the
    !> grid points (x1,y1), at the point (x2,y2). The value are saved in f2.
    !> In this case x1 and y1 are 1d arrays.
    !> \date OCTOBER 2016
    !>
    !> \param[in] x1 X coordinates of the original interpolation grid.
    !> \param[in] y1 Y coordinates of the original interpolation grid.
    !> \param[in] f1 Scalar values on the original grid.
    !> \param[in] x2 X coordinate of the requested interpolation point [m].
    !> \param[in] y2 Y coordinate of the requested interpolation point [m].
    !> \param[out] f2 Interpolated scalar value at (x2,y2).
    !-----------------------------------------------------------------------------

    SUBROUTINE interp_2d_scalarB(x1, y1, f1, x2, y2, f2)
    IMPLICIT NONE

        !> X coordinates of the original interpolation grid.
        REAL(wp), INTENT(IN), DIMENSION(:) :: x1

        !> Y coordinates of the original interpolation grid.
        REAL(wp), INTENT(IN), DIMENSION(:) :: y1

        !> Scalar values on the original grid.
        REAL(wp), INTENT(IN), DIMENSION(:,:) :: f1

        !> X coordinate of the requested interpolation point [m].
        REAL(wp), INTENT(IN) :: x2

        !> Y coordinate of the requested interpolation point [m].
        REAL(wp), INTENT(IN) :: y2

        !> Interpolated scalar value at (x2,y2).
        REAL(wp), INTENT(OUT) :: f2

        !> Source raster x index.
        INTEGER :: ix

        !> Source raster y index.
        INTEGER :: iy

        !> Dimensionless interpolation or cell-overlap weight in x.
        REAL(wp) :: alfa_x

        !> Dimensionless interpolation or cell-overlap weight in y.
        REAL(wp) :: alfa_y

        IF ( size(x1) .GT. 1 ) THEN

            ix = FLOOR( ( x2 - x1(1) ) / ( x1(2) - x1(1) ) ) + 1
            ix = MAX(0,MIN( ix , SIZE(x1)-1 ))
            alfa_x = ( x1(ix+1) - x2 ) / (  x1(ix+1) - x1(ix) )

        ELSE

            ix = 1
            alfa_x = 0.0_wp

        END IF

        IF ( size(y1) .GT. 1 ) THEN

            iy = FLOOR( ( y2 - y1(1) ) / ( y1(2) - y1(1) ) ) + 1
            iy = MAX(1,MIN( iy , SIZE(y1)-1 ))
            alfa_y = ( y1(iy+1) - y2 ) / (  y1(iy+1) - y1(iy) )

        ELSE

            iy = 1
            alfa_y = 0.0_wp

        END IF

        IF ( ( alfa_x .LT. 0.0_wp ) .OR. ( alfa_x .GT. 1.0_wp )                                                        &
            .OR. ( alfa_y .LT. 0.0_wp ) .OR. ( alfa_y .GT. 1.0_wp ) ) THEN

            f2 = 0.0_wp
            RETURN

        END IF


        IF ( size(x1) .EQ. 1 ) THEN

            f2 = alfa_y * f1(ix,iy) + ( 1.0_wp - alfa_y ) * f1(ix,iy+1)

        ELSEIF ( size(y1) .EQ. 1 ) THEN

            f2 = alfa_x * f1(ix,iy)  + ( 1.0_wp - alfa_x ) * f1(ix+1,iy)

        ELSE

            f2 = alfa_x * ( alfa_y * f1(ix,iy) + ( 1.0_wp - alfa_y ) * f1(ix,iy+1) )                                   &
                + ( 1.0_wp - alfa_x ) * ( alfa_y * f1(ix+1,iy) + ( 1.0_wp - alfa_y )                                   &
                * f1(ix+1,iy+1) )

        END IF

        RETURN

    END SUBROUTINE interp_2d_scalarB


    !-----------------------------------------------------------------------------
    !> \brief Average an input raster over one target control volume using overlap weights.
    !> @details Use input raster cell edges to identify overlapping cells and integrate each
    !> piecewise-constant value with the product of its x/y overlap fractions.
    !> Normalize by the full target-cell area, not the covered area. Requires positive
    !> cell widths and valid, consistently ordered regular raster edges.
    !>
    !> Scalar regrid (2D)
    !
    !> This subroutine interpolate the values of the  array f1, defined on the
    !> grid points (x1,y1), at the point (x2,y2). The value are saved in f2.
    !> In this case x1 and y1 are 1d arrays.
    !> \date OCTOBER 2016
    !>
    !> \param[in] xin X coordinates of the input raster grid [m].
    !> \param[in] yin Y coordinates of the input raster grid [m].
    !> \param[in] fin Input raster values to average over the target cell.
    !> \param[in] xl Left boundary of the target cell [m].
    !> \param[in] xr Right boundary of the target cell [m].
    !> \param[in] yl Lower boundary of the target cell [m].
    !> \param[in] yr Upper boundary of the target cell [m].
    !> \param[out] fout Overlap-weighted scalar average over the target cell.
    !-----------------------------------------------------------------------------

    SUBROUTINE regrid_scalar(xin, yin, fin, xl, xr , yl, yr, fout)
        IMPLICIT NONE

        !> X coordinates of the input raster grid [m].
        REAL(wp), INTENT(IN), DIMENSION(:) :: xin

        !> Y coordinates of the input raster grid [m].
        REAL(wp), INTENT(IN), DIMENSION(:) :: yin

        !> Input raster values to average over the target cell.
        REAL(wp), INTENT(IN), DIMENSION(:,:) :: fin

        !> Left boundary of the target cell [m].
        REAL(wp), INTENT(IN) :: xl

        !> Right boundary of the target cell [m].
        REAL(wp), INTENT(IN) :: xr

        !> Lower boundary of the target cell [m].
        REAL(wp), INTENT(IN) :: yl

        !> Upper boundary of the target cell [m].
        REAL(wp), INTENT(IN) :: yr

        !> Overlap-weighted scalar average over the target cell.
        REAL(wp), INTENT(OUT) :: fout

        !> Source raster x index.
        INTEGER :: ix

        !> Source raster y index.
        INTEGER :: iy

        !> Inclusive lower x index of overlapping source raster cells.
        INTEGER :: ix1

        !> Exclusive upper x index of overlapping source raster cells.
        INTEGER :: ix2

        !> Inclusive lower y index of overlapping source raster cells.
        INTEGER :: iy1

        !> Exclusive upper y index of overlapping source raster cells.
        INTEGER :: iy2

        !> Dimensionless interpolation or cell-overlap weight in x.
        REAL(wp) :: alfa_x

        !> Dimensionless interpolation or cell-overlap weight in y.
        REAL(wp) :: alfa_y

        !> Input raster cell width [m].
        REAL(wp) :: dXin

        !> Input raster cell height [m].
        REAL(wp) :: dYin

        !> Number of input raster cells in the x direction.
        INTEGER :: nXin

        !> Number of input raster cells in the y direction.
        INTEGER :: nYin

        ! Both counts refer to raster cells, not to the number of grid edges.
        nXin = SIZE(xin)-1
        nYin = SIZE(yin)-1

        dXin = xin(2) - xin(1)
        dYin = yin(2) - yin(1)

        ix1 = MAX(1,CEILING( ( xl - xin(1) ) / dXin ))
        ! The upper loop limits are exclusive, so the final cell needs nXin+1.
        ix2 = MIN(nXin+1,CEILING( ( xr -xin(1) ) / dXin )+1)

        iy1 = MAX(1,CEILING( ( yl - yin(1) ) / dYin ))
        iy2 = MIN(nYin+1,CEILING( ( yr - yin(1) ) / dYin ) + 1)

        fout = 0.0_wp

        ! Integrate overlap with the target control volume in each coordinate.
        DO ix=ix1,ix2-1

            alfa_x = ( MIN(xr,xin(ix+1)) - MAX(xl,xin(ix)) ) / ( xr - xl )

            DO iy=iy1,iy2-1

                alfa_y = ( MIN(yr,yin(iy+1)) - MAX(yl,yin(iy)) ) / ( yr - yl )

                fout = fout + alfa_x * alfa_y * fin(ix,iy)

            END DO

        END DO

    END SUBROUTINE regrid_scalar

    !******************************************************************************
    !> \brief Apply the configured slope limiter to a three-point stencil.
    !> @details Compute forward, backward and centred secants on distinct stencil coordinates.
    !> Select zero slope, minmod, superbee, generalized minmod, MC, centred or a
    !> one-sided secant according to the configured integer limiter. The caller
    !> must supply a supported selector; theta controls generalized minmod.
    !
    !> This subroutine limits the slope of the linear reconstruction of
    !> the physical variables, accordingly to the parameter "solve_limiter":\n
    !> - 'none'     => piecewise constant (zero slope);
    !> - 'minmod'   => minmod slope;
    !> - 'superbee' => superbee limiter (Roe, 1985);
    !> - 'van_leer' => monotonized central-difference limiter (van Leer, 1977)
    !> .
    !> \date 07/10/2016
    !> @author
    !> Mattia de' Michieli Vitturi
    !>
    !> \param[in] v Scalar values at the three stencil points.
    !> \param[in] z Coordinates of the three stencil points.
    !> \param[in] limiter Limiter selector; the supported cases are defined by this routine.
    !> \param[out] slope_lim Limited derivative along the stencil coordinate.
    !******************************************************************************

    PURE SUBROUTINE limit( v , z , limiter , slope_lim )

    USE parameters_2d, ONLY : theta

    IMPLICIT none

        !> Scalar values at the three stencil points.
        REAL(wp), INTENT(IN) :: v(3)

        !> Coordinates of the three stencil points.
        REAL(wp), INTENT(IN) :: z(3)

        !> Limiter selector; the supported cases are defined by this routine.
        INTEGER, INTENT(IN) :: limiter

        !> Limited derivative along the stencil coordinate.
        REAL(wp), INTENT(OUT) :: slope_lim

        !> One-sided slope between the central and positive-coordinate stencil samples.
        REAL(wp) :: a

        !> One-sided slope between the negative-coordinate and central stencil samples.
        REAL(wp) :: b

        !> Centered slope across the outer stencil samples.
        REAL(wp) :: c

        !> First superbee candidate slope.
        REAL(wp) :: sigma1

        !> Second superbee candidate slope.
        REAL(wp) :: sigma2

        a = ( v(3) - v(2) ) / ( z(3) - z(2) )
        b = ( v(2) - v(1) ) / ( z(2) - z(1) )
        c = ( v(3) - v(1) ) / ( z(3) - z(1) )

        SELECT CASE (limiter)

        CASE ( 0 )

            slope_lim = 0.0_wp

        CASE ( 1 )

            ! minmod
            slope_lim = minmod(a,b)

        CASE ( 2 )

            ! superbee
            sigma1 = minmod( a , 2.0_wp*b )
            sigma2 = minmod( 2.0_wp*a , b )
            slope_lim = maxmod( sigma1 , sigma2 )

        CASE ( 3 )

            ! generalized minmod
            slope_lim = minmod( c , theta * minmod( a , b ) )

        CASE ( 4 )

            ! monotonized central-difference (MC, LeVeque p.112)
            slope_lim = minmod( c , 2.0 * minmod( a , b ) )

        CASE ( 5 )

            ! centered
            slope_lim = c

        CASE (6)

            ! backward
            slope_lim = a

        CASE (7)

            !forward
            slope_lim = b

        END SELECT

    END SUBROUTINE limit

    !******************************************************************************
    !> \brief Return the smaller same-sign slope, or zero for incompatible slopes.
    !> @details Return zero when either magnitude is at most 1e-40 in working precision;
    !> otherwise combine the signs with the smaller magnitude. The elemental helper
    !> uses identical arithmetic for scalar and array reconstruction.
    !> ELEMENTAL permits both scalar limit() calls and component-wise SIMD array
    !> expressions to share the identical numerical threshold and sign formula.
    !
    !> This function compute the minmod between two real numbers
    !> \date 2021/04/30
    !> @author
    !> Mattia de' Michieli Vitturi
    !>
    !> \param[in] a First candidate slope.
    !> \param[in] b Second candidate slope.
    !> \return Same-sign minimum-magnitude slope, or zero near zero/opposite signs.
    !******************************************************************************

    PURE ELEMENTAL REAL(wp) FUNCTION minmod(a,b)

    IMPLICIT none

        !> First candidate slope.
        REAL(wp), INTENT(IN) :: a

        !> Second candidate slope.
        REAL(wp), INTENT(IN) :: b

        !> Sign of the first limiter operand.
        REAL(wp) :: sa

        !> Sign of the second limiter operand.
        REAL(wp) :: sb

        IF ( MIN(ABS(a),ABS(b)) .LE. 0.0e-40_wp ) THEN

            minmod = 0.0_wp

        ELSE

            ! SIGN avoids two divisions while preserving the existing limiter formula.
            sa = SIGN(1.0_wp,a)
            sb = SIGN(1.0_wp,b)

            minmod = 0.5_wp * ( sa+sb ) * MIN( ABS(a) , ABS(b) )

        END IF

    END FUNCTION minmod

    !> \brief Return the larger same-sign slope, or zero for incompatible slopes.
    !> @details Return zero when the magnitude of the product is at most 1e-30 in working
    !> precision. Otherwise combine the two signs with the larger absolute slope.
    !>
    !> \param[in] a First candidate slope.
    !> \param[in] b Second candidate slope.
    !> \return Same-sign maximum-magnitude slope, or zero near zero/opposite signs.

    PURE REAL(wp) function maxmod(a,b)

    IMPLICIT none

        !> First candidate slope.
        REAL(wp), INTENT(IN) :: a

        !> Second candidate slope.
        REAL(wp), INTENT(IN) :: b

        !> Sign of the first limiter operand.
        REAL(wp) :: sa

        !> Sign of the second limiter operand.
        REAL(wp) :: sb

        IF ( ABS(a*b) .LE. 0.0e-30_wp ) THEN

            maxmod = 0.0_wp

        ELSE

            ! SIGN avoids two divisions while preserving the existing limiter formula.
            sa = SIGN(1.0_wp,a)
            sb = SIGN(1.0_wp,b)

            maxmod = 0.5_wp * ( sa+sb ) * MAX( ABS(a) , ABS(b) )

        END IF

    END function maxmod

END MODULE geometry_2d
