!> @file reconstruction_2d.f90
!> @brief Cell and face reconstruction for hydrostatic path-conservative transport.
!> @details Builds layer-local primitive traces, free-surface paths and selected
!> transport depths from canonical cell states and boundary conditions.

!********************************************************************************
!> @brief Cell and face reconstruction for hydrostatic path-conservative transport.
!> @details Reconstruct limited primitive slopes on the HP workset. Cell-owned W/E/S/N
!> traces supply within-cell paths; face-oriented L/R/B/T traces supply the
!> numerical fluxes. The selected transport depths are shared by the speed
!> and flux passes. Free-surface elevations and independent depth candidates
!> remain available for hydrostatic paths. L2 uses the reconstructed L1
!> surface as its effective base. This workspace owns derived traces, not
!> an independently advanced fluid state.
!********************************************************************************

MODULE reconstruction_2d

    USE parameters_2d, ONLY : idx_h
    USE parameters_2d, ONLY : wp, n_vars, kt_trace_reconstruction, dry_thickness_tolerance
    USE parameters_2d, ONLY : lateral_source_flag, radial_source_flag,n_layers,source_layer
    USE parameters_2d, ONLY : bc, bcW, bcE, bcS, bcN
    USE parameters_2d, ONLY : idx_u, idx_v
    USE parameters_2d, ONLY : limiter, reconstr_coeff

    USE geometry_2d, ONLY : comp_cells_x, comp_cells_y
    USE geometry_2d, ONLY : comp_interfaces_x, comp_interfaces_y
    USE geometry_2d, ONLY : B_cent, B_face_x, B_face_y
    USE geometry_2d, ONLY : source_cell,is_source_boundary_cell
    USE geometry_2d, ONLY : one_by_dx, one_by_dy, dx, dy
    USE geometry_2d, ONLY : limit,grav_coeff
    USE equation_terms_2d, ONLY : eval_hydrostatic_coefficient
    USE geometry_2d, ONLY : x_comp, y_comp, dx2, dy2

    USE constitutive_parameters_2d, ONLY : grav
    USE profile_configuration_2d, ONLY : layer_profiles,has_nonuniform_profiles
    USE table_interpolation, ONLY : profile_uniform_at_thickness
    USE state_conversions, ONLY : primitive_to_conservative,favre_to_geometric_velocity
    USE parameters_2d, ONLY : idx_totMassEqn,idx_uEqn,idx_vEqn
    USE parameters_2d, ONLY : idx_solid_first,idx_solid_last,idx_add_gas_first,idx_add_gas_last
    USE state_composition, ONLY : normalize_face_composition

    IMPLICIT NONE

    PRIVATE

    ! Smooth transition from eta_x to h_x+B_x over this Froude band.
    !> Lower Froude threshold of the depth-reconstruction blend [-].
    REAL(wp), PARAMETER :: fr_blend_lower = 0.8_wp

    !> Upper Froude threshold of the depth-reconstruction blend [-].
    REAL(wp), PARAMETER :: fr_blend_upper = 1.2_wp

    !> \brief Persistent cell and face traces for the selected depth reconstruction.
    !> @details Owns the derived primitive and geometric candidates for one layer.
    !> Selected transport depths feed both wave speeds and numerical fluxes.
    TYPE, PUBLIC :: reconstruction_workspace_type

        !> Material layer selected when this spatial workspace is initialized.
        INTEGER :: layer=1


        ! Direct h_x-based states for the advective part of the PCCU flux.
        ! The existing interface states retain the eta-based reconstruction and
        ! are used for central-upwind dissipation and hydrostatic path terms.
        !> Advective primitive traces at left-oriented x faces (component,x-face,y-cell).
        REAL(wp), ALLOCATABLE :: qp_adv_interfaceL(:,:,:)
        !> Selected advective depth at left-oriented x faces [m]; exactly zero when dry.
        REAL(wp), ALLOCATABLE :: h_selected_interfaceL(:,:)
        !> Advective primitive traces at right-oriented x faces (component,x-face,y-cell).
        REAL(wp), ALLOCATABLE :: qp_adv_interfaceR(:,:,:)
        !> Selected advective depth at right-oriented x faces [m]; exactly zero when dry.
        REAL(wp), ALLOCATABLE :: h_selected_interfaceR(:,:)
        !> Advective primitive traces at bottom-oriented y faces.
        REAL(wp), ALLOCATABLE :: qp_adv_interfaceB(:,:,:)
        !> Selected advective depth at bottom-oriented y faces [m]; exactly zero when dry.
        REAL(wp), ALLOCATABLE :: h_selected_interfaceB(:,:)
        !> Advective primitive traces at top-oriented y faces.
        REAL(wp), ALLOCATABLE :: qp_adv_interfaceT(:,:,:)
        !> Selected advective depth at top-oriented y faces [m]; exactly zero when dry.
        REAL(wp), ALLOCATABLE :: h_selected_interfaceT(:,:)

    ! Direct h_x-based cell-side candidates retained for the advective flux
    ! while the eta-based HP states are used by dissipation and path terms.
        !> West cell-side advective primitive candidates (component,x-cell,y-cell).
        REAL(wp), ALLOCATABLE :: qp_cellW(:,:,:)
        !> East cell-side advective primitive candidates (component,x-cell,y-cell).
        REAL(wp), ALLOCATABLE :: qp_cellE(:,:,:)
        !> South cell-side advective primitive candidates (component,x-cell,y-cell).
        REAL(wp), ALLOCATABLE :: qp_cellS(:,:,:)
        !> North cell-side advective primitive candidates (component,x-cell,y-cell).
        REAL(wp), ALLOCATABLE :: qp_cellN(:,:,:)

        ! Final free-surface traces.  Both cell-side and face-oriented forms are
        ! stored because the following PCCU path discretization needs both views.
        ! Free-surface elevation traces at west and east cell sides [m].

        !> Unforced west/east L1 endpoints for L2 slope limiting [m].
        REAL(wp), ALLOCATABLE :: raw_x(:,:)

        !> Unforced south/north L1 endpoints for L2 slope limiting [m].
        REAL(wp), ALLOCATABLE :: raw_y(:,:)

        !> Reconstructed free-surface elevation on the west side of each cell [m].
        REAL(wp), ALLOCATABLE :: eta_cellW(:,:)

        !> Reconstructed free-surface elevation on the east side of each cell [m].
        REAL(wp), ALLOCATABLE :: eta_cellE(:,:)
        ! Free-surface elevation traces at south and north cell sides [m].

        !> Reconstructed free-surface elevation on the south side of each cell [m].
        REAL(wp), ALLOCATABLE :: eta_cellS(:,:)

        !> Reconstructed free-surface elevation on the north side of each cell [m].
        REAL(wp), ALLOCATABLE :: eta_cellN(:,:)
        ! Free-surface elevations at left/right x-face endpoints [m].

        !> Free-surface elevation of the left face trace [m].
        REAL(wp), ALLOCATABLE :: eta_interfaceL(:,:)

        !> Free-surface elevation of the right face trace [m].
        REAL(wp), ALLOCATABLE :: eta_interfaceR(:,:)
        ! Free-surface elevations at bottom/top y-face endpoints [m].

        !> Free-surface elevation of the bottom face trace [m].
        REAL(wp), ALLOCATABLE :: eta_interfaceB(:,:)

        !> Free-surface elevation of the top face trace [m].
        REAL(wp), ALLOCATABLE :: eta_interfaceT(:,:)
        ! Minmod-selected depths at left/right x-face endpoints [m].

        !> Minmod thickness candidate of the left face trace [m].
        REAL(wp), ALLOCATABLE :: h_minmod_interfaceL(:,:)

        !> Minmod thickness candidate of the right face trace [m].
        REAL(wp), ALLOCATABLE :: h_minmod_interfaceR(:,:)
        ! Minmod-selected depths at bottom/top y-face endpoints [m].

        !> Minmod thickness candidate of the bottom face trace [m].
        REAL(wp), ALLOCATABLE :: h_minmod_interfaceB(:,:)

        !> Minmod thickness candidate of the top face trace [m].
        REAL(wp), ALLOCATABLE :: h_minmod_interfaceT(:,:)
        ! Froude-blended depths at left/right x-face endpoints [m].

        !> Froude-blended thickness candidate of the left face trace [m].
        REAL(wp), ALLOCATABLE :: h_froude_interfaceL(:,:)

        !> Froude-blended thickness candidate of the right face trace [m].
        REAL(wp), ALLOCATABLE :: h_froude_interfaceR(:,:)
        ! Froude-blended depths at bottom/top y-face endpoints [m].

        !> Froude-blended thickness candidate of the bottom face trace [m].
        REAL(wp), ALLOCATABLE :: h_froude_interfaceB(:,:)

        !> Froude-blended thickness candidate of the top face trace [m].
        REAL(wp), ALLOCATABLE :: h_froude_interfaceT(:,:)

            !> Cell membership in the hydrostatic-path free-surface workset.
            LOGICAL, ALLOCATABLE :: hp_eta_mask(:,:)
            ! X and y indices for the hydrostatic-path cell worklist.

            !> X-cell indices of the compact HP reconstruction workset.
            INTEGER, ALLOCATABLE :: hp_eta_j(:)

            !> Y-cell indices of the compact HP reconstruction workset.
            INTEGER, ALLOCATABLE :: hp_eta_k(:)
            !> Number of cells in the hydrostatic-path cell worklist.
            INTEGER :: hp_eta_cells
            !> True after all HP cell/face membership has been prepared.
            LOGICAL :: hp_workset_prepared = .FALSE.
            ! Per direction: h-/h+, normal momentum-/+, then tangential momentum-/+.

    CONTAINS
        PROCEDURE :: initialize => initialize_reconstruction
        PROCEDURE :: finalize => finalize_reconstruction
        PROCEDURE :: reconstruct => reconstruction
        PROCEDURE :: prepare_hp_workset
        PROCEDURE :: reconstruct_kt_eta => reconstruct_kt_eta_traces
        PROCEDURE :: prepare_upper_layer_bed
    END TYPE reconstruction_workspace_type

CONTAINS

    !> @brief Return the effective base B+h1 for an upper-layer HP reconstruction.
    !> @details Cell-side values come directly from the completed L1 free-surface
    !> reconstruction. Opposite sides of a common face remain distinct: no
    !> averaging or premature choice of a common L2 face bed is made here.
    !> Outputs are caller-owned temporaries; only the existing HP workset
    !> cells have defined side values. No new persistent geometry is stored.
    !> @param[in] this Completed lower-layer reconstruction workspace.
    !> @param[in] h_lower Nonnegative cell-centered lower-layer thickness [m].
    !> @param[out] bed_center Effective upper-layer cell-center base [m].
    !> Cell-owned effective face bases [m].
    !> @param[out] bed_w Effective L2 west-cell base [m].
    !> @param[out] bed_e Effective L2 east-cell base [m].
    !> @param[out] bed_s Effective L2 south-cell base [m].
    !> @param[out] bed_n Effective L2 north-cell base [m].
    SUBROUTINE prepare_upper_layer_bed(this,h_lower,bed_center,bed_w,bed_e,bed_s,bed_n)

        !> Completed lower-layer reconstruction workspace.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: this
        ! Assumed shape accepts the noncontiguous qp(idx_h,:,:) view without
        ! a full-domain array temporary or a change in numerical evaluation.
        !> Nonnegative cell-centered lower-layer thickness [m].
        REAL(wp), INTENT(IN) :: h_lower(:,:)

        !> Effective upper-layer cell-center base [m]. Cell-owned effective face bases [m].
        REAL(wp), INTENT(OUT) :: bed_center(comp_cells_x,comp_cells_y)

        !> Effective L2 west-cell base [m].
        REAL(wp), INTENT(OUT) :: bed_w(comp_cells_x,comp_cells_y)

        !> Effective L2 east-cell base [m].
        REAL(wp), INTENT(OUT) :: bed_e(comp_cells_x,comp_cells_y)

        !> Effective L2 south-cell base [m].
        REAL(wp), INTENT(OUT) :: bed_s(comp_cells_x,comp_cells_y)

        !> Effective L2 north-cell base [m].
        REAL(wp), INTENT(OUT) :: bed_n(comp_cells_x,comp_cells_y)

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        IF (this%layer/=1) ERROR STOP 'Upper-layer base requires the L1 reconstruction'
        IF (SIZE(h_lower,1)/=comp_cells_x .OR. SIZE(h_lower,2)/=comp_cells_y) &
            ERROR STOP 'Invalid lower-layer thickness shape in upper-layer geometry'
        IF (ANY(h_lower<0.0_wp)) ERROR STOP 'Negative lower-layer thickness in upper-layer geometry'

        bed_center=B_cent+h_lower
        bed_w=0.0_wp
        bed_e=0.0_wp
        bed_s=0.0_wp
        bed_n=0.0_wp
        DO l=1,this%hp_eta_cells
            j=this%hp_eta_j(l)
            k=this%hp_eta_k(l)
            bed_w(j,k)=this%eta_cellW(j,k)
            bed_e(j,k)=this%eta_cellE(j,k)
            bed_s(j,k)=this%eta_cellS(j,k)
            bed_n(j,k)=this%eta_cellN(j,k)
        END DO
    END SUBROUTINE prepare_upper_layer_bed

    !> \brief Allocate interface traces, HP candidates and per-thread scratch storage.
    !> @details Validate the material layer slot and allocate cell-side, face-oriented,
    !> free-surface, alternative-depth and selected-depth arrays at grid sizes.
    !> Initialize the compact HP workset metadata.
    !>
    !> \param[in,out] this Persistent reconstructed traces, HP candidates and per-thread scratch.
    !> @param[in] layer Optional material layer; omitted means L1.

    SUBROUTINE initialize_reconstruction( this, layer )

        !> Persistent reconstructed traces, HP candidates and per-thread scratch.
        CLASS(reconstruction_workspace_type), INTENT(INOUT) :: this

        !> Optional material layer; omitted means L1.
        INTEGER, INTENT(IN), OPTIONAL :: layer

        this%layer=1
        IF (PRESENT(layer)) this%layer=layer
        IF (this%layer<1 .OR. this%layer>2) ERROR STOP 'Invalid reconstruction layer'

        ALLOCATE( this%qp_adv_interfaceL( n_vars, comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%h_selected_interfaceL( comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%qp_adv_interfaceR( n_vars, comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%h_selected_interfaceR( comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%qp_adv_interfaceB( n_vars, comp_cells_x, comp_interfaces_y ) )
        ALLOCATE( this%h_selected_interfaceB( comp_cells_x, comp_interfaces_y ) )
        ALLOCATE( this%qp_adv_interfaceT( n_vars, comp_cells_x, comp_interfaces_y ) )
        ALLOCATE( this%h_selected_interfaceT( comp_cells_x, comp_interfaces_y ) )

        ALLOCATE( this%qp_cellW( n_vars, comp_cells_x, comp_cells_y ) )
        ALLOCATE( this%qp_cellE( n_vars, comp_cells_x, comp_cells_y ) )
        ALLOCATE( this%qp_cellS( n_vars, comp_cells_x, comp_cells_y ) )
        ALLOCATE( this%qp_cellN( n_vars, comp_cells_x, comp_cells_y ) )

        IF (this%layer==1) ALLOCATE(this%raw_x(2,comp_cells_y),this%raw_y(2,comp_cells_x))
        ALLOCATE( this%eta_cellW( comp_cells_x, comp_cells_y ) )
        ALLOCATE( this%eta_cellE( comp_cells_x, comp_cells_y ) )
        ALLOCATE( this%eta_cellS( comp_cells_x, comp_cells_y ) )
        ALLOCATE( this%eta_cellN( comp_cells_x, comp_cells_y ) )
        ALLOCATE( this%eta_interfaceL( comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%eta_interfaceR( comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%eta_interfaceB( comp_cells_x, comp_interfaces_y ) )
        ALLOCATE( this%eta_interfaceT( comp_cells_x, comp_interfaces_y ) )
        ALLOCATE( this%h_minmod_interfaceL( comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%h_minmod_interfaceR( comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%h_minmod_interfaceB( comp_cells_x, comp_interfaces_y ) )
        ALLOCATE( this%h_minmod_interfaceT( comp_cells_x, comp_interfaces_y ) )
        ALLOCATE( this%h_froude_interfaceL( comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%h_froude_interfaceR( comp_interfaces_x, comp_cells_y ) )
        ALLOCATE( this%h_froude_interfaceB( comp_cells_x, comp_interfaces_y ) )
        ALLOCATE( this%h_froude_interfaceT( comp_cells_x, comp_interfaces_y ) )

        ALLOCATE( this%hp_eta_mask(comp_cells_x,comp_cells_y) )
        ALLOCATE( this%hp_eta_j(comp_cells_x*comp_cells_y) )
        ALLOCATE( this%hp_eta_k(comp_cells_x*comp_cells_y) )
        this%hp_eta_mask = .FALSE.
        this%hp_eta_cells = 0
        this%hp_workset_prepared = .FALSE.


    END SUBROUTINE initialize_reconstruction

    !> \brief Reconstruct physical traces, apply boundary conditions and finalize HP states.
    !> @details Reconstruct primitive traces on the HP workset, removing dry stencil
    !> velocities before applying the configured limiters. Interior cells with
    !> uniform limiter selection use the component-array kernel; boundary and
    !> source cells use the general reconstruction. Treat prescribed discharge
    !> in its physical units and defer nonuniform-profile velocity conversion
    !> until thermodynamic traces are complete. Build free-surface and alternative
    !> depth candidates, then complete boundary ghost states before the final
    !> transport-depth pass.
    !>
    !> \param[in,out] this Persistent reconstructed traces, HP candidates and per-thread scratch.
    !> \param[in] qp_expl Cell-centered physical states at the explicit stage, including the
    !> required
    !>                    stencil halo.
    !> \param[in] t Current simulation or stage time [s].
    !> \param[in] solve_cells Number of entries in the active-cell index lists.
    !> \param[in] j_cent X indices of active cells; only the first solve_cells entries are used.
    !> \param[in] k_cent Y indices of active cells; only the first solve_cells entries are used.
    !> \param[in] use_kt_direct Use direct KT traces instead of the HP dry-state projection.
    !> @param[in] lower_recon Optional L1 HP workspace supplying L2 side bases.
    !> @param[in] h_lower Optional L1 cell depths; required with lower_recon.


    SUBROUTINE reconstruction( this, qp_expl, t, solve_cells, j_cent, k_cent, use_kt_direct, &
        lower_recon, h_lower )

        ! External procedures
    USE mass_boundary_injection_2d, ONLY : eval_boundary_injection_explicit
    USE parameters_2d, ONLY : limiter, theta
    USE geometry_2d, ONLY : minmod

    USE geometry_2d, ONLY : x_comp , x_stag , y_comp , y_stag , dx2 , dy2

    USE geometry_2d, ONLY : sourceW , sourceE , sourceN , sourceS
    USE geometry_2d, ONLY : sourceW_vect_x , sourceW_vect_y
    USE geometry_2d, ONLY : sourceE_vect_x , sourceE_vect_y
    USE geometry_2d, ONLY : sourceN_vect_x , sourceN_vect_y
    USE geometry_2d, ONLY : sourceS_vect_x , sourceS_vect_y

    USE parameters_2d, ONLY : reconstr_coeff

    IMPLICIT NONE

        !> Persistent reconstructed traces, HP candidates and per-thread scratch.
        CLASS(reconstruction_workspace_type), INTENT(INOUT) :: this

        !> Cell-centered physical states at the explicit stage, including the required stencil halo.
        REAL(wp), INTENT(IN) :: qp_expl(:,:,:)

        !> Current simulation or stage time [s].
        REAL(wp), INTENT(IN) :: t

        !> Number of entries in the active-cell index lists.
        INTEGER, INTENT(IN) :: solve_cells

        !> X indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: j_cent(:)

        !> Y indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: k_cent(:)

        !> Use direct KT traces instead of the HP dry-state projection.
        LOGICAL, INTENT(IN) :: use_kt_direct

        !> Optional L1 HP workspace supplying L2 side bases.
        CLASS(reconstruction_workspace_type), INTENT(IN), OPTIONAL :: lower_recon

        !> Optional L1 cell depths; required with lower_recon.
        REAL(wp), INTENT(IN), OPTIONAL :: h_lower(:,:)

        !> Reconstructed primitive trace on the west side of the current cell.
        REAL(wp) :: qp_rec_w(n_vars)

        !> Reconstructed primitive trace on the east side of the current cell.
        REAL(wp) :: qp_rec_e(n_vars)

        !> Reconstructed primitive trace on the south side of the current cell.
        REAL(wp) :: qp_rec_s(n_vars)

        !> Reconstructed primitive trace on the north side of the current cell.
        REAL(wp) :: qp_rec_n(n_vars)

        !> Primitive source-side boundary trace.
        REAL(wp) :: source_bdry(n_vars)

        !> Limited x derivatives of primitive components at the current cell.
        REAL(wp) :: qp_slope_x(n_vars)

        !> Limited y derivatives of primitive components at the current cell.
        REAL(wp) :: qp_slope_y(n_vars)
        ! The five primitive stencil vectors are contiguous in their component index.
        ! They are private per OpenMP worker and never modify qp_expl.
        !> Primitive state at the central reconstruction stencil cell.
        REAL(wp) :: center_state(n_vars)

        !> Primitive state at the west stencil cell.
        REAL(wp) :: west_state(n_vars)

        !> Primitive state at the east stencil cell.
        REAL(wp) :: east_state(n_vars)

        !> Primitive state at the south stencil cell.
        REAL(wp) :: south_state(n_vars)

        !> Primitive state at the north stencil cell.
        REAL(wp) :: north_state(n_vars)

        !> Effective west boundary condition for the selected component.
        TYPE(bc) :: bcW_effective

        !> Effective east boundary condition for the selected component.
        TYPE(bc) :: bcE_effective

        !> Effective south boundary condition for the selected component.
        TYPE(bc) :: bcS_effective

        !> Effective north boundary condition for the selected component.
        TYPE(bc) :: bcN_effective

        !> Three primitive component values supplied to the slope limiter.
        REAL(wp) :: qp_stencil(3)

        !> Cartesian x coordinates of the reconstruction stencil [m].
        REAL(wp) :: x_stencil(3)

        !> Cartesian y coordinates of the reconstruction stencil [m].
        REAL(wp) :: y_stencil(3)

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Primitive component or velocity component index.
        INTEGER :: i

        !> Position in the ordered primitive-component reconstruction pass.
        INTEGER :: ivar

        !> Component traversal order; velocity follows other primitives for profiled layers.
        INTEGER :: variable_order(n_vars)

        !> Provisional Cartesian geometric velocity components on the four cell sides [m/s].
        REAL(wp) :: boundary_velocity(2,4)

        !> Whether the layer uses a nonuniform vertical-profile map.
        LOGICAL :: profiled

        !> Limited primitive component increment from cell centre to face.
        REAL(wp) :: delta_qp

        !> Whether the cell permits the regular interior reconstruction path.
        LOGICAL :: regular_interior

        !> Whether the cell touches a prescribed source boundary.
        LOGICAL :: source_boundary

        !> Whether all reconstructed components use the same generalized-minmod limiter.
        LOGICAL :: uniform_generalized_minmod

        ! Keep the same constant candidates for inactive neighbours, but initialize
        ! only cells that can contribute to an active HP trace.
        ! The configured limiter is constant across cells for this stage.
        ! A uniform generalized-minmod configuration can use a component-wise
        ! array kernel without choosing the limiter on every component.
        IF (PRESENT(lower_recon) .NEQV. PRESENT(h_lower)) &
            ERROR STOP 'L2 reconstruction requires both lower traces and depths'
        IF (PRESENT(lower_recon)) THEN
            IF (this%layer/=2 .OR. lower_recon%layer/=1) &
                ERROR STOP 'Invalid layer pairing for upper reconstruction'
            IF (ANY(h_lower<0.0_wp)) ERROR STOP 'Negative lower-layer depth'
        END IF
        uniform_generalized_minmod=ALL(limiter(1:n_vars)==3)
        profiled=ALLOCATED(layer_profiles(this%layer)%table)
        IF (profiled) profiled=has_nonuniform_profiles(this%layer)
        variable_order=[(i,i=1,n_vars)]
        ! Profiled boundary slopes need the complete thermodynamic face state
        ! before converting the coupled prescribed momentum velocities.
        IF (profiled) variable_order=                                                                                  &
            [PACK(variable_order,variable_order/=idx_u .AND. variable_order/=idx_v),idx_u,idx_v]
        IF (.NOT. this%hp_workset_prepared)                                                                            &
            CALL build_hp_workset(this, solve_cells, j_cent, k_cent)

        !$OMP PARALLEL DO PRIVATE(l,j,k,i,qp_rec_w,qp_rec_e,qp_rec_s,qp_rec_n,x_stencil,y_stencil,                     &
        !$OMP & qp_stencil,qp_slope_x,qp_slope_y,bcW_effective,bcE_effective,bcS_effective,bcN_effective,              &
        !$OMP & source_bdry,delta_qp,regular_interior,center_state,west_state,east_state,south_state,north_state,      &
        !$OMP & ivar,boundary_velocity,source_boundary)

        DO l = 1, this%hp_eta_cells
            j = this%hp_eta_j(l)
            k = this%hp_eta_k(l)
            qp_rec_w = qp_expl(:,j,k)
            IF (qp_expl(1,j,k) .LE. dry_thickness_tolerance)                                                           &
                qp_rec_w(idx_u:idx_v) = 0.0_wp
            qp_rec_e = qp_rec_w
            qp_rec_s = qp_rec_w
            qp_rec_n = qp_rec_w

            IF (l .LE. solve_cells) THEN
            source_boundary=is_source_boundary_cell(j,k,this%layer)
            x_stencil(2) = x_comp(j)
            y_stencil(2) = y_comp(k)

            ! Default source-side ghost state. For the conservative radial source,
            ! the ring is a wall and mass/momentum are injected through eval_expl_terms.
            ! The existing lateral boundary source keeps its Dirichlet treatment.
            source_bdry(1:n_vars) = qp_expl(1:n_vars,j,k)

            IF (lateral_source_flag .AND. source_boundary) THEN

                IF ( sourceE(j,k) ) THEN

                    CALL eval_boundary_injection_explicit( t, sourceE_vect_x(j,k), sourceE_vect_y(j,k), source_bdry )

                ELSEIF ( sourceW(j,k) ) THEN

                    CALL eval_boundary_injection_explicit( t, sourceW_vect_x(j,k), sourceW_vect_y(j,k), source_bdry )

                ELSEIF ( sourceS(j,k) ) THEN

                    CALL eval_boundary_injection_explicit( t, sourceS_vect_x(j,k), sourceS_vect_y(j,k), source_bdry )

                ELSEIF ( sourceN(j,k) ) THEN

                    CALL eval_boundary_injection_explicit( t, sourceN_vect_x(j,k), sourceN_vect_y(j,k), source_bdry )

                END IF

            END IF

            regular_interior = ( j .GT. 1 ) .AND. ( j .LT. comp_cells_x ) .AND.                                        &
                ( k .GT. 1 ) .AND. ( k .LT. comp_cells_y ) .AND.                                                       &
                (.NOT.source_boundary)

            IF ( regular_interior ) THEN

                ! Interior fast path: fetch each neighbour's complete primitive state
                ! once. In Fortran the component index is contiguous, so these
                ! short vector loads avoid five indexed function calls per component.
                ! No boundary conditions or source-wall substitutions occur here.
                center_state = qp_expl(:,j,k)
                west_state   = qp_expl(:,j-1,k)
                east_state   = qp_expl(:,j+1,k)
                south_state  = qp_expl(:,j,k-1)
                north_state  = qp_expl(:,j,k+1)

                ! Reproduce reconstruction_cell_value's dry-neighbour rule:
                ! a dry cell cannot contribute an auxiliary velocity to a limiter.
                ! Other physical variables, including h, are left unchanged.
                IF (center_state(idx_h) <= dry_thickness_tolerance) center_state(idx_u:idx_v)=0.0_wp
                IF (west_state(idx_h)   <= dry_thickness_tolerance) west_state(idx_u:idx_v)=0.0_wp
                IF (east_state(idx_h)   <= dry_thickness_tolerance) east_state(idx_u:idx_v)=0.0_wp
                IF (south_state(idx_h)  <= dry_thickness_tolerance) south_state(idx_u:idx_v)=0.0_wp
                IF (north_state(idx_h)  <= dry_thickness_tolerance) north_state(idx_u:idx_v)=0.0_wp

                x_stencil = [x_comp(j-1),x_comp(j),x_comp(j+1)]
                y_stencil = [y_comp(k-1),y_comp(k),y_comp(k+1)]

                IF (uniform_generalized_minmod) THEN
                    ! Specialized interior kernel for limiter=3 on all components.
                    ! These array expressions expose the five-component primitive
                    ! direction to the compiler without a per-component SELECT CASE.
                    ! Denominators and nested minmod follow geometry_2d::limit.
                    ! Using the original coordinate differences also preserves
                    ! the established nonuniform-grid arithmetic where applicable.
                    qp_slope_x=minmod(                                                                                 &
                        (east_state-west_state)/(x_stencil(3)-x_stencil(1)),                                          &
                        theta*minmod(                                                                                  &
                        (east_state-center_state)/(x_stencil(3)-x_stencil(2)),                                        &
                        (center_state-west_state)/(x_stencil(2)-x_stencil(1))))
                    qp_slope_y=minmod(                                                                                 &
                        (north_state-south_state)/(y_stencil(3)-y_stencil(1)),                                        &
                        theta*minmod(                                                                                  &
                        (north_state-center_state)/(y_stencil(3)-y_stencil(2)),                                       &
                        (center_state-south_state)/(y_stencil(2)-y_stencil(1))))

                    ! Opposite faces share a limited slope; this matches the
                    ! previous symmetric reconstruction for every component.
                    qp_rec_w=center_state-reconstr_coeff*dx2*qp_slope_x
                    qp_rec_e=center_state+reconstr_coeff*dx2*qp_slope_x
                    qp_rec_s=center_state-reconstr_coeff*dy2*qp_slope_y
                    qp_rec_n=center_state+reconstr_coeff*dy2*qp_slope_y

                ELSE
                    ! General fallback preserves every configured limiter,
                    ! including mixtures of methods across primitive variables.
                    DO CONCURRENT (i=1:n_vars)
                        CALL limit([west_state(i),center_state(i),east_state(i)],                                      &
                            x_stencil,limiter(i),qp_slope_x(i))
                        CALL limit([south_state(i),center_state(i),north_state(i)],                                    &
                            y_stencil,limiter(i),qp_slope_y(i))
                        qp_rec_w(i)=center_state(i)-reconstr_coeff*dx2*qp_slope_x(i)
                        qp_rec_e(i)=center_state(i)+reconstr_coeff*dx2*qp_slope_x(i)
                        qp_rec_s(i)=center_state(i)-reconstr_coeff*dy2*qp_slope_y(i)
                        qp_rec_n(i)=center_state(i)+reconstr_coeff*dy2*qp_slope_y(i)
                    END DO
                END IF
            ELSE

            vars_loop:DO ivar=1,n_vars
                i=variable_order(ivar)

                qp_stencil(2) = reconstruction_cell_value(qp_expl,i,j,k)
                bcW_effective=bcW(i,this%layer)
                bcE_effective=bcE(i,this%layer)
                bcS_effective=bcS(i,this%layer)
                bcN_effective=bcN(i,this%layer)
                ! HU/HV prescribe thickness times mass-weighted velocity.
                ! Uniform profiles retain the scalar limiter path and its arithmetic.
                IF (i==idx_u .OR. i==idx_v) THEN
                    IF (profiled) THEN
                        IF (i==idx_u) THEN
                            IF (j==1 .AND. comp_cells_x>1) CALL resolve_boundary_velocity(                             &
                                qp_rec_w,qp_rec_w(idx_h),qp_expl(:,j,k),qp_expl(:,j+1,k),bcW(2:3,this%layer),          &
                                dx2,one_by_dx,-1,idx_u,this%layer,.TRUE.,.FALSE.,boundary_velocity(:,1))
                            IF (j==comp_cells_x .AND. comp_cells_x>1) CALL resolve_boundary_velocity(                  &
                                qp_rec_e,qp_rec_e(idx_h),qp_expl(:,j,k),qp_expl(:,j-1,k),bcE(2:3,this%layer),          &
                                dx2,one_by_dx,1,idx_u,this%layer,.TRUE.,.FALSE.,boundary_velocity(:,2))
                            IF (k==1 .AND. comp_cells_y>1) CALL resolve_boundary_velocity(                             &
                                qp_rec_s,qp_rec_s(idx_h),qp_expl(:,j,k),qp_expl(:,j,k+1),bcS(2:3,this%layer),          &
                                dy2,one_by_dy,-1,idx_v,this%layer,.TRUE.,.FALSE.,boundary_velocity(:,3))
                            IF (k==comp_cells_y .AND. comp_cells_y>1) CALL resolve_boundary_velocity(                  &
                                qp_rec_n,qp_rec_n(idx_h),qp_expl(:,j,k),qp_expl(:,j,k-1),bcN(2:3,this%layer),          &
                                dy2,one_by_dy,1,idx_v,this%layer,.TRUE.,.FALSE.,boundary_velocity(:,4))
                        END IF

                        IF (j==1 .AND. comp_cells_x>1) THEN
                            bcW_effective%flag=0
                            bcW_effective%value=boundary_velocity(i-idx_u+1,1)
                        END IF

                        IF (j==comp_cells_x .AND. comp_cells_x>1) THEN
                            bcE_effective%flag=0
                            bcE_effective%value=boundary_velocity(i-idx_u+1,2)
                        END IF

                        IF (k==1 .AND. comp_cells_y>1) THEN
                            bcS_effective%flag=0
                            bcS_effective%value=boundary_velocity(i-idx_u+1,3)
                        END IF

                        IF (k==comp_cells_y .AND. comp_cells_y>1) THEN
                            bcN_effective%flag=0
                            bcN_effective%value=boundary_velocity(i-idx_u+1,4)
                        END IF
                    ELSE
                        IF (j==1 .AND. comp_cells_x>1) CALL discharge_bc_to_velocity(                                  &
                            bcW(i,this%layer),qp_expl(1,j,k),qp_expl(i,j,k),                                           &
                            qp_expl(1,j+1,k),qp_expl(i,j+1,k),qp_rec_w(1),dx2,one_by_dx,-1,                            &
                            i==idx_u,bcW_effective)
                        IF (j==comp_cells_x .AND. comp_cells_x>1) CALL discharge_bc_to_velocity(                       &
                            bcE(i,this%layer),qp_expl(1,j,k),qp_expl(i,j,k),                                           &
                            qp_expl(1,j-1,k),qp_expl(i,j-1,k),qp_rec_e(1),dx2,one_by_dx,1,                             &
                            i==idx_u,bcE_effective)
                        IF (k==1 .AND. comp_cells_y>1) CALL discharge_bc_to_velocity(                                  &
                            bcS(i,this%layer),qp_expl(1,j,k),qp_expl(i,j,k),                                           &
                            qp_expl(1,j,k+1),qp_expl(i,j,k+1),qp_rec_s(1),dy2,one_by_dy,-1,                            &
                            i==idx_v,bcS_effective)
                        IF (k==comp_cells_y .AND. comp_cells_y>1) CALL discharge_bc_to_velocity(                       &
                            bcN(i,this%layer),qp_expl(1,j,k),qp_expl(i,j,k),                                           &
                            qp_expl(1,j,k-1),qp_expl(i,j,k-1),qp_rec_n(1),dy2,one_by_dy,1,                             &
                            i==idx_v,bcN_effective)
                    END IF
                END IF

                ! x direction
                check_comp_cells_x:IF ( comp_cells_x .GT. 1 ) THEN

                    ! west boundary
                    check_x_boundary:IF ( j .EQ. 1 ) THEN

                        x_stencil(1) = x_stag(1)
                        x_stencil(3) = x_comp(j+1)

                        IF (source_boundary) THEN

                            CALL boundary_reconstruction_slope(                                                        &
                                qp_stencil(2), reconstruction_cell_value(qp_expl,i,j+1,k),                             &
                                x_stag(1), x_comp(j), x_comp(j+1), 0, source_bdry(i),                                  &
                                one_by_dx,                                                                             &
                                limiter(i), .TRUE., qp_slope_x(i))

                        ELSE

                            CALL boundary_reconstruction_slope(                                                        &
                                qp_stencil(2), reconstruction_cell_value(qp_expl,i,j+1,k),                             &
                                x_stag(1), x_comp(j), x_comp(j+1), bcW_effective%flag,                                        &
                                bcW_effective%value, one_by_dx, limiter(i), .TRUE.,                                           &
                                qp_slope_x(i))

                        END IF

                        !east boundary
                    ELSEIF ( j .EQ. comp_cells_x ) THEN

                        x_stencil(3) = x_stag(comp_interfaces_x)
                        x_stencil(1) = x_comp(j-1)

                        IF (source_boundary) THEN

                            CALL boundary_reconstruction_slope(                                                        &
                                qp_stencil(2), reconstruction_cell_value(qp_expl,i,j-1,k),                             &
                                x_stag(comp_interfaces_x), x_comp(j), x_comp(j-1), 0,                                  &
                                source_bdry(i), one_by_dx, limiter(i), .FALSE.,                                        &
                                qp_slope_x(i))

                        ELSE

                            CALL boundary_reconstruction_slope(                                                        &
                                qp_stencil(2), reconstruction_cell_value(qp_expl,i,j-1,k),                             &
                                x_stag(comp_interfaces_x), x_comp(j), x_comp(j-1),                                     &
                                bcE_effective%flag, bcE_effective%value, one_by_dx, limiter(i), .FALSE.,                           &
                                qp_slope_x(i))

                        END IF

                    ELSE

                        ! internal x cells

                        x_stencil(1) = x_comp(j-1)
                        x_stencil(3) = x_comp(j+1)

                        qp_stencil(1) = reconstruction_cell_value(qp_expl,i,j-1,k)
                        qp_stencil(3) = reconstruction_cell_value(qp_expl,i,j+1,k)

                        ! correction for radial source inlet x-interfaces values
                        ! used for the linear reconstruction
                        IF ( radial_source_flag .AND. ( source_cell(j,k).EQ.2 ) ) THEN

                            IF ( sourceE(j,k) ) THEN

                                x_stencil(3) = x_stag(j+1)
                                qp_stencil(3) = source_bdry(i)

                            ELSEIF ( sourceW(j,k) ) THEN

                                x_stencil(1) = x_stag(j)
                                qp_stencil(1) = source_bdry(i)

                            END IF

                        END IF

                        CALL limit( qp_stencil , x_stencil , limiter(i) , qp_slope_x(i) )

                    ENDIF check_x_boundary

                    delta_qp = reconstr_coeff* dx2 * qp_slope_x(i)

                    qp_rec_w(i) = qp_stencil(2) - delta_qp
                    qp_rec_e(i) = qp_stencil(2) + delta_qp


                    IF ( j .EQ. 1 ) THEN

                        IF (source_boundary) THEN

                            qp_rec_w(i) = source_bdry(i)

                        ELSE

                            ! Dirichelet boundary condition at the west of the domain
                            IF ( bcW_effective%flag .EQ. 0 ) THEN

                                qp_rec_w(i) = bcW_effective%value

                            ELSE

                                IF ( i .EQ. 2 ) qp_rec_w(i) = MIN( qp_rec_w(i) , 0.0_wp )

                            END IF

                        END IF

                    END IF

                    IF ( j .EQ. comp_cells_x ) THEN

                        IF (source_boundary) THEN

                            qp_rec_e(i) = source_bdry(i)

                        ELSE

                            ! Dirichelet boundary condition at the east of the domain
                            IF ( bcE_effective%flag .EQ. 0 ) THEN

                                qp_rec_e(i) = bcE_effective%value

                            ELSE

                                IF ( i .EQ. 2 ) qp_rec_e(i) = MAX( qp_rec_e(i) , 0.0_wp )

                            END IF

                        END IF

                    END IF

                END IF check_comp_cells_x

                ! y-direction
                check_comp_cells_y:IF ( comp_cells_y .GT. 1 ) THEN

                    ! South boundary
                    check_y_boundary:IF ( k .EQ. 1 ) THEN

                        y_stencil(1) = y_stag(1)
                        y_stencil(3) = y_comp(k+1)

                        CALL boundary_reconstruction_slope(                                                            &
                            qp_stencil(2), reconstruction_cell_value(qp_expl,i,j,k+1),                                 &
                            y_stag(1), y_comp(k), y_comp(k+1), bcS_effective%flag,                                            &
                            bcS_effective%value,                                                                              &
                            one_by_dy, limiter(i), .TRUE., qp_slope_y(i))

                        ! North boundary
                    ELSEIF ( k .EQ. comp_cells_y ) THEN

                            y_stencil(1) = y_comp(k-1)
                            y_stencil(3) = y_stag(comp_interfaces_y)

                            CALL boundary_reconstruction_slope(                                                        &
                            qp_stencil(2), reconstruction_cell_value(qp_expl,i,j,k-1),                                 &
                            y_stag(comp_interfaces_y), y_comp(k), y_comp(k-1),                                         &
                            bcN_effective%flag, bcN_effective%value, one_by_dy, limiter(i), .FALSE.,                               &
                            qp_slope_y(i))

                    ELSE

                        ! Internal y cells

                        y_stencil(1) = y_comp(k-1)
                        y_stencil(3) = y_comp(k+1)

                        qp_stencil(1) = reconstruction_cell_value(qp_expl,i,j,k-1)
                        qp_stencil(3) = reconstruction_cell_value(qp_expl,i,j,k+1)

                        ! correction for radial source inlet y-interfaces
                        ! used for the linear reconstruction
                        IF ( radial_source_flag .AND. ( source_cell(j,k).EQ.2 ) ) THEN

                            IF ( sourceS(j,k) ) THEN

                                y_stencil(1) = y_stag(k)
                                qp_stencil(1) = source_bdry(i)

                            ELSEIF ( sourceN(j,k) ) THEN

                                y_stencil(3) = y_stag(k+1)
                                qp_stencil(3) = source_bdry(i)

                            END IF

                        END IF

                        CALL limit( qp_stencil , y_stencil , limiter(i) , qp_slope_y(i) )

                    ENDIF check_y_boundary

                    delta_qp = reconstr_coeff * dy2 * qp_slope_y(i)

                    qp_rec_s(i) = qp_stencil(2) - delta_qp
                    qp_rec_n(i) = qp_stencil(2) + delta_qp

                    IF ( k .EQ. 1 ) THEN

                        IF (source_boundary) THEN

                            qp_rec_s(i) = source_bdry(i)

                        ELSE

                            ! Dirichlet boundary condition at the south of the domain
                            IF ( bcS_effective%flag .EQ. 0 ) THEN
                                qp_rec_s(i) = bcS_effective%value
                            ELSE
                                IF ( i .EQ. 3 ) qp_rec_s(i) = MIN( qp_rec_s(i) , 0.0_wp )

                            END IF

                        END IF

                    END IF

                    IF ( k .EQ. comp_cells_y ) THEN

                        IF (source_boundary) THEN

                            qp_rec_n(i) = source_bdry(i)

                        ELSE

                            ! Dirichlet boundary condition at the north of the domain
                            IF ( bcN_effective%flag .EQ. 0 ) THEN
                                qp_rec_n(i) = bcN_effective%value
                            ELSE
                                IF ( i .EQ. 3 ) qp_rec_n(i) = MAX( qp_rec_n(i) , 0.0_wp )

                            END IF

                        END IF

                    END IF

                ENDIF check_comp_cells_y

            ENDDO vars_loop


            ! Radial inlet states are prescribed on the source-facing traces.
            IF (radial_source_flag .AND. source_cell(j,k)==2) THEN
                IF (sourceE(j,k)) qp_rec_e=source_bdry
                IF (sourceW(j,k)) qp_rec_w=source_bdry
                IF (sourceS(j,k)) qp_rec_s=source_bdry
                IF (sourceN(j,k)) qp_rec_n=source_bdry
            END IF


            END IF

            END IF ! active cell

            this%qp_cellW(:,j,k) = qp_rec_w
            this%qp_cellE(:,j,k) = qp_rec_e
            this%qp_cellS(:,j,k) = qp_rec_s
            this%qp_cellN(:,j,k) = qp_rec_n
            CALL reconstruct_kt_eta_cell(this,qp_expl,j,k,lower_recon,h_lower)




            ! The transport interface arrays retain the finalized primitive traces.
            this%qp_adv_interfaceR(:,j,k) = this%qp_cellW(:,j,k)
            this%qp_adv_interfaceL(:,j+1,k) = this%qp_cellE(:,j,k)
            this%qp_adv_interfaceT(:,j,k) = this%qp_cellS(:,j,k)
            this%qp_adv_interfaceB(:,j,k+1) = this%qp_cellN(:,j,k)


        END DO

        !$OMP END PARALLEL DO

        CALL apply_hp_reconstruction( this, qp_expl, solve_cells, j_cent, k_cent, use_kt_direct )

        RETURN

    END SUBROUTINE reconstruction

    !> \brief Build a deduplicated eta workset containing active cells and immediate neighbours.
    !> @details For callers without a prepared domain list, clear old membership and
    !> append the solve cells followed by unique immediate Cartesian neighbours.
    !> This provides the additional stencil needed for the free-surface traces.
    !>
    !> \param[in,out] this Persistent reconstructed traces, HP candidates and per-thread scratch.
    !> \param[in] solve_cells Number of entries in the active-cell index lists.
    !> \param[in] j_cent X indices of active cells; only the first solve_cells entries are used.
    !> \param[in] k_cent Y indices of active cells; only the first solve_cells entries are used.
    !>
    !> \note Writes only the parent workspace eta mask/list; immediate neighbours provide the
    !>       additional continuity stencil needed by active cells.

    SUBROUTINE build_hp_workset(this, solve_cells, j_cent, k_cent)

        !> Persistent reconstructed traces, HP candidates and per-thread scratch.
        CLASS(reconstruction_workspace_type), INTENT(INOUT) :: this

        !> Number of entries in the active-cell index lists.
        INTEGER, INTENT(IN) :: solve_cells

        !> X indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: j_cent(:)

        !> Y indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: k_cent(:)

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        ! Clear only membership entries written by the preceding compact list.
        DO l = 1, this%hp_eta_cells
                this%hp_eta_mask(this%hp_eta_j(l),this%hp_eta_k(l)) = .FALSE.

        END DO

        this%hp_eta_cells = 0

        ! Active cells first, followed by unique stencil halo neighbours.
        DO l = 1, solve_cells
                j = j_cent(l)
                k = k_cent(l)
                CALL append_eta_cell(j,k)

        END DO

        DO l = 1, solve_cells
                j = j_cent(l)
                k = k_cent(l)
                IF ( j .GT. 1 ) CALL append_eta_cell(j-1,k)
                IF ( j .LT. comp_cells_x ) CALL append_eta_cell(j+1,k)
                IF ( k .GT. 1 ) CALL append_eta_cell(j,k-1)
                IF ( k .LT. comp_cells_y ) CALL append_eta_cell(j,k+1)

        END DO

    CONTAINS

        !> \brief Append one cell to the parent eta workset only if it is not already present.
        !> @details Use the host workspace's membership mask to append the cell only once;
        !> update the list and count together without changing the solve workset.
        !>
        !> \param[in] j_cell X index of the cell appended to the parent eta workset.
        !> \param[in] k_cell Y index of the cell appended to the parent eta workset.
        !>
        !> \note Updates the host-associated this workspace; the active-cell workset is not
        !> modified.

    SUBROUTINE append_eta_cell(j_cell,k_cell)

            !> X index of the cell appended to the parent eta workset.
            INTEGER, INTENT(IN) :: j_cell

            !> Y index of the cell appended to the parent eta workset.
            INTEGER, INTENT(IN) :: k_cell

            IF ( this%hp_eta_mask(j_cell,k_cell) ) RETURN

            this%hp_eta_mask(j_cell,k_cell) = .TRUE.
            this%hp_eta_cells = this%hp_eta_cells + 1
            this%hp_eta_j(this%hp_eta_cells) = j_cell
            this%hp_eta_k(this%hp_eta_cells) = k_cell

    END SUBROUTINE append_eta_cell

    END SUBROUTINE build_hp_workset

    !******************************************************************************
    !> \param[in,out] this Workspace containing the active HP-eta cell list and traces.
    !> \param[in] qp_expl Cell-centered physical states at the explicit stage.
    !******************************************************************************
    !> @brief Reconstruct free-surface elevation and transport-depth candidates for one cell.
    !> @details Reconstructs local slopes using configured limiter and topography;
    !>          preserves KT and Froude transport-depth candidates for face selection.
    !>          Directional blending uses each velocity component; isotropic blending uses
    !>          the horizontal speed for both slopes. The hydrostatic eta trace is independent.
    !> @param[in] j X index of the workset cell.
    !> @param[in] k Y index of the workset cell.
    !> @param[in] lower_recon Optional L1 HP traces; provided only for L2.
    !> @param[in] h_lower Optional L1 cell depths; required with lower_recon.
    SUBROUTINE reconstruct_kt_eta_cell(this,qp_expl,j,k,lower_recon,h_lower)

        !> Workspace containing the active HP-eta cell list and traces.
        CLASS(reconstruction_workspace_type), INTENT(INOUT) :: this

        !> Cell-centered physical states at the explicit stage.
        REAL(wp), INTENT(IN) :: qp_expl(:,:,:)

        !> X index of the workset cell.
        INTEGER, INTENT(IN) :: j

        !> Y index of the workset cell.
        INTEGER, INTENT(IN) :: k

        !> Optional L1 HP traces; provided only for L2.
        CLASS(reconstruction_workspace_type), INTENT(IN), OPTIONAL :: lower_recon

        !> Optional L1 cell depths; required with lower_recon.
        REAL(wp), INTENT(IN), OPTIONAL :: h_lower(:,:)

        !> Free-surface elevation stencil along x [m].
        REAL(wp) :: sx(3)

        !> Free-surface elevation stencil along y [m].
        REAL(wp) :: sy(3)

        !> Mobile thickness stencil along x [m].
        REAL(wp) :: hx(3)

        !> Mobile thickness stencil along y [m].
        REAL(wp) :: hy(3)

        !> Cartesian x coordinates of the free-surface stencil [m].
        REAL(wp) :: xx(3)

        !> Cartesian y coordinates of the free-surface stencil [m].
        REAL(wp) :: yy(3)

        !> Limited x derivative of free-surface elevation [-].
        REAL(wp) :: slope_x

        !> Limited y derivative of free-surface elevation [-].
        REAL(wp) :: slope_y

        !> Limited x derivative of mobile thickness [-].
        REAL(wp) :: slope_hx

        !> Limited y derivative of mobile thickness [-].
        REAL(wp) :: slope_hy

        !> Free-surface elevation at the cell centre [m].
        REAL(wp) :: eta_center

        !> West free-surface candidate [m].
        REAL(wp) :: eta_w

        !> East free-surface candidate [m].
        REAL(wp) :: eta_e

        !> South free-surface candidate [m].
        REAL(wp) :: eta_s

        !> North free-surface candidate [m].
        REAL(wp) :: eta_n

        !> Free-surface derivative obtained from limited depth and base derivatives [-].
        REAL(wp) :: slope_eta2

        !> Minmod combination of direct and depth-based free-surface derivatives [-].
        REAL(wp) :: slope_minmod

        !> West minmod free-surface candidate [m].
        REAL(wp) :: eta_w_mm

        !> East minmod free-surface candidate [m].
        REAL(wp) :: eta_e_mm

        !> South minmod free-surface candidate [m].
        REAL(wp) :: eta_s_mm

        !> North minmod free-surface candidate [m].
        REAL(wp) :: eta_n_mm

        !> Depth-based free-surface x derivative [-].
        REAL(wp) :: slope_eta2_x

        !> Depth-based free-surface y derivative [-].
        REAL(wp) :: slope_eta2_y

        !> Froude-weighted free-surface x derivative [-].
        REAL(wp) :: slope_blend_x

        !> Froude-weighted free-surface y derivative [-].
        REAL(wp) :: slope_blend_y

        !> West blended free-surface candidate [m].
        REAL(wp) :: eta_blend_w

        !> East blended free-surface candidate [m].
        REAL(wp) :: eta_blend_e

        !> South blended free-surface candidate [m].
        REAL(wp) :: eta_blend_s

        !> North blended free-surface candidate [m].
        REAL(wp) :: eta_blend_n

        !> Froude-dependent depth-reconstruction weight in x [-].
        REAL(wp) :: fr_weight_x

        !> Froude-dependent depth-reconstruction weight in y [-].
        REAL(wp) :: fr_weight_y

        !> Acceleration used in both directional wave speeds [m/s2].
        REAL(wp) :: blend_gravity

        !> Reduced gravity [m/s2] and hydrostatic coefficient [kg/(m2 s2)] at the cell centre.
        REAL(wp) :: g_prime,gamma_cell

        !> Local L1 elevations before forcing the boundary of the pressure path [m].
        REAL(wp) :: base_w,base_e,base_s,base_n

            ! A boundary datum is not an interior slope. Keep the unforced
            ! geometry for the limiter, including its opposite-face correction.
            IF (PRESENT(lower_recon)) THEN
                base_w=lower_recon%eta_cellW(j,k)
                IF (j==1) base_w=lower_recon%raw_x(1,k)
                base_e=lower_recon%eta_cellE(j,k)
                IF (j==comp_cells_x) base_e=lower_recon%raw_x(2,k)
                base_s=lower_recon%eta_cellS(j,k)
                IF (k==1) base_s=lower_recon%raw_y(1,j)
                base_n=lower_recon%eta_cellN(j,k)
                IF (k==comp_cells_y) base_n=lower_recon%raw_y(2,j)
            END IF
            IF (PRESENT(lower_recon)) THEN
                eta_center=qp_expl(1,j,k)+B_cent(j,k)+h_lower(j,k)
            ELSE
            eta_center=qp_expl(1,j,k)+B_cent(j,k)
            END IF
            slope_x=0.0_wp
            slope_y=0.0_wp
            slope_hx=0.0_wp
            slope_hy=0.0_wp

            IF ((j.GT.1).AND.(j.LT.comp_cells_x)) THEN
            IF (PRESENT(lower_recon)) THEN
                    sx=[qp_expl(1,j-1,k)+B_cent(j-1,k)+h_lower(j-1,k),eta_center, &
                        qp_expl(1,j+1,k)+B_cent(j+1,k)+h_lower(j+1,k)]
            ELSE
                sx=[qp_expl(1,j-1,k)+B_cent(j-1,k),eta_center,                                                         &
                    qp_expl(1,j+1,k)+B_cent(j+1,k)]
            END IF
                hx=[qp_expl(1,j-1,k),qp_expl(1,j,k),qp_expl(1,j+1,k)]
                xx=[x_comp(j-1),x_comp(j),x_comp(j+1)]
                CALL limit(sx,xx,limiter(1),slope_x)
                ! h_x is needed only by minmod and Froude-blended transport
                ! depths; the eta/path trace above is required by every mode.
                IF (kt_trace_reconstruction=='minmod' .OR.                                                           &
                    kt_trace_reconstruction=='froude_blend' .OR. &
                    kt_trace_reconstruction=='froude_blend_isotropic') CALL limit(hx,xx,limiter(1),slope_hx)

            END IF

            IF ((k.GT.1).AND.(k.LT.comp_cells_y)) THEN
            IF (PRESENT(lower_recon)) THEN
                    sy=[qp_expl(1,j,k-1)+B_cent(j,k-1)+h_lower(j,k-1),eta_center, &
                        qp_expl(1,j,k+1)+B_cent(j,k+1)+h_lower(j,k+1)]
            ELSE
                sy=[qp_expl(1,j,k-1)+B_cent(j,k-1),eta_center,                                                         &
                    qp_expl(1,j,k+1)+B_cent(j,k+1)]
            END IF
                hy=[qp_expl(1,j,k-1),qp_expl(1,j,k),qp_expl(1,j,k+1)]
                yy=[y_comp(k-1),y_comp(k),y_comp(k+1)]
                CALL limit(sy,yy,limiter(1),slope_y)
                IF (kt_trace_reconstruction=='minmod' .OR.                                                           &
                    kt_trace_reconstruction=='froude_blend' .OR. &
                    kt_trace_reconstruction=='froude_blend_isotropic') CALL limit(hy,yy,limiter(1),slope_hy)

            END IF

            eta_w=eta_center-reconstr_coeff*dx2*slope_x
            eta_e=eta_center+reconstr_coeff*dx2*slope_x
            eta_s=eta_center-reconstr_coeff*dy2*slope_y
            eta_n=eta_center+reconstr_coeff*dy2*slope_y

            ! K&P positivity correction for the eta_x traces used by the
            ! hydrostatic/path discretization.
            IF (PRESENT(lower_recon)) THEN
            IF ( eta_e .LT. base_e ) THEN
                eta_e=base_e
                eta_w=2.0_wp*eta_center-eta_e
            ELSEIF ( eta_w .LT. base_w ) THEN
                eta_w=base_w
                eta_e=2.0_wp*eta_center-eta_w

            END IF
            ELSE
            IF ( eta_e .LT. B_face_x(j+1,k) ) THEN
                eta_e=B_face_x(j+1,k)
                eta_w=2.0_wp*eta_center-eta_e
            ELSEIF ( eta_w .LT. B_face_x(j,k) ) THEN
                eta_w=B_face_x(j,k)
                eta_e=2.0_wp*eta_center-eta_w

            END IF
            END IF

            IF (PRESENT(lower_recon)) THEN
            IF ( eta_n .LT. base_n ) THEN
                eta_n=base_n
                eta_s=2.0_wp*eta_center-eta_n
            ELSEIF ( eta_s .LT. base_s ) THEN
                eta_s=base_s
                eta_n=2.0_wp*eta_center-eta_s

            END IF
            ELSE
            IF ( eta_n .LT. B_face_y(j,k+1) ) THEN
                eta_n=B_face_y(j,k+1)
                eta_s=2.0_wp*eta_center-eta_n
            ELSEIF ( eta_s .LT. B_face_y(j,k) ) THEN
                eta_s=B_face_y(j,k)
                eta_n=2.0_wp*eta_center-eta_s

            END IF
            END IF

            IF (this%layer==1) THEN
                IF (j==1) this%raw_x(1,k)=eta_w
                IF (j==comp_cells_x) this%raw_x(2,k)=eta_e
                IF (k==1) this%raw_y(1,j)=eta_s
                IF (k==comp_cells_y) this%raw_y(2,j)=eta_n
            END IF
            this%eta_cellW(j,k)=eta_w
            this%eta_cellE(j,k)=eta_e
            this%eta_cellS(j,k)=eta_s
            this%eta_cellN(j,k)=eta_n

            IF (kt_trace_reconstruction .EQ. 'minmod') THEN
                ! Alternative transport traces: minmod(eta_x, h_x+B_x), followed
                ! by the face-bed positivity correction. Hydrostatic eta stays above.
                IF (PRESENT(lower_recon)) THEN
                slope_eta2=reconstr_coeff*slope_hx +                                                                   &
                    (base_e-base_w)*one_by_dx
                ELSE
                slope_eta2=reconstr_coeff*slope_hx +                                                                   &
                    (B_face_x(j+1,k)-B_face_x(j,k))*one_by_dx
                END IF
                slope_minmod=minmod_slope_pair(reconstr_coeff*slope_x,slope_eta2)
                eta_w_mm=eta_center-dx2*slope_minmod
                eta_e_mm=eta_center+dx2*slope_minmod

                IF (PRESENT(lower_recon)) THEN
                IF ( eta_e_mm .LT. base_e ) THEN
                    eta_e_mm=base_e
                    eta_w_mm=2.0_wp*eta_center-eta_e_mm
                ELSEIF ( eta_w_mm .LT. base_w ) THEN
                    eta_w_mm=base_w
                    eta_e_mm=2.0_wp*eta_center-eta_w_mm

                END IF
                ELSE
                IF ( eta_e_mm .LT. B_face_x(j+1,k) ) THEN
                    eta_e_mm=B_face_x(j+1,k)
                    eta_w_mm=2.0_wp*eta_center-eta_e_mm
                ELSEIF ( eta_w_mm .LT. B_face_x(j,k) ) THEN
                    eta_w_mm=B_face_x(j,k)
                    eta_e_mm=2.0_wp*eta_center-eta_w_mm

                END IF
                END IF

                IF (PRESENT(lower_recon)) THEN
                this%h_minmod_interfaceR(j,k)=                                                                         &
                    MAX(eta_w_mm-base_w,0.0_wp)
                ELSE
                this%h_minmod_interfaceR(j,k)=                                                                         &
                    MAX(eta_w_mm-B_face_x(j,k),0.0_wp)
                END IF
                IF (PRESENT(lower_recon)) THEN
                this%h_minmod_interfaceL(j+1,k)=                                                                       &
                    MAX(eta_e_mm-base_e,0.0_wp)
                ELSE
                this%h_minmod_interfaceL(j+1,k)=                                                                       &
                    MAX(eta_e_mm-B_face_x(j+1,k),0.0_wp)
                END IF

                IF (PRESENT(lower_recon)) THEN
                slope_eta2=reconstr_coeff*slope_hy +                                                                   &
                    (base_n-base_s)*one_by_dy
                ELSE
                slope_eta2=reconstr_coeff*slope_hy +                                                                   &
                    (B_face_y(j,k+1)-B_face_y(j,k))*one_by_dy
                END IF
                slope_minmod=minmod_slope_pair(reconstr_coeff*slope_y,slope_eta2)
                eta_s_mm=eta_center-dy2*slope_minmod
                eta_n_mm=eta_center+dy2*slope_minmod

                IF (PRESENT(lower_recon)) THEN
                IF ( eta_n_mm .LT. base_n ) THEN
                    eta_n_mm=base_n
                    eta_s_mm=2.0_wp*eta_center-eta_n_mm
                ELSEIF ( eta_s_mm .LT. base_s ) THEN
                    eta_s_mm=base_s
                    eta_n_mm=2.0_wp*eta_center-eta_s_mm

                END IF
                ELSE
                IF ( eta_n_mm .LT. B_face_y(j,k+1) ) THEN
                    eta_n_mm=B_face_y(j,k+1)
                    eta_s_mm=2.0_wp*eta_center-eta_n_mm
                ELSEIF ( eta_s_mm .LT. B_face_y(j,k) ) THEN
                    eta_s_mm=B_face_y(j,k)
                    eta_n_mm=2.0_wp*eta_center-eta_s_mm

                END IF
                END IF

                IF (PRESENT(lower_recon)) THEN
                this%h_minmod_interfaceT(j,k)=                                                                         &
                    MAX(eta_s_mm-base_s,0.0_wp)
                ELSE
                this%h_minmod_interfaceT(j,k)=                                                                         &
                    MAX(eta_s_mm-B_face_y(j,k),0.0_wp)
                END IF
                IF (PRESENT(lower_recon)) THEN
                this%h_minmod_interfaceB(j,k+1)=                                                                       &
                    MAX(eta_n_mm-base_n,0.0_wp)
                ELSE
                this%h_minmod_interfaceB(j,k+1)=                                                                       &
                    MAX(eta_n_mm-B_face_y(j,k+1),0.0_wp)
                END IF

            END IF

        IF (kt_trace_reconstruction=='froude_blend' .OR.                                                               &
            kt_trace_reconstruction=='froude_blend_isotropic') THEN
            ! Use the same scalar blend law with either directional or horizontal speed.
            IF (kt_trace_reconstruction=='froude_blend_isotropic') THEN
                fr_weight_x=froude_h_blend_weight(qp_expl(1,j,k),                                                      &
                    HYPOT(qp_expl(idx_u,j,k),qp_expl(idx_v,j,k)),grav)
                fr_weight_y=fr_weight_x
            ELSE
                ! Match the single-layer uniform-profile wave speed at the donor cell.
                ! Keep the original scaling for coupled layers and nonuniform profiles.
                blend_gravity=grav
                IF (n_layers==1 .AND. qp_expl(idx_h,j,k)>dry_thickness_tolerance) THEN
                    IF (.NOT.has_nonuniform_profiles(this%layer)) THEN
                        CALL eval_hydrostatic_coefficient(qp_expl(:,j,k),g_prime,gamma_cell)
                        blend_gravity=grav_coeff(j,k)*g_prime
                    END IF
                END IF
                fr_weight_x=froude_h_blend_weight(qp_expl(idx_h,j,k),qp_expl(idx_u,j,k),blend_gravity)
                fr_weight_y=froude_h_blend_weight(qp_expl(idx_h,j,k),qp_expl(idx_v,j,k),blend_gravity)
            END IF
            IF (PRESENT(lower_recon)) THEN
                slope_eta2_x=reconstr_coeff*slope_hx +                                                                 &
                    (base_e-base_w)*one_by_dx
            ELSE
                slope_eta2_x=reconstr_coeff*slope_hx +                                                                 &
                    (B_face_x(j+1,k)-B_face_x(j,k))*one_by_dx
            END IF
            IF (PRESENT(lower_recon)) THEN
                slope_eta2_y=reconstr_coeff*slope_hy +                                                                 &
                    (base_n-base_s)*one_by_dy
            ELSE
                slope_eta2_y=reconstr_coeff*slope_hy +                                                                 &
                    (B_face_y(j,k+1)-B_face_y(j,k))*one_by_dy
            END IF
            slope_blend_x=(1.0_wp-fr_weight_x)*reconstr_coeff*slope_x +                                                &
                fr_weight_x*slope_eta2_x
            slope_blend_y=(1.0_wp-fr_weight_y)*reconstr_coeff*slope_y +                                                &
                fr_weight_y*slope_eta2_y

            eta_blend_w=eta_center-dx2*slope_blend_x
            eta_blend_e=eta_center+dx2*slope_blend_x

            IF (PRESENT(lower_recon)) THEN
                IF ( eta_blend_e .LT. base_e ) THEN
                    eta_blend_e=base_e
                    eta_blend_w=2.0_wp*eta_center-eta_blend_e
                ELSEIF ( eta_blend_w .LT. base_w ) THEN
                    eta_blend_w=base_w
                    eta_blend_e=2.0_wp*eta_center-eta_blend_w

                END IF
            ELSE
                IF ( eta_blend_e .LT. B_face_x(j+1,k) ) THEN
                    eta_blend_e=B_face_x(j+1,k)
                    eta_blend_w=2.0_wp*eta_center-eta_blend_e
                ELSEIF ( eta_blend_w .LT. B_face_x(j,k) ) THEN
                    eta_blend_w=B_face_x(j,k)
                    eta_blend_e=2.0_wp*eta_center-eta_blend_w

                END IF
            END IF

            IF (PRESENT(lower_recon)) THEN
                this%h_froude_interfaceR(j,k)=                                                                         &
                    MAX(eta_blend_w-base_w,0.0_wp)
            ELSE
                this%h_froude_interfaceR(j,k)=                                                                         &
                    MAX(eta_blend_w-B_face_x(j,k),0.0_wp)
            END IF
            IF (PRESENT(lower_recon)) THEN
                this%h_froude_interfaceL(j+1,k)=                                                                       &
                    MAX(eta_blend_e-base_e,0.0_wp)
            ELSE
                this%h_froude_interfaceL(j+1,k)=                                                                       &
                    MAX(eta_blend_e-B_face_x(j+1,k),0.0_wp)
            END IF

            eta_blend_s=eta_center-dy2*slope_blend_y
            eta_blend_n=eta_center+dy2*slope_blend_y

            IF (PRESENT(lower_recon)) THEN
                IF ( eta_blend_n .LT. base_n ) THEN
                    eta_blend_n=base_n
                    eta_blend_s=2.0_wp*eta_center-eta_blend_n
                ELSEIF ( eta_blend_s .LT. base_s ) THEN
                    eta_blend_s=base_s
                    eta_blend_n=2.0_wp*eta_center-eta_blend_s

                END IF
            ELSE
                IF ( eta_blend_n .LT. B_face_y(j,k+1) ) THEN
                    eta_blend_n=B_face_y(j,k+1)
                    eta_blend_s=2.0_wp*eta_center-eta_blend_n
                ELSEIF ( eta_blend_s .LT. B_face_y(j,k) ) THEN
                    eta_blend_s=B_face_y(j,k)
                    eta_blend_n=2.0_wp*eta_center-eta_blend_s

                END IF
            END IF

            IF (PRESENT(lower_recon)) THEN
                this%h_froude_interfaceT(j,k)=                                                                         &
                    MAX(eta_blend_s-base_s,0.0_wp)
            ELSE
                this%h_froude_interfaceT(j,k)=                                                                         &
                    MAX(eta_blend_s-B_face_y(j,k),0.0_wp)
            END IF
            IF (PRESENT(lower_recon)) THEN
                this%h_froude_interfaceB(j,k+1)=                                                                       &
                    MAX(eta_blend_n-base_n,0.0_wp)
            ELSE
                this%h_froude_interfaceB(j,k+1)=                                                                       &
                    MAX(eta_blend_n-B_face_y(j,k+1),0.0_wp)
            END IF

        END IF

    END SUBROUTINE reconstruct_kt_eta_cell

    !******************************************************************************
    !> \brief Compute a smooth blend weight from the local Froude number.
    !> @details Compute Fr=abs(speed)/sqrt(gravity*h) for wet depth and positive gravity.
    !> Directional single-layer uniform profiles use G*g_prime. Other branches use grav.
    !> Return the cubic smoothstep of the clamped normalized Froude number over
    !> [0.8,1.2]. Dry and nonpositive-gravity states return zero.
    !> \param[in] h Flow depth [m].
    !> \param[in] speed Velocity component or horizontal speed [m/s].
    !> \param[in] gravity Gravitational acceleration used for blending [m/s2].
    !> \return Blend weight between zero and one.
    !******************************************************************************
    PURE FUNCTION froude_h_blend_weight(h,speed,gravity) RESULT(weight)

        !> Flow depth [m].
        REAL(wp), INTENT(IN) :: h

        !> Velocity component or horizontal speed [m/s].
        REAL(wp), INTENT(IN) :: speed

        !> Gravitational acceleration used for blending [m/s2].
        REAL(wp), INTENT(IN) :: gravity

        !> Returned Froude-dependent depth-reconstruction weight [-].
        REAL(wp) :: weight

        !> Local blending Froude number [-].
        REAL(wp) :: fr

        !> Froude number mapped to the transition interval [-].
        REAL(wp) :: scaled

        weight=0.0_wp
        IF ( (h .LE. dry_thickness_tolerance) .OR. (gravity .LE. 0.0_wp) ) RETURN

        fr=ABS(speed)/SQRT(gravity*h)
        scaled=MIN(1.0_wp,MAX(0.0_wp,                                                                                  &
            (fr-fr_blend_lower)/(fr_blend_upper-fr_blend_lower)))
        weight=scaled*scaled*(3.0_wp-2.0_wp*scaled)
    END FUNCTION froude_h_blend_weight

    !******************************************************************************
    !> \brief Apply the two-argument minmod limiter to a pair of slopes.
    !> @details Return the signed smaller magnitude when the product of the slopes is
    !> positive, and zero otherwise. This local helper limits a pair of slopes.
    !> \param[in] slope_a First slope candidate.
    !> \param[in] slope_b Second slope candidate.
    !> \return Same-sign slope with the smaller magnitude, or zero.
    !******************************************************************************
    PURE FUNCTION minmod_slope_pair(slope_a,slope_b) RESULT(slope)

        !> First slope candidate.
        REAL(wp), INTENT(IN) :: slope_a

        !> Second slope candidate.
        REAL(wp), INTENT(IN) :: slope_b

        !> Returned minmod derivative, in the units of its input slopes.
        REAL(wp) :: slope
        slope=0.0_wp
        IF ( slope_a*slope_b .GT. 0.0_wp )                                                                             &
            slope=SIGN(MIN(ABS(slope_a),ABS(slope_b)),slope_a)
    END FUNCTION minmod_slope_pair

    !> \brief Apply one side's boundary condition to the linear reconstruction slope.
    !> \details Flag 0 limits a Dirichlet boundary stencil, flag 1 prescribes the
    !>          Neumann slope, and flag 2 uses the adjacent-cell secant.
    !> \param[in] center_value Value in the boundary-adjacent cell.
    !> \param[in] adjacent_value Value in the next cell inward from the boundary.
    !> \param[in] boundary_coordinate Coordinate of the physical boundary.
    !> \param[in] center_coordinate Coordinate of the boundary-adjacent cell center.
    !> \param[in] adjacent_coordinate Coordinate of the next cell inward.
    !> \param[in] boundary_flag Boundary mode (Dirichlet, Neumann or secant).
    !> \param[in] boundary_value Dirichlet value or Neumann derivative.
    !> \param[in] inverse_spacing Inverse uniform grid spacing for secant mode.
    !> \param[in] limiter_id Limiter selector.
    !> \param[in] lower_boundary True for west/south, false for east/north.
    !> \param[out] slope Limited or prescribed derivative.
    SUBROUTINE boundary_reconstruction_slope(center_value,adjacent_value,                                              &
            boundary_coordinate,center_coordinate,adjacent_coordinate,                                                 &
            boundary_flag,boundary_value,inverse_spacing,limiter_id,                                                   &
            lower_boundary,slope)

        !> Value in the boundary-adjacent cell.
        REAL(wp), INTENT(IN) :: center_value

        !> Value in the next cell inward from the boundary.
        REAL(wp), INTENT(IN) :: adjacent_value

        !> Coordinate of the physical boundary.
        REAL(wp), INTENT(IN) :: boundary_coordinate

        !> Coordinate of the boundary-adjacent cell center.
        REAL(wp), INTENT(IN) :: center_coordinate

        !> Coordinate of the next cell inward.
        REAL(wp), INTENT(IN) :: adjacent_coordinate

        !> Dirichlet value or Neumann derivative.
        REAL(wp), INTENT(IN) :: boundary_value

        !> Inverse uniform grid spacing for secant mode.
        REAL(wp), INTENT(IN) :: inverse_spacing

        !> Boundary mode (Dirichlet, Neumann or secant).
        INTEGER, INTENT(IN) :: boundary_flag

        !> Limiter selector.
        INTEGER, INTENT(IN) :: limiter_id

        !> True for west/south, false for east/north.
        LOGICAL, INTENT(IN) :: lower_boundary

        !> Limited or prescribed derivative.
        REAL(wp), INTENT(OUT) :: slope

        !> Three boundary reconstruction values of the selected component.
        REAL(wp) :: stencil_values(3)

        !> Three corresponding stencil coordinates [m].
        REAL(wp) :: stencil_coordinates(3)

        IF (boundary_flag .EQ. 0) THEN
            stencil_values(2)=center_value
            stencil_coordinates(2)=center_coordinate

            IF (lower_boundary) THEN
                stencil_values(1)=boundary_value
                stencil_values(3)=adjacent_value
                stencil_coordinates(1)=boundary_coordinate
                stencil_coordinates(3)=adjacent_coordinate
            ELSE
                stencil_values(1)=adjacent_value
                stencil_values(3)=boundary_value
                stencil_coordinates(1)=adjacent_coordinate
                stencil_coordinates(3)=boundary_coordinate

            END IF

            CALL limit(stencil_values,stencil_coordinates,limiter_id,slope)
        ELSEIF (boundary_flag .EQ. 1) THEN
            slope=boundary_value
        ELSEIF (boundary_flag .EQ. 2) THEN

            IF (lower_boundary) THEN
                slope=(adjacent_value-center_value)*inverse_spacing
            ELSE
                slope=(center_value-adjacent_value)*inverse_spacing

            END IF

        END IF
    END SUBROUTINE boundary_reconstruction_slope

    !> \brief Read one centre value for a direct reconstruction stencil.
    !> \details KT uses the cell-centred velocities already obtained by
    !>          qc_to_qp, which applies the v2 mass-based desingularization.
    !>          Auxiliary u/v are set to zero below the HP dry-depth threshold
    !>          so a dry cell cannot supply a velocity to a neighbouring limiter.
    !>          Depth, volumetric momenta, temperature and composition remain
    !>          unchanged; neither the input physical nor conservative state is
    !>          modified. The function is allocation-free and thread-safe.
    !> \param[in] qp_center Read-only physical centre fields, including halo.
    !> \param[in] component Primitive component index; idx_u/idx_v are velocities.
    !> \param[in] j X index of the centre stencil entry.
    !> \param[in] k Y index of the centre stencil entry.
    !> \return Original centre value, or zero for a dry velocity.
    PURE FUNCTION reconstruction_cell_value(qp_center,component,j,k) RESULT(value)

        !> Read-only physical centre fields, including halo.
        REAL(wp), INTENT(IN) :: qp_center(:,:,:)

        !> Primitive component index; idx_u/idx_v are velocities.
        INTEGER, INTENT(IN) :: component

        !> X index of the centre stencil entry.
        INTEGER, INTENT(IN) :: j

        !> Y index of the centre stencil entry.
        INTEGER, INTENT(IN) :: k

        !> Returned primitive component with the dry-velocity convention applied.
        REAL(wp) :: value

        value = qp_center(component,j,k)

        IF ((component .EQ. idx_u) .OR. (component .EQ. idx_v)) THEN
            IF (qp_center(1,j,k) .LE. dry_thickness_tolerance) value = 0.0_wp

        END IF
    END FUNCTION reconstruction_cell_value

    !******************************************************************************
    !> \brief Complete external ghost and radial-wall traces after reconstruction.
    !> @details Complete external ghost states and radial-source reflections after the
    !> cell-side reconstruction. Each worksharing region writes its own face
    !> entries. The subsequent KT pass selects transport depths; this procedure
    !> does not advance the conservative cell state.
    !>
    !> \param[in,out] this Persistent reconstructed traces, HP candidates and per-thread scratch.
    !> \param[in] qp_center Unmodified cell-centered physical states used by all HP candidate
    !> phases.
    !> \param[in] solve_cells Number of entries in the active-cell index lists.
    !> \param[in] j_cent X indices of active cells; only the first solve_cells entries are used.
    !> \param[in] k_cent Y indices of active cells; only the first solve_cells entries are used.
    !> \param[in] use_kt_direct Use direct KT traces instead of the HP dry-state projection.
    !******************************************************************************

    SUBROUTINE apply_hp_reconstruction( this, qp_center, solve_cells, j_cent, k_cent, use_kt_direct )

    USE geometry_2d, ONLY : sourceW, sourceE, sourceS, sourceN

    IMPLICIT NONE

        !> Persistent reconstructed traces, HP candidates and per-thread scratch.
        CLASS(reconstruction_workspace_type), INTENT(INOUT) :: this

        !> Unmodified cell-centered physical states used by all HP candidate phases.
        REAL(wp), INTENT(IN) :: qp_center(:,:,:)

        !> Number of entries in the active-cell index lists.
        INTEGER, INTENT(IN) :: solve_cells

        !> X indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: j_cent(:)

        !> Y indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: k_cent(:)

        !> Use direct KT traces instead of the HP dry-state projection.
        LOGICAL, INTENT(IN) :: use_kt_direct

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Entry index in the current compact worklist.
        INTEGER :: l

        ! Final primitive traces are already populated by reconstruct().
        ! This region handles only boundaries that require completed cell traces.
        !$OMP PARALLEL PRIVATE(l,j,k)

        ! Preserve the solver's existing external ghost convention after replacing
        ! the cell-owned traces.
        !$OMP DO
        DO k = 1, comp_cells_y
            this%qp_adv_interfaceL(:,1,k) = this%qp_adv_interfaceR(:,1,k)
            this%qp_adv_interfaceR(:,comp_interfaces_x,k) =                                                            &
                this%qp_adv_interfaceL(:,comp_interfaces_x,k)

        END DO
        !$OMP END DO

        !$OMP DO
        DO j = 1, comp_cells_x
            this%qp_adv_interfaceB(:,j,1) = this%qp_adv_interfaceT(:,j,1)
            this%qp_adv_interfaceT(:,j,comp_interfaces_y) =                                                            &
                this%qp_adv_interfaceB(:,j,comp_interfaces_y)

        END DO
        !$OMP END DO

        ! Rebuild the internal reflecting side of radial-source cells from the
        ! reconstructed transport state. Reflect primitive momentum and normal velocity.
        IF ( radial_source_flag ) THEN
            !$OMP DO
            DO l = 1, solve_cells
                j = j_cent(l)
                k = k_cent(l)
                IF ( source_cell(j,k) .NE. 2 ) CYCLE

                IF ( sourceE(j,k) ) THEN
                    this%qp_adv_interfaceR(:,j+1,k) =                                                                  &
                        this%qp_adv_interfaceL(:,j+1,k)
                    this%qp_adv_interfaceR(2,j+1,k) =                                                                  &
                        -this%qp_adv_interfaceR(2,j+1,k)
                    this%eta_interfaceR(j+1,k) = this%eta_interfaceL(j+1,k)
                ELSEIF ( sourceW(j,k) ) THEN
                    this%qp_adv_interfaceL(:,j,k) = this%qp_adv_interfaceR(:,j,k)
                    this%qp_adv_interfaceL(2,j,k) = -this%qp_adv_interfaceL(2,j,k)
                    this%eta_interfaceL(j,k) = this%eta_interfaceR(j,k)

                END IF

                IF ( sourceN(j,k) ) THEN
                    this%qp_adv_interfaceT(:,j,k+1) =                                                                  &
                        this%qp_adv_interfaceB(:,j,k+1)
                    this%qp_adv_interfaceT(3,j,k+1) =                                                                  &
                        -this%qp_adv_interfaceT(3,j,k+1)
                    this%eta_interfaceT(j,k+1) = this%eta_interfaceB(j,k+1)
                ELSEIF ( sourceS(j,k) ) THEN
                    this%qp_adv_interfaceB(:,j,k) = this%qp_adv_interfaceT(:,j,k)
                    this%qp_adv_interfaceB(3,j,k) = -this%qp_adv_interfaceB(3,j,k)
                    this%eta_interfaceB(j,k) = this%eta_interfaceT(j,k)

                END IF

            END DO
            !$OMP END DO
        END IF

        !$OMP END PARALLEL

    END SUBROUTINE apply_hp_reconstruction

    !> \brief Release all reconstructed-state and HP work arrays.
    !> @details Deallocate the initialized primitive, geometric, depth-candidate and HP
    !> workset arrays. The canonical fluid state and shared geometry are external.
    !>
    !> \param[in,out] this Persistent reconstructed traces, HP candidates and per-thread scratch.

    SUBROUTINE finalize_reconstruction( this )

        !> Persistent reconstructed traces, HP candidates and per-thread scratch.
        CLASS(reconstruction_workspace_type), INTENT(INOUT) :: this



        DEALLOCATE( this%qp_adv_interfaceL )
        DEALLOCATE( this%h_selected_interfaceL )
        DEALLOCATE( this%qp_adv_interfaceR )
        DEALLOCATE( this%h_selected_interfaceR )
        DEALLOCATE( this%qp_adv_interfaceB )
        DEALLOCATE( this%h_selected_interfaceB )
        DEALLOCATE( this%qp_adv_interfaceT )
        DEALLOCATE( this%h_selected_interfaceT )

        DEALLOCATE( this%qp_cellW )
        DEALLOCATE( this%qp_cellE )
        DEALLOCATE( this%qp_cellS )
        DEALLOCATE( this%qp_cellN )

        IF (this%layer==1) DEALLOCATE(this%raw_x,this%raw_y)
        DEALLOCATE( this%eta_cellW )
        DEALLOCATE( this%eta_cellE )
        DEALLOCATE( this%eta_cellS )
        DEALLOCATE( this%eta_cellN )
        DEALLOCATE( this%eta_interfaceL )
        DEALLOCATE( this%eta_interfaceR )
        DEALLOCATE( this%eta_interfaceB )
        DEALLOCATE( this%eta_interfaceT )
        DEALLOCATE( this%h_minmod_interfaceL )
        DEALLOCATE( this%h_minmod_interfaceR )
        DEALLOCATE( this%h_minmod_interfaceB )
        DEALLOCATE( this%h_minmod_interfaceT )
        DEALLOCATE( this%h_froude_interfaceL )
        DEALLOCATE( this%h_froude_interfaceR )
        DEALLOCATE( this%h_froude_interfaceB )
        DEALLOCATE( this%h_froude_interfaceT )

        DEALLOCATE( this%hp_eta_mask )
        DEALLOCATE( this%hp_eta_j )
        DEALLOCATE( this%hp_eta_k )


    END SUBROUTINE finalize_reconstruction

    !> @brief Store the HP workset built once by the active-domain refresh.
    !> @details Copy the active prefix of the caller's ordered HP list into the existing
    !> workspace and mark it prepared, avoiding a second neighbour search.
    !> @param[in,out] this Reconstruction workspace whose HP list is updated.
    !> @param[in] hp_cells Number of HP workset entries.
    !> @param[in] hp_j X-cell indices of the HP workset.
    !> @param[in] hp_k Y-cell indices of the HP workset.
    SUBROUTINE prepare_hp_workset(this, hp_cells, hp_j, hp_k)

        !> Reconstruction workspace whose HP list is updated.
        CLASS(reconstruction_workspace_type), INTENT(INOUT) :: this

        !> Number of HP workset entries.
        INTEGER, INTENT(IN) :: hp_cells

        !> X-cell indices of the HP workset.
        INTEGER, INTENT(IN) :: hp_j(:)

        !> Y-cell indices of the HP workset.
        INTEGER, INTENT(IN) :: hp_k(:)
        this%hp_eta_cells = hp_cells
        this%hp_eta_j(1:hp_cells) = hp_j(1:hp_cells)
        this%hp_eta_k(1:hp_cells) = hp_k(1:hp_cells)
        this%hp_workset_prepared = .TRUE.
    END SUBROUTINE prepare_hp_workset

    !> @brief Reconstruct KT free-surface and transport-depth traces on the HP workset.
    !> @details Decode the configured h_x, eta-based, minmod or Froude-blend mode.
    !> Complete candidate and boundary corrections before selecting the transport
    !> depths, so wave speeds and fluxes consume the same wet/dry state. Retain
    !> the independent geometric traces for the hydrostatic paths.
    !> @param[in,out] this Reconstruction workspace and output face traces.
    !> @param[in] qp_expl Cell-centered primitive states with stencil halo.
    !> @param[in] lower_recon Optional L1 HP workspace defining the L2 side bases.
    SUBROUTINE reconstruct_kt_eta_traces(this,qp_expl,lower_recon)
    USE geometry_2d, ONLY : sourceW,sourceE,sourceS,sourceN

        !> Reconstruction workspace and output face traces.
        CLASS(reconstruction_workspace_type), INTENT(INOUT) :: this

        !> Cell-centered primitive states with stencil halo.
        REAL(wp), INTENT(IN) :: qp_expl(:,:,:)

        !> Optional L1 HP workspace defining the L2 side bases.
        CLASS(reconstruction_workspace_type), INTENT(IN), OPTIONAL :: lower_recon

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Selected KT trace reconstruction mode.
        INTEGER :: kt_mode

        !> Whether the cell touches a prescribed source boundary.
        LOGICAL :: source_boundary

        IF (PRESENT(lower_recon)) THEN
            IF (this%layer/=2 .OR. lower_recon%layer/=1) &
                ERROR STOP 'Invalid L2 face-base reconstruction pairing'
        END IF

        ! Decode the configuration once, outside the reconstruction face loop.
        SELECT CASE (TRIM(kt_trace_reconstruction))
        CASE ('h_x')
            kt_mode=1
        CASE ('minmod')
            kt_mode=3
        CASE ('froude_blend','froude_blend_isotropic')
            kt_mode=4
        CASE DEFAULT
            kt_mode=2

        END SELECT

        IF (kt_trace_reconstruction=='froude_blend' .OR. &
                    kt_trace_reconstruction=='froude_blend_isotropic') THEN

            DO k=1,comp_cells_y
                this%h_froude_interfaceL(1,k)=this%h_froude_interfaceR(1,k)
                this%h_froude_interfaceR(comp_interfaces_x,k)=                                                         &
                    this%h_froude_interfaceL(comp_interfaces_x,k)

            END DO

            DO j=1,comp_cells_x
                this%h_froude_interfaceB(j,1)=this%h_froude_interfaceT(j,1)
                this%h_froude_interfaceT(j,comp_interfaces_y)=                                                         &
                    this%h_froude_interfaceB(j,comp_interfaces_y)

            END DO

        END IF

        ! The eta pass must complete before boundary/radial correction, and
        ! selected depths must wait for those corrections. Reuse one team
        ! across the two independent HP-cell passes and the serial middle phase.
        !$OMP PARALLEL PRIVATE(l,j,k,source_boundary)
        !$OMP DO
        DO l=1,this%hp_eta_cells
            j=this%hp_eta_j(l)
            k=this%hp_eta_k(l)
            this%eta_interfaceR(j,k)=this%eta_cellW(j,k)
            this%eta_interfaceL(j+1,k)=this%eta_cellE(j,k)
            this%eta_interfaceT(j,k)=this%eta_cellS(j,k)
            this%eta_interfaceB(j,k+1)=this%eta_cellN(j,k)

            IF (j.EQ.1) THEN
                this%eta_interfaceL(1,k)=this%eta_interfaceR(1,k)
                IF ( kt_trace_reconstruction .EQ. 'minmod' )                                                           &
                    this%h_minmod_interfaceL(1,k)=this%h_minmod_interfaceR(1,k)

            END IF

            IF (j.EQ.comp_cells_x) THEN
                this%eta_interfaceR(comp_interfaces_x,k)=                                                              &
                    this%eta_interfaceL(comp_interfaces_x,k)
                IF ( kt_trace_reconstruction .EQ. 'minmod' )                                                           &
                    this%h_minmod_interfaceR(comp_interfaces_x,k)=                                                     &
                    this%h_minmod_interfaceL(comp_interfaces_x,k)

            END IF

            IF (k.EQ.1) THEN
                this%eta_interfaceB(j,1)=this%eta_interfaceT(j,1)
                IF ( kt_trace_reconstruction .EQ. 'minmod' )                                                           &
                    this%h_minmod_interfaceB(j,1)=this%h_minmod_interfaceT(j,1)

            END IF

            IF (k.EQ.comp_cells_y) THEN
                this%eta_interfaceT(j,comp_interfaces_y)=                                                              &
                    this%eta_interfaceB(j,comp_interfaces_y)
                IF ( kt_trace_reconstruction .EQ. 'minmod' )                                                           &
                    this%h_minmod_interfaceT(j,comp_interfaces_y)=                                                     &
                    this%h_minmod_interfaceB(j,comp_interfaces_y)

            END IF

        END DO
        !$OMP END DO

        !$OMP SINGLE
        DO k=1,comp_cells_y
            this%qp_adv_interfaceL(:,1,k)=this%qp_adv_interfaceR(:,1,k)
            this%qp_adv_interfaceR(:,comp_interfaces_x,k)=                                                             &
                this%qp_adv_interfaceL(:,comp_interfaces_x,k)

        END DO

        DO j=1,comp_cells_x
            this%qp_adv_interfaceB(:,j,1)=this%qp_adv_interfaceT(:,j,1)
            this%qp_adv_interfaceT(:,j,comp_interfaces_y)=                                                             &
                this%qp_adv_interfaceB(:,j,comp_interfaces_y)

        END DO
        ! reconstruct() has already reflected the primitive states
        ! at the internal radial-source wall. The eta pass above overwrites its
        ! scalar ghost traces: restore equal depths on both sides, including the
        ! selected transport reconstruction, before evaluating speeds and fluxes.
        ! Injection is volumetric; no mass may cross this excluded inner boundary.
        IF ( radial_source_flag ) THEN

            DO l=1,this%hp_eta_cells
                j=this%hp_eta_j(l)
                k=this%hp_eta_k(l)
                IF ( source_cell(j,k) .NE. 2 ) CYCLE

                IF ( sourceE(j,k) ) THEN
                    this%eta_interfaceR(j+1,k)=this%eta_interfaceL(j+1,k)
                    IF ( kt_trace_reconstruction .EQ. 'minmod' )                                                       &
                        this%h_minmod_interfaceR(j+1,k)=this%h_minmod_interfaceL(j+1,k)
                    IF (kt_trace_reconstruction=='froude_blend' .OR. &
                    kt_trace_reconstruction=='froude_blend_isotropic') &
                        this%h_froude_interfaceR(j+1,k)=this%h_froude_interfaceL(j+1,k)
                ELSEIF ( sourceW(j,k) ) THEN
                    this%eta_interfaceL(j,k)=this%eta_interfaceR(j,k)
                    IF ( kt_trace_reconstruction .EQ. 'minmod' )                                                       &
                        this%h_minmod_interfaceL(j,k)=this%h_minmod_interfaceR(j,k)
                    IF (kt_trace_reconstruction=='froude_blend' .OR. &
                    kt_trace_reconstruction=='froude_blend_isotropic') &
                        this%h_froude_interfaceL(j,k)=this%h_froude_interfaceR(j,k)

                END IF

                IF ( sourceN(j,k) ) THEN
                    this%eta_interfaceT(j,k+1)=this%eta_interfaceB(j,k+1)
                    IF ( kt_trace_reconstruction .EQ. 'minmod' )                                                       &
                        this%h_minmod_interfaceT(j,k+1)=this%h_minmod_interfaceB(j,k+1)
                    IF (kt_trace_reconstruction=='froude_blend' .OR. &
                    kt_trace_reconstruction=='froude_blend_isotropic') &
                        this%h_froude_interfaceT(j,k+1)=this%h_froude_interfaceB(j,k+1)
                ELSEIF ( sourceS(j,k) ) THEN
                    this%eta_interfaceB(j,k)=this%eta_interfaceT(j,k)
                    IF ( kt_trace_reconstruction .EQ. 'minmod' )                                                       &
                        this%h_minmod_interfaceB(j,k)=this%h_minmod_interfaceT(j,k)
                    IF (kt_trace_reconstruction=='froude_blend' .OR. &
                    kt_trace_reconstruction=='froude_blend_isotropic') &
                        this%h_froude_interfaceB(j,k)=this%h_froude_interfaceT(j,k)

                END IF

            END DO

        END IF

        ! A prescribed boundary depth is an external wet state even when the
        ! adjacent interior cell starts dry. The cell-based eta/minmod/Froude
        ! candidates above must not erase a Dirichlet depth imposed by the
        ! first primitive reconstruction pass. Apply this before the final
        ! composition normalization and discharge-to-velocity conversion.
        ! Select final depths after eta and radial boundary corrections.
        ! Keep the direct h_x candidate available for characteristic speed bounds.
        !$OMP END SINGLE

        !$OMP DO
        DO l=1,this%hp_eta_cells
            j=this%hp_eta_j(l)
            k=this%hp_eta_k(l)
            source_boundary=is_source_boundary_cell(j,k,this%layer)
            IF (PRESENT(lower_recon)) THEN
            IF (.NOT.source_boundary) THEN
                IF (j==1) CALL preserve_dirichlet_hp_depth(bcW(idx_h,this%layer),this%qp_adv_interfaceR(:,j,k),        &
                    lower_recon%eta_cellW(j,k),this%eta_interfaceR(j,k),this%h_minmod_interfaceR(j,k), &
                    this%h_froude_interfaceR(j,k))
                IF (j==comp_cells_x) CALL preserve_dirichlet_hp_depth(bcE(idx_h,this%layer),                           &
                    this%qp_adv_interfaceL(:,j+1,k),lower_recon%eta_cellE(j,k), &
                    this%eta_interfaceL(j+1,k), &
                    this%h_minmod_interfaceL(j+1,k),this%h_froude_interfaceL(j+1,k))
                IF (k==1) CALL preserve_dirichlet_hp_depth(bcS(idx_h,this%layer),this%qp_adv_interfaceT(:,j,k),        &
                    lower_recon%eta_cellS(j,k),this%eta_interfaceT(j,k),this%h_minmod_interfaceT(j,k), &
                    this%h_froude_interfaceT(j,k))
                IF (k==comp_cells_y) CALL preserve_dirichlet_hp_depth(bcN(idx_h,this%layer),                           &
                    this%qp_adv_interfaceB(:,j,k+1),lower_recon%eta_cellN(j,k), &
                    this%eta_interfaceB(j,k+1), &
                    this%h_minmod_interfaceB(j,k+1),this%h_froude_interfaceB(j,k+1))
            END IF
            ! If only L1 is imposed, translate the L2 surface with its base.
            ! Preserve the independently reconstructed upper thickness.
            IF (.NOT.source_boundary .AND. .NOT.(lateral_source_flag .AND. source_cell(j,k)==2)) THEN
                IF (j==1 .AND. comp_cells_x>1 .AND. bcW(idx_h,1)%flag==0 .AND. bcW(idx_h,2)%flag/=0) THEN
                    this%eta_interfaceR(j,k)=lower_recon%eta_cellW(j,k) +                                              &
                        MAX(0.0_wp,this%eta_cellW(j,k)-lower_recon%raw_x(1,k))
                END IF
                IF (j==comp_cells_x .AND. comp_cells_x>1 .AND. bcE(idx_h,1)%flag==0 .AND. bcE(idx_h,2)%flag/=0) THEN
                    this%eta_interfaceL(j+1,k)=lower_recon%eta_cellE(j,k) +                                            &
                        MAX(0.0_wp,this%eta_cellE(j,k)-lower_recon%raw_x(2,k))
                END IF
                IF (k==1 .AND. comp_cells_y>1 .AND. bcS(idx_h,1)%flag==0 .AND. bcS(idx_h,2)%flag/=0) THEN
                    this%eta_interfaceT(j,k)=lower_recon%eta_cellS(j,k) +                                              &
                        MAX(0.0_wp,this%eta_cellS(j,k)-lower_recon%raw_y(1,j))
                END IF
                IF (k==comp_cells_y .AND. comp_cells_y>1 .AND. bcN(idx_h,1)%flag==0 .AND. bcN(idx_h,2)%flag/=0) THEN
                    this%eta_interfaceB(j,k+1)=lower_recon%eta_cellN(j,k) +                                            &
                        MAX(0.0_wp,this%eta_cellN(j,k)-lower_recon%raw_y(2,j))
                END IF
            END IF
            CALL select_final_transport_trace(this%qp_adv_interfaceR(:,j,k), &
                this%eta_interfaceR(j,k),lower_recon%eta_cellW(j,k), &
                this%h_minmod_interfaceR(j,k),this%h_froude_interfaceR(j,k),                                           &
                j==1 .AND. ((.NOT.source_boundary .AND. bcW(idx_h,this%layer)%flag==0) .OR.                            &
                (lateral_source_flag .AND. source_boundary)),                                                          &
                this%h_selected_interfaceR(j,k),'KT reconstruction west',kt_mode)
            CALL select_final_transport_trace(this%qp_adv_interfaceL(:,j+1,k),                                         &
                this%eta_interfaceL(j+1,k),lower_recon%eta_cellE(j,k), &
                this%h_minmod_interfaceL(j+1,k),this%h_froude_interfaceL(j+1,k),                                       &
                j==comp_cells_x .AND. ((.NOT.source_boundary .AND. bcE(idx_h,this%layer)%flag==0) .OR.                 &
                (lateral_source_flag .AND. source_boundary)),                                                          &
                this%h_selected_interfaceL(j+1,k),'KT reconstruction east',kt_mode)
            CALL select_final_transport_trace(this%qp_adv_interfaceT(:,j,k), &
                this%eta_interfaceT(j,k),lower_recon%eta_cellS(j,k), &
                this%h_minmod_interfaceT(j,k),this%h_froude_interfaceT(j,k),                                           &
                k==1 .AND. ((.NOT.source_boundary .AND. bcS(idx_h,this%layer)%flag==0) .OR.                            &
                (lateral_source_flag .AND. source_boundary)),                                                          &
                this%h_selected_interfaceT(j,k),'KT reconstruction south',kt_mode)
            CALL select_final_transport_trace(this%qp_adv_interfaceB(:,j,k+1),                                         &
                this%eta_interfaceB(j,k+1),lower_recon%eta_cellN(j,k), &
                this%h_minmod_interfaceB(j,k+1),this%h_froude_interfaceB(j,k+1),                                       &
                k==comp_cells_y .AND. ((.NOT.source_boundary .AND. bcN(idx_h,this%layer)%flag==0) .OR.                 &
                (lateral_source_flag .AND. source_boundary)),                                                          &
                this%h_selected_interfaceB(j,k+1),'KT reconstruction north',kt_mode)

            ELSE
            IF (.NOT.source_boundary) THEN
                IF (j==1) CALL preserve_dirichlet_hp_depth(bcW(idx_h,this%layer),this%qp_adv_interfaceR(:,j,k),        &
                    B_face_x(j,k),this%eta_interfaceR(j,k),this%h_minmod_interfaceR(j,k), &
                    this%h_froude_interfaceR(j,k))
                IF (j==comp_cells_x) CALL preserve_dirichlet_hp_depth(bcE(idx_h,this%layer),                           &
                    this%qp_adv_interfaceL(:,j+1,k),B_face_x(j+1,k),this%eta_interfaceL(j+1,k),                        &
                    this%h_minmod_interfaceL(j+1,k),this%h_froude_interfaceL(j+1,k))
                IF (k==1) CALL preserve_dirichlet_hp_depth(bcS(idx_h,this%layer),this%qp_adv_interfaceT(:,j,k),        &
                    B_face_y(j,k),this%eta_interfaceT(j,k),this%h_minmod_interfaceT(j,k), &
                    this%h_froude_interfaceT(j,k))
                IF (k==comp_cells_y) CALL preserve_dirichlet_hp_depth(bcN(idx_h,this%layer),                           &
                    this%qp_adv_interfaceB(:,j,k+1),B_face_y(j,k+1),this%eta_interfaceB(j,k+1),                        &
                    this%h_minmod_interfaceB(j,k+1),this%h_froude_interfaceB(j,k+1))
            END IF
            CALL select_final_transport_trace(this%qp_adv_interfaceR(:,j,k), this%eta_interfaceR(j,k),B_face_x(j,k),   &
                this%h_minmod_interfaceR(j,k),this%h_froude_interfaceR(j,k),                                           &
                j==1 .AND. ((.NOT.source_boundary .AND. bcW(idx_h,this%layer)%flag==0) .OR.                            &
                (lateral_source_flag .AND. source_boundary)),                                                          &
                this%h_selected_interfaceR(j,k),'KT reconstruction west',kt_mode)
            CALL select_final_transport_trace(this%qp_adv_interfaceL(:,j+1,k),                                         &
                this%eta_interfaceL(j+1,k),B_face_x(j+1,k),                                                            &
                this%h_minmod_interfaceL(j+1,k),this%h_froude_interfaceL(j+1,k),                                       &
                j==comp_cells_x .AND. ((.NOT.source_boundary .AND. bcE(idx_h,this%layer)%flag==0) .OR.                 &
                (lateral_source_flag .AND. source_boundary)),                                                          &
                this%h_selected_interfaceL(j+1,k),'KT reconstruction east',kt_mode)
            CALL select_final_transport_trace(this%qp_adv_interfaceT(:,j,k), this%eta_interfaceT(j,k),B_face_y(j,k),   &
                this%h_minmod_interfaceT(j,k),this%h_froude_interfaceT(j,k),                                           &
                k==1 .AND. ((.NOT.source_boundary .AND. bcS(idx_h,this%layer)%flag==0) .OR.                            &
                (lateral_source_flag .AND. source_boundary)),                                                          &
                this%h_selected_interfaceT(j,k),'KT reconstruction south',kt_mode)
            CALL select_final_transport_trace(this%qp_adv_interfaceB(:,j,k+1),                                         &
                this%eta_interfaceB(j,k+1),B_face_y(j,k+1),                                                            &
                this%h_minmod_interfaceB(j,k+1),this%h_froude_interfaceB(j,k+1),                                       &
                k==comp_cells_y .AND. ((.NOT.source_boundary .AND. bcN(idx_h,this%layer)%flag==0) .OR.                 &
                (lateral_source_flag .AND. source_boundary)),                                                          &
                this%h_selected_interfaceB(j,k+1),'KT reconstruction north',kt_mode)

            END IF
            ! Use one physical surface for the pressure path and both face traces.
            ! Coupled lateral inlets have their own geometry below.
            IF (.NOT.source_boundary .AND. .NOT.(lateral_source_flag .AND. source_cell(j,k)==2)) THEN
                IF (j==1 .AND. comp_cells_x>1) THEN
                    IF (bcW(idx_h,this%layer)%flag==0 .OR. bcW(idx_h,1)%flag==0) THEN
                        this%eta_cellW(j,k)=this%eta_interfaceR(j,k)
                        this%eta_interfaceL(j,k)=this%eta_interfaceR(j,k)
                    END IF
                END IF
                IF (j==comp_cells_x .AND. comp_cells_x>1) THEN
                    IF (bcE(idx_h,this%layer)%flag==0 .OR. bcE(idx_h,1)%flag==0) THEN
                        this%eta_cellE(j,k)=this%eta_interfaceL(j+1,k)
                        this%eta_interfaceR(j+1,k)=this%eta_interfaceL(j+1,k)
                    END IF
                END IF
                IF (k==1 .AND. comp_cells_y>1) THEN
                    IF (bcS(idx_h,this%layer)%flag==0 .OR. bcS(idx_h,1)%flag==0) THEN
                        this%eta_cellS(j,k)=this%eta_interfaceT(j,k)
                        this%eta_interfaceB(j,k)=this%eta_interfaceT(j,k)
                    END IF
                END IF
                IF (k==comp_cells_y .AND. comp_cells_y>1) THEN
                    IF (bcN(idx_h,this%layer)%flag==0 .OR. bcN(idx_h,1)%flag==0) THEN
                        this%eta_cellN(j,k)=this%eta_interfaceB(j,k+1)
                        this%eta_interfaceT(j,k+1)=this%eta_interfaceB(j,k+1)
                    END IF
                END IF
            END IF
        END DO
        !$OMP END DO
        !$OMP END PARALLEL

        ! Apply prescribed boundary discharge to the final HP transport depths.
        ! This is intentionally after h_selected is finalized and before ghost copies.
        DO k=1,comp_cells_y
            IF (comp_cells_x>1) THEN
                IF (.NOT.is_source_boundary_cell(1,k,this%layer)) THEN
                    CALL enforce_boundary_discharge(this%qp_adv_interfaceR(:,1,k),                                     &
                        this%h_selected_interfaceR(1,k),qp_expl(:,1,k),                                                &
                        qp_expl(:,2,k),bcW(2:3,this%layer),dx2,one_by_dx,-1,idx_u,this%layer,                          &
                        has_nonuniform_profiles(this%layer) .AND. .NOT.layer_profiles(this%layer)%analytic_lava)
                END IF
                IF (.NOT.is_source_boundary_cell(comp_cells_x,k,this%layer)) THEN
                    CALL enforce_boundary_discharge(this%qp_adv_interfaceL(:,comp_interfaces_x,k),                     &
                        this%h_selected_interfaceL(comp_interfaces_x,k),qp_expl(:,comp_cells_x,k),                     &
                        qp_expl(:,comp_cells_x-1,k),bcE(2:3,this%layer),dx2,one_by_dx,1,idx_u,this%layer,              &
                        has_nonuniform_profiles(this%layer) .AND. .NOT.layer_profiles(this%layer)%analytic_lava)
                END IF
            END IF
        END DO
        DO j=1,comp_cells_x
            IF (comp_cells_y>1) THEN
                IF (.NOT.is_source_boundary_cell(j,1,this%layer)) THEN
                    CALL enforce_boundary_discharge(this%qp_adv_interfaceT(:,j,1),                                     &
                        this%h_selected_interfaceT(j,1),qp_expl(:,j,1),                                                &
                        qp_expl(:,j,2),bcS(2:3,this%layer),dy2,one_by_dy,-1,idx_v,this%layer,                          &
                        has_nonuniform_profiles(this%layer) .AND. .NOT.layer_profiles(this%layer)%analytic_lava)
                END IF
                IF (.NOT.is_source_boundary_cell(j,comp_cells_y,this%layer)) THEN
                    CALL enforce_boundary_discharge(this%qp_adv_interfaceB(:,j,comp_interfaces_y),                     &
                        this%h_selected_interfaceB(j,comp_interfaces_y),qp_expl(:,j,comp_cells_y),                     &
                        qp_expl(:,j,comp_cells_y-1),bcN(2:3,this%layer),dy2,one_by_dy,1,idx_v,this%layer,              &
                        has_nonuniform_profiles(this%layer) .AND. .NOT.layer_profiles(this%layer)%analytic_lava)
                END IF
            END IF
        END DO
        ! Keep both sides of an external interface identical after the correction.
        DO k=1,comp_cells_y
            this%qp_adv_interfaceL(:,1,k)=this%qp_adv_interfaceR(:,1,k)
            this%qp_adv_interfaceR(:,comp_interfaces_x,k)=this%qp_adv_interfaceL(:,comp_interfaces_x,k)
        END DO
        DO j=1,comp_cells_x
            this%qp_adv_interfaceB(:,j,1)=this%qp_adv_interfaceT(:,j,1)
            this%qp_adv_interfaceT(:,j,comp_interfaces_y)=this%qp_adv_interfaceB(:,j,comp_interfaces_y)
        END DO

        ! External ghost states inherit the selected depths of their owners.
        DO k=1,comp_cells_y
            this%h_selected_interfaceL(1,k)=this%h_selected_interfaceR(1,k)
            this%h_selected_interfaceR(comp_interfaces_x,k)=                                                           &
                this%h_selected_interfaceL(comp_interfaces_x,k)

        END DO

        DO j=1,comp_cells_x
            this%h_selected_interfaceB(j,1)=this%h_selected_interfaceT(j,1)
            this%h_selected_interfaceT(j,comp_interfaces_y)=                                                           &
                this%h_selected_interfaceB(j,comp_interfaces_y)

        END DO

        ! At a coupled inlet the external interface uses the imposed layer depth.
        ! Keep independent cell-path geometry unchanged. The upper interface uses
        ! the actual lower interface as its base, including when L1 is fed.
        IF (n_layers==2 .AND. lateral_source_flag) THEN
            DO k=1,comp_cells_y
                IF (source_cell(1,k)/=2) CYCLE
                IF (PRESENT(lower_recon)) THEN
                    this%eta_interfaceR(1,k)=lower_recon%eta_interfaceR(1,k)                                           &
                        +this%h_selected_interfaceR(1,k)
                ELSEIF (this%layer==source_layer) THEN
                    this%eta_interfaceR(1,k)=B_face_x(1,k)                                                             &
                        +this%h_selected_interfaceR(1,k)
                ELSE
                    CYCLE
                END IF
                this%eta_interfaceL(1,k)=this%eta_interfaceR(1,k)
            END DO
            DO k=1,comp_cells_y
                IF (source_cell(comp_cells_x,k)/=2) CYCLE
                IF (PRESENT(lower_recon)) THEN
                    this%eta_interfaceL(comp_interfaces_x,k)=lower_recon%eta_interfaceL(comp_interfaces_x,k)           &
                        +this%h_selected_interfaceL(comp_interfaces_x,k)
                ELSEIF (this%layer==source_layer) THEN
                    this%eta_interfaceL(comp_interfaces_x,k)=B_face_x(comp_interfaces_x,k)                             &
                        +this%h_selected_interfaceL(comp_interfaces_x,k)
                ELSE
                    CYCLE
                END IF
                this%eta_interfaceR(comp_interfaces_x,k)=this%eta_interfaceL(comp_interfaces_x,k)
            END DO
            DO j=1,comp_cells_x
                IF (source_cell(j,1)/=2) CYCLE
                IF (PRESENT(lower_recon)) THEN
                    this%eta_interfaceT(j,1)=lower_recon%eta_interfaceT(j,1)                                           &
                        +this%h_selected_interfaceT(j,1)
                ELSEIF (this%layer==source_layer) THEN
                    this%eta_interfaceT(j,1)=B_face_y(j,1)                                                             &
                        +this%h_selected_interfaceT(j,1)
                ELSE
                    CYCLE
                END IF
                this%eta_interfaceB(j,1)=this%eta_interfaceT(j,1)
            END DO
            DO j=1,comp_cells_x
                IF (source_cell(j,comp_cells_y)/=2) CYCLE
                IF (PRESENT(lower_recon)) THEN
                    this%eta_interfaceB(j,comp_interfaces_y)=lower_recon%eta_interfaceB(j,comp_interfaces_y)           &
                        +this%h_selected_interfaceB(j,comp_interfaces_y)
                ELSEIF (this%layer==source_layer) THEN
                    this%eta_interfaceB(j,comp_interfaces_y)=B_face_y(j,comp_interfaces_y)                             &
                        +this%h_selected_interfaceB(j,comp_interfaces_y)
                ELSE
                    CYCLE
                END IF
                this%eta_interfaceT(j,comp_interfaces_y)=this%eta_interfaceB(j,comp_interfaces_y)
            END DO
        END IF
    END SUBROUTINE reconstruct_kt_eta_traces




    !> @brief Retain a prescribed external depth through HP face selection.
    !> @details A dry interior cell may border a wet Dirichlet inlet. The
    !>          cell-based eta, minmod and Froude candidates are then dry,
    !>          but the external face must use its prescribed wet depth.
    !>          Neumann/outflow and source boundaries are left unchanged.
    !> @param[in] depth_bc Prescribed depth boundary condition.
    !> @param[in,out] trace Primitive external-face trace whose depth is prescribed.
    !> @param[in] bed Local external-face bed elevation [m].
    !> @param[in,out] eta Free-surface elevation updated for the inlet [m].
    !> @param[in,out] h_minmod External-face minmod depth candidate [m].
    !> @param[in,out] h_froude External-face Froude depth candidate [m].
    SUBROUTINE preserve_dirichlet_hp_depth(depth_bc,trace,bed,eta,h_minmod,h_froude)

        !> Prescribed depth boundary condition.
        TYPE(bc), INTENT(IN) :: depth_bc

        !> Primitive external-face trace whose depth is prescribed.
        REAL(wp), INTENT(INOUT) :: trace(n_vars)

        !> Free-surface elevation updated for the inlet [m].
        REAL(wp), INTENT(INOUT) :: eta

        !> External-face minmod depth candidate [m].
        REAL(wp), INTENT(INOUT) :: h_minmod

        !> External-face Froude depth candidate [m].
        REAL(wp), INTENT(INOUT) :: h_froude

        !> Local external-face bed elevation [m].
        REAL(wp), INTENT(IN) :: bed

        !> Prescribed nonnegative boundary thickness [m].
        REAL(wp) :: depth

        IF (depth_bc%flag/=0) RETURN
        depth=MAX(depth_bc%value,0.0_wp)
        trace(idx_h)=depth
        eta=bed+depth
        h_minmod=depth
        h_froude=depth
    END SUBROUTINE preserve_dirichlet_hp_depth

    !> Convert an imposed uniform-profile discharge (Dirichlet or Neumann) into a primitive
    !> velocity boundary value, using the reconstructed first-pass depth.
    !> @brief Convert prescribed uniform-profile discharge into a provisional velocity.
    !> @details Evaluate the uniform-column boundary discharge from thickness times
    !> velocity. Divide by the provisional positive face depth; use zero velocity
    !> for a dry candidate. The final HP pass reimposes the discharge constraint.
    !> @param[in] discharge_bc Specified momentum discharge boundary condition.
    !> @param[in] hc Interior cell depth [m].
    !> @param[in] uc Interior velocity component [m/s].
    !> @param[in] hn Adjacent cell depth [m].
    !> @param[in] un Adjacent velocity component [m/s].
    !> @param[in] hface Reconstructed face depth [m].
    !> @param[in] half Half normal cell width [m].
    !> @param[in] inv_dx Inverse normal cell spacing [1/m].
    !> @param[in] side Boundary orientation sign.
    !> @param[in] normal True for the normal discharge component.
    !> @param[out] velocity_bc Derived face velocity condition [m/s].
    SUBROUTINE discharge_bc_to_velocity(discharge_bc,hc,uc,hn,un,hface,half,inv_dx,side,normal,velocity_bc)

        !> Specified momentum discharge boundary condition.
        TYPE(bc), INTENT(IN) :: discharge_bc

        !> Interior cell depth [m].
        REAL(wp), INTENT(IN) :: hc

        !> Interior velocity component [m/s].
        REAL(wp), INTENT(IN) :: uc

        !> Adjacent cell depth [m].
        REAL(wp), INTENT(IN) :: hn

        !> Adjacent velocity component [m/s].
        REAL(wp), INTENT(IN) :: un

        !> Reconstructed face depth [m].
        REAL(wp), INTENT(IN) :: hface

        !> Half normal cell width [m].
        REAL(wp), INTENT(IN) :: half

        !> Inverse normal cell spacing [1/m].
        REAL(wp), INTENT(IN) :: inv_dx

        !> Boundary orientation sign.
        INTEGER, INTENT(IN) :: side

        !> True for the normal discharge component.
        LOGICAL, INTENT(IN) :: normal

        !> Derived face velocity condition [m/s].
        TYPE(bc), INTENT(OUT) :: velocity_bc

        !> Depth-integrated discharge at the relevant cell or face [m2/s].
        REAL(wp) :: discharge
        CALL boundary_discharge_value(discharge_bc,hc*uc,hn*un,half,inv_dx,side,normal,discharge)
        velocity_bc%flag=0
        velocity_bc%value=0.0_wp
        IF (hface>dry_thickness_tolerance) THEN
            velocity_bc%value=discharge/hface
        ELSE
            ! The first-pass h trace is only a provisional limiter candidate.
            ! It can be dry even when the subsequent HP selection is wet.
            ! Use a zero provisional velocity rather than dividing by a dry
            ! depth; the physical hu/hv constraint is applied after HP.
            velocity_bc%value=0.0_wp
        END IF
    END SUBROUTINE discharge_bc_to_velocity

    !> Evaluate the boundary discharge in the original physical input units.
    !> @brief Evaluate a prescribed Dirichlet or Neumann discharge.
    !> @details Use the Dirichlet value, prescribed Neumann gradient, or the adjacent-cell
    !> secant according to the boundary flag. Constrain non-Dirichlet normal
    !> components to outward discharge; retain prescribed Dirichlet inflow.
    !> @param[in] discharge_bc Configured discharge boundary condition.
    !> @param[in] qc Interior cell discharge.
    !> @param[in] qn Neighboring cell discharge.
    !> @param[in] half Half normal cell width [m].
    !> @param[in] inv_dx Inverse normal grid spacing [1/m].
    !> @param[in] side Boundary orientation sign.
    !> @param[in] normal True for the normal component.
    !> @param[out] discharge Boundary discharge selected by the condition.
    SUBROUTINE boundary_discharge_value(discharge_bc,qc,qn,half,inv_dx,side,normal,discharge)

        !> Configured discharge boundary condition.
        TYPE(bc), INTENT(IN) :: discharge_bc

        !> Interior cell discharge.
        REAL(wp), INTENT(IN) :: qc

        !> Neighboring cell discharge.
        REAL(wp), INTENT(IN) :: qn

        !> Half normal cell width [m].
        REAL(wp), INTENT(IN) :: half

        !> Inverse normal grid spacing [1/m].
        REAL(wp), INTENT(IN) :: inv_dx

        !> Boundary orientation sign.
        INTEGER, INTENT(IN) :: side

        !> True for the normal component.
        LOGICAL, INTENT(IN) :: normal

        !> Boundary discharge selected by the condition.
        REAL(wp), INTENT(OUT) :: discharge

        !> One-sided derivative of the prescribed discharge along the boundary-normal axis [m/s].
        REAL(wp) :: gradient
        SELECT CASE(discharge_bc%flag)
        CASE(0)
            discharge=discharge_bc%value
        CASE(1)
            discharge=qc+side*reconstr_coeff*half*discharge_bc%value
        CASE(2)
            IF (side<0) THEN
                gradient=(qn-qc)*inv_dx
            ELSE
                gradient=(qc-qn)*inv_dx
            END IF
            discharge=qc+side*reconstr_coeff*half*gradient
        CASE DEFAULT
            ERROR STOP 'Invalid boundary discharge condition'
        END SELECT
        IF (normal .AND. discharge_bc%flag/=0) THEN
            IF (side<0) discharge=MIN(discharge,0.0_wp)
            IF (side>0) discharge=MAX(discharge,0.0_wp)
        END IF
    END SUBROUTINE boundary_discharge_value

    !> @brief Evaluate the boundary discharge of a synchronized geometric primitive cell.
    !> @details For thin or uniform columns the original h*U arithmetic is exact.
    !>          Otherwise use the canonical conservative map, not a second velocity field.
    !> @param[in] qp Cell primitive vector with geometric Cartesian velocity.
    !> @param[in] layer Canonical profile layer slot.
    !> @return Thickness times mass-weighted Cartesian velocity [m2/s].
    FUNCTION profile_cell_discharge(qp,layer) RESULT(discharge)

        !> Cell primitive vector with geometric Cartesian velocity.
        REAL(wp), INTENT(IN) :: qp(n_vars)

        !> Canonical profile layer slot.
        INTEGER, INTENT(IN) :: layer

        !> Depth-integrated discharge at the relevant cell or face [m2/s].
        REAL(wp) :: discharge(2)

        !> Conservative state used to recover the profiled cell discharge.
        REAL(wp) :: q(n_vars)

        !> Whether the local state or map was accepted.
        LOGICAL :: accepted

        discharge=0.0_wp
        IF (qp(idx_h)<=dry_thickness_tolerance) RETURN

        IF (profile_uniform_at_thickness(layer_profiles(layer)%table,qp(idx_h))) THEN
            discharge=qp(idx_h)*qp(idx_u:idx_v)
        ELSE
            CALL primitive_to_conservative(qp,q,accepted,profile=layer_profiles(layer)%table)
            IF (.NOT.accepted .OR. q(idx_totMassEqn)<=0.0_wp) ERROR STOP 'Invalid profile boundary stencil state'
            discharge=qp(idx_h)*(q(idx_uEqn:idx_vEqn)/q(idx_totMassEqn))
        END IF

    END FUNCTION profile_cell_discharge

    !> @brief Convert a pair of boundary discharges into geometrical face velocities.
    !> @details Discharge conditions use h*Q/M, including the Neumann and extrapolated
    !>          gradient. The face thermodynamic state must be complete before this
    !>          conversion. No physical profile substitution is permitted.
    !> @param[in] trace Reconstructed primitive face vector.
    !> @param[in] hface Current face thickness [m].
    !> @param[in] qcenter Interior geometric primitive state.
    !> @param[in] qneighbor Neighboring geometric primitive state.
    !> @param[in] discharge_bc Conditions on the Cartesian discharges [m2/s].
    !> @param[in] half Half normal cell width [m].
    !> @param[in] inv_dx Inverse normal grid spacing [1/m].
    !> @param[in] side Boundary orientation sign.
    !> @param[in] normal_idx Primitive normal velocity component.
    !> @param[in] layer Canonical profile layer slot.
    !> @param[in] profiled Whether the layer has a nonuniform table.
    !> @param[in] final_pass True after selection of the definitive HP face thickness.
    !> @param[out] velocity Geometric Cartesian velocity pair [m/s].
    SUBROUTINE resolve_boundary_velocity(trace,hface,qcenter,qneighbor,discharge_bc,half,inv_dx,side,normal_idx,       &
        layer,profiled,final_pass,velocity)

        !> Reconstructed primitive face vector.
        REAL(wp), INTENT(IN) :: trace(n_vars)

        !> Current face thickness [m].
        REAL(wp), INTENT(IN) :: hface

        !> Interior geometric primitive state.
        REAL(wp), INTENT(IN) :: qcenter(n_vars)

        !> Neighboring geometric primitive state.
        REAL(wp), INTENT(IN) :: qneighbor(n_vars)

        !> Half normal cell width [m].
        REAL(wp), INTENT(IN) :: half

        !> Inverse normal grid spacing [1/m].
        REAL(wp), INTENT(IN) :: inv_dx

        !> Conditions on the Cartesian discharges [m2/s].
        TYPE(bc), INTENT(IN) :: discharge_bc(2)

        !> Boundary orientation sign.
        INTEGER, INTENT(IN) :: side

        !> Primitive normal velocity component.
        INTEGER, INTENT(IN) :: normal_idx

        !> Canonical profile layer slot.
        INTEGER, INTENT(IN) :: layer

        !> Whether the layer has a nonuniform table.
        LOGICAL, INTENT(IN) :: profiled

        !> True after selection of the definitive HP face thickness.
        LOGICAL, INTENT(IN) :: final_pass

        !> Geometric Cartesian velocity pair [m/s].
        REAL(wp), INTENT(OUT) :: velocity(2)

        !> Cartesian discharge components of the boundary-adjacent cell [m2/s].
        REAL(wp) :: center(2)

        !> Cartesian discharge components of the neighboring cell [m2/s].
        REAL(wp) :: neighbor(2)

        !> Depth-integrated discharge at the relevant cell or face [m2/s].
        REAL(wp) :: discharge(2)

        !> Primitive boundary trace used for conservative-map evaluation.
        REAL(wp) :: state(n_vars)

        !> Whether the local state or map was accepted.
        LOGICAL :: accepted

        !> Primitive component or velocity component index.
        INTEGER :: i

        IF (profiled) THEN
            center=0.0_wp
            neighbor=0.0_wp
            IF (ANY(discharge_bc%flag/=0)) center=profile_cell_discharge(qcenter,layer)
            IF (ANY(discharge_bc%flag==2)) neighbor=profile_cell_discharge(qneighbor,layer)
        ELSE
            center=qcenter(idx_h)*qcenter(idx_u:idx_v)
            neighbor=qneighbor(idx_h)*qneighbor(idx_u:idx_v)
        END IF

        ! Enforce the physical discharge vector before changing velocity convention.
        DO i=1,2
            CALL boundary_discharge_value(discharge_bc(i),center(i),neighbor(i),half,inv_dx,side,                      &
                idx_u+i-1==normal_idx,discharge(i))
        END DO

        velocity=0.0_wp

        IF (hface<=dry_thickness_tolerance) THEN
            ! A provisional depth can be dry before HP preserves the prescribed inlet.
            IF (final_pass) THEN
                IF (ANY(discharge_bc%flag==0 .AND. ABS(discharge)>dry_thickness_tolerance))                            &
                    ERROR STOP 'Nonzero Dirichlet discharge at a dry HP boundary'
            END IF
            RETURN
        END IF

        velocity=discharge/hface

        IF (profiled) THEN
            state=trace
            state(idx_h)=hface
            state(idx_u:idx_v)=velocity
            IF (.NOT.normalize_face_composition(state(idx_solid_first:idx_solid_last),                                 &
                state(idx_add_gas_first:idx_add_gas_last))) ERROR STOP 'Invalid profile boundary composition'
            CALL favre_to_geometric_velocity(state,layer_profiles(layer)%table,accepted)

            IF (.NOT.accepted) THEN
                WRITE(*,*) 'Profile boundary conversion: layer, side, final pass=',layer,side,final_pass
                WRITE(*,*) 'Profile boundary primitive target (Favre velocity): ',state
                ERROR STOP 'Inadmissible prescribed profile boundary velocity'
            END IF

            velocity=state(idx_u:idx_v)
        END IF

    END SUBROUTINE resolve_boundary_velocity

    !> @brief Enforce the coupled Cartesian discharge after final HP depth selection.
    !> @details Resolve both discharge components at the final selected depth. For a
    !> nonuniform profile, convert the implied Favre velocity using the canonical
    !> profile map and completed thermodynamic trace. Reject a nonzero prescribed
    !> Dirichlet discharge at a dry final face.
    !> @param[in,out] trace Selected primitive face vector; only velocity is modified.
    !> @param[in] hselected Final HP face depth [m].
    !> @param[in] qcenter Interior geometric primitive state.
    !> @param[in] qneighbor Neighboring geometric primitive state.
    !> @param[in] discharge_bc Conditions on the Cartesian discharges [m2/s].
    !> @param[in] half Half normal cell width [m].
    !> @param[in] inv_dx Inverse normal grid spacing [1/m].
    !> @param[in] side Boundary orientation sign.
    !> @param[in] normal_idx Primitive normal velocity component.
    !> @param[in] layer Canonical profile layer slot.
    !> @param[in] profiled Whether the layer has a nonuniform table.
    SUBROUTINE enforce_boundary_discharge(trace,hselected,qcenter,qneighbor,discharge_bc,half,inv_dx,side,             &
        normal_idx,layer,profiled)

        !> Selected primitive face vector; only velocity is modified.
        REAL(wp), INTENT(INOUT) :: trace(n_vars)

        !> Final HP face depth [m].
        REAL(wp), INTENT(IN) :: hselected

        !> Interior geometric primitive state.
        REAL(wp), INTENT(IN) :: qcenter(n_vars)

        !> Neighboring geometric primitive state.
        REAL(wp), INTENT(IN) :: qneighbor(n_vars)

        !> Half normal cell width [m].
        REAL(wp), INTENT(IN) :: half

        !> Inverse normal grid spacing [1/m].
        REAL(wp), INTENT(IN) :: inv_dx

        !> Conditions on the Cartesian discharges [m2/s].
        TYPE(bc), INTENT(IN) :: discharge_bc(2)

        !> Boundary orientation sign.
        INTEGER, INTENT(IN) :: side

        !> Primitive normal velocity component.
        INTEGER, INTENT(IN) :: normal_idx

        !> Canonical profile layer slot.
        INTEGER, INTENT(IN) :: layer

        !> Whether the layer has a nonuniform table.
        LOGICAL, INTENT(IN) :: profiled

        !> Recovered Cartesian boundary velocity components [m/s].
        REAL(wp) :: velocity(2)

        CALL resolve_boundary_velocity(trace,hselected,qcenter,qneighbor,discharge_bc,half,inv_dx,side,                &
            normal_idx,layer,profiled,.TRUE.,velocity)
        trace(idx_u:idx_v)=velocity

    END SUBROUTINE enforce_boundary_discharge

    !> @brief Select the admissible transport depth and finalize face fractions.
    !> @details Couples the depth choice to the component-fraction closure rather
    !>          than projecting those fields independently. A prescribed depth takes
    !> precedence over subtraction of large absolute elevations. Close wet-trace
    !> fractions and reject materially negative values; set dry selected depth
    !> exactly to zero while retaining geometric candidates.
    !> @param[in,out] qp Face primitive state whose fractions and depth are finalized.
    !> @param[in] eta Reconstructed free-surface elevation [m].
    !> @param[in] bed Bed elevation at the face [m].
    !> @param[in] h_minmod Minmod transport-depth candidate [m].
    !> @param[in] h_froude Froude-limited transport-depth candidate [m].
    !> @param[in] prescribed_depth Use the primitive depth already set by a source or Dirichlet boundary.
    !> @param[out] h_selected Accepted transport depth [m], exactly zero for a dry trace.
    !> @param[in] context Context string used in physical closure diagnostics.
    !> @param[in] kt_mode Selected KT trace reconstruction mode.
    SUBROUTINE select_final_transport_trace(qp,eta,bed,h_minmod,h_froude,prescribed_depth,h_selected,context,kt_mode)
        USE diagnostics_2d, ONLY : fatal_error
        USE parameters_2d, ONLY : n_solid,n_add_gas

        !> Face primitive state whose fractions and depth are finalized.
        REAL(wp), INTENT(INOUT) :: qp(n_vars)

        !> Reconstructed free-surface elevation [m].
        REAL(wp), INTENT(IN) :: eta

        !> Bed elevation at the face [m].
        REAL(wp), INTENT(IN) :: bed

        !> Minmod transport-depth candidate [m].
        REAL(wp), INTENT(IN) :: h_minmod

        !> Froude-limited transport-depth candidate [m].
        REAL(wp), INTENT(IN) :: h_froude

        !> Use the primitive depth already set by a source or Dirichlet boundary.
        LOGICAL, INTENT(IN) :: prescribed_depth

        !> Accepted transport depth [m], exactly zero for a dry trace.
        REAL(wp), INTENT(OUT) :: h_selected

        !> Context string used in physical closure diagnostics.
        CHARACTER(LEN=*), INTENT(IN) :: context

        !> Selected KT trace reconstruction mode.
        INTEGER, INTENT(IN) :: kt_mode

        !> Solid mass fractions of the selected face trace, by class [-].
        REAL(wp) :: x_s(n_solid)

        !> Additional-gas mass fractions of the selected face trace, by species [-].
        REAL(wp) :: x_g(n_add_gas)

        ! Prescribed boundary depth is authoritative. Recovering it from
        ! eta-bed can lose significant digits or cross the dry threshold
        ! when the absolute bed elevation is much larger than the depth.
        IF (prescribed_depth) THEN
            h_selected=MAX(qp(idx_h),0.0_wp)
        ELSE
            SELECT CASE (kt_mode)
            CASE (1)
                h_selected=MAX(qp(idx_h),0.0_wp)
            CASE (3)
                h_selected=MAX(h_minmod,0.0_wp)
            CASE (4)
                h_selected=MAX(h_froude,0.0_wp)
            CASE DEFAULT
                h_selected=MAX(eta-bed,0.0_wp)

            END SELECT
        END IF

        ! Use one wet/dry classification for the selected transport depth.
        ! Wave speeds, conservative maps and interlayer face loads must not
        ! see a positive depth after the flux has classified the trace as dry.
        ! Keep eta and the independent geometric candidates for cell paths.
        IF (h_selected .LE. dry_thickness_tolerance) THEN
            h_selected=0.0_wp
        ELSE
            x_s=qp(idx_solid_first:idx_solid_last)
            x_g=qp(idx_add_gas_first:idx_add_gas_last)
            IF (.NOT.normalize_face_composition(x_s,x_g))                                                              &
                CALL fatal_error(TRIM(context)//': Material negative face mass fraction')
            qp(idx_solid_first:idx_solid_last)=x_s
            qp(idx_add_gas_first:idx_add_gas_last)=x_g
        END IF
    END SUBROUTINE select_final_transport_trace

END MODULE reconstruction_2d
