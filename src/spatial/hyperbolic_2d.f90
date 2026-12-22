!> @file hyperbolic_2d.f90
!> @brief HP-PCCU characteristic speeds, oriented fluxes and cell pressure paths.
!> @details Evaluates layer-local numerical transport on compact cell and face worksets,
!> including common wave bounds and paired pressure for two layers.

!********************************************************************************
!> @brief HP-PCCU characteristic speeds, oriented fluxes and cell pressure paths.
!> @details Owns signed wave bounds, hydrostatic coefficients and oriented numerical
!> face values. Inertial fluxes and conservative jumps use the selected
!> transport traces; pressure and terrain enter nonconservative face and
!> within-cell paths. Nonuniform face maps are reused between speed and flux
!> passes. The two-layer total-depth envelope is not the exact coupled
!> eigenspectrum. Reconstruction, geometry and evolving state are external.
!********************************************************************************

MODULE hyperbolic_2d
    USE profile_configuration_2d, ONLY : layer_profiles,has_nonuniform_profiles
    USE table_interpolation, ONLY : profile_table_type
    USE biagioli_profiles, ONLY : biagioli_moments
    USE parameters_2d, ONLY : bottom_radial_source_flag,bottom_fissural_source_flag
    USE parameters_2d, ONLY : face_curvature, face_power_log
    USE geometry_2d, ONLY : B_prime_x_geom,B_prime_y_geom,grav_coeff
    USE geometry_2d, ONLY : cell_source_fractions
    USE table_moments, ONLY : thin_layer_weight,profile_is_finite
    USE thermal_parameters_2d, ONLY : thermal_l1
    USE substrate_parameters_2d, ONLY : substrate
    USE constitutive_parameters_2d, ONLY : rho_l,sp_heat_l

    USE parameters_2d, ONLY : wp, n_eqns, n_vars, idx_u, idx_v,idx_h,idx_totMassEqn,idx_uEqn
    USE parameters_2d, ONLY : dry_thickness_tolerance,idx_T,idx_vEqn,idx_engyEqn
    USE parameters_2d, ONLY : idx_solidEqn_first, idx_solidEqn_last
    USE parameters_2d, ONLY : idx_solid_first, idx_solid_last
    USE parameters_2d, ONLY : kt_trace_reconstruction,n_layers
    USE parameters_2d, ONLY : lateral_source_flag, radial_source_flag,source_layer
    USE parameters_2d, ONLY : bcW, bcE, bcS, bcN
    USE geometry_2d, ONLY : comp_cells_x, comp_cells_y
    USE geometry_2d, ONLY : comp_interfaces_x, comp_interfaces_y
    USE geometry_2d, ONLY : grav_coeff_stag_x, grav_coeff_stag_y
    USE geometry_2d, ONLY : B_face_x, B_face_y
    USE geometry_2d, ONLY : one_by_dx, one_by_dy
    USE geometry_2d, ONLY : source_cell, sourceE, sourceW, sourceN, sourceS,is_source_boundary_cell

    USE reconstruction_2d, ONLY : reconstruction_workspace_type
    USE packing_diagnostics_2d, ONLY : packing_diagnostics_requested,report_packing_face
    IMPLICIT NONE

    PRIVATE

    PUBLIC :: add_interlayer_terms, eval_total_depth_face_speed_bounds

    !> \brief Persistent wave speeds, oriented face contributions and cell paths.
    !> \details Face arrays distinguish the contribution seen by either adjacent
    !>          cell; hydrostatic pressure belongs to the path terms, not the
    !>          inertial endpoint flux.
    TYPE, PUBLIC :: hyperbolic_workspace_type
        ! One common characteristic bound per face and sign, not per equation.
        !> Negative-going x-normal wave-speed bound at each x face [m/s].
        REAL(wp), ALLOCATABLE :: a_interface_xNeg(:,:)
        !> Positive-going x-normal wave-speed bound at each x face [m/s].
        REAL(wp), ALLOCATABLE :: a_interface_xPos(:,:)
        !> Negative-going y-normal wave-speed bound at each y face [m/s].
        REAL(wp), ALLOCATABLE :: a_interface_yNeg(:,:)
        !> Positive-going y-normal wave-speed bound at each y face [m/s].
        REAL(wp), ALLOCATABLE :: a_interface_yPos(:,:)
        ! Hydrostatic coefficients derived while evaluating the same final
        ! endpoint traces for characteristic speeds. Owned by the HP workspace.
        ! Left/right hydrostatic density-gravity coefficients at x faces.

        !> Hydrostatic density-gravity coefficient of the left trace at each x face.
        REAL(wp), ALLOCATABLE :: gamma_interface_xL(:,:)

        !> Hydrostatic density-gravity coefficient of the right trace at each x face.
        REAL(wp), ALLOCATABLE :: gamma_interface_xR(:,:)
        ! Bottom/top hydrostatic density-gravity coefficients at y faces.

        !> Hydrostatic density-gravity coefficient of the bottom trace at each y face.
        REAL(wp), ALLOCATABLE :: gamma_interface_yB(:,:)

        !> Hydrostatic density-gravity coefficient of the top trace at each y face.
        REAL(wp), ALLOCATABLE :: gamma_interface_yT(:,:)
        !> Hydrostatic path contributions on left-oriented x-face traces.
        REAL(wp), ALLOCATABLE :: G_interface_xL(:,:,:)
        !> Hydrostatic path contributions on right-oriented x-face traces.
        REAL(wp), ALLOCATABLE :: G_interface_xR(:,:,:)
        !> Hydrostatic path contributions on bottom-oriented y-face traces.
        REAL(wp), ALLOCATABLE :: G_interface_yB(:,:,:)
        !> Hydrostatic path contributions on top-oriented y-face traces.
        REAL(wp), ALLOCATABLE :: G_interface_yT(:,:,:)
        !> Cell-centered x-direction nonconservative pressure-path residuals.
        REAL(wp), ALLOCATABLE :: P_cell_x(:,:,:)
        !> Cell-centered y-direction nonconservative pressure-path residuals.
        REAL(wp), ALLOCATABLE :: P_cell_y(:,:,:)
        ! Stage-local face map (variable, Q/C, endpoint, active-list slot).
        ! Allocated only for a layer with nonuniform profiles. The speed pass
        ! writes each active slot and the residual consumes it without interpolation.

        !> Stage-local x-face map indexed by variable, Q/C, endpoint and active-list slot.
        REAL(wp), ALLOCATABLE, PRIVATE :: mapped_x(:,:,:,:)

        !> Stage-local y-face map indexed by variable, Q/C, endpoint and active-list slot.
        REAL(wp), ALLOCATABLE, PRIVATE :: mapped_y(:,:,:,:)
        !> For L2 only, suppress negative reduced gravity in hydrostatic pressure.
        LOGICAL :: clamp_buoyant_pressure=.FALSE.
        !> Enable optional spatial reconstruction/flux timing.
        LOGICAL :: profile_enabled=.FALSE.
        !> Number of sampled hyperbolic evaluation calls.
        INTEGER :: profile_calls=0
        ! Cumulative reconstruction, flux and assembly timings [s].

        !> Cumulative reconstruction timing [s].
        REAL(wp) :: profile_reconstruction=0.0_wp

        !> Cumulative numerical face-flux timing [s].
        REAL(wp) :: profile_flux=0.0_wp

        !> Cumulative residual assembly timing [s].
        REAL(wp) :: profile_assembly=0.0_wp
    CONTAINS
        PROCEDURE :: initialize => initialize_hyperbolic
        PROCEDURE :: finalize => finalize_hyperbolic
        PROCEDURE :: evaluate_terms => eval_hyperbolic_terms
        PROCEDURE :: evaluate_speeds => eval_speeds
        PROCEDURE :: evaluate_total_depth_speeds => eval_total_depth_speeds
        PROCEDURE :: diagnose_cell => diagnose_hyperbolic_cell
    END TYPE hyperbolic_workspace_type

CONTAINS

    !> @brief Estimate a shared two-layer wave envelope using the total depth.
    !> @details Each physically present layer uses the single-layer local-speed
    !> kernel with h=h1+h2 and actual-layer profile coefficients. For uniform
    !> profiles the conditional bounds are described in docs/TWO_LAYER_HYPERBOLICITY.md.
    !> For nonuniform profiles this is only an extension of the existing
    !> envelope strategy, not an enclosure of the full coupled eigensystem.
    !> Complex coupled roots cannot be detected or repaired by this envelope.
    !> @param[in] qp_l1_left Lower-layer primitive trace at the negative face endpoint.
    !> @param[in] qp_l2_left Upper-layer primitive trace at the negative face endpoint.
    !> @param[in] qp_l1_right Lower-layer primitive trace at the positive face endpoint.
    !> @param[in] qp_l2_right Upper-layer primitive trace at the positive face endpoint.
    !> @param[in] metric Large-slope gravity factor at the shared face.
    !> @param[in] normal Normal velocity index (idx_u or idx_v).
    !> @param[out] a_minus Lower shared characteristic-speed envelope.
    !> @param[out] a_plus Upper shared characteristic-speed envelope.
    !> @param[in] moments Optional actual-layer density, C_M and C_P (quantity,layer,endpoint).
    SUBROUTINE eval_total_depth_face_speed_bounds(qp_l1_left,qp_l2_left,qp_l1_right,qp_l2_right,                       &
        metric,normal,a_minus,a_plus,moments)
        USE equation_terms_2d, ONLY : eval_local_speeds_direction

        !> Lower-layer primitive trace at the negative face endpoint.
        REAL(wp), INTENT(IN) :: qp_l1_left(n_vars)

        !> Upper-layer primitive trace at the negative face endpoint.
        REAL(wp), INTENT(IN) :: qp_l2_left(n_vars)

        !> Lower-layer primitive trace at the positive face endpoint.
        REAL(wp), INTENT(IN) :: qp_l1_right(n_vars)

        !> Upper-layer primitive trace at the positive face endpoint.
        REAL(wp), INTENT(IN) :: qp_l2_right(n_vars)

        !> Large-slope gravity factor at the shared face.
        REAL(wp), INTENT(IN) :: metric

        !> Normal velocity index (idx_u or idx_v).
        INTEGER, INTENT(IN) :: normal

        !> Lower shared characteristic-speed envelope.
        REAL(wp), INTENT(OUT) :: a_minus

        !> Upper shared characteristic-speed envelope.
        REAL(wp), INTENT(OUT) :: a_plus

        !> Optional actual-layer density, C_M and C_P (quantity,layer,endpoint).
        REAL(wp), INTENT(IN), OPTIONAL :: moments(3,2,2)

        !> Primitive endpoint state with the selected total depth.
        REAL(wp) :: qp_eval(n_vars)

        !> Total depth at the selected face endpoint [m].
        REAL(wp) :: h_total

        !> Lower characteristic-speed bound of the current evaluation [m/s].
        REAL(wp) :: lambda_min

        !> Upper characteristic-speed bound of the current evaluation [m/s].
        REAL(wp) :: lambda_max

        !> Index selecting the negative or positive face endpoint.
        INTEGER :: endpoint

        !> Mobile layer index.
        INTEGER :: layer

        a_minus=0.0_wp
        a_plus=0.0_wp

        DO endpoint=1,2
            IF (endpoint==1) THEN
                h_total=qp_l1_left(1)+qp_l2_left(1)
            ELSE
                h_total=qp_l1_right(1)+qp_l2_right(1)
            END IF

            ! An entirely dry endpoint contributes no propagating wave.
            IF (h_total<=dry_thickness_tolerance) CYCLE

            DO layer=1,2
                IF (endpoint==1) THEN
                    IF (layer==1) THEN
                        qp_eval=qp_l1_left
                    ELSE
                        qp_eval=qp_l2_left
                    END IF
                ELSE
                    IF (layer==1) THEN
                        qp_eval=qp_l1_right
                    ELSE
                        qp_eval=qp_l2_right
                    END IF
                END IF

                ! A dry layer cannot contribute an independent wave.
                IF (qp_eval(1)<=dry_thickness_tolerance) CYCLE
                qp_eval(1)=h_total
                IF (PRESENT(moments)) THEN
                    CALL eval_local_speeds_direction(qp_eval,metric,normal,lambda_min,lambda_max,                      &
                        coefficients=moments(2:3,layer,endpoint),bulk_density=moments(1,layer,endpoint),               &
                        clamp_buoyant_pressure=layer==2)
                ELSE
                    CALL eval_local_speeds_direction(qp_eval,metric,normal,lambda_min,lambda_max)
                END IF
                a_minus=MIN(a_minus,lambda_min)
                a_plus=MAX(a_plus,lambda_max)
            END DO
        END DO
    END SUBROUTINE eval_total_depth_face_speed_bounds

    !> @brief Populate canonical face-speed storage using the total-depth envelope.
    !> @details Both reconstruction workspaces must be current on the shared OR
    !> face workset. The single-layer path remains unchanged. See
    !> docs/TWO_LAYER_HYPERBOLICITY.md for the conditional speed bound.
    !> @param[in,out] this Existing HP-PCCU face-speed workspace.
    !> @param[in] lower Prepared lower-layer reconstruction workspace.
    !> @param[in] upper Prepared upper-layer reconstruction workspace.
    !> @param[in] nxfaces Number of active x-direction faces.
    !> @param[in] jx X-direction face column indices.
    !> @param[in] kx X-direction face row indices.
    !> @param[in] nyfaces Number of active y-direction faces.
    !> @param[in] jy Y-direction face column indices.
    !> @param[in] ky Y-direction face row indices.
    !> @param[in] upper_hp Upper-layer backend holding its prepared face moment map.
    SUBROUTINE eval_total_depth_speeds(this,lower,upper,nxfaces,jx,kx,nyfaces,jy,ky,upper_hp)

        !> Existing HP-PCCU face-speed workspace.
        CLASS(hyperbolic_workspace_type), INTENT(INOUT) :: this

        !> Prepared lower-layer reconstruction workspace.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: lower

        !> Prepared upper-layer reconstruction workspace.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: upper

        !> Upper-layer backend holding its prepared face moment map.
        CLASS(hyperbolic_workspace_type), INTENT(IN) :: upper_hp

        !> Number of active x-direction faces.
        INTEGER, INTENT(IN) :: nxfaces

        !> Number of active y-direction faces.
        INTEGER, INTENT(IN) :: nyfaces

        !> X-direction face column indices.
        INTEGER, INTENT(IN) :: jx(:)

        !> X-direction face row indices.
        INTEGER, INTENT(IN) :: kx(:)

        !> Y-direction face column indices.
        INTEGER, INTENT(IN) :: jy(:)

        !> Y-direction face row indices.
        INTEGER, INTENT(IN) :: ky(:)

        !> Lower-layer primitive trace at the negative face endpoint.
        REAL(wp) :: qp_l1_minus(n_vars)

        !> Lower-layer primitive trace at the positive face endpoint.
        REAL(wp) :: qp_l1_plus(n_vars)

        !> Upper-layer primitive trace at the negative face endpoint.
        REAL(wp) :: qp_l2_minus(n_vars)

        !> Upper-layer primitive trace at the positive face endpoint.
        REAL(wp) :: qp_l2_plus(n_vars)

        !> Cached profile wave-moment factors indexed by moment, layer and endpoint as applicable.
        REAL(wp) :: moments(3,2,2)

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Whether the relevant face trace uses a nonuniform vertical-profile closure.
        LOGICAL :: profiled

        IF (lower%layer/=1 .OR. upper%layer/=2) &
            ERROR STOP 'Total-depth bounds require both prepared layer reconstructions'

        profiled=ALLOCATED(this%mapped_x) .OR. ALLOCATED(upper_hp%mapped_x)

        IF (comp_cells_x>1) THEN
            !$OMP PARALLEL DO PRIVATE(l,j,k,qp_l1_minus,qp_l1_plus,qp_l2_minus,qp_l2_plus,moments)
            DO l=1,nxfaces
                j=jx(l)
                k=kx(l)
                qp_l1_minus=lower%qp_adv_interfaceL(:,j,k)
                qp_l1_plus=lower%qp_adv_interfaceR(:,j,k)
                qp_l2_minus=upper%qp_adv_interfaceL(:,j,k)
                qp_l2_plus=upper%qp_adv_interfaceR(:,j,k)
                qp_l1_minus(1)=lower%h_selected_interfaceL(j,k)
                qp_l1_plus(1)=lower%h_selected_interfaceR(j,k)
                qp_l2_minus(1)=upper%h_selected_interfaceL(j,k)
                qp_l2_plus(1)=upper%h_selected_interfaceR(j,k)
                IF (profiled) THEN
                    CALL read_face_wave_moments(this%mapped_x,l,[qp_l1_minus(idx_h),qp_l1_plus(idx_h)],moments(:,1,:))
                    CALL read_face_wave_moments(upper_hp%mapped_x,l,[qp_l2_minus(idx_h),qp_l2_plus(idx_h)],moments(:,  &
                        2,:))
                    CALL eval_total_depth_face_speed_bounds(qp_l1_minus,qp_l2_minus,qp_l1_plus,qp_l2_plus,             &
                        grav_coeff_stag_x(j,k),idx_u,                                                                  &
                        this%a_interface_xNeg(j,k),this%a_interface_xPos(j,k),moments)
                ELSE
                    CALL eval_total_depth_face_speed_bounds(qp_l1_minus,qp_l2_minus,qp_l1_plus,qp_l2_plus,             &
                        grav_coeff_stag_x(j,k),idx_u,                                                                  &
                        this%a_interface_xNeg(j,k),this%a_interface_xPos(j,k))
                END IF
            END DO
            !$OMP END PARALLEL DO
        END IF

        IF (comp_cells_y>1) THEN
            !$OMP PARALLEL DO PRIVATE(l,j,k,qp_l1_minus,qp_l1_plus,qp_l2_minus,qp_l2_plus,moments)
            DO l=1,nyfaces
                j=jy(l)
                k=ky(l)
                qp_l1_minus=lower%qp_adv_interfaceB(:,j,k)
                qp_l1_plus=lower%qp_adv_interfaceT(:,j,k)
                qp_l2_minus=upper%qp_adv_interfaceB(:,j,k)
                qp_l2_plus=upper%qp_adv_interfaceT(:,j,k)
                qp_l1_minus(1)=lower%h_selected_interfaceB(j,k)
                qp_l1_plus(1)=lower%h_selected_interfaceT(j,k)
                qp_l2_minus(1)=upper%h_selected_interfaceB(j,k)
                qp_l2_plus(1)=upper%h_selected_interfaceT(j,k)
                IF (profiled) THEN
                    CALL read_face_wave_moments(this%mapped_y,l,[qp_l1_minus(idx_h),qp_l1_plus(idx_h)],moments(:,1,:))
                    CALL read_face_wave_moments(upper_hp%mapped_y,l,[qp_l2_minus(idx_h),qp_l2_plus(idx_h)],moments(:,  &
                        2,:))
                    CALL eval_total_depth_face_speed_bounds(qp_l1_minus,qp_l2_minus,qp_l1_plus,qp_l2_plus,             &
                        grav_coeff_stag_y(j,k),idx_v,                                                                  &
                        this%a_interface_yNeg(j,k),this%a_interface_yPos(j,k),moments)
                ELSE
                    CALL eval_total_depth_face_speed_bounds(qp_l1_minus,qp_l2_minus,qp_l1_plus,qp_l2_plus,             &
                        grav_coeff_stag_y(j,k),idx_v,                                                                  &
                        this%a_interface_yNeg(j,k),this%a_interface_yPos(j,k))
                END IF
            END DO
            !$OMP END PARALLEL DO
        END IF
    END SUBROUTINE eval_total_depth_speeds

    !> @brief Read actual-depth moments from the prepared active-face map.
    !> @details For each wet endpoint recover mean density from mapped mass divided by
    !> actual depth, and read the mass and momentum advective factors. Without a
    !> profile map or at a dry endpoint retain zero density and unit factors.
    !> @param[in] cache Optional nonuniform-layer stage-local conservative/coefficient map.
    !> @param[in] slot Current active-list face index.
    !> @param[in] h Actual selected layer depths, negative and positive endpoints [m].
    !> @param[out] moments Bulk density, C_M and C_P for each endpoint.
    SUBROUTINE read_face_wave_moments(cache,slot,h,moments)

        !> Optional nonuniform-layer stage-local conservative/coefficient map.
        REAL(wp), INTENT(IN), OPTIONAL, CONTIGUOUS :: cache(:,:,:,:)

        !> Current active-list face index.
        INTEGER, INTENT(IN) :: slot

        !> Actual selected layer depths, negative and positive endpoints [m].
        REAL(wp), INTENT(IN) :: h(2)

        !> Bulk density, C_M and C_P for each endpoint.
        REAL(wp), INTENT(OUT) :: moments(3,2)

        !> Index selecting the negative or positive face endpoint.
        INTEGER :: endpoint

        moments(1,:)=0.0_wp
        moments(2:3,:)=1.0_wp
        IF (.NOT.PRESENT(cache)) RETURN

        DO endpoint=1,2
            IF (h(endpoint)<=dry_thickness_tolerance) CYCLE
            moments(1,endpoint)=cache(idx_totMassEqn,1,endpoint,slot)/h(endpoint)
            moments(2,endpoint)=cache(idx_totMassEqn,2,endpoint,slot)
            moments(3,endpoint)=cache(idx_uEqn,2,endpoint,slot)
        END DO

    END SUBROUTINE read_face_wave_moments

    !> @brief Reserve active-list face-map capacity only for nonuniform layers.
    !> @details Retain existing allocation while its active-face capacity is sufficient.
    !> Release disabled or undersized storage; allocate only for nonuniform
    !> profiles. The speed pass overwrites the active entries.
    !> @param[in,out] cache Layer-local scratch, overwritten during every speed pass.
    !> @param[in] required Number of active faces in the current direction.
    !> @param[in] enabled True for a nonuniform profile selection.
    SUBROUTINE reserve_face_map(cache,required,enabled)

        !> Layer-local scratch, overwritten during every speed pass.
        REAL(wp), ALLOCATABLE, INTENT(INOUT) :: cache(:,:,:,:)

        !> Number of active faces in the current direction.
        INTEGER, INTENT(IN) :: required

        !> True for a nonuniform profile selection.
        LOGICAL, INTENT(IN) :: enabled

        IF (ALLOCATED(cache)) THEN
            IF (.NOT.enabled .OR. SIZE(cache,4)<required) DEALLOCATE(cache)
        END IF

        IF (enabled .AND. .NOT.ALLOCATED(cache)) ALLOCATE(cache(n_vars,2,2,required))

    END SUBROUTINE reserve_face_map

    !> @brief Map one selected trace with the same dry convention as the face flux.
    !> @details Apply the selected-depth dry convention, then map geometric primitives
    !> through the canonical conservative conversion and obtain advective factors.
    !> Analytic lava retains uniform conservative variables but uses Biagioli
    !> momentum and thermal moments when active. The frozen adjacent deposit
    !> supplies the contact inventory. Reject inadmissible maps and contacts.
    !> @param[in] qp Reconstructed primitive trace, including its selected depth.
    !> @param[in] profile Optional canonical layer profile table.
    !> @param[in] layer Canonical layer slot.
    !> @param[in] deposit_depth Depth of the adjacent cell's immobile lava [m].
    !> @param[in] deposit_energy Adjacent cell's canonical deposit sensible energy [J/m2].
    !> @param[in] source_cell True when the adjacent cell contains a bottom source.
    !> @param[out] mapped Conservative vector and dimensionless advective corrections.
    SUBROUTINE map_selected_trace(qp,profile,layer,deposit_depth,deposit_energy,source_cell,mapped)
        USE state_conversions, ONLY : primitive_to_conservative
        USE diagnostics_2d, ONLY : fatal_error

        !> Reconstructed primitive trace, including its selected depth.
        REAL(wp), INTENT(IN) :: qp(n_vars)

        !> Optional canonical layer profile table.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Canonical layer slot.
        INTEGER, INTENT(IN) :: layer

        !> Depth of the adjacent cell's immobile lava [m].
        REAL(wp), INTENT(IN) :: deposit_depth

        !> Adjacent cell's canonical deposit sensible energy [J/m2].
        REAL(wp), INTENT(IN) :: deposit_energy

        !> True when the adjacent cell contains a bottom source.
        LOGICAL, INTENT(IN) :: source_cell

        !> Conservative vector and dimensionless advective corrections.
        REAL(wp), INTENT(OUT) :: mapped(n_vars,2)

        !> Primitive selected transport trace supplied to the profile map.
        REAL(wp) :: state(n_vars)

        !> Selected mobile thickness [m].
        REAL(wp) :: h

        !> Thin-layer blending weight for nonuniform profile corrections [-].
        REAL(wp) :: omega

        !> Mean immobile lava temperature [K].
        REAL(wp) :: td

        !> Integrated profile moment factors from the selected closure.
        REAL(wp) :: bulk(4)

        !> Profile factors at the basal and surface boundaries.
        REAL(wp) :: ends(4)

        !> Basal thermal flux returned by the Biagioli closure [W/m2].
        REAL(wp) :: basal_flux

        !> Whether the local state or map was accepted.
        LOGICAL :: accepted

        ! Apply the dry transport convention before encoding the conservative state.
        state=qp

        IF (state(idx_h)<=dry_thickness_tolerance) THEN
            state(1:3)=0.0_wp
            state(idx_u:idx_v)=0.0_wp
        END IF

        CALL primitive_to_conservative(state,mapped(:,1),accepted,profile=profile,coefficients=mapped(:,2))
        IF (.NOT.accepted) CALL fatal_error('HP-PCCU selected face trace: inadmissible state')
        IF (.NOT.layer_profiles(layer)%analytic_lava) RETURN

        ! Pure lava has the uniform conservative map. Only its flux moments change.
        h=state(idx_h)
        IF (h<=dry_thickness_tolerance) RETURN
        IF (h>layer_profiles(layer)%h_max) CALL fatal_error('Analytic lava face exceeds profile thickness domain')
        omega=thin_layer_weight(h,layer_profiles(layer)%h_min,layer_profiles(layer)%transition_ratio)
        IF (omega==0.0_wp) RETURN

        ! Use the adjacent cell's frozen deposit inventory, not an interpolated deposit face.
        IF (ANY(.NOT.profile_is_finite([deposit_depth,deposit_energy])))                                               &
            CALL fatal_error('Nonfinite lava face contact inventory')
        IF (deposit_depth<0.0_wp .OR. deposit_energy<0.0_wp) CALL fatal_error('Invalid lava face contact inventory')
        td=0.0_wp

        IF (deposit_depth>0.0_wp) THEN
            td=deposit_energy/(rho_l*sp_heat_l*deposit_depth)
        ELSE IF (deposit_energy/=0.0_wp) THEN
            CALL fatal_error('Dry lava deposit has nonzero thermal inventory')
        END IF

        CALL biagioli_moments(h,state(idx_T),deposit_depth,td,substrate%T_ground,thermal_l1%enne,thermal_l1%emme,      &
            thermal_l1%thermal_conductivity,substrate%thermal_conductivity,omega,bulk,ends,basal_flux,accepted,        &
            uniform_temperature=source_cell)
        IF (.NOT.accepted) CALL fatal_error('HP-PCCU analytic lava trace: inadmissible thermal profile')
        mapped(idx_uEqn:idx_vEqn,2)=bulk(2)
        mapped(idx_engyEqn,2)=bulk(4)

    END SUBROUTINE map_selected_trace

    !> @brief Accumulate coupled interlayer face and within-cell pressure in both residuals.
    !> @details Reuses the common pressure kernel and shared total-depth face-speed
    !> envelope on the OR workset. Subtract within-cell paths with
    !> the exact Gamma2 selected by the existing L2 hydrostatic cell kernel.
    !> Reconstructed layer traces on the shared workset.
    !> @param[in] hp2 Upper-layer pressure coefficients from the same traces.
    !> Existing layer spatial residuals.
    !> @param[in] active Shared active-cell mask.
    !> Shared active cell count and coordinates.
    !> @param[in] qp2 Upper-layer primitive state for dry-cell treatment.
    !> Shared face counts by Cartesian direction.
    !> Shared compact face coordinates.
    !> Shared total-depth face-speed bounds.
    !> @param[in] l1 Lower-layer reconstructed face traces.
    !> @param[in] l2 Upper-layer reconstructed face traces.
    !> @param[in,out] r1 Lower-layer residual accumulated in place.
    !> @param[in,out] r2 Upper-layer residual accumulated in place.
    !> @param[in] nc Count of shared active cells.
    !> @param[in] jc X indices of shared active cells.
    !> @param[in] kc Y indices of shared active cells.
    !> @param[in] nx Count of active x-normal faces.
    !> @param[in] jx X-face indices of active x-normal faces.
    !> @param[in] kx Y-cell indices of active x-normal faces.
    !> @param[in] ny Count of active y-normal faces.
    !> @param[in] jy X-cell indices of active y-normal faces.
    !> @param[in] ky Y-face indices of active y-normal faces.
    !> @param[in] axn Negative-going x-normal wave speeds [m/s].
    !> @param[in] axp Positive-going x-normal wave speeds [m/s].
    !> @param[in] ayn Negative-going y-normal wave speeds [m/s].
    !> @param[in] ayp Positive-going y-normal wave speeds [m/s].
    SUBROUTINE add_interlayer_terms(l1,l2,hp2,r1,r2,active,nc,jc,kc,qp2, &
        nx,jx,kx,ny,jy,ky,axn,axp,ayn,ayp)
        USE nonconservative_2d, ONLY : PATH_DIR_X,PATH_DIR_Y
        USE pccu_2d, ONLY : eval_interlayer_oriented_face,eval_interlayer_pressure_correction

        !> Lower-layer reconstructed face traces.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: l1

        !> Upper-layer reconstructed face traces.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: l2

        !> Upper-layer pressure coefficients from the same traces. Existing layer spatial residuals.
        CLASS(hyperbolic_workspace_type), INTENT(IN) :: hp2

        !> Lower-layer residual accumulated in place.
        REAL(wp), INTENT(INOUT) :: r1(n_eqns,comp_cells_x,comp_cells_y)

        !> Upper-layer residual accumulated in place.
        REAL(wp), INTENT(INOUT) :: r2(n_eqns,comp_cells_x,comp_cells_y)

        !> Shared active-cell mask. Shared active cell count and coordinates.
        LOGICAL, INTENT(IN) :: active(comp_cells_x,comp_cells_y)

        !> Count of shared active cells.
        INTEGER, INTENT(IN) :: nc

        !> X indices of shared active cells.
        INTEGER, INTENT(IN) :: jc(:)

        !> Y indices of shared active cells.
        INTEGER, INTENT(IN) :: kc(:)

        !> Upper-layer primitive state for dry-cell treatment. Shared face counts by Cartesian
        !> direction. Shared compact face coordinates. Shared total-depth face-speed bounds.
        REAL(wp), INTENT(IN) :: qp2(n_vars,comp_cells_x,comp_cells_y)

        !> Count of active x-normal faces.
        INTEGER, INTENT(IN) :: nx

        !> Count of active y-normal faces.
        INTEGER, INTENT(IN) :: ny

        !> X-face indices of active x-normal faces.
        INTEGER, INTENT(IN) :: jx(:)

        !> Y-cell indices of active x-normal faces.
        INTEGER, INTENT(IN) :: kx(:)

        !> X-cell indices of active y-normal faces.
        INTEGER, INTENT(IN) :: jy(:)

        !> Y-face indices of active y-normal faces.
        INTEGER, INTENT(IN) :: ky(:)

        !> Negative-going x-normal wave speeds [m/s].
        REAL(wp), INTENT(IN) :: axn(:,:)

        !> Positive-going x-normal wave speeds [m/s].
        REAL(wp), INTENT(IN) :: axp(:,:)

        !> Negative-going y-normal wave speeds [m/s].
        REAL(wp), INTENT(IN) :: ayn(:,:)

        !> Positive-going y-normal wave speeds [m/s].
        REAL(wp), INTENT(IN) :: ayp(:,:)

        !> Oriented interlayer flux contribution for the negative-side lower-layer cell.
        REAL(wp) :: fl1(n_eqns)

        !> Oriented interlayer flux contribution for the positive-side lower-layer cell.
        REAL(wp) :: fr1(n_eqns)

        !> Oriented interlayer flux contribution for the negative-side upper-layer cell.
        REAL(wp) :: fl2(n_eqns)

        !> Oriented interlayer flux contribution for the positive-side upper-layer cell.
        REAL(wp) :: fr2(n_eqns)

        !> Integrated lower-layer interlayer pressure contribution.
        REAL(wp) :: path1(n_eqns)

        !> Integrated upper-layer interlayer pressure correction.
        REAL(wp) :: path2(n_eqns)

        !> Upper-layer hydrostatic path contribution already represented by the single-layer
        !> operator.
        REAL(wp) :: hydro_path(n_eqns)

        !> Primitive path state at the negative endpoint.
        REAL(wp) :: qp_a(n_vars)

        !> Primitive path state at the positive endpoint.
        REAL(wp) :: qp_b(n_vars)

        !> Lower-layer thickness at the negative endpoint [m].
        REAL(wp) :: h1a

        !> Lower-layer thickness at the positive endpoint [m].
        REAL(wp) :: h1b

        !> Upper-layer thickness at the negative endpoint [m].
        REAL(wp) :: h2a

        !> Upper-layer thickness at the positive endpoint [m].
        REAL(wp) :: h2b

        !> Upper-layer hydrostatic coefficient at the negative endpoint.
        REAL(wp) :: gamma_a

        !> Upper-layer hydrostatic coefficient at the positive endpoint.
        REAL(wp) :: gamma_b

        !> Upper-layer free-surface elevation at the negative endpoint [m].
        REAL(wp) :: eta_a

        !> Upper-layer free-surface elevation at the positive endpoint [m].
        REAL(wp) :: eta_b

        !> Dimensionless gravity correction at the face.
        REAL(wp) :: metric

        !> Signed lower characteristic-speed bound at the face [m/s].
        REAL(wp) :: am

        !> Signed upper characteristic-speed bound at the face [m/s].
        REAL(wp) :: ap

        !> Cell spacing in the selected Cartesian direction [m].
        REAL(wp) :: spacing

        !> Dimensionless gravity correction at the negative path endpoint.
        REAL(wp) :: metric_a

        !> Dimensionless gravity correction at the positive path endpoint.
        REAL(wp) :: metric_b

        !> Selected advective thickness at the negative endpoint [m].
        REAL(wp) :: selected_a

        !> Selected advective thickness at the positive endpoint [m].
        REAL(wp) :: selected_b

        !> Cached hydrostatic coefficient at the negative endpoint.
        REAL(wp) :: cached_a

        !> Cached hydrostatic coefficient at the positive endpoint.
        REAL(wp) :: cached_b

        !> Cartesian orientation of the current face or path.
        INTEGER :: direction

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> X index of the negative-side neighboring face.
        INTEGER :: prev_j

        !> Y index of the negative-side neighboring face.
        INTEGER :: prev_k

        !> Number of faces in the current directional worklist.
        INTEGER :: nfaces

        IF (l1%layer/=1 .OR. l2%layer/=2) ERROR STOP 'Invalid interlayer face ordering'
        IF (.NOT.hp2%clamp_buoyant_pressure) ERROR STOP 'Interlayer face requires L2 pressure'

        DO direction=PATH_DIR_X,PATH_DIR_Y
            nfaces=nx
            spacing=one_by_dx
            IF (direction==PATH_DIR_Y) THEN
                nfaces=ny
                spacing=one_by_dy
            END IF

            DO l=1,nfaces
                IF (direction==PATH_DIR_X) THEN
                    j=jx(l)
                    k=kx(l)
                    h1a=l1%h_selected_interfaceL(j,k)
                    h1b=l1%h_selected_interfaceR(j,k)
                    h2a=l2%h_selected_interfaceL(j,k)
                    h2b=l2%h_selected_interfaceR(j,k)
                    gamma_a=hp2%gamma_interface_xL(j,k)
                    gamma_b=hp2%gamma_interface_xR(j,k)
                    eta_a=l2%eta_interfaceL(j,k)
                    eta_b=l2%eta_interfaceR(j,k)
                    metric=grav_coeff_stag_x(j,k)
                    am=axn(j,k)
                    ap=axp(j,k)
                    prev_j=j-1
                    prev_k=k
                ELSE
                    j=jy(l)
                    k=ky(l)
                    h1a=l1%h_selected_interfaceB(j,k)
                    h1b=l1%h_selected_interfaceT(j,k)
                    h2a=l2%h_selected_interfaceB(j,k)
                    h2b=l2%h_selected_interfaceT(j,k)
                    gamma_a=hp2%gamma_interface_yB(j,k)
                    gamma_b=hp2%gamma_interface_yT(j,k)
                    eta_a=l2%eta_interfaceB(j,k)
                    eta_b=l2%eta_interfaceT(j,k)
                    metric=grav_coeff_stag_y(j,k)
                    am=ayn(j,k)
                    ap=ayp(j,k)
                    prev_j=j
                    prev_k=k-1
                END IF

                CALL eval_interlayer_oriented_face(direction,h1a,h2a,gamma_a,eta_a, &
                    h1b,h2b,gamma_b,eta_b,metric,am,ap,fl1,fr1,fl2,fr2)
                IF (prev_j>=1 .AND. prev_k>=1) THEN
                    IF (active(prev_j,prev_k)) THEN
                        r1(:,prev_j,prev_k)=r1(:,prev_j,prev_k)+fl1*spacing
                        r2(:,prev_j,prev_k)=r2(:,prev_j,prev_k)+fl2*spacing
                    END IF
                END IF
                IF (j<=comp_cells_x .AND. k<=comp_cells_y) THEN
                    IF (active(j,k)) THEN
                        r1(:,j,k)=r1(:,j,k)-fr1*spacing
                        r2(:,j,k)=r2(:,j,k)-fr2*spacing
                    END IF
                END IF
            END DO
        END DO

        ! Keep the same west/east and south/north endpoint ordering as P_cell.
        ! The Gamma2 outputs include the L2 dry-endpoint regularization.
        DO l=1,nc
            j=jc(l)
            k=kc(l)

            IF (.NOT.active(j,k)) ERROR STOP 'Interlayer cell outside shared workset'
            IF (qp2(1,j,k)<=dry_thickness_tolerance) CYCLE

            DO direction=PATH_DIR_X,PATH_DIR_Y
                IF (direction==PATH_DIR_X .AND. comp_cells_x<=1) CYCLE
                IF (direction==PATH_DIR_Y .AND. comp_cells_y<=1) CYCLE

                IF (direction==PATH_DIR_X) THEN
                    h1a=MAX(l1%eta_cellW(j,k)-B_face_x(j,k),0.0_wp)
                    h1b=MAX(l1%eta_cellE(j,k)-B_face_x(j+1,k),0.0_wp)
                    h2a=MAX(l2%eta_cellW(j,k)-l1%eta_cellW(j,k),0.0_wp)
                    h2b=MAX(l2%eta_cellE(j,k)-l1%eta_cellE(j,k),0.0_wp)
                    eta_a=l2%eta_cellW(j,k)
                    eta_b=l2%eta_cellE(j,k)
                    metric_a=grav_coeff_stag_x(j,k)
                    metric_b=grav_coeff_stag_x(j+1,k)
                    selected_a=l2%h_selected_interfaceR(j,k)
                    selected_b=l2%h_selected_interfaceL(j+1,k)
                    gamma_a=hp2%gamma_interface_xR(j,k)
                    gamma_b=hp2%gamma_interface_xL(j+1,k)
                    qp_a=l2%qp_adv_interfaceR(:,j,k)
                    qp_b=l2%qp_adv_interfaceL(:,j+1,k)
                    spacing=one_by_dx
                ELSE
                    h1a=MAX(l1%eta_cellS(j,k)-B_face_y(j,k),0.0_wp)
                    h1b=MAX(l1%eta_cellN(j,k)-B_face_y(j,k+1),0.0_wp)
                    h2a=MAX(l2%eta_cellS(j,k)-l1%eta_cellS(j,k),0.0_wp)
                    h2b=MAX(l2%eta_cellN(j,k)-l1%eta_cellN(j,k),0.0_wp)
                    eta_a=l2%eta_cellS(j,k)
                    eta_b=l2%eta_cellN(j,k)
                    metric_a=grav_coeff_stag_y(j,k)
                    metric_b=grav_coeff_stag_y(j,k+1)
                    selected_a=l2%h_selected_interfaceT(j,k)
                    selected_b=l2%h_selected_interfaceB(j,k+1)
                    gamma_a=hp2%gamma_interface_yT(j,k)
                    gamma_b=hp2%gamma_interface_yB(j,k+1)
                    qp_a=l2%qp_adv_interfaceT(:,j,k)
                    qp_b=l2%qp_adv_interfaceB(:,j,k+1)
                    spacing=one_by_dy
                END IF

                qp_a(1)=h2a
                qp_b(1)=h2b
                IF (h2a<=dry_thickness_tolerance) qp_a(2:3)=0.0_wp
                IF (h2b<=dry_thickness_tolerance) qp_b(2:3)=0.0_wp

                ! Return exactly the pressure coefficients used by the L2 path.
                cached_a=gamma_a
                cached_b=gamma_b
                CALL eval_cell_hydrostatic_path(qp_a,eta_a,metric_a,qp_b,eta_b,metric_b, &
                    direction,hydro_path,cached_a,selected_a,cached_b,selected_b, &
                    hp2%clamp_buoyant_pressure,gamma_minus_out=gamma_a,gamma_plus_out=gamma_b)
                CALL eval_interlayer_pressure_correction(direction, &
                    h1a,h2a,gamma_a,eta_a,metric_a, &
                    h1b,h2b,gamma_b,eta_b,metric_b,path1,path2)
                r1(:,j,k)=r1(:,j,k)-path1*spacing
                r2(:,j,k)=r2(:,j,k)-path2*spacing
            END DO
        END DO
    END SUBROUTINE add_interlayer_terms

    !> @brief Report the resolved face contributions to one conservative residual.
    !> @details Read assembled cell-facing fluxes and within-cell paths and report their
    !> directional residual contributions. Include solid trace information when
    !> diagnosing a solid equation. No numerical value is modified.
    !> @param[in] this Face-oriented HP-PCCU workspace.
    !> @param[in] recon Reconstructed primitive traces on each face.
    !> @param[in] j Horizontal index of the failing cell.
    !> @param[in] k Vertical index of the failing cell.
    !> @param[in] eq Conservative equation index.
    SUBROUTINE diagnose_hyperbolic_cell(this,recon,j,k,eq)

        !> Face-oriented HP-PCCU workspace.
        CLASS(hyperbolic_workspace_type), INTENT(IN) :: this

        !> Reconstructed primitive traces on each face.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: recon

        !> Horizontal index of the failing cell.
        INTEGER, INTENT(IN) :: j

        !> Vertical index of the failing cell.
        INTEGER, INTENT(IN) :: k

        !> Conservative equation index.
        INTEGER, INTENT(IN) :: eq

        !> Right-face oriented flux component used in the cell diagnostic.
        REAL(wp) :: x_right

        !> Left-face oriented flux component used in the cell diagnostic.
        REAL(wp) :: x_left

        !> Top-face oriented flux component used in the cell diagnostic.
        REAL(wp) :: y_top

        !> Bottom-face oriented flux component used in the cell diagnostic.
        REAL(wp) :: y_bottom

        !> X-oriented cell path contribution to the diagnosed equation.
        REAL(wp) :: path_x

        !> Y-oriented cell path contribution to the diagnosed equation.
        REAL(wp) :: path_y
        x_right=0.0_wp
        x_left=0.0_wp
        y_top=0.0_wp
        y_bottom=0.0_wp
        path_x=0.0_wp
        path_y=0.0_wp
        IF (comp_cells_x>1) THEN
            x_right=this%G_interface_xL(eq,j+1,k)
            x_left=this%G_interface_xR(eq,j,k)
            path_x=this%P_cell_x(eq,j,k)
        END IF
        IF (comp_cells_y>1) THEN
            y_top=this%G_interface_yB(eq,j,k+1)
            y_bottom=this%G_interface_yT(eq,j,k)
            path_y=this%P_cell_y(eq,j,k)
        END IF
        WRITE(*,'(A,I0,A,6(1X,ES23.15))') 'LIE_FACE_FAILURE equation=',eq, &
            ' right/left/top/bottom/path_x/path_y=', &
            x_right,x_left,y_top,y_bottom,path_x,path_y
        WRITE(*,'(A,I0,A,3(1X,ES23.15))') 'LIE_FACE_FAILURE equation=',eq, &
            ' div_x/div_y/total=', &
            (x_right-x_left-path_x)*one_by_dx, &
            (y_top-y_bottom-path_y)*one_by_dy, &
            (x_right-x_left-path_x)*one_by_dx+(y_top-y_bottom-path_y)*one_by_dy
        IF (eq>=idx_solidEqn_first .AND. eq<=idx_solidEqn_last) THEN
            WRITE(*,'(A,4(1X,ES23.15))') 'LIE_TRACE_FAILURE y_upper solidB/solidT/hB/hT=', &
                recon%qp_adv_interfaceB(idx_solid_first+eq-idx_solidEqn_first,j,k+1), &
                recon%qp_adv_interfaceT(idx_solid_first+eq-idx_solidEqn_first,j,k+1), &
                recon%h_selected_interfaceB(j,k+1),recon%h_selected_interfaceT(j,k+1)
            WRITE(*,'(A,4(1X,ES23.15))') 'LIE_TRACE_FAILURE y_upper vB/vT/amin/aplus=', &
                recon%qp_adv_interfaceB(idx_v,j,k+1),recon%qp_adv_interfaceT(idx_v,j,k+1), &
                this%a_interface_yNeg(j,k+1),this%a_interface_yPos(j,k+1)
        END IF
    END SUBROUTINE diagnose_hyperbolic_cell

    !> \brief Allocate and zero wave-speed and oriented KT work arrays.
    !> @details Allocate and zero grid-shaped signed speeds, hydrostatic coefficients,
    !> oriented face values and cell-path vectors. Set the pressure-clamp policy
    !> and optional timing flag. Nonuniform face maps are allocated on demand.
    !>
    !> \param[in,out] this Persistent face-speed, oriented-flux and cell-path workspace.
    !> @param[in] clamp_buoyant_pressure Suppress negative hydrostatic pressure for the dilute upper layer.

    SUBROUTINE initialize_hyperbolic( this, clamp_buoyant_pressure )

        !> Persistent face-speed, oriented-flux and cell-path workspace.
        CLASS(hyperbolic_workspace_type), INTENT(INOUT) :: this

        !> Suppress negative hydrostatic pressure for the dilute upper layer.
        LOGICAL, INTENT(IN), OPTIONAL :: clamp_buoyant_pressure

        BLOCK

            !> Environment-variable text read at initialization.
            CHARACTER(LEN=8) :: value

            !> Status code returned by the current operation.
            INTEGER :: status
            value=''
            CALL GET_ENVIRONMENT_VARIABLE('IMEX_PROFILE_LIE',value,STATUS=status)
            this%profile_enabled=status==0 .AND. TRIM(value)=='1'
        END BLOCK
        this%clamp_buoyant_pressure=.FALSE.
        IF (PRESENT(clamp_buoyant_pressure)) this%clamp_buoyant_pressure=clamp_buoyant_pressure
        ALLOCATE( this%a_interface_xNeg(comp_interfaces_x,comp_cells_y) )
        ALLOCATE( this%a_interface_xPos(comp_interfaces_x,comp_cells_y) )
        ALLOCATE( this%a_interface_yNeg(comp_cells_x,comp_interfaces_y) )
        ALLOCATE( this%a_interface_yPos(comp_cells_x,comp_interfaces_y) )
        ALLOCATE( this%gamma_interface_xL(comp_interfaces_x,comp_cells_y) )
        ALLOCATE( this%gamma_interface_xR(comp_interfaces_x,comp_cells_y) )
        ALLOCATE( this%gamma_interface_yB(comp_cells_x,comp_interfaces_y) )
        ALLOCATE( this%gamma_interface_yT(comp_cells_x,comp_interfaces_y) )

        ALLOCATE( this%G_interface_xL(n_eqns,comp_interfaces_x,comp_cells_y) )
        ALLOCATE( this%G_interface_xR(n_eqns,comp_interfaces_x,comp_cells_y) )
        ALLOCATE( this%G_interface_yB(n_eqns,comp_cells_x,comp_interfaces_y) )
        ALLOCATE( this%G_interface_yT(n_eqns,comp_cells_x,comp_interfaces_y) )
        ALLOCATE( this%P_cell_x(n_eqns,comp_cells_x,comp_cells_y) )
        ALLOCATE( this%P_cell_y(n_eqns,comp_cells_x,comp_cells_y) )

        this%a_interface_xNeg = 0.0_wp
        this%a_interface_xPos = 0.0_wp
        this%a_interface_yNeg = 0.0_wp
        this%a_interface_yPos = 0.0_wp
        this%gamma_interface_xL = 0.0_wp
        this%gamma_interface_xR = 0.0_wp
        this%gamma_interface_yB = 0.0_wp
        this%gamma_interface_yT = 0.0_wp
        this%G_interface_xL = 0.0_wp
        this%G_interface_xR = 0.0_wp
        this%G_interface_yB = 0.0_wp
        this%G_interface_yT = 0.0_wp
        this%P_cell_x = 0.0_wp
        this%P_cell_y = 0.0_wp

    END SUBROUTINE initialize_hyperbolic

    !> \brief Assemble the complete HP-PCCU spatial term on active cells.
    !> @details Reconstruct and prepare speeds unless unchanged CFL traces may be reused.
    !> Evaluate oriented face values and cell hydrostatic paths. Assemble the
    !> residual from the positive face minus the negative face minus the cell
    !> path, divided by spacing in each resolved direction. At exactly stationary
    !> stencils only, remove pressure-scaled arithmetic cancellation noise.
    !> Return the left-hand spatial term, not a time update.
    !>
    !> \param[in,out] this Persistent face-speed, oriented-flux and cell-path workspace.
    !> \param[in,out] recon Reconstructed cell-owned and face-oriented physical/conservative traces.
    !> \param[in] qp_expl Cell-centered physical states at the explicit stage, including the
    !> required
    !>                    stencil halo.
    !> \param[out] divFlux_iRK Complete stage spatial term, including face and cell paths, indexed
    !>                         (equation,x,y).
    !> \param[in] t Current simulation or stage time [s].
    !> \param[in] solve_cells Number of entries in the active-cell index lists.
    !> \param[in] j_cent X indices of active cells; only the first solve_cells entries are used.
    !> \param[in] k_cent Y indices of active cells; only the first solve_cells entries are used.
    !> \param[in] solve_interfaces_x Number of active x-normal faces.
    !> \param[in] j_stag_x X-face indices paired with k_stag_x.
    !> \param[in] k_stag_x Y-cell indices of active x-normal faces.
    !> \param[in] solve_interfaces_y Number of active y-normal faces.
    !> \param[in] j_stag_y X-cell indices of active y-normal faces.
    !> \param[in] k_stag_y Y-face indices paired with j_stag_y.

    !> @param[in] reuse_cfl_traces Flag allowing reuse of CFL reconstruction traces.
    !> @param[in] lower_recon Lower-layer reconstruction.
    !> @param[in] h_lower Lower-layer depth.
    !> @param[in] deposit_depth Optional canonical cell deposit thickness [m].
    !> @param[in] deposit_energy Optional canonical cell deposit sensible energy [J/m2].
    SUBROUTINE eval_hyperbolic_terms( this, recon, qp_expl,                                                            &
            divFlux_iRK, t, solve_cells, j_cent, k_cent, solve_interfaces_x,                                           &
            j_stag_x, k_stag_x, solve_interfaces_y, j_stag_y, k_stag_y,                                                &
            reuse_cfl_traces,lower_recon,h_lower,deposit_depth,deposit_energy )

    IMPLICIT NONE

        !> Persistent face-speed, oriented-flux and cell-path workspace.
        CLASS(hyperbolic_workspace_type), INTENT(INOUT) :: this

        !> Reconstructed cell-owned and face-oriented physical/conservative traces.
        CLASS(reconstruction_workspace_type), INTENT(INOUT) :: recon

        !> Cell-centered physical states at the explicit stage, including the required stencil halo.
        REAL(wp), INTENT(IN) :: qp_expl(n_vars,comp_cells_x,comp_cells_y)

        !> Complete stage spatial term, including face and cell paths, indexed (equation,x,y).
        REAL(wp), INTENT(OUT) :: divFlux_iRK(n_eqns,comp_cells_x,comp_cells_y)

        !> Current simulation or stage time [s].
        REAL(wp), INTENT(IN) :: t

        !> Number of entries in the active-cell index lists.
        INTEGER, INTENT(IN) :: solve_cells

        !> X indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: j_cent(:)

        !> Y indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: k_cent(:)

        !> Number of active x-normal faces.
        INTEGER, INTENT(IN) :: solve_interfaces_x

        !> Number of active y-normal faces.
        INTEGER, INTENT(IN) :: solve_interfaces_y

        !> X-face indices paired with k_stag_x.
        INTEGER, INTENT(IN) :: j_stag_x(:)

        !> Y-cell indices of active x-normal faces.
        INTEGER, INTENT(IN) :: k_stag_x(:)

        !> X-cell indices of active y-normal faces.
        INTEGER, INTENT(IN) :: j_stag_y(:)

        !> Y-face indices paired with j_stag_y.
        INTEGER, INTENT(IN) :: k_stag_y(:)

        !> Flag allowing reuse of CFL reconstruction traces.
        LOGICAL, INTENT(IN), OPTIONAL :: reuse_cfl_traces

        !> Lower-layer reconstruction.
        CLASS(reconstruction_workspace_type), INTENT(IN), OPTIONAL :: lower_recon

        !> Lower-layer depth.
        REAL(wp), INTENT(IN), OPTIONAL :: h_lower(:,:)

        !> Optional canonical cell deposit thickness [m].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_depth(:,:)

        !> Optional canonical cell deposit sensible energy [J/m2].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_energy(:,:)

        !> Whether prepared face traces can be reused for this residual.
        LOGICAL :: use_cached_traces

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Conservative equation index.
        INTEGER :: i

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> System-clock reading at the start of the timed block.
        INTEGER :: tick

        !> System-clock reading at the end of the timed block.
        INTEGER :: tock

        !> System-clock ticks per second.
        INTEGER :: tick_rate
        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tick,tick_rate)
            this%profile_calls=this%profile_calls+1
        END IF

        ! The CFL pass has already reconstructed the same unchanged state and
        ! evaluated these face speeds. Only production explicitly opts in.
        use_cached_traces=.FALSE.
        IF (PRESENT(reuse_cfl_traces)) use_cached_traces=reuse_cfl_traces
        IF (PRESENT(lower_recon) .NEQV. PRESENT(h_lower)) &
            ERROR STOP 'L2 residual requires lower reconstruction and thickness'
        IF (PRESENT(lower_recon)) THEN
            IF (recon%layer/=2 .OR. lower_recon%layer/=1) ERROR STOP 'Invalid L1/L2 HP pairing'
        END IF
        IF (.NOT.use_cached_traces) THEN
            IF (PRESENT(lower_recon)) THEN
                CALL recon%reconstruct(qp_expl,t,solve_cells,j_cent,k_cent,.TRUE., &
                    lower_recon=lower_recon,h_lower=h_lower)
                CALL recon%reconstruct_kt_eta(qp_expl,lower_recon=lower_recon)
            ELSE
                CALL recon%reconstruct(qp_expl,t,solve_cells,j_cent,k_cent,.TRUE.)
                CALL recon%reconstruct_kt_eta(qp_expl)
            END IF
            CALL this%evaluate_speeds( recon, solve_interfaces_x, j_stag_x,                                            &
                k_stag_x, solve_interfaces_y, j_stag_y, k_stag_y,deposit_depth,deposit_energy )
        END IF

        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            this%profile_reconstruction=this%profile_reconstruction+REAL(tock-tick,wp)/REAL(tick_rate,wp)
            tick=tock
        END IF
        ! The production spatial operator is the single HP-PCCU baseline.
        CALL eval_flux_PCCU( this, recon, qp_expl,                                                                     &
            .TRUE., t,                                                                                                 &
            solve_interfaces_x, j_stag_x,                                                                              &
            k_stag_x, solve_interfaces_y, j_stag_y, k_stag_y, lower_recon )

        CALL eval_cell_hydrostatic_paths( this, recon, qp_expl,                                                        &
            .TRUE., solve_cells, j_cent, k_cent, lower_recon )

        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            this%profile_flux=this%profile_flux+REAL(tock-tick,wp)/REAL(tick_rate,wp)
            tick=tock
        END IF
        ! Assemble each cell from its outward-oriented face values, then subtract
        ! the within-cell hydrostatic path. This cancellation is essential for
        ! lake-at-rest balance; adding a separate bed-force source would count it twice.
        !$OMP PARALLEL DO private(l,j,k,i)

        cells_loop:DO l = 1,solve_cells

            j = j_cent(l)
            k = k_cent(l)

            DO i=1,n_eqns

                divFlux_iRK(i,j,k) = 0.0_wp

                IF ( comp_cells_x .GT. 1 ) THEN

                    divFlux_iRK(i,j,k) = divFlux_iRK(i,j,k) +                                                          &
                        ( this%G_interface_xL(i,j+1,k)                                                                 &
                        - this%G_interface_xR(i,j,k)                                                                   &
                        - this%P_cell_x(i,j,k) ) * one_by_dx

                END IF

                IF ( comp_cells_y .GT. 1 ) THEN

                    divFlux_iRK(i,j,k) = divFlux_iRK(i,j,k) +                                                          &
                        ( this%G_interface_yB(i,j,k+1)                                                                 &
                        - this%G_interface_yT(i,j,k)                                                                   &
                        - this%P_cell_y(i,j,k) ) * one_by_dy

                END IF

            END DO

            ! Only a completely stationary stencil may discard hydrostatic
            ! cancellation noise. Never classify a nonzero physical velocity as
            ! rest: even tiny motion must retain the unmodified spatial operator.
            ! A pressure-scaled roundoff residual otherwise creates a tiny discharge
            ! which disables the exact-rest scalar-flux guard at the next stage.
            IF ( exactly_resting_stencil(recon,qp_expl(:,j,k),j,k) ) THEN
                IF ( comp_cells_x .GT. 1 ) CALL cancel_resting_roundoff(                                               &
                    this,recon,j,k,1,divFlux_iRK(2,j,k) )
                IF ( comp_cells_y .GT. 1 ) CALL cancel_resting_roundoff(                                               &
                    this,recon,j,k,2,divFlux_iRK(3,j,k) )

            END IF

        END DO cells_loop

        !$OMP END PARALLEL DO
        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            this%profile_assembly=this%profile_assembly+REAL(tock-tick,wp)/REAL(tick_rate,wp)
        END IF
        RETURN
    END SUBROUTINE eval_hyperbolic_terms

    !> \brief Require exact stationarity of a cell and every adjacent face endpoint.
    !> @details Apply the exact-zero tests to the cell-centre and adjacent reconstructed
    !> states used by the stationary correction. Nonzero motion, however small,
    !> is excluded from that correction.
    !> \param[in] recon Final reconstructed physical interface states.
    !> \param[in] qp_cell Physical cell state; entries 2:3 are volumetric momenta.
    !> \param[in] j Cell x index.
    !> \param[in] k Cell y index.
    !> \return True only when all participating momenta are exactly zero.
    PURE FUNCTION exactly_resting_stencil(recon,qp_cell,j,k) RESULT(resting)

        !> Final reconstructed physical interface states.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: recon

        !> Physical cell state; entries 2:3 are volumetric momenta.
        REAL(wp), INTENT(IN) :: qp_cell(:)

        !> Cell x index.
        INTEGER, INTENT(IN) :: j

        !> Cell y index.
        INTEGER, INTENT(IN) :: k

        !> Whether the cell stencil satisfies the exact-rest criterion.
        LOGICAL :: resting

        resting = ALL(qp_cell(2:3) .EQ. 0.0_wp)
        IF ( .NOT. resting ) RETURN

        IF ( comp_cells_x .GT. 1 ) THEN
            resting = ALL(recon%qp_adv_interfaceL(2:3,j:j+1,k) .EQ. 0.0_wp) .AND.                                      &
                ALL(recon%qp_adv_interfaceR(2:3,j:j+1,k) .EQ. 0.0_wp)
            IF ( .NOT. resting ) RETURN

        END IF

        IF ( comp_cells_y .GT. 1 ) THEN
            resting = ALL(recon%qp_adv_interfaceB(2:3,j,k:k+1) .EQ. 0.0_wp) .AND.                                      &
                ALL(recon%qp_adv_interfaceT(2:3,j,k:k+1) .EQ. 0.0_wp)

        END IF
    END FUNCTION exactly_resting_stencil

    !> \brief Remove only pressure-scaled arithmetic noise from stationary momentum balance.
    !> \details Called only for an exactly stationary stencil. The fixed 64-epsilon
    !>          allowance covers closure, path quadrature and the three-term
    !>          cancellation; the scale retains sensitivity to absolute eta in
    !>          path differences. It has no absolute force or velocity floor.
    !>          Scalar fluxes and moving states are never modified here.
    !> \param[in] recon Final face states and free-surface traces.
    !> \param[in] j Cell x index.
    !> \param[in] k Cell y index.
    !> \param[in] axis One for x momentum, two for y momentum.
    !> \param[in,out] residual Assembled normal-momentum spatial term.
    !> @param[in] this Owning object.
    SUBROUTINE cancel_resting_roundoff(this,recon,j,k,axis,residual)

        !> Owning object.
        CLASS(hyperbolic_workspace_type), INTENT(IN) :: this

        !> Final face states and free-surface traces.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: recon

        !> Cell x index.
        INTEGER, INTENT(IN) :: j

        !> Cell y index.
        INTEGER, INTENT(IN) :: k

        !> One for x momentum, two for y momentum.
        INTEGER, INTENT(IN) :: axis

        !> Assembled normal-momentum spatial term.
        REAL(wp), INTENT(INOUT) :: residual

        !> Hydrostatic arithmetic scale used to bound cancellation roundoff.
        REAL(wp) :: scale

        !> Reciprocal cell spacing in the diagnosed direction [1/m].
        REAL(wp) :: inverse_spacing

        ! An already vanishing momentum residual requires no thermodynamics.
        IF (residual==0.0_wp) THEN
            residual=0.0_wp
            RETURN
        END IF

        IF (axis .EQ. 1) THEN
            scale = MAX(                                                                                               &
                hydrostatic_arithmetic_scale(recon%qp_adv_interfaceL(:,j,k),                                           &
                recon%eta_interfaceL(j,k),grav_coeff_stag_x(j,k),                                                     &
                this%gamma_interface_xL(j,k),recon%h_selected_interfaceL(j,k),                                         &
                this%clamp_buoyant_pressure),                                                                          &
                hydrostatic_arithmetic_scale(recon%qp_adv_interfaceR(:,j,k),                                           &
                recon%eta_interfaceR(j,k),grav_coeff_stag_x(j,k),                                                     &
                this%gamma_interface_xR(j,k),recon%h_selected_interfaceR(j,k),                                         &
                this%clamp_buoyant_pressure),                                                                          &
                hydrostatic_arithmetic_scale(recon%qp_adv_interfaceL(:,j+1,k),                                         &
                recon%eta_interfaceL(j+1,k),grav_coeff_stag_x(j+1,k),                                                 &
                this%gamma_interface_xL(j+1,k),recon%h_selected_interfaceL(j+1,k),                                     &
                this%clamp_buoyant_pressure),                                                                          &
                hydrostatic_arithmetic_scale(recon%qp_adv_interfaceR(:,j+1,k),                                         &
                recon%eta_interfaceR(j+1,k),grav_coeff_stag_x(j+1,k),                                                 &
                this%gamma_interface_xR(j+1,k),recon%h_selected_interfaceR(j+1,k),                                     &
                this%clamp_buoyant_pressure) )
            inverse_spacing = one_by_dx
        ELSE
            scale = MAX(                                                                                               &
                hydrostatic_arithmetic_scale(recon%qp_adv_interfaceB(:,j,k),                                           &
                recon%eta_interfaceB(j,k),grav_coeff_stag_y(j,k),                                                     &
                this%gamma_interface_yB(j,k),recon%h_selected_interfaceB(j,k),                                         &
                this%clamp_buoyant_pressure),                                                                          &
                hydrostatic_arithmetic_scale(recon%qp_adv_interfaceT(:,j,k),                                           &
                recon%eta_interfaceT(j,k),grav_coeff_stag_y(j,k),                                                     &
                this%gamma_interface_yT(j,k),recon%h_selected_interfaceT(j,k),                                         &
                this%clamp_buoyant_pressure),                                                                          &
                hydrostatic_arithmetic_scale(recon%qp_adv_interfaceB(:,j,k+1),                                         &
                recon%eta_interfaceB(j,k+1),grav_coeff_stag_y(j,k+1),                                                 &
                this%gamma_interface_yB(j,k+1),recon%h_selected_interfaceB(j,k+1),                                     &
                this%clamp_buoyant_pressure),                                                                          &
                hydrostatic_arithmetic_scale(recon%qp_adv_interfaceT(:,j,k+1),                                         &
                recon%eta_interfaceT(j,k+1),grav_coeff_stag_y(j,k+1),                                                 &
                this%gamma_interface_yT(j,k+1),recon%h_selected_interfaceT(j,k+1),                                     &
                this%clamp_buoyant_pressure) )
            inverse_spacing = one_by_dy

        END IF

        IF ( ABS(residual) .LE. 64.0_wp*EPSILON(1.0_wp)*scale*inverse_spacing )                                        &
            residual = 0.0_wp
    END SUBROUTINE cancel_resting_roundoff

    !> Estimate the hydrostatic arithmetic scale for one unmodified face trace.
    !> The cached coefficient comes from the selected-depth CFL trace and uses
    !> identical temperature and mass fractions. Only the depth can differ.
    !> If it changes the wet/dry branch, retain the original evaluation.
    !> @param[in] qp_face Final primitive face state.
    !> @param[in] eta Reconstructed free-surface elevation.
    !> @param[in] gravity_factor Terrain large-slope metric.
    !> @param[in] cached_gamma Hydrostatic coefficient from the CFL face trace.
    !> @param[in] selected_h Depth at which cached_gamma was evaluated.
    !> @param[in] clamp_buoyant_pressure Apply the upper-layer nonnegative-pressure condition.
    !> @return Absolute pressure scale used only for stationary-roundoff cancellation.
    !> @brief Estimate hydrostatic pressure scale for roundoff cancellation.
    !> @details Estimate abs(G*Gamma)*h*max(h,abs(eta)) using the unmodified path depth.
    !> Reuse cached Gamma only on compatible wet branches; otherwise evaluate
    !> the material coefficient. Apply the configured buoyancy clamp. The scale
    !> is used only to bound stationary cancellation roundoff.
    FUNCTION hydrostatic_arithmetic_scale(qp_face,eta,gravity_factor,cached_gamma,selected_h,                          &
        clamp_buoyant_pressure) RESULT(scale)
    USE equation_terms_2d, ONLY : eval_hydrostatic_coefficient

        !> Final primitive face state.
        REAL(wp), INTENT(IN) :: qp_face(:)

        !> Reconstructed free-surface elevation.
        REAL(wp), INTENT(IN) :: eta

        !> Terrain large-slope metric.
        REAL(wp), INTENT(IN) :: gravity_factor

        !> Hydrostatic coefficient from the CFL face trace.
        REAL(wp), INTENT(IN) :: cached_gamma

        !> Depth at which cached_gamma was evaluated.
        REAL(wp), INTENT(IN) :: selected_h

        !> Apply the upper-layer nonnegative-pressure condition.
        LOGICAL, INTENT(IN) :: clamp_buoyant_pressure

        !> Hydrostatic arithmetic scale used to bound cancellation roundoff.
        REAL(wp) :: scale

        !> Hydrostatic pressure coefficient of the selected face trace.
        REAL(wp) :: gamma

        !> Reduced gravity of the face primitive state [m/s2].
        REAL(wp) :: g_prime

        !> Selected mobile thickness [m].
        REAL(wp) :: h

        h = MAX(0.0_wp,qp_face(1))
        scale = 0.0_wp
        IF (h .EQ. 0.0_wp) RETURN
        IF (h<=EPSILON(1.0_wp)) THEN
            gamma=0.0_wp
        ELSEIF (selected_h>EPSILON(1.0_wp)) THEN
            gamma=cached_gamma
        ELSE
            CALL eval_hydrostatic_coefficient(qp_face,g_prime,gamma)
        END IF
        IF (clamp_buoyant_pressure) gamma=MAX(gamma,0.0_wp)
        scale = ABS(gravity_factor*gamma)*h*MAX(h,ABS(eta))
    END FUNCTION hydrostatic_arithmetic_scale

    !******************************************************************************
    !> \brief Build both oriented KT values at every active face.
    !> @details Traverse the compact x- and y-normal face lists, passing the selected
    !> transport endpoints to the common interface kernel. The directional sweeps
    !> write disjoint arrays. Enforce the existing one-way external boundary
    !> policy on incoming transport, retaining normal momentum and exempting
    !> prescribed source boundaries.
    !>
    !> The conservative endpoint flux is purely inertial.  Hydrostatic pressure
    !> and bed geometry enter only through the path contribution used to form the
    !> two oriented values at each face.
    !>
    !> \param[in,out] this Persistent face-speed, oriented-flux and cell-path workspace.
    !> \param[in] recon Reconstructed cell-owned and face-oriented physical/conservative traces.
    !> \param[in] qp_center Cell-centered physical state used for face fluxes.
    !> \param[in] use_dry_donor Enable the dry-donor face treatment.
    !> \param[in] t Current simulation or stage time [s].
    !> \param[in] solve_interfaces_x Number of active x-normal faces.
    !> \param[in] j_stag_x X-face indices paired with k_stag_x.
    !> \param[in] k_stag_x Y-cell indices of active x-normal faces.
    !> \param[in] solve_interfaces_y Number of active y-normal faces.
    !> \param[in] j_stag_y X-cell indices of active y-normal faces.
    !> \param[in] k_stag_y Y-face indices paired with j_stag_y.
    !******************************************************************************

    !> @param[in] lower_recon Lower-layer reconstruction.
    SUBROUTINE eval_flux_PCCU( this, recon, qp_center, use_dry_donor, t, solve_interfaces_x, j_stag_x,                 &
            k_stag_x, solve_interfaces_y, j_stag_y, k_stag_y, lower_recon )

    USE nonconservative_2d, ONLY : PATH_DIR_X, PATH_DIR_Y

    IMPLICIT NONE

        !> Persistent face-speed, oriented-flux and cell-path workspace.
        CLASS(hyperbolic_workspace_type), INTENT(INOUT) :: this

        !> Reconstructed cell-owned and face-oriented physical/conservative traces.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: recon

        !> Cell-centered physical state used for face fluxes.
        REAL(wp), INTENT(IN) :: qp_center(n_vars,comp_cells_x,comp_cells_y)

        !> Enable the dry-donor face treatment.
        LOGICAL, INTENT(IN) :: use_dry_donor

        !> Current simulation or stage time [s].
        REAL(wp), INTENT(IN) :: t

        !> Number of active x-normal faces.
        INTEGER, INTENT(IN) :: solve_interfaces_x

        !> Number of active y-normal faces.
        INTEGER, INTENT(IN) :: solve_interfaces_y

        !> X-face indices paired with k_stag_x.
        INTEGER, INTENT(IN) :: j_stag_x(:)

        !> Y-cell indices of active x-normal faces.
        INTEGER, INTENT(IN) :: k_stag_x(:)

        !> X-cell indices of active y-normal faces.
        INTEGER, INTENT(IN) :: j_stag_y(:)

        !> Y-face indices paired with j_stag_y.
        INTEGER, INTENT(IN) :: k_stag_y(:)

        !> Lower-layer reconstruction.
        CLASS(reconstruction_workspace_type), INTENT(IN), OPTIONAL :: lower_recon

        !> Nonpositive one-sided characteristic bound at the face [m/s].
        REAL(wp) :: a_minus

        !> Nonnegative one-sided characteristic bound at the face [m/s].
        REAL(wp) :: a_plus

        !> Source-side inward mass flux.
        REAL(wp) :: source_inflow

        !> Inward mass flux on the other side.
        REAL(wp) :: other_inflow

        !> Net inward mass flux used by the face diagnostic.
        REAL(wp) :: face_inflow

        !> Whether the negative-side donor trace is classified as dry.
        LOGICAL :: dry_donor_left

        !> Whether the positive-side donor trace is classified as dry.
        LOGICAL :: dry_donor_right

        !> Whether optional front-trace diagnostics are enabled.
        LOGICAL :: front_trace_enabled

        !> Whether the current face is selected for front diagnostics.
        LOGICAL :: trace_front_face

        !> Whether optional packing-trace diagnostics are enabled.
        LOGICAL :: packing_trace_enabled

        !> Final inertial mass and momentum fluxes before adding pressure paths.
        REAL(wp) :: inertial(3)

        !> Pair production [W/m], positive and negative sums [W] and peak [W/m].
        REAL(wp) :: production, positive, negative, peak

        !> Number of internal faces with strictly positive kinetic production.
        INTEGER :: producing

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Status of the diagnostic environment-variable lookup.
        INTEGER :: diagnostic_status

        !> Text read from the diagnostic environment flag.
        CHARACTER(LEN=1) :: diagnostic_flag

        positive=0.0_wp
        negative=0.0_wp
        peak=0.0_wp
        producing=0
        diagnostic_flag=''
        CALL GET_ENVIRONMENT_VARIABLE('IMEX_FRONT_MASS_DIAGNOSTICS',diagnostic_flag,STATUS=diagnostic_status)
        front_trace_enabled=diagnostic_status==0 .AND. diagnostic_flag=='1'
        packing_trace_enabled=packing_diagnostics_requested()

        ! X- and Y-face kernels write disjoint oriented arrays. Keep one
        ! OpenMP team and let workers begin Y faces as soon as X work ends.
        !$OMP PARALLEL IF(comp_cells_x>1 .OR. comp_cells_y>1) &
        !$OMP& PRIVATE(l,j,k,a_minus,a_plus,dry_donor_left,dry_donor_right,trace_front_face,inertial,production) &
        !$OMP& REDUCTION(+:positive,negative,producing) REDUCTION(MAX:peak)
        IF ( comp_cells_x .GT. 1 ) THEN

            !$OMP DO
            DO l = 1, solve_interfaces_x

                j = j_stag_x(l)
                k = k_stag_x(l)

                a_minus = this%a_interface_xNeg(j,k)
                a_plus = this%a_interface_xPos(j,k)
                dry_donor_left = recon%qp_adv_interfaceL(1,j,k) .LE. dry_thickness_tolerance
                dry_donor_right = recon%qp_adv_interfaceR(1,j,k) .LE. dry_thickness_tolerance
                IF ( j .GT. 1 ) dry_donor_left =                                                                       &
                    qp_center(1,j-1,k) .LE. dry_thickness_tolerance
                IF ( j .LE. comp_cells_x ) dry_donor_right =                                                           &
                    qp_center(1,j,k) .LE. dry_thickness_tolerance
                trace_front_face=.FALSE.
                IF (front_trace_enabled .AND. recon%layer==1) THEN
                    IF (j>1 .AND. j<=comp_cells_x) THEN
                        trace_front_face=qp_center(1,j-1,k)>dry_thickness_tolerance .AND. &
                            qp_center(1,j,k)<=dry_thickness_tolerance
                    END IF
                END IF
                IF (trace_front_face) THEN
                    WRITE(*,'(A,2(I0,1X),A,ES24.16)') &
                        'FRONT_KERNEL enter face(j,k)=',j,k,' t=',t
                END IF
                IF (PRESENT(lower_recon)) THEN
                    CALL eval_pccu_interface( recon%eta_interfaceL(j,k), recon%eta_interfaceR(j,k), B_face_x(j,k),         &
                        recon%h_selected_interfaceL(j,k),                                                              &
                        recon%h_selected_interfaceR(j,k),                                                              &
                    recon%qp_adv_interfaceL(:,j,k),                                                                    &
                    recon%qp_adv_interfaceR(:,j,k), grav_coeff_stag_x(j,k),                                            &
                    a_minus, a_plus, this%gamma_interface_xL(j,k),this%gamma_interface_xR(j,k),                      &
                    PATH_DIR_X, 2, j, k, use_dry_donor,                                               &
                    dry_donor_left,dry_donor_right,t,                                                                  &
                    this%G_interface_xL(:,j,k), this%G_interface_xR(:,j,k), l, recon%layer,                            &
                    bed_face_left=lower_recon%eta_interfaceL(j,k), &
                    bed_face_right=lower_recon%eta_interfaceR(j,k),diagnose_front=trace_front_face,                    &
                    profile=layer_profiles(recon%layer)%table,                                                         &
                    cache=this%mapped_x,diagnose_packing=packing_trace_enabled )
                ELSE
                    CALL eval_pccu_interface( recon%eta_interfaceL(j,k), recon%eta_interfaceR(j,k), B_face_x(j,k),         &
                        recon%h_selected_interfaceL(j,k),                                                              &
                        recon%h_selected_interfaceR(j,k),                                                              &
                    recon%qp_adv_interfaceL(:,j,k),                                                                    &
                    recon%qp_adv_interfaceR(:,j,k), grav_coeff_stag_x(j,k),                                            &
                    a_minus, a_plus, this%gamma_interface_xL(j,k),this%gamma_interface_xR(j,k),                      &
                    PATH_DIR_X, 2, j, k, use_dry_donor,                                               &
                    dry_donor_left,dry_donor_right,t,                                                                  &
                    this%G_interface_xL(:,j,k), this%G_interface_xR(:,j,k), l, recon%layer,                            &
                    diagnose_front=trace_front_face,profile=layer_profiles(recon%layer)%table,                         &
                    cache=this%mapped_x,diagnose_packing=packing_trace_enabled,inertial=inertial )
                END IF
                IF (face_curvature .AND. j>1 .AND. j<=comp_cells_x) THEN
                    CALL project_face_momentum(qp_center,j-1,k,j,k,inertial, &
                        this%G_interface_xL(2:3,j,k),this%G_interface_xR(2:3,j,k),production)
                    positive=positive+MAX(0.0_wp,production)/one_by_dy
                    negative=negative+MIN(0.0_wp,production)/one_by_dy
                    peak=MAX(peak,production)
                    IF (production>0.0_wp) producing=producing+1
                END IF
                IF (trace_front_face) THEN
                    WRITE(*,'(A,2(ES24.16,1X))') 'FRONT_KERNEL exit left,right=', &
                        this%G_interface_xL(1,j,k),this%G_interface_xR(1,j,k)
                END IF

                ! Apply the boundary's one-way condition to the final numerical flux.
                ! V2 limited the reconstructed normal momentum to outward-only values
                ! (west/south <= 0; east/north >= 0). HP reconstruction follows the
                ! primitive boundary trace and can otherwise reintroduce inflow, so
                ! remove incoming mass-carried transport here. Keep normal momentum
                ! flux, which contains the wall pressure contribution. Source cells
                ! are exempt, as in the legacy reconstruction.
                IF ( ( j .EQ. 1 ) .AND. ( .NOT.is_source_boundary_cell(MIN(j,SIZE(source_cell,1)),                     &
                    MIN(k,SIZE(source_cell,2)),recon%layer) ) .AND.                                                    &
                    ( bcW(2,recon%layer)%flag .NE. 0 ) .AND.                                                           &
                    ( this%G_interface_xL(1,j,k) .GT. 0.0_wp ) ) THEN
                    this%G_interface_xL(1,j,k) = 0.0_wp
                    this%G_interface_xR(1,j,k) = 0.0_wp
                    this%G_interface_xL(3:n_eqns,j,k) = 0.0_wp
                    this%G_interface_xR(3:n_eqns,j,k) = 0.0_wp
                ELSEIF ( ( j .EQ. 1 ) .AND. ( .NOT.is_source_boundary_cell(MIN(j,SIZE(source_cell,1)),                 &
                    MIN(k,SIZE(source_cell,2)),recon%layer) ) .AND.                                                    &
                    ( bcW(2,recon%layer)%flag .EQ. 0 ) .AND.                                                           &
                    ( bcW(2,recon%layer)%value .EQ. 0.0_wp ) ) THEN
                    this%G_interface_xL(1,j,k) = 0.0_wp
                    this%G_interface_xR(1,j,k) = 0.0_wp
                    this%G_interface_xL(3:n_eqns,j,k) = 0.0_wp
                    this%G_interface_xR(3:n_eqns,j,k) = 0.0_wp
                ELSEIF ( ( j .EQ. comp_interfaces_x ) .AND.                                                            &
                    ( .NOT.is_source_boundary_cell(MAX(1,MIN(j-1,SIZE(source_cell,1))),                                &
                    MIN(k,SIZE(source_cell,2)),recon%layer) ) .AND.                                                    &
                    ( bcE(2,recon%layer)%flag .NE. 0 ) .AND.                                                           &
                    ( this%G_interface_xL(1,j,k) .LT. 0.0_wp ) ) THEN
                    this%G_interface_xL(1,j,k) = 0.0_wp
                    this%G_interface_xR(1,j,k) = 0.0_wp
                    this%G_interface_xL(3:n_eqns,j,k) = 0.0_wp
                    this%G_interface_xR(3:n_eqns,j,k) = 0.0_wp
                ELSEIF ( ( j .EQ. comp_interfaces_x ) .AND.                                                            &
                    ( .NOT.is_source_boundary_cell(MAX(1,MIN(j-1,SIZE(source_cell,1))),                                &
                    MIN(k,SIZE(source_cell,2)),recon%layer) ) .AND.                                                    &
                    ( bcE(2,recon%layer)%flag .EQ. 0 ) .AND.                                                           &
                    ( bcE(2,recon%layer)%value .EQ. 0.0_wp ) ) THEN
                    this%G_interface_xL(1,j,k) = 0.0_wp
                    this%G_interface_xR(1,j,k) = 0.0_wp
                    this%G_interface_xL(3:n_eqns,j,k) = 0.0_wp
                    this%G_interface_xR(3:n_eqns,j,k) = 0.0_wp

                END IF

            END DO
            !$OMP END DO NOWAIT

        END IF

        IF ( comp_cells_y .GT. 1 ) THEN

            !$OMP DO
            DO l = 1, solve_interfaces_y

                j = j_stag_y(l)
                k = k_stag_y(l)

                a_minus = this%a_interface_yNeg(j,k)
                a_plus = this%a_interface_yPos(j,k)
                dry_donor_left = recon%qp_adv_interfaceB(1,j,k) .LE. dry_thickness_tolerance
                dry_donor_right = recon%qp_adv_interfaceT(1,j,k) .LE. dry_thickness_tolerance
                IF ( k .GT. 1 ) dry_donor_left =                                                                       &
                    qp_center(1,j,k-1) .LE. dry_thickness_tolerance
                IF ( k .LE. comp_cells_y ) dry_donor_right =                                                           &
                    qp_center(1,j,k) .LE. dry_thickness_tolerance
                IF (PRESENT(lower_recon)) THEN
                    CALL eval_pccu_interface( recon%eta_interfaceB(j,k), recon%eta_interfaceT(j,k), B_face_y(j,k),         &
                        recon%h_selected_interfaceB(j,k),                                                              &
                        recon%h_selected_interfaceT(j,k),                                                              &
                    recon%qp_adv_interfaceB(:,j,k),                                                                    &
                    recon%qp_adv_interfaceT(:,j,k), grav_coeff_stag_y(j,k),                                            &
                    a_minus, a_plus, this%gamma_interface_yB(j,k),this%gamma_interface_yT(j,k),                      &
                    PATH_DIR_Y, 3, j, k, use_dry_donor,                                               &
                    dry_donor_left,dry_donor_right,t,                                                                  &
                    this%G_interface_yB(:,j,k), this%G_interface_yT(:,j,k), l, recon%layer,                            &
                    bed_face_left=lower_recon%eta_interfaceB(j,k), &
                    bed_face_right=lower_recon%eta_interfaceT(j,k),profile=layer_profiles(recon%layer)%table,          &
                    cache=this%mapped_y,diagnose_packing=packing_trace_enabled )
                ELSE
                    CALL eval_pccu_interface( recon%eta_interfaceB(j,k), recon%eta_interfaceT(j,k), B_face_y(j,k),         &
                        recon%h_selected_interfaceB(j,k),                                                              &
                        recon%h_selected_interfaceT(j,k),                                                              &
                    recon%qp_adv_interfaceB(:,j,k),                                                                    &
                    recon%qp_adv_interfaceT(:,j,k), grav_coeff_stag_y(j,k),                                            &
                    a_minus, a_plus, this%gamma_interface_yB(j,k),this%gamma_interface_yT(j,k),                      &
                    PATH_DIR_Y, 3, j, k, use_dry_donor,                                               &
                    dry_donor_left,dry_donor_right,t,                                                                  &
                    this%G_interface_yB(:,j,k), this%G_interface_yT(:,j,k), l, recon%layer,                            &
                    profile=layer_profiles(recon%layer)%table,                                                         &
                    cache=this%mapped_y,diagnose_packing=packing_trace_enabled,inertial=inertial )
                END IF
                IF (face_curvature .AND. k>1 .AND. k<=comp_cells_y) THEN
                    CALL project_face_momentum(qp_center,j,k-1,j,k,inertial, &
                        this%G_interface_yB(2:3,j,k),this%G_interface_yT(2:3,j,k),production)
                    positive=positive+MAX(0.0_wp,production)/one_by_dx
                    negative=negative+MIN(0.0_wp,production)/one_by_dx
                    peak=MAX(peak,production)
                    IF (production>0.0_wp) producing=producing+1
                END IF

                IF ( ( k .EQ. 1 ) .AND. ( .NOT.is_source_boundary_cell(MIN(j,SIZE(source_cell,1)),                     &
                    MIN(k,SIZE(source_cell,2)),recon%layer) ) .AND.                                                    &
                    ( bcS(3,recon%layer)%flag .NE. 0 ) .AND.                                                           &
                    ( this%G_interface_yB(1,j,k) .GT. 0.0_wp ) ) THEN
                    this%G_interface_yB(1:2,j,k) = 0.0_wp
                    this%G_interface_yT(1:2,j,k) = 0.0_wp
                    this%G_interface_yB(4:n_eqns,j,k) = 0.0_wp
                    this%G_interface_yT(4:n_eqns,j,k) = 0.0_wp
                ELSEIF ( ( k .EQ. 1 ) .AND. ( .NOT.is_source_boundary_cell(MIN(j,SIZE(source_cell,1)),                 &
                    MIN(k,SIZE(source_cell,2)),recon%layer) ) .AND.                                                    &
                    ( bcS(3,recon%layer)%flag .EQ. 0 ) .AND.                                                           &
                    ( bcS(3,recon%layer)%value .EQ. 0.0_wp ) ) THEN
                    this%G_interface_yB(1:2,j,k) = 0.0_wp
                    this%G_interface_yT(1:2,j,k) = 0.0_wp
                    this%G_interface_yB(4:n_eqns,j,k) = 0.0_wp
                    this%G_interface_yT(4:n_eqns,j,k) = 0.0_wp
                ELSEIF ( ( k .EQ. comp_interfaces_y ) .AND.                                                            &
                    ( .NOT.is_source_boundary_cell(MIN(j,SIZE(source_cell,1)),                                         &
                    MAX(1,MIN(k-1,SIZE(source_cell,2))),recon%layer) ) .AND.                                           &
                    ( bcN(3,recon%layer)%flag .NE. 0 ) .AND.                                                           &
                    ( this%G_interface_yB(1,j,k) .LT. 0.0_wp ) ) THEN
                    this%G_interface_yB(1:2,j,k) = 0.0_wp
                    this%G_interface_yT(1:2,j,k) = 0.0_wp
                    this%G_interface_yB(4:n_eqns,j,k) = 0.0_wp
                    this%G_interface_yT(4:n_eqns,j,k) = 0.0_wp
                ELSEIF ( ( k .EQ. comp_interfaces_y ) .AND.                                                            &
                    ( .NOT.is_source_boundary_cell(MIN(j,SIZE(source_cell,1)),                                         &
                    MAX(1,MIN(k-1,SIZE(source_cell,2))),recon%layer) ) .AND.                                           &
                    ( bcN(3,recon%layer)%flag .EQ. 0 ) .AND.                                                           &
                    ( bcN(3,recon%layer)%value .EQ. 0.0_wp ) ) THEN
                    this%G_interface_yB(1:2,j,k) = 0.0_wp
                    this%G_interface_yT(1:2,j,k) = 0.0_wp
                    this%G_interface_yB(4:n_eqns,j,k) = 0.0_wp
                    this%G_interface_yT(4:n_eqns,j,k) = 0.0_wp

                END IF

            END DO
            !$OMP END DO

        END IF
        !$OMP END PARALLEL

        IF (face_power_log) WRITE(*,'(A,4(ES24.16E3,1X),I0)') 'CURV_POWER ',t,positive,negative,peak,producing

        ! Optional stage-level boundary budget for source-mass CI diagnostics.
        ! The oriented mass contributions are measured on the interior side of
        ! each domain boundary, after the one-way boundary treatment.
        IF (lateral_source_flag .AND. recon%layer==source_layer .AND. t .GE. 0.0999_wp .AND. t .LE. 0.1001_wp) THEN
            CALL GET_ENVIRONMENT_VARIABLE('IMEX_SOURCE_BOUNDARY_BUDGET', diagnostic_flag, STATUS=diagnostic_status)

            IF (diagnostic_status .EQ. 0 .AND. diagnostic_flag .EQ. '1') THEN
                source_inflow = 0.0_wp
                other_inflow = 0.0_wp

                DO l = 1, solve_interfaces_x
                    j = j_stag_x(l)
                    k = k_stag_x(l)

                    IF (j .EQ. 1) THEN
                        face_inflow = this%G_interface_xR(1,j,k) / one_by_dy

                        IF (source_cell(1,k) .EQ. 2) THEN
                            source_inflow = source_inflow + face_inflow
                        ELSE
                            other_inflow = other_inflow + face_inflow

                        END IF
                    ELSEIF (j .EQ. comp_interfaces_x) THEN
                        face_inflow = -this%G_interface_xL(1,j,k) / one_by_dy

                        IF (source_cell(comp_cells_x,k) .EQ. 2) THEN
                            source_inflow = source_inflow + face_inflow
                        ELSE
                            other_inflow = other_inflow + face_inflow

                        END IF

                    END IF

                END DO

                DO l = 1, solve_interfaces_y
                    j = j_stag_y(l)
                    k = k_stag_y(l)

                    IF (k .EQ. 1) THEN
                        face_inflow = this%G_interface_yT(1,j,k) / one_by_dx

                        IF (source_cell(j,1) .EQ. 2) THEN
                            source_inflow = source_inflow + face_inflow
                        ELSE
                            other_inflow = other_inflow + face_inflow

                        END IF
                    ELSEIF (k .EQ. comp_interfaces_y) THEN
                        face_inflow = -this%G_interface_yB(1,j,k) / one_by_dx

                        IF (source_cell(j,comp_cells_y) .EQ. 2) THEN
                            source_inflow = source_inflow + face_inflow
                        ELSE
                            other_inflow = other_inflow + face_inflow

                        END IF

                    END IF

                END DO

                WRITE (*, '(A,ES23.15,A,ES23.15,A,ES23.15)')                                                           &
                    'SOURCE_BOUNDARY_BUDGET t=', t,                                                                    &
                    ' source_kg_s=', source_inflow,                                                                    &
                    ' other_kg_s=', other_inflow

            END IF

        END IF

    END SUBROUTINE eval_flux_PCCU

    !> @brief Project transferred tangent momentum onto the receiving terrain.
    !> @details Shared internal face oriented from left to right. The residual subtracts
    !> the right-cell flux and adds the left-cell flux before the time update.
    !> @param[in] qp Cell-centred primitive states.
    !> @param[in] jl Left column.
    !> @param[in] kl Left row.
    !> @param[in] jr Right column.
    !> @param[in] kr Right row.
    !> @param[in] flux Inertial mass and horizontal momentum flux.
    !> @param[in,out] left Oriented left momentum flux.
    !> @param[in,out] right Oriented right momentum flux.
    !> @param[out] power Kinetic production per unit face length [W/m].
    SUBROUTINE project_face_momentum(qp,jl,kl,jr,kr,flux,left,right,power)
        !> Primitive field at the spatial stage.
        REAL(wp), INTENT(IN) :: qp(:,:,:)
        !> Left column.
        INTEGER, INTENT(IN) :: jl
        !> Left row.
        INTEGER, INTENT(IN) :: kl
        !> Right column.
        INTEGER, INTENT(IN) :: jr
        !> Right row.
        INTEGER, INTENT(IN) :: kr
        !> Pressure-free mass and momentum fluxes.
        REAL(wp), INTENT(IN) :: flux(3)
        !> Left momentum flux including pressure.
        REAL(wp), INTENT(INOUT) :: left(2)
        !> Right momentum flux including pressure.
        REAL(wp), INTENT(INOUT) :: right(2)
        !> Kinetic production excluding the pressure work [W/m].
        REAL(wp), INTENT(OUT) :: power
        !> Terrain slopes, horizontal speeds and geometric momentum increments.
        REAL(wp) :: b(2),c(2),u(2),v(2),sl(2),sr(2)
        !> Signed mass flux, upwind dissipation and vertical speeds.
        REAL(wp) :: f,d,wu,wv
        !> Wetness of the two cell centres.
        LOGICAL :: wet_l,wet_r

        b=[B_prime_x_geom(jl,kl),B_prime_y_geom(jl,kl)]
        c=[B_prime_x_geom(jr,kr),B_prime_y_geom(jr,kr)]
        wet_l=qp(idx_h,jl,kl)>dry_thickness_tolerance
        wet_r=qp(idx_h,jr,kr)>dry_thickness_tolerance
        u=0.0_wp
        v=0.0_wp
        IF (wet_l) u=qp(idx_u:idx_v,jl,kl)
        IF (wet_r) v=qp(idx_u:idx_v,jr,kr)
        f=flux(1)
        d=MERGE(0.0_wp,0.5_wp*ABS(f),wet_l.AND.wet_r)
        sl=-grav_coeff(jl,kl)*b*((0.5_wp*f-d)*DOT_PRODUCT(c-b,v))
        sr=-grav_coeff(jr,kr)*c*((0.5_wp*f+d)*DOT_PRODUCT(c-b,u))
        left=left-sl
        right=right+sr
        wu=DOT_PRODUCT(b,u)
        wv=DOT_PRODUCT(c,v)
        power=DOT_PRODUCT((v+wv*c)-(u+wu*b),flux(2:3)-(0.5_wp*f+d)*u-(0.5_wp*f-d)*v) &
            -d*(SUM((v-u)**2)+(wv-wu)**2)
    END SUBROUTINE project_face_momentum

    !> \brief Evaluate both oriented PCCU values for one interface.
    !> @details Use the same selected depths for inertial fluxes and conservative jumps.
    !> Reuse prepared profile maps or encode uniform endpoints on demand. Form
    !> the factored PCCU flux with corrected normal velocities and the uncorrected
    !> conservative jump. Guard against outflow from dry donors, roundoff diffusion
    !> at stationary equilibria and receding radial-wall diffusion. Construct
    !> the pressure path separately, extend Gamma across wet/dry endpoints and
    !> split the path with the signed wave bounds. Retain donor-side pressure policy.
    !>
    !> The operation order is shared by x and y faces; the caller supplies their
    !> orientation, normal momentum slot, endpoint traces and output arrays.
    !> \param[in] eta_left Free-surface elevation at the negative-side endpoint.
    !> \param[in] eta_right Free-surface elevation at the positive-side endpoint.
    !> \param[in] bed_face Unique bed elevation shared by both states at this face.
    !> \param[in] qp_adv_left Physical face state, including advective velocities.
    !> \param[in] qp_adv_right Physical face state, including advective velocities.
    !> \param[in] grav_coeff Large-slope gravity factor at the interface.
    !> \param[in] a_minus Negative face speed bound.
    !> \param[in] a_plus Positive face speed bound.
    !> \param[in] direction Cartesian face orientation.
    !> \param[in] normal_momentum_index Normal momentum slot in physical state.
    !> \param[in] face_i X interface index.
    !> \param[in] face_j Y interface index.
    !> \param[in] use_dry_donor Enable the dry-donor face treatment.
    !> \param[in] dry_donor_left Whether the negative side uses a dry-donor trace.
    !> \param[in] dry_donor_right Whether the positive side uses a dry-donor trace.
    !> \param[in] t Current simulation or stage time [s].
    !> \param[out] value_left PCCU contribution assigned to the negative-side cell.
    !> @param[in] diagnose_front Enable opt-in diagnostic for a wet-to-dry x-face.
    !> \param[out] value_right PCCU contribution assigned to the positive-side cell.
    !> @param[in] h_selected_left Selected left-trace depth [m].
    !> @param[in] h_selected_right Selected right-trace depth [m].
    !> @param[in] gamma_left_cached Hydrostatic coefficient cached from the left CFL trace.
    !> @param[in] gamma_right_cached Hydrostatic coefficient cached from the right CFL trace.
    !> @param[in] bed_face_left Optional left-oriented face bed elevation [m].
    !> @param[in] bed_face_right Optional right-oriented face bed elevation [m].
    !> @param[in] profile Optional validated table of the reconstructed layer.
    !> @param[in] slot Active-list face index.
    !> @param[in] layer Layer whose boundary and hydrostatic path are evaluated.
    !> @param[in] cache Optional face map prepared by the speed pass.
    !> @param[in] diagnose_packing Observe actual selected traces before flux evaluation.
    !> @param[out] inertial Inertial flux before the pressure path.
    SUBROUTINE eval_pccu_interface(eta_left,eta_right,bed_face, h_selected_left,h_selected_right,                      &
            qp_adv_left,qp_adv_right,                                                                                  &
            grav_coeff,a_minus,a_plus,gamma_left_cached,gamma_right_cached,                                          &
            direction,normal_momentum_index,face_i,                                                                    &
            face_j,use_dry_donor,dry_donor_left,dry_donor_right,t,                                                     &
            value_left,value_right,slot,layer,bed_face_left,bed_face_right,diagnose_front,profile,cache,               &
            diagnose_packing,inertial)

    USE equation_terms_2d, ONLY : eval_inertial_flux
    USE state_conversions, ONLY : primitive_to_conservative
    USE diagnostics_2d, ONLY : fatal_error
    USE pccu_2d, ONLY : eval_hydrostatic_path
    USE pccu_2d, ONLY : eval_oriented_pccu_pair
    USE pccu_2d, ONLY : eval_pccu_advective_flux
    USE nonconservative_2d, ONLY : PATH_DIR_X

    IMPLICIT NONE

        !> Free-surface elevation at the negative-side endpoint.
        REAL(wp), INTENT(IN) :: eta_left

        !> Free-surface elevation at the positive-side endpoint.
        REAL(wp), INTENT(IN) :: eta_right

        !> Unique bed elevation shared by both states at this face.
        REAL(wp), INTENT(IN) :: bed_face

        !> Optional left-oriented face bed elevation [m].
        REAL(wp), INTENT(IN), OPTIONAL :: bed_face_left

        !> Optional right-oriented face bed elevation [m].
        REAL(wp), INTENT(IN), OPTIONAL :: bed_face_right

        !> Selected left-trace depth [m].
        REAL(wp), INTENT(IN) :: h_selected_left

        !> Selected right-trace depth [m].
        REAL(wp), INTENT(IN) :: h_selected_right

        !> Physical face state, including advective velocities.
        REAL(wp), INTENT(IN) :: qp_adv_left(n_vars)

        !> Physical face state, including advective velocities.
        REAL(wp), INTENT(IN) :: qp_adv_right(n_vars)

        !> Large-slope gravity factor at the interface.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Negative face speed bound.
        REAL(wp), INTENT(IN) :: a_minus

        !> Positive face speed bound.
        REAL(wp), INTENT(IN) :: a_plus

        !> Hydrostatic coefficient cached from the left CFL trace.
        REAL(wp), INTENT(IN) :: gamma_left_cached

        !> Hydrostatic coefficient cached from the right CFL trace.
        REAL(wp), INTENT(IN) :: gamma_right_cached

        !> Cartesian face orientation.
        INTEGER, INTENT(IN) :: direction

        !> Normal momentum slot in physical state.
        INTEGER, INTENT(IN) :: normal_momentum_index

        !> X interface index.
        INTEGER, INTENT(IN) :: face_i

        !> Y interface index.
        INTEGER, INTENT(IN) :: face_j

        !> Enable the dry-donor face treatment.
        LOGICAL, INTENT(IN) :: use_dry_donor

        !> Whether the negative side uses a dry-donor trace.
        LOGICAL, INTENT(IN) :: dry_donor_left

        !> Whether the positive side uses a dry-donor trace.
        LOGICAL, INTENT(IN) :: dry_donor_right

        !> Enable opt-in diagnostic for a wet-to-dry x-face.
        LOGICAL, INTENT(IN), OPTIONAL :: diagnose_front

        !> Observe actual selected traces before flux evaluation.
        LOGICAL, INTENT(IN), OPTIONAL :: diagnose_packing

        !> Optional mass and momentum flux for geometric projection.
        REAL(wp), INTENT(OUT), OPTIONAL :: inertial(3)

        !> Optional validated table of the reconstructed layer.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Active-list face index.
        INTEGER, INTENT(IN) :: slot

        !> Layer whose boundary and hydrostatic path are evaluated.
        INTEGER, INTENT(IN) :: layer

        !> Optional face map prepared by the speed pass.
        REAL(wp), INTENT(IN), OPTIONAL, CONTIGUOUS :: cache(:,:,:,:)

        !> Current simulation or stage time [s].
        REAL(wp), INTENT(IN) :: t

        !> PCCU contribution assigned to the negative-side cell.
        REAL(wp), INTENT(OUT) :: value_left(n_eqns)

        !> PCCU contribution assigned to the positive-side cell.
        REAL(wp), INTENT(OUT) :: value_right(n_eqns)

        !> Conservative advective state of the selected negative-side face trace.
        REAL(wp) :: q_adv_left_use(n_vars)

        !> Conservative advective state of the selected positive-side face trace.
        REAL(wp) :: q_adv_right_use(n_vars)

        !> Dimensionless advective profile corrections in equation order on the negative side.
        REAL(wp) :: c_left(n_vars)

        !> Dimensionless advective profile corrections in equation order on the positive side.
        REAL(wp) :: c_right(n_vars)

        !> Primitive advective trace used on the negative side.
        REAL(wp) :: qp_adv_left_use(n_vars)

        !> Primitive advective trace used on the positive side.
        REAL(wp) :: qp_adv_right_use(n_vars)

        !> Physical inertial flux of the negative-side trace, in equation order.
        REAL(wp) :: flux_left(n_eqns)

        !> Physical inertial flux of the positive-side trace, in equation order.
        REAL(wp) :: flux_right(n_eqns)

        !> Integrated nonconservative path contribution in equation order.
        REAL(wp) :: path_contribution(n_eqns)

        !> Numerical conservative face flux before orientation of path terms.
        REAL(wp) :: interface_flux(n_eqns)

        !> Primitive negative-side trace used for the hydrostatic path.
        REAL(wp) :: qp_path_left(n_vars)

        !> Primitive positive-side trace used for the hydrostatic path.
        REAL(wp) :: qp_path_right(n_vars)

        !> Hydrostatic pressure coefficient of the negative-side trace.
        REAL(wp) :: gamma_left

        !> Hydrostatic pressure coefficient of the positive-side trace.
        REAL(wp) :: gamma_right

        !> Scale of the reconstructed free-surface elevations [m].
        REAL(wp) :: eta_scale

        !> Roundoff bound for comparing reconstructed free-surface elevations [m].
        REAL(wp) :: eta_roundoff

        !> Depth-integrated hydrostatic pressure on the negative side [N/m].
        REAL(wp) :: pressure_left

        !> Depth-integrated hydrostatic pressure on the positive side [N/m].
        REAL(wp) :: pressure_right

        !> Roundoff bound for the depth-integrated pressure comparison [N/m].
        REAL(wp) :: pressure_roundoff

        !> Signed negative-side normal velocity [m/s].
        REAL(wp) :: u_normal_left

        !> Signed positive-side normal velocity [m/s].
        REAL(wp) :: u_normal_right

        !> Negative-side free-surface elevation used for the path [m].
        REAL(wp) :: eta_path_left

        !> Positive-side free-surface elevation used for the path [m].
        REAL(wp) :: eta_path_right

        !> Negative-side depth reconstructed from the free surface [m].
        REAL(wp) :: h_eta_left

        !> Positive-side depth reconstructed from the free surface [m].
        REAL(wp) :: h_eta_right

        !> Whether the negative-side trace belongs to the prescribed source.
        LOGICAL :: source_trace_left

        !> Whether the positive-side trace belongs to the prescribed source.
        LOGICAL :: source_trace_right

        !> Whether conversion of the selected face state succeeded.
        LOGICAL :: face_conversion_ok

        !> Whether diagnostic output is requested for this front face.
        LOGICAL :: trace_front
        ! Source-side flags remain necessary for hydrostatic path endpoints.

        trace_front=.FALSE.
        IF (PRESENT(diagnose_front)) trace_front=diagnose_front

        qp_adv_left_use=qp_adv_left
        qp_adv_right_use=qp_adv_right
        CALL lateral_source_trace_sides(direction,face_i,face_j,layer,source_trace_left,source_trace_right)
        h_eta_left=h_selected_left
        h_eta_right=h_selected_right
        ! Reconstruct u,v separately at cell centres and form the face
        ! momenta as h_face*u_face using the selected shared depth traces.
        qp_adv_left_use(1)=h_eta_left
        qp_adv_right_use(1)=h_eta_right

        IF ( h_eta_left .LE. dry_thickness_tolerance ) THEN
            qp_adv_left_use(1:3)=0.0_wp
            qp_adv_left_use(idx_u:idx_v)=0.0_wp
        ELSE


        END IF

        IF ( h_eta_right .LE. dry_thickness_tolerance ) THEN
            qp_adv_right_use(1:3)=0.0_wp
            qp_adv_right_use(idx_u:idx_v)=0.0_wp
        ELSE


        END IF

        ! Nonuniform traces were mapped by the speed pass. Uniform layers
        ! retain the original on-demand conversion and allocate no face map.
        IF (PRESENT(cache)) THEN
            q_adv_left_use=cache(:,1,1,slot)
            q_adv_right_use=cache(:,1,2,slot)
            c_left=cache(:,2,1,slot)
            c_right=cache(:,2,2,slot)
        ELSE
            CALL primitive_to_conservative(qp_adv_left_use,q_adv_left_use,face_conversion_ok,profile=profile,          &
                coefficients=c_left)
            IF (.NOT.face_conversion_ok) CALL fatal_error('KT interface left advective trace: inadmissible state')
            CALL primitive_to_conservative(qp_adv_right_use,q_adv_right_use,face_conversion_ok,profile=profile,        &
                coefficients=c_right)
            IF (.NOT.face_conversion_ok) CALL fatal_error('KT interface right advective trace: inadmissible state')
        END IF

        IF (PRESENT(diagnose_packing)) THEN
            IF (diagnose_packing) THEN
                CALL report_packing_face(t,face_i,face_j,layer,direction,'negative',q_adv_left_use,qp_adv_left_use)
                CALL report_packing_face(t,face_i,face_j,layer,direction,'positive',q_adv_right_use,qp_adv_right_use)
            END IF
        END IF

        CALL eval_inertial_flux(q_adv_left_use,qp_adv_left_use,direction,flux_left,c_left(1:n_eqns))
        CALL eval_inertial_flux(q_adv_right_use,qp_adv_right_use,direction,flux_right,c_right(1:n_eqns))

        ! Build jump/path states from the same eta-based face depths. Both sides use
        ! the single shared bed value at the face.
        ! The selected-depth conservative and primitive states are already ready.
        ! Avoid copying four whole face vectors merely to name the flux endpoints.

        ! The advective and jump states share the selected depth traces. Keep
        ! separate primitive states for the hydrostatic path contribution.
        ! Factor the central-upwind transport using corrected velocities C_k*U_n.
        ! The conservative jump is uncorrected; avoid convective/diffusive
        ! cancellation without dividing by the transported inventory.
        IF ( direction .EQ. PATH_DIR_X ) THEN
            u_normal_left=qp_adv_left_use(idx_u)
            u_normal_right=qp_adv_right_use(idx_u)
        ELSE
            u_normal_left=qp_adv_left_use(idx_v)
            u_normal_right=qp_adv_right_use(idx_v)

        END IF
        ! eval_inertial_flux returns a zero endpoint flux below this same
        ! threshold; represent that endpoint consistently in the factorized
        ! expression even if its conservative trace is nonzero by roundoff.
        IF ( qp_adv_left_use(1) .LE. EPSILON(1.0_wp) ) u_normal_left=0.0_wp
        IF ( qp_adv_right_use(1) .LE. EPSILON(1.0_wp) ) u_normal_right=0.0_wp

        CALL eval_pccu_advective_flux(a_minus,a_plus,u_normal_left,u_normal_right,                                  &
            q_adv_left_use(1:n_eqns),q_adv_right_use(1:n_eqns),flux_left,flux_right,interface_flux,                    &
            c_left(1:n_eqns),c_right(1:n_eqns))
        IF (trace_front) THEN
            WRITE(*,'(A,4(ES24.16,1X))') 'FRONT_KERNEL input qL,qR,uL,uR=', &
                q_adv_left_use(1),q_adv_right_use(1),u_normal_left,u_normal_right
            WRITE(*,'(A,4(ES24.16,1X))') 'FRONT_KERNEL speeds,endpoint_fluxL,fluxR=', &
                a_minus,a_plus,flux_left(1),flux_right(1)
            WRITE(*,'(A,ES24.16)') 'FRONT_KERNEL after_pccu=',interface_flux(1)
            WRITE(*,'(A,3(L1,1X))') 'FRONT_KERNEL dry_flags enable,left,right=', &
                use_dry_donor,dry_donor_left,dry_donor_right
        END IF

        ! Positivity guard: when the total mass flux points out of a dry donor,
        ! suppress the complete inertial flux vector, not only the mass equation.
        ! Keep the nonconservative hydrostatic path contribution below untouched.
        IF ( use_dry_donor ) THEN
            IF ( (interface_flux(1) .GT. 0.0_wp) .AND.                                                                 &
                (dry_donor_left .OR.                                                                                   &
                (qp_adv_left_use(1) .LE. dry_thickness_tolerance)) ) THEN
                IF (trace_front) WRITE(*,'(A)') 'FRONT_KERNEL suppressed_by_dry_left'
                interface_flux=0.0_wp
            ELSEIF ( (interface_flux(1) .LT. 0.0_wp) .AND.                                                             &
                (dry_donor_right .OR.                                                                                  &
                (qp_adv_right_use(1) .LE. dry_thickness_tolerance)) ) THEN
                IF (trace_front) WRITE(*,'(A)') 'FRONT_KERNEL suppressed_by_dry_right'
                interface_flux=0.0_wp

            END IF

        END IF

        IF (trace_front) WRITE(*,'(A,ES24.16)') 'FRONT_KERNEL after_dry_guard=',interface_flux(1)

        ! Suppress only the roundoff-level mass diffusion of a hydrostatic rest
        ! state. Zero normal velocity alone is not enough: on a flat bed, for
        ! example, a wet cell next to dry cells has unequal free-surface levels
        ! and must be allowed to drain. At an excavation crest, HP reconstruction
        ! makes both states dry (so no uphill flux is introduced), while equal-eta
        ! resting traces remain protected from a spurious central-upwind flux.
        eta_scale = MAX(1.0_wp,ABS(eta_left),ABS(eta_right))
        eta_roundoff = 8.0_wp*EPSILON(1.0_wp)*eta_scale
        IF ( ( qp_adv_left(normal_momentum_index) .EQ. 0.0_wp ) .AND.                                                  &
            ( qp_adv_right(normal_momentum_index) .EQ. 0.0_wp ) .AND.                                                  &
            ( ABS(eta_left-eta_right) .LE. eta_roundoff ) ) THEN
            IF (trace_front) WRITE(*,'(A)') 'FRONT_KERNEL suppressed_by_rest_guard'
            interface_flux(1) = 0.0_wp
            interface_flux(4:n_vars) = 0.0_wp

        END IF

        IF (trace_front) THEN
            WRITE(*,'(A,3(ES24.16,1X))') 'FRONT_KERNEL after_rest_guard,eta_diff,tolerance=', &
                interface_flux(1),eta_left-eta_right,eta_roundoff
        END IF

        ! The radial-source interior is excluded from the domain. At its
        ! reflecting interface a receding ring trace must not experience
        ! central-upwind momentum diffusion towards the wall. Incoming
        ! flow retains the reflecting-wall compression. The hydrostatic
        ! path is evaluated independently below.
        IF (radial_source_flag) THEN
            IF (ring_wall_receding(direction,face_i,face_j,u_normal_left,u_normal_right)) &
                interface_flux=0.0_wp
        END IF

        qp_path_left=qp_adv_left_use
        qp_path_right=qp_adv_right_use
        eta_path_left=eta_left
        eta_path_right=eta_right
        IF (PRESENT(bed_face_left)) THEN
            IF (source_trace_left) eta_path_left=bed_face_left+h_eta_left
        ELSE
            IF ( source_trace_left ) eta_path_left=bed_face+h_eta_left
        END IF
        IF (PRESENT(bed_face_right)) THEN
            IF (source_trace_right) eta_path_right=bed_face_right+h_eta_right
        ELSE
            IF ( source_trace_right ) eta_path_right=bed_face+h_eta_right
        END IF

        IF ( use_dry_donor ) THEN

            IF ( qp_adv_left_use(1) .LE. dry_thickness_tolerance ) THEN
                qp_path_left(1)=0.0_wp
                IF (PRESENT(bed_face_left)) THEN
                    eta_path_left=bed_face_left
                ELSE
                    eta_path_left=bed_face
                END IF

            END IF

            IF ( qp_adv_right_use(1) .LE. dry_thickness_tolerance ) THEN
                qp_path_right(1)=0.0_wp
                IF (PRESENT(bed_face_right)) THEN
                    eta_path_right=bed_face_right
                ELSE
                    eta_path_right=bed_face
                END IF

            END IF

        END IF

        ! The characteristic-speed pass already evaluated rho_m*g' from the
        ! identical finalized temperature and component fractions at this face.
        ! Only the dry-donor path may change endpoint depth to zero; reproduce
        ! exactly the hydrostatic kernel's zero-depth branch in that case.
        gamma_left=gamma_left_cached
        gamma_right=gamma_right_cached
        IF (qp_path_left(1)<=EPSILON(1.0_wp)) gamma_left=0.0_wp
        IF (qp_path_right(1)<=EPSILON(1.0_wp)) gamma_right=0.0_wp
        CALL regularize_dry_gamma_pair(qp_path_left(1),gamma_left, qp_path_right(1),gamma_right)
        CALL eval_hydrostatic_path(direction,qp_path_left(1),gamma_left,eta_path_left,                                 &
            grav_coeff,qp_path_right(1),gamma_right,eta_path_right,grav_coeff,                                         &
            path_contribution)

        ! At a stationary material contact on a common bed, the hydrostatic
        ! one-form is the exact differential of -G*Gamma*h**2/2. Equal
        ! pressures therefore require no mass, species or energy transport,
        ! even when the two free-surface elevations differ. Retain the
        ! computed path and its existing cell-level roundoff treatment.
        ! Interlayer loading requires a separate coupled equilibrium.
        IF (n_layers==1 .AND. .NOT.source_trace_left .AND. .NOT.source_trace_right) THEN
            IF (ALL(qp_adv_left(2:3)==0.0_wp) .AND. ALL(qp_adv_right(2:3)==0.0_wp)) THEN
                IF (qp_path_left(1)>dry_thickness_tolerance .AND. qp_path_right(1)>dry_thickness_tolerance) THEN
                    IF (ABS((eta_path_right-eta_path_left)-(qp_path_right(1)-qp_path_left(1)))<=eta_roundoff) THEN
                        pressure_left=0.5_wp*gamma_left*qp_path_left(1)**2
                        pressure_right=0.5_wp*gamma_right*qp_path_right(1)**2
                        pressure_roundoff=32.0_wp*EPSILON(1.0_wp)*MAX(ABS(pressure_left),ABS(pressure_right))

                        IF (ABS(pressure_right-pressure_left)<=pressure_roundoff) THEN
                            interface_flux=0.0_wp
                            IF (trace_front) WRITE(*,'(A)') 'FRONT_KERNEL suppressed_by_pressure_rest_guard'
                        END IF

                    END IF
                END IF
            END IF
        END IF

        IF (PRESENT(inertial)) inertial=interface_flux(1:3)
        CALL eval_oriented_pccu_pair(interface_flux,path_contribution,a_minus, a_plus,value_left,value_right)
        IF (trace_front) THEN
            WRITE(*,'(A,3(ES24.16,1X))') 'FRONT_KERNEL oriented flux,path,left=', &
                interface_flux(1),path_contribution(1),value_left(1)
            WRITE(*,'(A,ES24.16)') 'FRONT_KERNEL oriented_right=',value_right(1)
        END IF

        ! A dry adjacent column receives no share of the nonconservative path;
        ! the wet side retains its own oriented contribution.
        IF ( use_dry_donor ) THEN
            IF ( qp_adv_left_use(1) .LE. dry_thickness_tolerance ) value_left=interface_flux
            IF ( qp_adv_right_use(1) .LE. dry_thickness_tolerance ) value_right=interface_flux

        END IF
        IF (trace_front) THEN
            WRITE(*,'(A,2(ES24.16,1X))') 'FRONT_KERNEL final left,right=',value_left(1),value_right(1)
        END IF

    END SUBROUTINE eval_pccu_interface

    !******************************************************************************
    !> \brief Use the wet endpoint pressure coefficient on a wet/dry path.
    !> @details At a wet/dry pair, extend the wet material pressure coefficient to the
    !> dry endpoint. This removes a fictitious coefficient jump without adding
    !> mass or changing depth. Leave two wet or two dry endpoints unchanged.
    !>
    !> Gamma is a material coefficient, not a thickness variable.  A dry final
    !> trace carries no composition and eval_hydrostatic_coefficient therefore
    !> returns Gamma=0.  Along a wet/dry shoreline this artificial jump would
    !> create a spurious -0.5*h^2*dGamma contribution in the hydrostatic path.
    !> Use the wet-side limiting value at the dry endpoint instead.
    !>
    !> \param[in] h_left Depth at the negative/left path endpoint [m].
    !> \param[in,out] gamma_left Left coefficient, replaced by the right one if only the left trace
    !> is
    !>                           dry.
    !> \param[in] h_right Depth at the positive/right path endpoint [m].
    !> \param[in,out] gamma_right Right coefficient, replaced by the left one if only the right
    !> trace
    !>                            is dry.
    !******************************************************************************

    PURE SUBROUTINE regularize_dry_gamma_pair(h_left,gamma_left,h_right,gamma_right)

        !> Depth at the negative/left path endpoint [m].
        REAL(wp), INTENT(IN) :: h_left

        !> Depth at the positive/right path endpoint [m].
        REAL(wp), INTENT(IN) :: h_right

        !> Left coefficient, replaced by the right one if only the left trace is dry.
        REAL(wp), INTENT(INOUT) :: gamma_left

        !> Right coefficient, replaced by the left one if only the right trace is dry.
        REAL(wp), INTENT(INOUT) :: gamma_right
        IF ( ( h_left .LE. dry_thickness_tolerance ) .AND.                                                             &
            ( h_right .GT. dry_thickness_tolerance ) ) THEN
            gamma_left = gamma_right
        ELSEIF ( ( h_right .LE. dry_thickness_tolerance ) .AND.                                                        &
            ( h_left .GT. dry_thickness_tolerance ) ) THEN
            gamma_right = gamma_left

        END IF
    END SUBROUTINE regularize_dry_gamma_pair

    !******************************************************************************
    !> \brief Identify lateral source traces on the domain boundary.
    !> @details Identify the exterior side of a Cartesian boundary face only when lateral
    !> injection is enabled for the requested layer. Interior faces and other
    !> layers keep both flags false.
    !> \param[in] direction Cartesian orientation of the face.
    !> \param[in] face_i X interface index.
    !> \param[in] face_j Y interface index.
    !> @param[in] layer Layer whose source sides are queried.
    !> \param[out] source_left True when the negative-side trace is a source cell.
    !> \param[out] source_right True when the positive-side trace is a source cell.
    !******************************************************************************
    SUBROUTINE lateral_source_trace_sides(direction,face_i,face_j,layer,source_left,source_right)

    USE nonconservative_2d, ONLY : PATH_DIR_X, PATH_DIR_Y

    IMPLICIT NONE

        !> Cartesian orientation of the face.
        INTEGER, INTENT(IN) :: direction

        !> X interface index.
        INTEGER, INTENT(IN) :: face_i

        !> Y interface index.
        INTEGER, INTENT(IN) :: face_j

        !> Layer whose source sides are queried.
        INTEGER, INTENT(IN) :: layer

        !> True when the negative-side trace is a source cell.
        LOGICAL, INTENT(OUT) :: source_left

        !> True when the positive-side trace is a source cell.
        LOGICAL, INTENT(OUT) :: source_right

        source_left=.FALSE.
        source_right=.FALSE.
        IF (.NOT.lateral_source_flag .OR. layer/=source_layer) RETURN

        SELECT CASE (direction)
        CASE (PATH_DIR_X)
            IF ( face_i .EQ. 1 ) source_left=source_cell(1,face_j) .EQ. 2
            IF ( face_i .EQ. comp_interfaces_x )                                                                       &
                source_right=source_cell(comp_cells_x,face_j) .EQ. 2
        CASE (PATH_DIR_Y)
            IF ( face_j .EQ. 1 ) source_left=source_cell(face_i,1) .EQ. 2
            IF ( face_j .EQ. comp_interfaces_y )                                                                       &
                source_right=source_cell(face_i,comp_cells_y) .EQ. 2

        END SELECT

    END SUBROUTINE lateral_source_trace_sides

    !> @brief Identify a receding trace at the radial-source inner wall.
    !> @details Use the exact source-facing flags that own the mirrored
    !> reconstruction; no second geometric classification is introduced.
    !> @param[in] direction Face-normal direction.
    !> @param[in] face_i X face index.
    !> @param[in] face_j Y face index.
    !> @param[in] u_left Normal velocity on the negative face side [m/s].
    !> @param[in] u_right Normal velocity on the positive face side [m/s].
    !> @return True only when the ring material moves away from its inner wall.
    LOGICAL FUNCTION ring_wall_receding(direction,face_i,face_j,u_left,u_right)
        USE nonconservative_2d, ONLY : PATH_DIR_X, PATH_DIR_Y

        !> Face-normal direction.
        INTEGER, INTENT(IN) :: direction

        !> X face index.
        INTEGER, INTENT(IN) :: face_i

        !> Y face index.
        INTEGER, INTENT(IN) :: face_j

        !> Normal velocity on the negative face side [m/s].
        REAL(wp), INTENT(IN) :: u_left

        !> Normal velocity on the positive face side [m/s].
        REAL(wp), INTENT(IN) :: u_right

        ring_wall_receding=.FALSE.
        SELECT CASE(direction)
        CASE(PATH_DIR_X)
            IF (face_i<=1 .OR. face_i>=comp_interfaces_x) RETURN
            IF (source_cell(face_i-1,face_j)==2 .AND. sourceE(face_i-1,face_j)) THEN
                ring_wall_receding=u_left<0.0_wp
            ELSE IF (source_cell(face_i,face_j)==2 .AND. sourceW(face_i,face_j)) THEN
                ring_wall_receding=u_right>0.0_wp
            END IF
        CASE(PATH_DIR_Y)
            IF (face_j<=1 .OR. face_j>=comp_interfaces_y) RETURN
            IF (source_cell(face_i,face_j-1)==2 .AND. sourceN(face_i,face_j-1)) THEN
                ring_wall_receding=u_left<0.0_wp
            ELSE IF (source_cell(face_i,face_j)==2 .AND. sourceS(face_i,face_j)) THEN
                ring_wall_receding=u_right>0.0_wp
            END IF
        END SELECT
    END FUNCTION ring_wall_receding

    !******************************************************************************
    !> \brief Integrate the hydrostatic path between the final traces of each active cell.
    !> @details For each active cell form west-to-east and south-to-north pressure paths
    !> using its own side traces and shared metrics. Skip dry-donor paths when
    !> configured, omit unresolved axes and reuse compatible cached coefficients.
    !>
    !> \param[in,out] this Persistent face-speed, oriented-flux and cell-path workspace.
    !> \param[in] recon Reconstructed cell-owned and face-oriented physical/conservative traces.
    !> \param[in] qp_expl Cell-centered physical state at the explicit stage.
    !> \param[in] use_dry_donor Enable the dry-donor face treatment.
    !> \param[in] solve_cells Number of entries in the active-cell index lists.
    !> \param[in] j_cent X indices of active cells; only the first solve_cells entries are used.
    !> \param[in] k_cent Y indices of active cells; only the first solve_cells entries are used.
    !******************************************************************************

    !> @param[in] lower_recon Lower-layer reconstruction.
    SUBROUTINE eval_cell_hydrostatic_paths( this, recon, qp_expl, use_dry_donor, solve_cells, j_cent, k_cent, &
        lower_recon )

    USE nonconservative_2d, ONLY : PATH_DIR_X, PATH_DIR_Y

    IMPLICIT NONE

        !> Persistent face-speed, oriented-flux and cell-path workspace.
        CLASS(hyperbolic_workspace_type), INTENT(INOUT) :: this

        !> Reconstructed cell-owned and face-oriented physical/conservative traces.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: recon

        !> Cell-centered physical state at the explicit stage.
        REAL(wp), INTENT(IN) :: qp_expl(n_vars,comp_cells_x,comp_cells_y)

        !> Enable the dry-donor face treatment.
        LOGICAL, INTENT(IN) :: use_dry_donor

        !> Number of entries in the active-cell index lists.
        INTEGER, INTENT(IN) :: solve_cells

        !> X indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: j_cent(:)

        !> Y indices of active cells; only the first solve_cells entries are used.
        INTEGER, INTENT(IN) :: k_cent(:)

        !> Lower-layer reconstruction.
        CLASS(reconstruction_workspace_type), INTENT(IN), OPTIONAL :: lower_recon

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Primitive trace at the negative endpoint of the cell path.
        REAL(wp) :: qp_path_minus(n_vars)

        !> Primitive trace at the positive endpoint of the cell path.
        REAL(wp) :: qp_path_plus(n_vars)

        !$OMP PARALLEL DO private(l,j,k,qp_path_minus,qp_path_plus)
        ! Evaluate hydrostatic paths only on the active cell list.
        DO l = 1, solve_cells

            j = j_cent(l)
            k = k_cent(l)

            IF ( use_dry_donor .AND. (qp_expl(1,j,k) .LE. dry_thickness_tolerance) ) THEN
                this%P_cell_x(:,j,k)=0.0_wp
                this%P_cell_y(:,j,k)=0.0_wp
                CYCLE

            END IF

            IF ( comp_cells_x .GT. 1 ) THEN
                qp_path_minus=recon%qp_adv_interfaceR(:,j,k)
                qp_path_plus=recon%qp_adv_interfaceL(:,j+1,k)
                IF (PRESENT(lower_recon)) THEN
                    qp_path_minus(1)=MAX(recon%eta_cellW(j,k)-lower_recon%eta_cellW(j,k),0.0_wp)
                ELSE
                qp_path_minus(1)=MAX(recon%eta_cellW(j,k)-B_face_x(j,k),0.0_wp)
                END IF
                IF (PRESENT(lower_recon)) THEN
                    qp_path_plus(1)=MAX(recon%eta_cellE(j,k)-lower_recon%eta_cellE(j,k),0.0_wp)
                ELSE
                qp_path_plus(1)=MAX(recon%eta_cellE(j,k)-B_face_x(j+1,k),0.0_wp)
                END IF
                IF (qp_path_minus(1).LE.dry_thickness_tolerance) qp_path_minus(2:3)=0.0_wp
                IF (qp_path_plus(1).LE.dry_thickness_tolerance) qp_path_plus(2:3)=0.0_wp
                CALL eval_cell_hydrostatic_path( qp_path_minus, recon%eta_cellW(j,k),grav_coeff_stag_x(j,k),           &
                    qp_path_plus,recon%eta_cellE(j,k),                                                                 &
                    grav_coeff_stag_x(j+1,k),PATH_DIR_X,this%P_cell_x(:,j,k),                                      &
                    this%gamma_interface_xR(j,k),recon%h_selected_interfaceR(j,k),                                   &
                    this%gamma_interface_xL(j+1,k),recon%h_selected_interfaceL(j+1,k),                            &
                    this%clamp_buoyant_pressure )

            END IF

            IF ( comp_cells_y .GT. 1 ) THEN
                qp_path_minus=recon%qp_adv_interfaceT(:,j,k)
                qp_path_plus=recon%qp_adv_interfaceB(:,j,k+1)
                IF (PRESENT(lower_recon)) THEN
                    qp_path_minus(1)=MAX(recon%eta_cellS(j,k)-lower_recon%eta_cellS(j,k),0.0_wp)
                ELSE
                qp_path_minus(1)=MAX(recon%eta_cellS(j,k)-B_face_y(j,k),0.0_wp)
                END IF
                IF (PRESENT(lower_recon)) THEN
                    qp_path_plus(1)=MAX(recon%eta_cellN(j,k)-lower_recon%eta_cellN(j,k),0.0_wp)
                ELSE
                qp_path_plus(1)=MAX(recon%eta_cellN(j,k)-B_face_y(j,k+1),0.0_wp)
                END IF
                IF (qp_path_minus(1).LE.dry_thickness_tolerance) qp_path_minus(2:3)=0.0_wp
                IF (qp_path_plus(1).LE.dry_thickness_tolerance) qp_path_plus(2:3)=0.0_wp
                CALL eval_cell_hydrostatic_path( qp_path_minus, recon%eta_cellS(j,k),grav_coeff_stag_y(j,k),           &
                    qp_path_plus,recon%eta_cellN(j,k),                                                                 &
                    grav_coeff_stag_y(j,k+1),PATH_DIR_Y,this%P_cell_y(:,j,k),                                      &
                    this%gamma_interface_yT(j,k),recon%h_selected_interfaceT(j,k),                                   &
                    this%gamma_interface_yB(j,k+1),recon%h_selected_interfaceB(j,k+1),                            &
                    this%clamp_buoyant_pressure )

            END IF

        END DO
        !$OMP END PARALLEL DO

    END SUBROUTINE eval_cell_hydrostatic_paths

    !> \brief Compute the hydrostatic path through one cell in either direction.
    !> @details Evaluate the endpoint material coefficients, reusing cached values only
    !> on compatible wet branches. Apply the optional buoyancy clamp and shoreline
    !> extension, then integrate the hydrostatic one-form between the two faces.
    !>
    !> Endpoint ordering is negative-to-positive: west-to-east in x and
    !> south-to-north in y. The cell-specific trace and gravity mapping stays in
    !> the caller, alongside its direction-specific output array.
    !> \param[in] qp_minus Physical state at the negative path endpoint.
    !> \param[in] eta_minus Free-surface elevation at the negative path endpoint.
    !> \param[in] grav_minus Large-slope gravity factor at the negative endpoint.
    !> \param[in] qp_plus Physical state at the positive path endpoint.
    !> \param[in] eta_plus Free-surface elevation at the positive path endpoint.
    !> \param[in] grav_plus Large-slope gravity factor at the positive endpoint.
    !> \param[in] direction Cartesian path orientation.
    !> \param[out] path Hydrostatic path contribution across the cell.
    !> @param[in] cached_gamma_minus Face pressure coefficient from the CFL pass.
    !> @param[in] selected_h_minus Final face depth used for its cached coefficient.
    !> @param[in] cached_gamma_plus Corresponding positive-side pressure coefficient.
    !> @param[in] selected_h_plus Final face depth of the positive side.
    !> @param[in] clamp_buoyant_pressure Suppress negative pressure at buoyant L2 endpoints.
    !> Optional resolved pressure coefficients.
    !> @param[out] gamma_minus_out Optional negative-endpoint hydrostatic coefficient.
    !> @param[out] gamma_plus_out Optional positive-endpoint hydrostatic coefficient.
    SUBROUTINE eval_cell_hydrostatic_path(qp_minus,eta_minus,grav_minus, qp_plus,eta_plus,grav_plus,direction,path, &
        cached_gamma_minus,selected_h_minus,cached_gamma_plus,selected_h_plus,clamp_buoyant_pressure, &
        gamma_minus_out,gamma_plus_out)

    USE equation_terms_2d, ONLY : eval_hydrostatic_coefficient
    USE pccu_2d, ONLY : eval_hydrostatic_path

    IMPLICIT NONE

        !> Physical state at the negative path endpoint.
        REAL(wp), INTENT(IN) :: qp_minus(:)

        !> Free-surface elevation at the negative path endpoint.
        REAL(wp), INTENT(IN) :: eta_minus

        !> Large-slope gravity factor at the negative endpoint.
        REAL(wp), INTENT(IN) :: grav_minus

        !> Physical state at the positive path endpoint.
        REAL(wp), INTENT(IN) :: qp_plus(:)

        !> Free-surface elevation at the positive path endpoint.
        REAL(wp), INTENT(IN) :: eta_plus

        !> Large-slope gravity factor at the positive endpoint.
        REAL(wp), INTENT(IN) :: grav_plus

        !> Face pressure coefficient from the CFL pass.
        REAL(wp), INTENT(IN) :: cached_gamma_minus

        !> Final face depth used for its cached coefficient.
        REAL(wp), INTENT(IN) :: selected_h_minus

        !> Corresponding positive-side pressure coefficient.
        REAL(wp), INTENT(IN) :: cached_gamma_plus

        !> Final face depth of the positive side.
        REAL(wp), INTENT(IN) :: selected_h_plus

        !> Suppress negative pressure at buoyant L2 endpoints. Optional resolved pressure
        !> coefficients.
        LOGICAL, INTENT(IN) :: clamp_buoyant_pressure

        !> Cartesian path orientation.
        INTEGER, INTENT(IN) :: direction

        !> Hydrostatic path contribution across the cell.
        REAL(wp), INTENT(OUT) :: path(:)

        !> Optional negative-endpoint hydrostatic coefficient.
        REAL(wp), INTENT(OUT), OPTIONAL :: gamma_minus_out

        !> Optional positive-endpoint hydrostatic coefficient.
        REAL(wp), INTENT(OUT), OPTIONAL :: gamma_plus_out

        !> Hydrostatic pressure coefficient of the negative-side endpoint.
        REAL(wp) :: gamma_minus

        !> Hydrostatic pressure coefficient of the positive-side endpoint.
        REAL(wp) :: gamma_plus

        !> Reduced gravity of the negative-side path endpoint [m/s2].
        REAL(wp) :: g_prime_minus

        !> Reduced gravity of the positive-side path endpoint [m/s2].
        REAL(wp) :: g_prime_plus

        ! Face speed coefficients were evaluated on the same thermodynamic
        ! primitive traces. Their selected depths may differ from the path
        ! depths, so reuse only when both endpoints are genuinely wet.
        ! Otherwise retain the original density evaluation and shoreline
        ! regularization. No tolerance-based comparison of compositions.
        IF (qp_minus(1)>EPSILON(1.0_wp) .AND. selected_h_minus>EPSILON(1.0_wp)) THEN
            gamma_minus=cached_gamma_minus
        ELSE
            CALL eval_hydrostatic_coefficient(qp_minus,g_prime_minus,gamma_minus)
        END IF
        IF (qp_plus(1)>EPSILON(1.0_wp) .AND. selected_h_plus>EPSILON(1.0_wp)) THEN
            gamma_plus=cached_gamma_plus
        ELSE
            CALL eval_hydrostatic_coefficient(qp_plus,g_prime_plus,gamma_plus)
        END IF
        IF (clamp_buoyant_pressure) THEN
            gamma_minus=MAX(gamma_minus,0.0_wp)
            gamma_plus=MAX(gamma_plus,0.0_wp)
        END IF
        CALL regularize_dry_gamma_pair(qp_minus(1),gamma_minus,qp_plus(1), gamma_plus)
        IF (PRESENT(gamma_minus_out)) gamma_minus_out=gamma_minus
        IF (PRESENT(gamma_plus_out)) gamma_plus_out=gamma_plus
        CALL eval_hydrostatic_path(direction,qp_minus(1),gamma_minus,eta_minus,                                        &
            grav_minus,qp_plus(1),gamma_plus,eta_plus,grav_plus,path)

    END SUBROUTINE eval_cell_hydrostatic_path

    !> \brief Release the hyperbolic workspace arrays.
    !> @details Deallocate initialized speed, coefficient, oriented-flux and cell-path
    !> arrays and optional active-list profile maps. Retain external geometry.
    !>
    !> \param[in,out] this Persistent face-speed, oriented-flux and cell-path workspace.

    SUBROUTINE finalize_hyperbolic( this )

        !> Persistent face-speed, oriented-flux and cell-path workspace.
        CLASS(hyperbolic_workspace_type), INTENT(INOUT) :: this

        DEALLOCATE( this%a_interface_xNeg )
        DEALLOCATE( this%a_interface_xPos )
        DEALLOCATE( this%a_interface_yNeg )
        DEALLOCATE( this%a_interface_yPos )
        DEALLOCATE( this%gamma_interface_xL )
        DEALLOCATE( this%gamma_interface_xR )
        DEALLOCATE( this%gamma_interface_yB )
        DEALLOCATE( this%gamma_interface_yT )
        DEALLOCATE( this%G_interface_xL )
        DEALLOCATE( this%G_interface_xR )
        DEALLOCATE( this%G_interface_yB )
        DEALLOCATE( this%G_interface_yT )
        DEALLOCATE( this%P_cell_x )
        DEALLOCATE( this%P_cell_y )
        IF (ALLOCATED(this%mapped_x)) DEALLOCATE(this%mapped_x)
        IF (ALLOCATED(this%mapped_y)) DEALLOCATE(this%mapped_y)

    END SUBROUTINE finalize_hyperbolic

    !******************************************************************************
    !> \brief Evaluate facewise characteristic bounds from the reconstructed endpoint states.
    !> @details Reserve profile mapping capacity only when required. For each active face,
    !> use the final selected depths, dry velocities and thermodynamic traces.
    !> Map each nonuniform endpoint once for subsequent flux reuse. Reduce the
    !> endpoint wave bounds and store matching pressure coefficients. Different
    !> faces write disjoint slots in the parallel sweeps.
    !
    !> This subroutine evaluates the largest characteristic speed at the
    !> cells interfaces from the reconstructed states.
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 2019/11/11
    !>
    !> \param[in,out] this Persistent face-speed, oriented-flux and cell-path workspace.
    !> \param[in] recon Reconstructed cell-owned and face-oriented physical/conservative traces.
    !> \param[in] solve_interfaces_x Number of active x-normal faces.
    !> \param[in] j_stag_x X-face indices paired with k_stag_x.
    !> \param[in] k_stag_x Y-cell indices of active x-normal faces.
    !> \param[in] solve_interfaces_y Number of active y-normal faces.
    !> \param[in] j_stag_y X-cell indices of active y-normal faces.
    !> \param[in] k_stag_y Y-face indices paired with j_stag_y.
    !******************************************************************************

    !> @param[in] deposit_depth Optional canonical cell deposit thickness [m].
    !> @param[in] deposit_energy Optional canonical cell deposit sensible energy [J/m2].
    SUBROUTINE eval_speeds( this, recon, solve_interfaces_x, j_stag_x,                                                 &
            k_stag_x, solve_interfaces_y, j_stag_y, k_stag_y,deposit_depth,deposit_energy )

        ! External procedures
    USE equation_terms_2d, ONLY : eval_local_speeds_direction

    IMPLICIT NONE

        !> Persistent face-speed, oriented-flux and cell-path workspace.
        CLASS(hyperbolic_workspace_type), INTENT(INOUT) :: this

        !> Reconstructed cell-owned and face-oriented physical/conservative traces.
        CLASS(reconstruction_workspace_type), INTENT(IN) :: recon

        !> Number of active x-normal faces.
        INTEGER, INTENT(IN) :: solve_interfaces_x

        !> Number of active y-normal faces.
        INTEGER, INTENT(IN) :: solve_interfaces_y

        !> X-face indices paired with k_stag_x.
        INTEGER, INTENT(IN) :: j_stag_x(:)

        !> Y-cell indices of active x-normal faces.
        INTEGER, INTENT(IN) :: k_stag_x(:)

        !> X-cell indices of active y-normal faces.
        INTEGER, INTENT(IN) :: j_stag_y(:)

        !> Y-face indices paired with j_stag_y.
        INTEGER, INTENT(IN) :: k_stag_y(:)

        !> Optional canonical cell deposit thickness [m].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_depth(:,:)

        !> Optional canonical cell deposit sensible energy [J/m2].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_energy(:,:)

        !> Lower characteristic-speed bound from the selected interface [m/s].
        REAL(wp) :: min_r

        !> Upper characteristic-speed bound from the selected interface [m/s].
        REAL(wp) :: max_r

        !> Immobile deposit depth at the two face-side contacts [m].
        REAL(wp) :: contact_depth(2)

        !> Immobile deposit energy at the two face-side contacts [J/m2].
        REAL(wp) :: contact_energy(2)

        !> Whether each face-side contact lies within an injection source.
        LOGICAL :: contact_source(2)

        !> Selected negative-side transport thickness [m].
        REAL(wp) :: h_eta_minus

        !> Selected positive-side transport thickness [m].
        REAL(wp) :: h_eta_plus

        !> Negative-side primitive transport trace used for wave speeds.
        REAL(wp) :: qp_eta_minus(n_vars)

        !> Positive-side primitive transport trace used for wave speeds.
        REAL(wp) :: qp_eta_plus(n_vars)

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Whether the relevant face trace uses a nonuniform vertical-profile closure.
        LOGICAL :: profiled

        !> Whether wave-speed mapping uses the analytic lava profile.
        LOGICAL :: analytic_lava

        profiled=has_nonuniform_profiles(recon%layer)
        analytic_lava=layer_profiles(recon%layer)%analytic_lava

        IF (analytic_lava) THEN
            IF (.NOT.PRESENT(deposit_depth) .OR. .NOT.PRESENT(deposit_energy))                                         &
                ERROR STOP 'Analytic lava face mapping requires canonical deposit inventories'
            IF (ANY(SHAPE(deposit_depth)/=[comp_cells_x,comp_cells_y]) .OR.                                            &
                ANY(SHAPE(deposit_energy)/=[comp_cells_x,comp_cells_y])) ERROR STOP 'Invalid lava contact grid shape'
        END IF

        CALL reserve_face_map(this%mapped_x,solve_interfaces_x,profiled)
        CALL reserve_face_map(this%mapped_y,solve_interfaces_y,profiled)

        !$OMP PARALLEL

        IF ( comp_cells_x .GT. 1 ) THEN

            !$OMP DO private(j,k,min_r,max_r,h_eta_minus,h_eta_plus, &
            !$OMP& qp_eta_minus,qp_eta_plus,contact_depth,contact_energy,contact_source)

            x_interfaces_loop:DO l = 1,solve_interfaces_x

                j = j_stag_x(l)
                k = k_stag_x(l)
                ! Selected-depth endpoint states are the only wave-speed inputs.
                h_eta_minus=recon%h_selected_interfaceL(j,k)
                h_eta_plus=recon%h_selected_interfaceR(j,k)
                qp_eta_minus=recon%qp_adv_interfaceL(:,j,k)
                qp_eta_plus=recon%qp_adv_interfaceR(:,j,k)
                qp_eta_minus(1)=h_eta_minus
                qp_eta_plus(1)=h_eta_plus
                IF (h_eta_minus .LE. dry_thickness_tolerance)                                                          &
                    qp_eta_minus(idx_u:idx_v)=0.0_wp
                IF (h_eta_plus .LE. dry_thickness_tolerance)                                                           &
                    qp_eta_plus(idx_u:idx_v)=0.0_wp


                contact_depth=0.0_wp
                contact_energy=0.0_wp
                contact_source=.FALSE.

                IF (analytic_lava) THEN
                    contact_depth=[deposit_depth(MAX(1,j-1),k),deposit_depth(MIN(comp_cells_x,j),k)]
                    contact_energy=[deposit_energy(MAX(1,j-1),k),deposit_energy(MIN(comp_cells_x,j),k)]
                    IF (bottom_radial_source_flag .OR. bottom_fissural_source_flag) THEN
                        contact_source=[cell_source_fractions(MAX(1,j-1),k)>0.0_wp,                                    &
                            cell_source_fractions(MIN(comp_cells_x,j),k)>0.0_wp]
                    END IF
                END IF

                CALL eval_interface_speed_bounds(qp_eta_minus,qp_eta_plus,grav_coeff_stag_x(j,k),idx_u,min_r,max_r, &
                    this%gamma_interface_xL(j,k),this%gamma_interface_xR(j,k),this%clamp_buoyant_pressure,             &
                    l,layer_profiles(recon%layer)%table,this%mapped_x,recon%layer,                                     &
                    contact_depth,contact_energy,contact_source)

                this%a_interface_xNeg(j,k) = min_r
                this%a_interface_xPos(j,k) = max_r

            END DO x_interfaces_loop

            !$OMP END DO NOWAIT

        END IF

        IF ( comp_cells_y .GT. 1 ) THEN

            !$OMP DO private(j,k,min_r,max_r,h_eta_minus,h_eta_plus, &
            !$OMP& qp_eta_minus,qp_eta_plus,contact_depth,contact_energy,contact_source)

            y_interfaces_loop:DO l = 1,solve_interfaces_y

                j = j_stag_y(l)
                k = k_stag_y(l)
                ! Selected-depth endpoint states are the only wave-speed inputs.
                h_eta_minus=recon%h_selected_interfaceB(j,k)
                h_eta_plus=recon%h_selected_interfaceT(j,k)
                qp_eta_minus=recon%qp_adv_interfaceB(:,j,k)
                qp_eta_plus=recon%qp_adv_interfaceT(:,j,k)
                qp_eta_minus(1)=h_eta_minus
                qp_eta_plus(1)=h_eta_plus
                IF (h_eta_minus .LE. dry_thickness_tolerance)                                                          &
                    qp_eta_minus(idx_u:idx_v)=0.0_wp
                IF (h_eta_plus .LE. dry_thickness_tolerance)                                                           &
                    qp_eta_plus(idx_u:idx_v)=0.0_wp


                contact_depth=0.0_wp
                contact_energy=0.0_wp
                contact_source=.FALSE.

                IF (analytic_lava) THEN
                    contact_depth=[deposit_depth(j,MAX(1,k-1)),deposit_depth(j,MIN(comp_cells_y,k))]
                    contact_energy=[deposit_energy(j,MAX(1,k-1)),deposit_energy(j,MIN(comp_cells_y,k))]
                    IF (bottom_radial_source_flag .OR. bottom_fissural_source_flag) THEN
                        contact_source=[cell_source_fractions(j,MAX(1,k-1))>0.0_wp,                                    &
                            cell_source_fractions(j,MIN(comp_cells_y,k))>0.0_wp]
                    END IF
                END IF

                CALL eval_interface_speed_bounds(qp_eta_minus,qp_eta_plus,grav_coeff_stag_y(j,k),idx_v,min_r,max_r, &
                    this%gamma_interface_yB(j,k),this%gamma_interface_yT(j,k),this%clamp_buoyant_pressure,             &
                    l,layer_profiles(recon%layer)%table,this%mapped_y,recon%layer,                                     &
                    contact_depth,contact_energy,contact_source)

                this%a_interface_yNeg(j,k) = min_r
                this%a_interface_yPos(j,k) = max_r

            END DO y_interfaces_loop

            !$OMP END DO

        END IF

        !$OMP END PARALLEL

        RETURN

    END SUBROUTINE eval_speeds

    !> \brief Reduce the characteristic bounds from both endpoints of one face.
    !> @details Evaluate endpoint characteristic intervals in the requested direction,
    !> using actual-depth profile moments if a map is supplied. Include zero in
    !> the signed face bounds and retain the hydrostatic coefficients with the
    !> configured upper-layer pressure clamp.
    !>
    !> The caller supplies the face-normal velocity component and keeps its
    !> x/y-specific face list and output storage separate.
    !> \param[in] qp_minus Physical state at the negative-side face endpoint.
    !> \param[in] qp_plus Physical state at the positive-side face endpoint.
    !> \param[in] grav_coeff Large-slope gravity factor at the face.
    !> \param[in] normal_velocity_index Index of the face-normal velocity.
    !> \param[out] speed_minus Minimum wave speed, bounded above by zero.
    !> \param[out] speed_plus Maximum wave speed, bounded below by zero.
    !> Resolve the configuration string outside all active-interface loops.


    !> @param[out] gamma_minus Hydrostatic coefficient of the negative trace.
    !> @param[out] gamma_plus Hydrostatic coefficient of the positive trace.
    !> @param[in] clamp_buoyant_pressure Suppress negative L2 hydrostatic coefficients.
    !> @param[in] slot Active-list face index.
    !> @param[in] profile Optional canonical table of the layer.
    !> @param[in,out] cache Optional stage face map, written only at this face slot.
    !> @param[in] layer Canonical layer slot.
    !> @param[in] contact_depth Adjacent cell deposit thickness for each face endpoint [m].
    !> @param[in] contact_energy Adjacent cell deposit energy for each face endpoint [J/m2].
    !> @param[in] contact_source Permanent bottom-source classification of each adjacent cell.
    SUBROUTINE eval_interface_speed_bounds(qp_minus,qp_plus,grav_coeff,normal_velocity_index,speed_minus,speed_plus,   &
        gamma_minus,gamma_plus,clamp_buoyant_pressure,slot,profile,cache,layer,contact_depth,contact_energy,           &
        contact_source)

    USE equation_terms_2d, ONLY : eval_local_speeds_direction

    IMPLICIT NONE

        !> Physical state at the negative-side face endpoint.
        REAL(wp), INTENT(IN) :: qp_minus(:)

        !> Physical state at the positive-side face endpoint.
        REAL(wp), INTENT(IN) :: qp_plus(:)

        !> Large-slope gravity factor at the face.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Index of the face-normal velocity.
        INTEGER, INTENT(IN) :: normal_velocity_index

        !> Minimum wave speed, bounded above by zero.
        REAL(wp), INTENT(OUT) :: speed_minus

        !> Maximum wave speed, bounded below by zero. Resolve the configuration string outside all
        !> active-interface loops.
        REAL(wp), INTENT(OUT) :: speed_plus

        !> Hydrostatic coefficient of the negative trace.
        REAL(wp), INTENT(OUT) :: gamma_minus

        !> Hydrostatic coefficient of the positive trace.
        REAL(wp), INTENT(OUT) :: gamma_plus

        !> Suppress negative L2 hydrostatic coefficients.
        LOGICAL, INTENT(IN) :: clamp_buoyant_pressure

        !> Active-list face index.
        INTEGER, INTENT(IN) :: slot

        !> Optional canonical table of the layer.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Optional stage face map, written only at this face slot.
        REAL(wp), INTENT(INOUT), OPTIONAL, CONTIGUOUS :: cache(:,:,:,:)

        !> Canonical layer slot.
        INTEGER, INTENT(IN) :: layer

        !> Adjacent cell deposit thickness for each face endpoint [m].
        REAL(wp), INTENT(IN) :: contact_depth(2)

        !> Adjacent cell deposit energy for each face endpoint [J/m2].
        REAL(wp), INTENT(IN) :: contact_energy(2)

        !> Permanent bottom-source classification of each adjacent cell.
        LOGICAL, INTENT(IN) :: contact_source(2)

        !> Lower characteristic speed of the negative endpoint [m/s].
        REAL(wp) :: minus_min

        !> Upper characteristic speed of the negative endpoint [m/s].
        REAL(wp) :: minus_max

        !> Lower characteristic speed of the positive endpoint [m/s].
        REAL(wp) :: plus_min

        !> Upper characteristic speed of the positive endpoint [m/s].
        REAL(wp) :: plus_max

        !> Cached profile wave-moment factors indexed by moment, layer and endpoint as applicable.
        REAL(wp) :: moments(3,2)

        IF (PRESENT(cache)) THEN
            CALL map_selected_trace(qp_minus,profile,layer,contact_depth(1),contact_energy(1),                         &
                contact_source(1),cache(:,:,1,slot))
            CALL map_selected_trace(qp_plus,profile,layer,contact_depth(2),contact_energy(2),                          &
                contact_source(2),cache(:,:,2,slot))
            CALL read_face_wave_moments(cache,slot,[qp_minus(idx_h),qp_plus(idx_h)],moments)
            CALL eval_local_speeds_direction(qp_minus,grav_coeff,normal_velocity_index,minus_min,minus_max,            &
                gamma_minus,moments(2:3,1),moments(1,1),clamp_buoyant_pressure)
            CALL eval_local_speeds_direction(qp_plus,grav_coeff,normal_velocity_index,plus_min,plus_max,               &
                gamma_plus,moments(2:3,2),moments(1,2),clamp_buoyant_pressure)
        ELSE
            CALL eval_local_speeds_direction(qp_minus,grav_coeff,normal_velocity_index,minus_min,minus_max,gamma_minus)
            CALL eval_local_speeds_direction(qp_plus,grav_coeff,normal_velocity_index,plus_min,plus_max,gamma_plus)
        END IF

        ! Keep the cached hydrostatic coefficient consistent with the existing
        ! L2 pressure clamp at both face and cell paths.
        IF (clamp_buoyant_pressure) THEN
            gamma_minus=MAX(gamma_minus,0.0_wp)
            gamma_plus=MAX(gamma_plus,0.0_wp)
        END IF

        speed_minus = MIN(minus_min,plus_min,0.0_wp)
        speed_plus = MAX(minus_max,plus_max,0.0_wp)

    END SUBROUTINE eval_interface_speed_bounds

END MODULE hyperbolic_2d
