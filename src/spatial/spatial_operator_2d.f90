!> @file spatial_operator_2d.f90
!> @brief Public spatial operator and directional CFL policy.
!> @details Coordinates reconstruction, the HP-PCCU backend and face-speed reductions
!> for the timestep driver while keeping numerical storage layer-local.

!********************************************************************************
!> @brief Public spatial operator and directional CFL policy.
!> @details Provides the model-facing spatial API for one or two material layers.
!> Prepare synchronized primitive halos and selected traces before evaluating
!> wave bounds. Reuse prepared traces in the residual, adding paired pressure
!> once. The driver combines the spatial CFL estimate with positivity and
!> other timestep limits. This module owns derived numerical workspaces, not
!> conservative fields or constitutive coefficients.
!********************************************************************************

MODULE spatial_operator_2d
    USE parameters_2d, ONLY : idx_totMassEqn, idx_h, idx_T, idx_u, idx_v, dry_thickness_tolerance

    USE parameters_2d, ONLY : wp, n_eqns, n_vars, max_dt, cfl, cfl_policy
    USE diagnostics_2d, ONLY : fatal_error
    USE constitutive_parameters_2d, ONLY : T_ambient
    USE geometry_2d, ONLY : comp_cells_x, comp_cells_y, comp_interfaces_x, comp_interfaces_y, dx, dy, B_cent
    USE state_conversions, ONLY : conservative_to_primitive,primitive_to_conservative
    USE profile_configuration_2d, ONLY : layer_profiles
    USE domain_2d, ONLY : domain_type
    USE reconstruction_2d, ONLY : reconstruction_workspace_type
    USE hyperbolic_2d, ONLY : hyperbolic_workspace_type, add_interlayer_terms
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

    IMPLICIT NONE

    PRIVATE

    !> \brief Numerical backend owned by one model-facing spatial operator.
    !> \details Its private reconstruction/flux workspaces are reused by both
    !>          spatial-term evaluation and the CFL calculation.
    TYPE, PUBLIC :: spatial_operator_type
    PRIVATE
        !> Layer-specific reconstruction and face-trace workspace.
        TYPE(reconstruction_workspace_type) :: reconstruction
        !> Layer-specific hyperbolic HP-PCCU flux and path workspace.
        TYPE(hyperbolic_workspace_type) :: hp_pccu
        !> Enable optional CFL and spatial-operator timing.
        LOGICAL :: profile_enabled=.FALSE.
        !> Number of CFL calls included in spatial profiling.
        INTEGER :: profile_cfl_calls=0
        !> Cumulative CFL evaluation cost [s].
        REAL(wp) :: profile_cfl_seconds=0.0_wp
    CONTAINS
        PROCEDURE, PUBLIC :: initialize => initialize_spatial_operator
        PROCEDURE, PUBLIC :: finalize => finalize_spatial_operator
        PROCEDURE, PUBLIC :: evaluate => evaluate_spatial_operator
        PROCEDURE, PUBLIC :: evaluate_coupled => evaluate_coupled_spatial_operator
        PROCEDURE, PUBLIC :: diagnose_cell => diagnose_spatial_cell
        PROCEDURE, PUBLIC :: diagnose_positivity => diagnose_spatial_positivity
        PROCEDURE, PUBLIC :: front_mass_flux => spatial_front_mass_flux
        PROCEDURE, PUBLIC :: boundary_inventory_rate => spatial_boundary_inventory_rate
        PROCEDURE, PUBLIC :: compute_timestep => compute_spatial_timestep
        PROCEDURE, PUBLIC :: prepare_traces => prepare_spatial_traces
        PROCEDURE, PUBLIC :: accumulate_cfl_cell => spatial_accumulate_cfl_cell
        PROCEDURE, PUBLIC :: limit_from_speeds => spatial_timestep_from_speeds
        PROCEDURE, PUBLIC :: report_cfl_face => report_spatial_cfl_face
        PROCEDURE, PUBLIC :: compute_coupled_timestep => compute_coupled_spatial_timestep
        PROCEDURE, PUBLIC :: prepare_hp_workset => prepare_spatial_hp_workset
    END TYPE spatial_operator_type

CONTAINS

    !> @brief Report oriented HP-PCCU fluxes of a failed spatial cell.
    !> @details Delegate to the prepared HP-PCCU backend. Report one equation's oriented
    !> face and cell-path contributions without modifying the rejected candidate.
    !> @param[in] this Workspace holding the last evaluated spatial fluxes.
    !> @param[in] j Horizontal cell index.
    !> @param[in] k Vertical cell index.
    !> @param[in] eq Conservative equation index.
    SUBROUTINE diagnose_spatial_cell(this,j,k,eq)

        !> Workspace holding the last evaluated spatial fluxes.
        CLASS(spatial_operator_type), INTENT(IN) :: this

        !> Horizontal cell index.
        INTEGER, INTENT(IN) :: j

        !> Vertical cell index.
        INTEGER, INTENT(IN) :: k

        !> Conservative equation index.
        INTEGER, INTENT(IN) :: eq
        CALL this%hp_pccu%diagnose_cell(this%reconstruction,j,k,eq)
    END SUBROUTINE diagnose_spatial_cell

    !> @brief Diagnose the four-face positivity decomposition after a rejected spatial step.
    !> @details Uses the final transport traces and actual coupled face bounds, without
    !> changing fluxes or candidate states. The decomposition assumes a central-upwind
    !> mass flux; dry-donor guards are reported separately by the existing face diagnosis.
    !> @param[in] this Prepared layer-local spatial and reconstruction workspaces.
    !> @param[in] qp_cell Published primitive state in that cell.
    !> @param[in] mass_cell Published conservative mixture mass per unit area.
    !> @param[in] dt Rejected forward-Euler spatial timestep.
    !> @param[in] lower Optional lower-layer spatial operator for L2 base diagnostics.
    !> @param[in] lower_h_cell Lower-layer cell depth for the effective center base.
    !> @param[in] j X-cell index of diagnosed front.
    !> @param[in] k Y-cell index of diagnosed front.
    SUBROUTINE diagnose_spatial_positivity(this,j,k,qp_cell,mass_cell,dt,lower,lower_h_cell)

        !> Prepared layer-local spatial and reconstruction workspaces.
        CLASS(spatial_operator_type), INTENT(IN) :: this

        !> X-cell index of diagnosed front.
        INTEGER, INTENT(IN) :: j

        !> Y-cell index of diagnosed front.
        INTEGER, INTENT(IN) :: k

        !> Published primitive state in that cell.
        REAL(wp), INTENT(IN) :: qp_cell(n_vars)

        !> Published conservative mixture mass per unit area.
        REAL(wp), INTENT(IN) :: mass_cell

        !> Rejected forward-Euler spatial timestep.
        REAL(wp), INTENT(IN) :: dt

        !> Optional lower-layer spatial operator for L2 base diagnostics.
        CLASS(spatial_operator_type), INTENT(IN), OPTIONAL :: lower

        !> Lower-layer cell depth for the effective center base.
        REAL(wp), INTENT(IN), OPTIONAL :: lower_h_cell

        !> Lower-layer free-surface elevations on the current cell's four sides [m].
        REAL(wp) :: base_own(4)

        !> Lower-layer free-surface elevations of the opposite face traces [m].
        REAL(wp) :: base_opposite(4)

        !> Upper-layer base elevation at the current cell centre [m].
        REAL(wp) :: base_center

        !> Unselected reconstructed thicknesses on the four cell sides [m].
        REAL(wp) :: raw_h(4)

        !> Areal masses from the unselected reconstructed traces [kg/m2].
        REAL(wp) :: raw_mass(4)

        !> Mixture densities of the unselected reconstructed traces [kg/m3].
        REAL(wp) :: raw_density(4)

        !> Mixture densities of the selected transport traces [kg/m3].
        REAL(wp) :: selected_density(4)

        !> Selected transport thickness on the four cell sides [m].
        REAL(wp) :: h(4)

        !> Areal masses from the selected transport traces [kg/m2].
        REAL(wp) :: mass_face(4)

        !> Signed normal velocities of the cell's own face traces [m/s].
        REAL(wp) :: u(4)

        !> Nonpositive characteristic bounds on the four cell sides [m/s].
        REAL(wp) :: am(4)

        !> Nonnegative characteristic bounds on the four cell sides [m/s].
        REAL(wp) :: ap(4)

        !> Weights multiplying the current cell's face inventories in the positivity diagnostic [-].
        REAL(wp) :: coefficient(4)

        !> Selected transport depths of the opposite face traces [m].
        REAL(wp) :: h_neighbor(4)

        !> Areal masses of the opposite face traces [kg/m2].
        REAL(wp) :: mass_neighbor(4)

        !> Signed normal velocities of the opposite face traces [m/s].
        REAL(wp) :: u_neighbor(4)

        !> Weights multiplying opposite face inventories in the positivity diagnostic [-].
        REAL(wp) :: coefficient_neighbor(4)

        !> Time-step to cell-spacing ratio for each face orientation [s/m].
        REAL(wp) :: dt_over_spacing(4)

        !> Primitive state of the current face trace.
        REAL(wp) :: qp_face(n_vars)

        !> Conservative map of the current face trace.
        REAL(wp) :: q_face(n_vars)

        !> Difference between the one-sided characteristic bounds [m/s].
        REAL(wp) :: denominator

        !> Advective profile coefficients in conservative equation order [-].
        REAL(wp) :: corrections(n_vars)

        !> Normal velocity corrected by the mass profile coefficient [m/s].
        REAL(wp) :: mass_velocity(4)

        !> Corrected normal mass-transport velocity on the opposite side [m/s].
        REAL(wp) :: neighbor_mass_velocity(4)

        !> Arithmetic mean of the four selected own-side thicknesses [m].
        REAL(wp) :: average_h

        !> Arithmetic mean of the four selected own-side areal masses [kg/m2].
        REAL(wp) :: average_mass

        !> Whether the local state or map was accepted.
        LOGICAL :: accepted

        !> Whether the diagnostic face coefficients can be formed.
        LOGICAL :: valid_coefficients

        !> Index of the west, east, south or north cell side.
        INTEGER :: side

        ! W,E,S,N are cell-owned traces; L/R and B/T name face sides.
        h(1)=this%reconstruction%h_selected_interfaceR(j,k)
        h(2)=this%reconstruction%h_selected_interfaceL(j+1,k)
        h(3)=this%reconstruction%h_selected_interfaceT(j,k)
        h(4)=this%reconstruction%h_selected_interfaceB(j,k+1)
        u(1)=this%reconstruction%qp_adv_interfaceR(idx_u,j,k)
        u(2)=this%reconstruction%qp_adv_interfaceL(idx_u,j+1,k)
        u(3)=this%reconstruction%qp_adv_interfaceT(idx_v,j,k)
        u(4)=this%reconstruction%qp_adv_interfaceB(idx_v,j,k+1)
        am(1)=this%hp_pccu%a_interface_xNeg(j,k)
        am(2)=this%hp_pccu%a_interface_xNeg(j+1,k)
        am(3)=this%hp_pccu%a_interface_yNeg(j,k)
        am(4)=this%hp_pccu%a_interface_yNeg(j,k+1)
        ap(1)=this%hp_pccu%a_interface_xPos(j,k)
        ap(2)=this%hp_pccu%a_interface_xPos(j+1,k)
        ap(3)=this%hp_pccu%a_interface_yPos(j,k)
        ap(4)=this%hp_pccu%a_interface_yPos(j,k+1)
        dt_over_spacing=[dt/dx,dt/dx,dt/dy,dt/dy]

        mass_face=0.0_wp
        mass_neighbor=0.0_wp
        mass_velocity=u
        neighbor_mass_velocity=0.0_wp
        DO side=1,4
            IF (side==1) qp_face=this%reconstruction%qp_adv_interfaceR(:,j,k)
            IF (side==2) qp_face=this%reconstruction%qp_adv_interfaceL(:,j+1,k)
            IF (side==3) qp_face=this%reconstruction%qp_adv_interfaceT(:,j,k)
            IF (side==4) qp_face=this%reconstruction%qp_adv_interfaceB(:,j,k+1)
            qp_face(idx_h)=h(side)
            IF (h(side)>0.0_wp) THEN
                CALL primitive_to_conservative(qp_face,q_face,accepted,                                                &
                    profile=layer_profiles(this%reconstruction%layer)%table,coefficients=corrections)
                IF (accepted) THEN
                    mass_face(side)=q_face(idx_totMassEqn)
                    mass_velocity(side)=u(side)*corrections(idx_totMassEqn)
                ELSE
                    WRITE(*,'(A,I0)') 'KP_POSITIVITY face_conversion_rejected side=',side
                END IF
            END IF

            IF (side==1) THEN
                qp_face=this%reconstruction%qp_adv_interfaceL(:,j,k)
                h_neighbor(side)=this%reconstruction%h_selected_interfaceL(j,k)
                u_neighbor(side)=qp_face(idx_u)
            ELSEIF (side==2) THEN
                qp_face=this%reconstruction%qp_adv_interfaceR(:,j+1,k)
                h_neighbor(side)=this%reconstruction%h_selected_interfaceR(j+1,k)
                u_neighbor(side)=qp_face(idx_u)
            ELSEIF (side==3) THEN
                qp_face=this%reconstruction%qp_adv_interfaceB(:,j,k)
                h_neighbor(side)=this%reconstruction%h_selected_interfaceB(j,k)
                u_neighbor(side)=qp_face(idx_v)
            ELSE
                qp_face=this%reconstruction%qp_adv_interfaceT(:,j,k+1)
                h_neighbor(side)=this%reconstruction%h_selected_interfaceT(j,k+1)
                u_neighbor(side)=qp_face(idx_v)
            END IF
            qp_face(idx_h)=h_neighbor(side)
            neighbor_mass_velocity(side)=u_neighbor(side)
            IF (h_neighbor(side)>0.0_wp) THEN
                CALL primitive_to_conservative(qp_face,q_face,accepted,                                                &
                    profile=layer_profiles(this%reconstruction%layer)%table,coefficients=corrections)
                IF (accepted) THEN
                    mass_neighbor(side)=q_face(idx_totMassEqn)
                    neighbor_mass_velocity(side)=u_neighbor(side)*corrections(idx_totMassEqn)
                ELSE
                    WRITE(*,'(A,I0)') 'KP_POSITIVITY neighbor_conversion_rejected side=',side
                END IF
            END IF
        END DO

        raw_h=[this%reconstruction%qp_cellW(idx_h,j,k),this%reconstruction%qp_cellE(idx_h,j,k), &
            this%reconstruction%qp_cellS(idx_h,j,k),this%reconstruction%qp_cellN(idx_h,j,k)]
        raw_mass=0.0_wp
        DO side=1,4
            IF (side==1) qp_face=this%reconstruction%qp_cellW(:,j,k)
            IF (side==2) qp_face=this%reconstruction%qp_cellE(:,j,k)
            IF (side==3) qp_face=this%reconstruction%qp_cellS(:,j,k)
            IF (side==4) qp_face=this%reconstruction%qp_cellN(:,j,k)
            IF (raw_h(side)>0.0_wp) THEN
                CALL primitive_to_conservative(qp_face,q_face,accepted,                                                &
                    profile=layer_profiles(this%reconstruction%layer)%table)
                IF (accepted) raw_mass(side)=q_face(idx_totMassEqn)
            END IF
        END DO
        raw_density=0.0_wp
        selected_density=0.0_wp
        WHERE (raw_h>0.0_wp) raw_density=raw_mass/MAX(raw_h,TINY(1.0_wp))
        WHERE (h>0.0_wp) selected_density=mass_face/MAX(h,TINY(1.0_wp))
        WRITE(*,'(A,4(ES24.16,1X))') 'KP_TRACE raw_h_W,E,S,N=',raw_h
        WRITE(*,'(A,4(ES24.16,1X))') 'KP_TRACE raw_mass_W,E,S,N=',raw_mass
        WRITE(*,'(A,3(ES24.16,1X))') 'KP_TRACE raw_mass_cell,face_average,difference=', &
            mass_cell,0.25_wp*SUM(raw_mass),0.25_wp*SUM(raw_mass)-mass_cell
        WRITE(*,'(A,4(ES24.16,1X))') 'KP_TRACE raw_density_W,E,S,N=',raw_density
        WRITE(*,'(A,4(ES24.16,1X))') 'KP_TRACE selected_density_W,E,S,N=',selected_density
        IF (PRESENT(lower) .AND. PRESENT(lower_h_cell)) THEN
            IF (this%reconstruction%layer/=2 .OR. lower%reconstruction%layer/=1) &
                ERROR STOP 'Invalid L1/L2 positivity geometry diagnosis'
            base_center=B_cent(j,k)+lower_h_cell
            base_own=[lower%reconstruction%eta_cellW(j,k),lower%reconstruction%eta_cellE(j,k), &
                lower%reconstruction%eta_cellS(j,k),lower%reconstruction%eta_cellN(j,k)]
            base_opposite=[lower%reconstruction%eta_interfaceL(j,k), &
                lower%reconstruction%eta_interfaceR(j+1,k), &
                lower%reconstruction%eta_interfaceB(j,k), &
                lower%reconstruction%eta_interfaceT(j,k+1)]
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_BASE L2_base_W,E,S,N=',base_own
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_BASE opposite_W,E,S,N=',base_opposite
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_BASE jump_opposite_minus_own_W,E,S,N=', &
                base_opposite-base_own
            WRITE(*,'(A,3(ES24.16,1X))') 'KP_BASE center,mean,mean_minus_center=', &
                base_center,0.25_wp*SUM(base_own),0.25_wp*SUM(base_own)-base_center
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_BASE eta2_minus_base_W,E,S,N=', &
                [this%reconstruction%eta_cellW(j,k),this%reconstruction%eta_cellE(j,k), &
                this%reconstruction%eta_cellS(j,k),this%reconstruction%eta_cellN(j,k)]-base_own
        END IF

        average_h=SUM(h)*0.25_wp
        average_mass=SUM(mass_face)*0.25_wp
        WRITE(*,'(A,I0)') 'KP_POSITIVITY layer=',this%reconstruction%layer
        WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY h_W,E,S,N=',h
        WRITE(*,'(A,3(ES24.16,1X))') 'KP_POSITIVITY h_cell,face_average,difference=', &
            qp_cell(idx_h),average_h,average_h-qp_cell(idx_h)
        WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY mass_W,E,S,N=',mass_face
        WRITE(*,'(A,3(ES24.16,1X))') 'KP_POSITIVITY mass_cell,face_average,difference=', &
            mass_cell,average_mass,average_mass-mass_cell
        WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY u_W,E,v_S,N=',u
        WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY a_minus_W,E,S,N=',am
        WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY a_plus_W,E,S,N=',ap
        WRITE(*,'(A,2(ES24.16,1X))') 'KP_POSITIVITY cfl_x,cfl_y=', &
            MAXVAL(dt_over_spacing(1:2)*MAX(ap(1:2),-am(1:2))),                                                        &
            MAXVAL(dt_over_spacing(3:4)*MAX(ap(3:4),-am(3:4)))
        IF (ANY(mass_velocity/=u))                                                                                     &
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY mass_transport_velocity_W,E,S,N=',mass_velocity
        WRITE(*,'(A,4(L1,1X))') 'KP_POSITIVITY speed_encloses_W,E,S,N=', &
            mass_velocity>=am .AND. mass_velocity<=ap

        coefficient=0.0_wp
        coefficient_neighbor=0.0_wp
        valid_coefficients=.TRUE.
        DO side=1,4
            denominator=ap(side)-am(side)
            IF (denominator<=1.0E-14_wp) THEN
                valid_coefficients=.FALSE.
                CYCLE
            END IF
            IF (side==1 .OR. side==3) THEN
                coefficient(side)=0.25_wp-dt_over_spacing(side)*am(side)*(mass_velocity(side)-ap(side))/denominator
                coefficient_neighbor(side)=dt_over_spacing(side)*ap(side)*(neighbor_mass_velocity(side)-am(side))/     &
                    denominator
            ELSE
                coefficient(side)=0.25_wp-dt_over_spacing(side)*ap(side)*(mass_velocity(side)-am(side))/denominator
                coefficient_neighbor(side)=dt_over_spacing(side)*am(side)*(neighbor_mass_velocity(side)-ap(side))/     &
                    denominator
            END IF
        END DO
        IF (valid_coefficients) THEN
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY own_coeff_W,E,S,N=',coefficient
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY own_mass_terms_W,E,S,N=', &
                coefficient*mass_face
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY neighbor_mass_W,E,S,N=',mass_neighbor
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY neighbor_coeff_W,E,S,N=',coefficient_neighbor
            WRITE(*,'(A,4(L1,1X))') 'KP_POSITIVITY neighbor_speed_enclosed_W,E,S,N=', &
                neighbor_mass_velocity>=am .AND. neighbor_mass_velocity<=ap
            WRITE(*,'(A,4(ES24.16,1X))') 'KP_POSITIVITY neighbor_mass_terms_W,E,S,N=', &
                coefficient_neighbor*mass_neighbor
            WRITE(*,'(A,3(ES24.16,1X))') 'KP_POSITIVITY eight_terms,conservation_offset,total=', &
                SUM(coefficient*mass_face)+SUM(coefficient_neighbor*mass_neighbor), &
                mass_cell-average_mass, &
                SUM(coefficient*mass_face)+SUM(coefficient_neighbor*mass_neighbor)+mass_cell-average_mass
        ELSE
            WRITE(*,'(A)') 'KP_POSITIVITY degenerate_face: eight-term split needs branch handling'
        END IF
    END SUBROUTINE diagnose_spatial_positivity

    !> @brief Read the mass flux facing each cell at a selected x-interface.
    !> @details Only used for opt-in diagnostics; never recomputes numerical fluxes.
    !> @param[in] this Owning object.
    !> @param[in] j X-cell index of queried front.
    !> @param[in] k Y-cell index of queried front.
    !> @param[out] flux_left Mass flux at the left cell face.
    !> @param[out] flux_right Mass flux at the right cell face.
    SUBROUTINE spatial_front_mass_flux(this,j,k,flux_left,flux_right)

        !> Owning object.
        CLASS(spatial_operator_type), INTENT(IN) :: this

        !> X-cell index of queried front.
        INTEGER, INTENT(IN) :: j

        !> Y-cell index of queried front.
        INTEGER, INTENT(IN) :: k

        !> Mass flux at the left cell face.
        REAL(wp), INTENT(OUT) :: flux_left

        !> Mass flux at the right cell face.
        REAL(wp), INTENT(OUT) :: flux_right

        IF (j<1 .OR. j>comp_interfaces_x .OR. k<1 .OR. k>comp_cells_y) &
            CALL fatal_error('Front diagnostic face outside computational domain')
        flux_left=this%hp_pccu%G_interface_xL(idx_totMassEqn,j,k)
        flux_right=this%hp_pccu%G_interface_xR(idx_totMassEqn,j,k)
        WRITE(*,'(A,4(ES24.16,1X))') 'FRONT_TRACE selected_hL,hR,etaL,etaR=', &
            this%reconstruction%h_selected_interfaceL(j,k), &
            this%reconstruction%h_selected_interfaceR(j,k), &
            this%reconstruction%eta_interfaceL(j,k),this%reconstruction%eta_interfaceR(j,k)
        WRITE(*,'(A,4(ES24.16,1X))') 'FRONT_TRACE reconstructed_hL,hR,uL,uR=', &
            this%reconstruction%qp_adv_interfaceL(idx_h,j,k), &
            this%reconstruction%qp_adv_interfaceR(idx_h,j,k), &
            this%reconstruction%qp_adv_interfaceL(idx_u,j,k), &
            this%reconstruction%qp_adv_interfaceR(idx_u,j,k)
        WRITE(*,'(A,4(ES24.16,1X))') 'FRONT_TRACE h_froudeL,h_froudeR,a_minus,a_plus=', &
            this%reconstruction%h_froude_interfaceL(j,k), &
            this%reconstruction%h_froude_interfaceR(j,k), &
            this%hp_pccu%a_interface_xNeg(j,k),this%hp_pccu%a_interface_xPos(j,k)
    END SUBROUTINE spatial_front_mass_flux

    !> @brief Integrate existing boundary fluxes of mass and sensible heat.
    !> @details Follow compact face lists, not stale inactive face storage.
    !> Use the oriented face values of the cell residual and omit degenerate axes.
    !> @param[in] this Spatial operator holding evaluated HP-PCCU fluxes.
    !> @param[in] domain Shared active face worklists of the spatial evaluation.
    !> @param[out] rate Signed inward inventory rate [kg/s, J/s].
    SUBROUTINE spatial_boundary_inventory_rate(this,domain,rate)
        USE parameters_2d, ONLY : idx_engyEqn

        !> Spatial operator holding evaluated HP-PCCU fluxes.
        CLASS(spatial_operator_type), INTENT(IN) :: this

        !> Shared active face worklists of the spatial evaluation.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Signed inward inventory rate [kg/s, J/s].
        REAL(wp), INTENT(OUT) :: rate(2)

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Mass and energy conservative equation indices selected for the boundary ledger.
        INTEGER :: eq(2)

        eq=[idx_totMassEqn,idx_engyEqn]
        rate=0.0_wp

        IF (comp_cells_x>1) THEN
            DO l=1,domain%solve_interfaces_x
                j=domain%j_stag_x(l)
                k=domain%k_stag_x(l)
                IF (j==1) rate=rate+dy*this%hp_pccu%G_interface_xR(eq,j,k)
                IF (j==comp_interfaces_x) rate=rate-dy*this%hp_pccu%G_interface_xL(eq,j,k)
            END DO
        END IF

        IF (comp_cells_y>1) THEN
            DO l=1,domain%solve_interfaces_y
                j=domain%j_stag_y(l)
                k=domain%k_stag_y(l)
                IF (k==1) rate=rate+dx*this%hp_pccu%G_interface_yT(eq,j,k)
                IF (k==comp_interfaces_y) rate=rate-dx*this%hp_pccu%G_interface_yB(eq,j,k)
            END DO
        END IF
    END SUBROUTINE spatial_boundary_inventory_rate

    !> \brief Initialize the reconstruction and KT flux workspace.
    !> @details Validate the selected material layer (default L1), initialize both owned
    !> workspaces and enable the hydrostatic pressure clamp only for L2. Read
    !> optional phase-timing controls during setup.
    !>
    !> \param[in,out] this Spatial operator owning reconstruction and HP-PCCU backend storage.
    !> @param[in] layer Optional material layer slot (1 or 2); omitted means legacy L1 behavior.

    SUBROUTINE initialize_spatial_operator( this, layer )

        !> Spatial operator owning reconstruction and HP-PCCU backend storage.
        CLASS(spatial_operator_type), INTENT(INOUT) :: this

        !> Optional material layer slot (1 or 2); omitted means legacy L1 behavior.
        INTEGER, INTENT(IN), OPTIONAL :: layer

        !> Layer assigned to the spatial-operator workspace.
        INTEGER :: selected_layer

        BLOCK

            !> Environment-variable text read at initialization.
            CHARACTER(LEN=8) :: value

            !> Status code returned by the current operation.
            INTEGER :: status
            value=''
            CALL GET_ENVIRONMENT_VARIABLE('IMEX_PROFILE_LIE',value,STATUS=status)
            this%profile_enabled=status==0 .AND. TRIM(value)=='1'
        END BLOCK
        selected_layer=1
        IF (PRESENT(layer)) selected_layer=layer
        IF (selected_layer<1 .OR. selected_layer>2) CALL fatal_error('Invalid spatial layer slot')

        CALL this%reconstruction%initialize(layer=selected_layer)
        CALL this%hp_pccu%initialize(clamp_buoyant_pressure=selected_layer==2)

    END SUBROUTINE initialize_spatial_operator

    !******************************************************************************
    !> \brief Evaluate the complete explicit spatial term on the active domain.
    !> @details Delegate the complete residual to HP-PCCU on the supplied compact workset.
    !> Reuse prepared traces only when explicitly requested and still valid. L2
    !> requires both the lower operator and lower depth; a single layer may pass
    !> deposit fields for analytic lava moments. The sign is Q_t+term=sources.
    !>
    !> The returned term includes conservative interface transport and the
    !> cell/interface path contributions assembled by HP-PCCU.  Its sign follows
    !> q_t + spatial_term = local_sources.
    !>
    !> \param[in,out] this Spatial operator owning reconstruction and HP-PCCU backend storage.
    !> \param[in] qp Canonical physical states: h, hu, hv, T, component mass fractions, then
    !> appended
    !>               u and v.
    !> \param[out] spatial_term Complete explicit spatial term with sign
    !>                          q_t+spatial_term=local_sources.
    !> \param[in] time Current simulation time [s].
    !> \param[in] domain Active-cell/face lists and reconstruction halo for this simulation.
    !>
    !> \note The sign convention is q_t+spatial_term=local_sources; hydrostatic pressure/topography
    !>       are already included through path terms.
    !******************************************************************************

    !> @param[in] reuse_cfl_traces Flag allowing reuse of CFL reconstruction traces.
    !> @param[in] lower_operator L1 workspace providing coupled L2 pressure data.
    !> @param[in] h_lower Lower-layer depth.
    !> @param[in] deposit_depth Optional canonical cell deposit thickness [m].
    !> @param[in] deposit_energy Optional canonical cell deposit sensible energy [J/m2].
    SUBROUTINE evaluate_spatial_operator( this, qp, spatial_term, time, domain,                                        &
        reuse_cfl_traces, lower_operator, h_lower,deposit_depth,deposit_energy )

        !> Spatial operator owning reconstruction and HP-PCCU backend storage.
        CLASS(spatial_operator_type), INTENT(INOUT) :: this

        !> Canonical physical states: h, hu, hv, T, component mass fractions, then appended u and v.
        REAL(wp), INTENT(IN) :: qp(n_vars,comp_cells_x,comp_cells_y)

        !> Complete explicit spatial term with sign q_t+spatial_term=local_sources.
        REAL(wp), INTENT(OUT) :: spatial_term(n_eqns,comp_cells_x,comp_cells_y)

        !> Current simulation time [s].
        REAL(wp), INTENT(IN) :: time

        !> Active-cell/face lists and reconstruction halo for this simulation.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Flag allowing reuse of CFL reconstruction traces.
        LOGICAL, INTENT(IN), OPTIONAL :: reuse_cfl_traces

        !> L1 workspace providing coupled L2 pressure data.
        CLASS(spatial_operator_type), INTENT(IN), OPTIONAL :: lower_operator

        !> Lower-layer depth.
        REAL(wp), INTENT(IN), OPTIONAL :: h_lower(:,:)

        !> Optional canonical cell deposit thickness [m].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_depth(:,:)

        !> Optional canonical cell deposit sensible energy [J/m2].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_energy(:,:)

        IF (PRESENT(lower_operator) .NEQV. PRESENT(h_lower)) &
            ERROR STOP 'Upper-layer spatial evaluation needs L1 operator and thickness'
        IF (PRESENT(lower_operator)) THEN
            IF (this%reconstruction%layer/=2 .OR. lower_operator%reconstruction%layer/=1) &
                ERROR STOP 'Invalid L1/L2 spatial operator pairing'
        END IF

        IF (PRESENT(lower_operator)) THEN
            CALL this%hp_pccu%evaluate_terms( this%reconstruction, qp, spatial_term, &
                time, domain%solve_cells, domain%j_cent, domain%k_cent, &
                domain%solve_interfaces_x, domain%j_stag_x, domain%k_stag_x, &
                domain%solve_interfaces_y, domain%j_stag_y, domain%k_stag_y, &
                reuse_cfl_traces=reuse_cfl_traces,                                                                     &
                lower_recon=lower_operator%reconstruction,h_lower=h_lower)
        ELSE
            CALL this%hp_pccu%evaluate_terms( this%reconstruction, qp, spatial_term,                                   &
                time, domain%solve_cells, domain%j_cent, domain%k_cent,                                                &
                domain%solve_interfaces_x, domain%j_stag_x, domain%k_stag_x,                                           &
                domain%solve_interfaces_y, domain%j_stag_y, domain%k_stag_y,                                           &
                reuse_cfl_traces=reuse_cfl_traces,                                                                     &
                deposit_depth=deposit_depth,deposit_energy=deposit_energy )
        END IF

    END SUBROUTINE evaluate_spatial_operator

    !> @brief Evaluate both HP-PCCU residuals with shared total-depth face bounds.
    !> @details Requires up-to-date L1/L2 reconstruction and hydrostatic
    !> coefficients from CFL passes on the SAME union workset. Reuses both
    !> layer operators and adds the interlayer terms once; no second engine.
    !> The production two-layer path uses the total-depth envelope conditionally;
    !> it is not a full coupled eigenvalue or shear-hyperbolicity solver. See
    !> docs/TWO_LAYER_HYPERBOLICITY.md for its scope and limitations.
    !> @param[in,out] this Prepared lower-layer spatial operator.
    !> @param[in,out] upper Prepared upper-layer spatial operator.
    !> @param[in] time Explicit stage time [s].
    !> @param[in] domain Shared OR cell, face and HP reconstruction workset.
    !> @param[out] dt Optional preliminary shared CFL timestep [s].
    !> @param[in] qp1 Layer-one primitive state.
    !> @param[in] qp2 Layer-two primitive state.
    !> @param[out] term1 Layer-one spatial terms.
    !> @param[out] term2 Layer-two spatial terms.
    SUBROUTINE evaluate_coupled_spatial_operator(this,upper,qp1,qp2,term1,term2,time,domain,dt)

        !> Prepared lower-layer spatial operator.
        CLASS(spatial_operator_type), INTENT(INOUT) :: this

        !> Prepared upper-layer spatial operator.
        CLASS(spatial_operator_type), INTENT(INOUT) :: upper

        !> Layer-one primitive state.
        REAL(wp), INTENT(IN) :: qp1(n_vars,comp_cells_x,comp_cells_y)

        !> Layer-two primitive state.
        REAL(wp), INTENT(IN) :: qp2(n_vars,comp_cells_x,comp_cells_y)

        !> Layer-one spatial terms.
        REAL(wp), INTENT(OUT) :: term1(n_eqns,comp_cells_x,comp_cells_y)

        !> Layer-two spatial terms.
        REAL(wp), INTENT(OUT) :: term2(n_eqns,comp_cells_x,comp_cells_y)

        !> Explicit stage time [s].
        REAL(wp), INTENT(IN) :: time

        !> Shared OR cell, face and HP reconstruction workset.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Optional preliminary shared CFL timestep [s].
        REAL(wp), INTENT(OUT), OPTIONAL :: dt

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        IF (this%reconstruction%layer/=1 .OR. upper%reconstruction%layer/=2) &
            ERROR STOP 'Coupled spatial operator requires ordered L1/L2'

        ! Hydrostatic gamma coefficients were cached by each isolated
        ! reconstruction pass; overwrite only the characteristic bounds.
        CALL this%hp_pccu%evaluate_total_depth_speeds(this%reconstruction,upper%reconstruction, &
            domain%solve_interfaces_x,domain%j_stag_x,domain%k_stag_x, &
            domain%solve_interfaces_y,domain%j_stag_y,domain%k_stag_y,upper%hp_pccu)

        ! Both backends use the same coupled speeds only on active faces.
        ! Do not copy unrelated inactive grid entries at every timestep.
        ! Keep hydrostatic Gamma and reconstructed geometry layer-local.
        DO l=1,domain%solve_interfaces_x
            j=domain%j_stag_x(l)
            k=domain%k_stag_x(l)
            upper%hp_pccu%a_interface_xNeg(j,k)=this%hp_pccu%a_interface_xNeg(j,k)
            upper%hp_pccu%a_interface_xPos(j,k)=this%hp_pccu%a_interface_xPos(j,k)
        END DO
        DO l=1,domain%solve_interfaces_y
            j=domain%j_stag_y(l)
            k=domain%k_stag_y(l)
            upper%hp_pccu%a_interface_yNeg(j,k)=this%hp_pccu%a_interface_yNeg(j,k)
            upper%hp_pccu%a_interface_yPos(j,k)=this%hp_pccu%a_interface_yPos(j,k)
        END DO

        IF (PRESENT(dt)) THEN
            CALL this%compute_coupled_timestep(domain, &
                this%hp_pccu%a_interface_xNeg,this%hp_pccu%a_interface_xPos, &
                this%hp_pccu%a_interface_yNeg,this%hp_pccu%a_interface_yPos,dt)
        ELSEIF (cfl/=-1.0_wp) THEN
            ! The production timestep now reduces CFL after the residual,
            ! but retains the original coupled-speed validation before fluxes.
            CALL validate_coupled_speed_bounds(domain, &
                this%hp_pccu%a_interface_xNeg,this%hp_pccu%a_interface_xPos, &
                this%hp_pccu%a_interface_yNeg,this%hp_pccu%a_interface_yPos)
        END IF

        ! Use the two previously prepared reconstructions, without rebuilding
        ! the faces and undoing the common characteristic bounds.
        CALL this%evaluate(qp1,term1,time,domain,reuse_cfl_traces=.TRUE.)
        CALL upper%evaluate(qp2,term2,time,domain,reuse_cfl_traces=.TRUE., &
            lower_operator=this,h_lower=qp1(1,:,:))

        CALL add_interlayer_terms(this%reconstruction,upper%reconstruction,upper%hp_pccu, &
            term1,term2,domain%solve_mask,domain%solve_cells,domain%j_cent,domain%k_cent,qp2, &
            domain%solve_interfaces_x,domain%j_stag_x,domain%k_stag_x, &
            domain%solve_interfaces_y,domain%j_stag_y,domain%k_stag_y, &
            this%hp_pccu%a_interface_xNeg,this%hp_pccu%a_interface_xPos, &
            this%hp_pccu%a_interface_yNeg,this%hp_pccu%a_interface_yPos)
    END SUBROUTINE evaluate_coupled_spatial_operator


    !> @brief Prepare primitive halos, HP traces and face speeds without selecting dt.
    !> @details Decode the reconstruction halo from conservative cells using the
    !> selected layer profile and ambient dry convention. Finish HP traces and
    !> selected depths before computing speeds. L2 requires completed L1 side
    !> bases. Downstream kernels reuse these finalized states.
    !> @param[in,out] this Owns the canonical reconstruction and face-speed workspace.
    !> @param[in] q Cell-centered conservative state.
    !> @param[in,out] qp Refreshed primitive state and reconstruction halo.
    !> @param[in] time Beginning of the spatial stage [s].
    !> @param[in] domain Shared active cell and face workset.
    !> @param[in] lower_operator Optional prepared lower layer for L2 reconstruction.
    !> @param[in] h_lower Optional L1 cell depth paired with lower_operator.
    !> @param[in] deposit_depth Optional canonical cell deposit thickness [m].
    !> @param[in] deposit_energy Optional canonical cell deposit sensible energy [J/m2].
    SUBROUTINE prepare_spatial_traces(this,q,qp,time,domain,lower_operator,h_lower,                                    &
        deposit_depth,deposit_energy)

        !> Owns the canonical reconstruction and face-speed workspace.
        CLASS(spatial_operator_type), INTENT(INOUT) :: this

        !> Cell-centered conservative state.
        REAL(wp), INTENT(IN) :: q(n_vars,comp_cells_x,comp_cells_y)

        !> Refreshed primitive state and reconstruction halo.
        REAL(wp), INTENT(INOUT) :: qp(n_vars,comp_cells_x,comp_cells_y)

        !> Beginning of the spatial stage [s].
        REAL(wp), INTENT(IN) :: time

        !> Shared active cell and face workset.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Optional prepared lower layer for L2 reconstruction.
        CLASS(spatial_operator_type), INTENT(IN), OPTIONAL :: lower_operator

        !> Optional L1 cell depth paired with lower_operator.
        REAL(wp), INTENT(IN), OPTIONAL :: h_lower(:,:)

        !> Optional canonical cell deposit thickness [m].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_depth(:,:)

        !> Optional canonical cell deposit sensible energy [J/m2].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_energy(:,:)

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Diagnostic dynamic pressure recovered from the synchronized state [Pa].
        REAL(wp) :: dynamic_pressure

        !> Whether the conservative/primitive conversion accepted the state.
        LOGICAL :: conversion_ok

        !> Whether a required state conversion failed.
        LOGICAL :: conversion_failed

        ! Refresh wet cells and the dry halo: the HP stencil reads beyond solve_cells.
        ! The end-of-loop barrier makes every cache entry available to reconstruction.
        conversion_failed=.FALSE.
        !$OMP PARALLEL DO PRIVATE(j,k,dynamic_pressure,conversion_ok) REDUCTION(.OR.:conversion_failed)
        DO l = 1, domain%reconstruction_cells
            j = domain%j_reconstruction(l)
            k = domain%k_reconstruction(l)

            IF ( q(idx_totMassEqn,j,k) .GT. 0.0_wp ) THEN
                CALL conservative_to_primitive(q(:,j,k),qp(:,j,k),accepted=conversion_ok, &
                    p_dyn=dynamic_pressure,profile=layer_profiles(this%reconstruction%layer)%table)
                IF (.NOT.conversion_ok) conversion_failed=.TRUE.
            ELSE
                qp(:,j,k) = 0.0_wp
                qp(idx_T,j,k) = T_ambient

            END IF

        END DO
        !$OMP END PARALLEL DO
        IF (conversion_failed) CALL fatal_error('CFL reconstruction conversion rejected')

        ! Preserve the existing single-layer reconstruction path unchanged.
        ! Upper-layer traces use the already prepared L1 HP surfaces as local
        ! cell-side bases; this does not yet implement coupled eigenvalues.
        IF (PRESENT(lower_operator) .NEQV. PRESENT(h_lower)) &
            ERROR STOP 'Upper-layer CFL requires lower operator and thickness'
        IF (PRESENT(lower_operator)) THEN
            IF (this%reconstruction%layer/=2 .OR. lower_operator%reconstruction%layer/=1) &
                ERROR STOP 'Invalid layer pairing in upper-layer CFL'
            CALL this%reconstruction%reconstruct(qp,time,domain%solve_cells, &
                domain%j_cent,domain%k_cent,.TRUE.,                                                                    &
                lower_recon=lower_operator%reconstruction,h_lower=h_lower)
            CALL this%reconstruction%reconstruct_kt_eta(qp,lower_recon=lower_operator%reconstruction)
        ELSE
            ! CFL speeds must use the same selected advective traces as the spatial operator.
            CALL this%reconstruction%reconstruct( qp, time, domain%solve_cells,                                        &
                domain%j_cent, domain%k_cent,                                                                          &
                .TRUE. )

            ! Match the KT face depths and desingularized velocities used by the
            ! spatial operator before evaluating the CFL wave speeds.
            CALL this%reconstruction%reconstruct_kt_eta( qp )
        END IF

        CALL this%hp_pccu%evaluate_speeds( this%reconstruction,                                                        &
            domain%solve_interfaces_x, domain%j_stag_x, domain%k_stag_x,                                               &
            domain%solve_interfaces_y, domain%j_stag_y, domain%k_stag_y,deposit_depth,deposit_energy )

    END SUBROUTINE prepare_spatial_traces

    !> @brief Accumulate the unchanged four-face characteristic maxima for one cell.
    !> @details Reduce the absolute signed bounds of both faces in each Cartesian direction.
    !> For the paired envelope explicitly omit collapsed axes; otherwise retain
    !> the isolated-layer four-face reduction and its operand order.
    !> @param[in] this Owns the reconstructed face-speed arrays.
    !> @param[in] paired_bounds Skip collapsed axes for the shared coupled envelope.
    !> @param[in] j X-cell index in the active worklist.
    !> @param[in] k Y-cell index in the active worklist.
    !> @param[in,out] max_a_x Maximum x-direction propagation speed.
    !> @param[in,out] max_a_y Maximum y-direction propagation speed.
    SUBROUTINE spatial_accumulate_cfl_cell(this,j,k,max_a_x,max_a_y,paired_bounds)

        !> Owns the reconstructed face-speed arrays.
        CLASS(spatial_operator_type), INTENT(IN) :: this

        !> X-cell index in the active worklist.
        INTEGER, INTENT(IN) :: j

        !> Y-cell index in the active worklist.
        INTEGER, INTENT(IN) :: k

        !> Maximum x-direction propagation speed.
        REAL(wp), INTENT(INOUT) :: max_a_x

        !> Maximum y-direction propagation speed.
        REAL(wp), INTENT(INOUT) :: max_a_y

        !> Skip collapsed axes for the shared coupled envelope.
        LOGICAL, INTENT(IN), OPTIONAL :: paired_bounds

        IF (PRESENT(paired_bounds)) THEN
            IF (paired_bounds) THEN
                IF (comp_cells_x>1) THEN
                    max_a_x=MAX(max_a_x,this%hp_pccu%a_interface_xPos(j,k), &
                        -this%hp_pccu%a_interface_xNeg(j,k), &
                        this%hp_pccu%a_interface_xPos(j+1,k),-this%hp_pccu%a_interface_xNeg(j+1,k))
                END IF
                IF (comp_cells_y>1) THEN
                    max_a_y=MAX(max_a_y,this%hp_pccu%a_interface_yPos(j,k), &
                        -this%hp_pccu%a_interface_yNeg(j,k), &
                        this%hp_pccu%a_interface_yPos(j,k+1),-this%hp_pccu%a_interface_yNeg(j,k+1))
                END IF
                RETURN
            END IF
        END IF
        CALL accumulate_directional_face_speeds(this%hp_pccu,j,k,max_a_x,max_a_y)
    END SUBROUTINE spatial_accumulate_cfl_cell

    !> @brief Validate the coupled face-speed envelopes without reducing CFL.
    !> @details Check active face entries for finiteness and signed orientation before
    !> flux evaluation. This validates the numerical bounds, not reality of the
    !> full coupled characteristic spectrum.
    !> @param[in] domain Shared active face workset.
    !> @param[in] axneg Nonpositive x-normal characteristic bounds [m/s].
    !> @param[in] axpos Nonnegative x-normal characteristic bounds [m/s].
    !> @param[in] ayneg Nonpositive y-normal characteristic bounds [m/s].
    !> @param[in] aypos Nonnegative y-normal characteristic bounds [m/s].
    SUBROUTINE validate_coupled_speed_bounds(domain,axneg,axpos,ayneg,aypos)

        !> Shared active face workset.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Nonpositive x-normal characteristic bounds [m/s].
        REAL(wp), INTENT(IN) :: axneg(comp_interfaces_x,comp_cells_y)

        !> Nonnegative x-normal characteristic bounds [m/s].
        REAL(wp), INTENT(IN) :: axpos(comp_interfaces_x,comp_cells_y)

        !> Nonpositive y-normal characteristic bounds [m/s].
        REAL(wp), INTENT(IN) :: ayneg(comp_cells_x,comp_interfaces_y)

        !> Nonnegative y-normal characteristic bounds [m/s].
        REAL(wp), INTENT(IN) :: aypos(comp_cells_x,comp_interfaces_y)

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        ! Validate each actual face once; inactive array entries are irrelevant.
        DO l=1,domain%solve_interfaces_x
            j=domain%j_stag_x(l)
            k=domain%k_stag_x(l)
            IF (.NOT.ieee_is_finite(axneg(j,k)) .OR. .NOT.ieee_is_finite(axpos(j,k))) &
                CALL fatal_error('Nonfinite coupled x-face wave bound')
            IF (axneg(j,k)>0.0_wp .OR. axpos(j,k)<0.0_wp) &
                CALL fatal_error('Coupled x-face wave bounds have invalid signs')
        END DO

        DO l=1,domain%solve_interfaces_y
            j=domain%j_stag_y(l)
            k=domain%k_stag_y(l)
            IF (.NOT.ieee_is_finite(ayneg(j,k)) .OR. .NOT.ieee_is_finite(aypos(j,k))) &
                CALL fatal_error('Nonfinite coupled y-face wave bound')
            IF (ayneg(j,k)>0.0_wp .OR. aypos(j,k)<0.0_wp) &
                CALL fatal_error('Coupled y-face wave bounds have invalid signs')
        END DO


    END SUBROUTINE validate_coupled_speed_bounds

    !> @brief Convert reduced characteristic maxima to the existing CFL policy bound.
    !> @details Start from max_dt and apply the configured CFL policy to the already
    !> reduced speeds unless CFL=-1 selects prescribed-step operation. No new
    !> reconstruction or characteristic evaluation is required.
    !> @param[in] this Operator whose CFL policy is applied.
    !> @param[out] dt Resulting spatial CFL bound [s].
    !> @param[in] max_a_x Maximum x-direction propagation speed.
    !> @param[in] max_a_y Maximum y-direction propagation speed.
    SUBROUTINE spatial_timestep_from_speeds(this,max_a_x,max_a_y,dt)

        !> Operator whose CFL policy is applied.
        CLASS(spatial_operator_type), INTENT(IN) :: this

        !> Maximum x-direction propagation speed.
        REAL(wp), INTENT(IN) :: max_a_x

        !> Maximum y-direction propagation speed.
        REAL(wp), INTENT(IN) :: max_a_y

        !> Resulting spatial CFL bound [s].
        REAL(wp), INTENT(OUT) :: dt
        dt=max_dt
        IF (cfl/=-1.0_wp) CALL limit_timestep_by_spatial_speeds(max_a_x,max_a_y,dt)
    END SUBROUTINE spatial_timestep_from_speeds

    !> @brief Preserve the existing sampled limiting-face diagnostic.
    !> @details When requested and the x maximum exceeds 100 m/s, find the first active
    !> face attaining it in list order. Report selected depths, endpoint states,
    !> bounds and adjacent cells after the parallel speed reductions.
    !> @param[in] this Layer-specific HP reconstruction and speed caches.
    !> @param[in] q Published conservative field.
    !> @param[in] qp Published primitive field.
    !> @param[in] domain Active face workset.
    !> @param[in] max_a_x Maximum x characteristic speed [m/s].
    !> @param[in] diagnose_max_x_face Optional sampled diagnostic switch.
    SUBROUTINE report_spatial_cfl_face(this,q,qp,domain,max_a_x,diagnose_max_x_face)

        !> Layer-specific HP reconstruction and speed caches.
        CLASS(spatial_operator_type), INTENT(IN) :: this

        !> Published conservative field.
        REAL(wp), INTENT(IN) :: q(n_vars,comp_cells_x,comp_cells_y)

        !> Published primitive field.
        REAL(wp), INTENT(IN) :: qp(n_vars,comp_cells_x,comp_cells_y)

        !> Active face workset.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Maximum x characteristic speed [m/s].
        REAL(wp), INTENT(IN) :: max_a_x

        !> Optional sampled diagnostic switch.
        LOGICAL, INTENT(IN), OPTIONAL :: diagnose_max_x_face

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> X index of the face selected for the CFL diagnostic.
        INTEGER :: face_j

        !> Y index of the face selected for the CFL diagnostic.
        INTEGER :: face_k

        !> Maximum characteristic speed magnitude of the diagnosed face [m/s].
        REAL(wp) :: face_speed

        !> Primitive negative-side trace of the diagnosed face.
        REAL(wp) :: qp_face_l(n_vars)

        !> Primitive positive-side trace of the diagnosed face.
        REAL(wp) :: qp_face_r(n_vars)

        ! Run this serial diagnostic only after all OpenMP speed reductions
        ! have completed. Reuse the exact selected traces and cached bounds.
        IF (PRESENT(diagnose_max_x_face)) THEN
            IF (diagnose_max_x_face .AND. max_a_x>100.0_wp) THEN
                face_j=0
                face_k=0
                DO l=1,domain%solve_interfaces_x
                    j=domain%j_stag_x(l)
                    k=domain%k_stag_x(l)
                    face_speed=MAX(this%hp_pccu%a_interface_xPos(j,k), &
                        -this%hp_pccu%a_interface_xNeg(j,k))
                    IF (face_speed==max_a_x) THEN
                        face_j=j
                        face_k=k
                        EXIT
                    END IF
                END DO
                IF (face_j>0) THEN
                    j=face_j
                    k=face_k
                    qp_face_l=this%reconstruction%qp_adv_interfaceL(:,j,k)
                    qp_face_r=this%reconstruction%qp_adv_interfaceR(:,j,k)
                    qp_face_l(1)=this%reconstruction%h_selected_interfaceL(j,k)
                    qp_face_r(1)=this%reconstruction%h_selected_interfaceR(j,k)
                    IF (qp_face_l(1)<=dry_thickness_tolerance) qp_face_l(idx_u:idx_v)=0.0_wp
                    IF (qp_face_r(1)<=dry_thickness_tolerance) qp_face_r(idx_u:idx_v)=0.0_wp
                    WRITE(*,'(A,2(A,I0),3(A,ES24.16))') 'CFL_X_FACE', &
                        ' j=',j,' k=',k, &
                        ' a_neg=',this%hp_pccu%a_interface_xNeg(j,k), &
                        ' a_pos=',this%hp_pccu%a_interface_xPos(j,k), &
                        ' max_a_x=',max_a_x
                    WRITE(*,'(A,*(ES24.16,1X))') 'CFL_X_FACE left_speed_input=',qp_face_l
                    WRITE(*,'(A,*(ES24.16,1X))') 'CFL_X_FACE right_speed_input=',qp_face_r
                    WRITE(*,'(A,4(A,ES24.16))') 'CFL_X_FACE geometry', &
                        ' selected_h_l=',qp_face_l(1),' selected_h_r=',qp_face_r(1), &
                        ' gamma_l=',this%hp_pccu%gamma_interface_xL(j,k), &
                        ' gamma_r=',this%hp_pccu%gamma_interface_xR(j,k)
                    IF (j>1) THEN
                        WRITE(*,'(A,*(ES24.16,1X))') 'CFL_X_FACE left_center_q=',q(:,j-1,k)
                        WRITE(*,'(A,*(ES24.16,1X))') 'CFL_X_FACE left_center_qp=',qp(:,j-1,k)
                    END IF
                    IF (j<=comp_cells_x) THEN
                        WRITE(*,'(A,*(ES24.16,1X))') 'CFL_X_FACE right_center_q=',q(:,j,k)
                        WRITE(*,'(A,*(ES24.16,1X))') 'CFL_X_FACE right_center_qp=',qp(:,j,k)
                    END IF
                END IF
            END IF
        END IF

    END SUBROUTINE report_spatial_cfl_face

    !******************************************************************************
    !> \brief Refresh the reconstruction states and compute the face-speed CFL timestep.
    !> @details Unless the fixed-step sentinel is selected, refresh primitive halos, HP
    !> traces and isolated face bounds, then reduce directional speed maxima.
    !> Apply the CFL policy and optionally report the limiting face. CFL=-1
    !> returns max_dt directly without preparing traces.
    !>
    !> \param[in,out] this Spatial operator owning reconstruction and HP-PCCU backend storage.
    !> \param[in] q Cell-centered conservative states, indexed as (variable,x-cell,y-cell).
    !> \param[in,out] qp Physical state cache refreshed from q on the reconstruction workset.
    !> \param[in] time Current simulation time [s].
    !> \param[out] dt Returned CFL-limited timestep, bounded by max_dt [s].
    !> \param[in] domain Active-cell/face lists and reconstruction halo for this simulation.
    !> @param[out] max_speed_x Optional maximum x-face characteristic speed for diagnostics [m/s].
    !> @param[out] max_speed_y Optional maximum y-face characteristic speed for diagnostics [m/s].
    !> @param[in] diagnose_max_x_face Print the CFL-limiting x-face and its input states when requested.
    !> @param[in] lower_operator Optional prepared L1 spatial operator; L2 reconstruction only.
    !> @param[in] h_lower Optional lower-layer thickness, paired with lower_operator.
    !> @param[in] deposit_depth Optional canonical cell deposit thickness [m].
    !> @param[in] deposit_energy Optional canonical cell deposit sensible energy [J/m2].
    !> @note The returned CFL still uses isolated-layer characteristic bounds;
    !>       it is not a validated coupled two-layer stability bound.
    !******************************************************************************

    SUBROUTINE compute_spatial_timestep( this, q, qp, time, dt, domain,                                                &
        lower_operator, h_lower, max_speed_x, max_speed_y, diagnose_max_x_face,deposit_depth,deposit_energy )

        !> Spatial operator owning reconstruction and HP-PCCU backend storage.
        CLASS(spatial_operator_type), INTENT(INOUT) :: this

        !> Cell-centered conservative states, indexed as (variable,x-cell,y-cell).
        REAL(wp), INTENT(IN) :: q(n_vars,comp_cells_x,comp_cells_y)

        !> Physical state cache refreshed from q on the reconstruction workset.
        REAL(wp), INTENT(INOUT) :: qp(n_vars,comp_cells_x,comp_cells_y)

        !> Current simulation time [s].
        REAL(wp), INTENT(IN) :: time

        !> Returned CFL-limited timestep, bounded by max_dt [s].
        REAL(wp), INTENT(OUT) :: dt

        !> Active-cell/face lists and reconstruction halo for this simulation.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Optional prepared L1 spatial operator; L2 reconstruction only.
        CLASS(spatial_operator_type), INTENT(IN), OPTIONAL :: lower_operator

        !> Optional lower-layer thickness, paired with lower_operator.
        REAL(wp), INTENT(IN), OPTIONAL :: h_lower(:,:)

        !> Optional maximum x-face characteristic speed for diagnostics [m/s].
        REAL(wp), INTENT(OUT), OPTIONAL :: max_speed_x

        !> Optional maximum y-face characteristic speed for diagnostics [m/s].
        REAL(wp), INTENT(OUT), OPTIONAL :: max_speed_y

        !> Print the CFL-limiting x-face and its input states when requested.
        LOGICAL, INTENT(IN), OPTIONAL :: diagnose_max_x_face

        !> Optional canonical cell deposit thickness [m].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_depth(:,:)

        !> Optional canonical cell deposit sensible energy [J/m2].
        REAL(wp), INTENT(IN), OPTIONAL :: deposit_energy(:,:)

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Maximum magnitude of the x characteristic bounds [m/s].
        REAL(wp) :: max_a_x

        !> Maximum magnitude of the y characteristic bounds [m/s].
        REAL(wp) :: max_a_y

        !> System-clock reading at the start of the timed block.
        INTEGER :: tick

        !> System-clock reading at the end of the timed block.
        INTEGER :: tock

        !> System-clock ticks per second.
        INTEGER :: tick_rate
        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tick,tick_rate)
            this%profile_cfl_calls=this%profile_cfl_calls+1
        END IF

        dt = max_dt
        IF (PRESENT(max_speed_x)) max_speed_x=0.0_wp
        IF (PRESENT(max_speed_y)) max_speed_y=0.0_wp

        ! The sentinel selects the prescribed max_dt without evaluating face speeds.
        IF ( cfl .EQ. -1.0_wp ) THEN
            IF (this%profile_enabled) THEN
                CALL SYSTEM_CLOCK(tock)
                this%profile_cfl_seconds=this%profile_cfl_seconds+REAL(tock-tick,wp)/REAL(tick_rate,wp)
            END IF
            RETURN
        END IF

        CALL this%prepare_traces(q,qp,time,domain,lower_operator,h_lower,                                              &
            deposit_depth,deposit_energy)

        max_a_x = 0.0_wp
        max_a_y = 0.0_wp

        ! Each active cell contributes all of its faces; a global maximum gives
        ! one timestep valid for every participating OpenMP thread.
        !$OMP PARALLEL DO PRIVATE(j,k) REDUCTION(MAX:max_a_x,max_a_y)
        DO l = 1, domain%solve_cells
            j = domain%j_cent(l)
            k = domain%k_cent(l)

            CALL accumulate_directional_face_speeds(this%hp_pccu,j,k, max_a_x,max_a_y)

        END DO
        !$OMP END PARALLEL DO

        CALL this%limit_from_speeds(max_a_x,max_a_y,dt)
        IF (PRESENT(max_speed_x)) max_speed_x=max_a_x
        IF (PRESENT(max_speed_y)) max_speed_y=max_a_y
        CALL this%report_cfl_face(q,qp,domain,max_a_x,diagnose_max_x_face)

        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            this%profile_cfl_seconds=this%profile_cfl_seconds+REAL(tock-tick,wp)/REAL(tick_rate,wp)
        END IF
    END SUBROUTINE compute_spatial_timestep

    !> @brief Limit a timestep using externally validated coupled face-speed bounds.
    !> @details The caller owns the coupled eigensystem, hyperbolicity check
    !> and bounds. The method only reduces the same directional face rates
    !> and applies the unchanged single-layer CFL policy. In particular,
    !> isolated L1/L2 eigenvalues are not substituted for coupled bounds.
    !> @param[in] this Spatial operator carrying the public timestep API.
    !> @param[in] domain Shared OR cell/face workset for the coupled pair.
    !> @param[out] dt Shared CFL-limited timestep [s].
    !> @param[in] axneg Negative x-face wave-speed array [m/s].
    !> @param[in] axpos Positive x-face wave-speed array [m/s].
    !> @param[in] ayneg Negative y-face wave-speed array [m/s].
    !> @param[in] aypos Positive y-face wave-speed array [m/s].
    SUBROUTINE compute_coupled_spatial_timestep(this,domain,axneg,axpos,ayneg,aypos,dt)

        !> Spatial operator carrying the public timestep API.
        CLASS(spatial_operator_type), INTENT(IN) :: this

        !> Shared OR cell/face workset for the coupled pair.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Negative x-face wave-speed array [m/s].
        REAL(wp), INTENT(IN) :: axneg(comp_interfaces_x,comp_cells_y)

        !> Positive x-face wave-speed array [m/s].
        REAL(wp), INTENT(IN) :: axpos(comp_interfaces_x,comp_cells_y)

        !> Negative y-face wave-speed array [m/s].
        REAL(wp), INTENT(IN) :: ayneg(comp_cells_x,comp_interfaces_y)

        !> Positive y-face wave-speed array [m/s].
        REAL(wp), INTENT(IN) :: aypos(comp_cells_x,comp_interfaces_y)

        !> Shared CFL-limited timestep [s].
        REAL(wp), INTENT(OUT) :: dt

        !> Maximum magnitude of the x characteristic bounds [m/s].
        REAL(wp) :: max_a_x

        !> Maximum magnitude of the y characteristic bounds [m/s].
        REAL(wp) :: max_a_y

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        dt=max_dt
        IF (cfl==-1.0_wp) RETURN

        CALL validate_coupled_speed_bounds(domain,axneg,axpos,ayneg,aypos)

        max_a_x=0.0_wp
        max_a_y=0.0_wp
        ! Reduce only resolved directions from the supplied shared face bounds.
        DO l=1,domain%solve_cells
            j=domain%j_cent(l)
            k=domain%k_cent(l)
            ! Match the four-face rate and MAX operand order of the L1 CFL.
            IF (comp_cells_x>1) THEN
                max_a_x=MAX(max_a_x,axpos(j,k),-axneg(j,k), &
                    axpos(j+1,k),-axneg(j+1,k))
            END IF
            IF (comp_cells_y>1) THEN
                max_a_y=MAX(max_a_y,aypos(j,k),-ayneg(j,k), &
                    aypos(j,k+1),-ayneg(j,k+1))
            END IF
        END DO

        CALL limit_timestep_by_spatial_speeds(max_a_x,max_a_y,dt)
    END SUBROUTINE compute_coupled_spatial_timestep

    !> @brief Apply the canonical CFL policy to maximum directional wave speeds.
    !> @details Cap the configured CFL number at 0.25. For directional_min, limit
    !> dt separately by each positive directional speed. For combined, use
    !> CFL/(a_x/dx+a_y/dy) in 2D and preserve the original division order in 1D.
    !> Zero propagation imposes no extra bound; an invalid policy is fatal.
    !> @param[in,out] dt Existing maximum permitted timestep [s].
    !> @param[in] max_a_x Maximum x-direction propagation speed.
    !> @param[in] max_a_y Maximum y-direction propagation speed.
    SUBROUTINE limit_timestep_by_spatial_speeds(max_a_x,max_a_y,dt)

        !> Maximum x-direction propagation speed.
        REAL(wp), INTENT(IN) :: max_a_x

        !> Maximum y-direction propagation speed.
        REAL(wp), INTENT(IN) :: max_a_y

        !> Existing maximum permitted timestep [s].
        REAL(wp), INTENT(INOUT) :: dt

        !> Courant factor capped by the active spatial discretization [-].
        REAL(wp) :: cfl_spatial

        !> Sum of directional characteristic speeds divided by their cell spacings [1/s].
        REAL(wp) :: propagation_rate

        cfl_spatial = cfl
        cfl_spatial = MIN(cfl_spatial,0.25_wp)

        SELECT CASE (TRIM(cfl_policy))
        CASE ('directional_min')
            IF ( max_a_x .GT. 0.0_wp ) dt = MIN(dt,cfl_spatial*dx/max_a_x)
            IF ( max_a_y .GT. 0.0_wp ) dt = MIN(dt,cfl_spatial*dy/max_a_y)
        CASE ('combined')
            ! Use the legacy division order in 1D: mathematical equivalence alone
            ! would allow a one-ulp difference from cfl/(lambda/dx).
            IF ( comp_cells_y .EQ. 1 ) THEN
                IF ( comp_cells_x .GT. 1 .AND. max_a_x .GT. 0.0_wp ) dt = MIN(dt,cfl_spatial*dx/max_a_x)
            ELSEIF ( comp_cells_x .EQ. 1 ) THEN
                IF ( max_a_y .GT. 0.0_wp ) dt = MIN(dt,cfl_spatial*dy/max_a_y)
            ELSE
                propagation_rate = max_a_x/dx + max_a_y/dy
                IF ( propagation_rate .GT. 0.0_wp ) dt = MIN(dt,cfl_spatial/propagation_rate)

            END IF
        CASE DEFAULT
            ! Also protect callers that configure the module without input I/O.
            CALL fatal_error('CFL_POLICY must be directional_min or combined')

        END SELECT
    END SUBROUTINE limit_timestep_by_spatial_speeds

    !> \brief Include all four reconstructed face speeds for one active cell.
    !> \details The MAX operand order is kept identical to the original CFL loop.
    !> \param[in] speeds Reconstructed face-speed arrays.
    !> \param[in] j X index of the active cell.
    !> \param[in] k Y index of the active cell.
    !> \param[in,out] max_a_x Maximum outward wave speed in x.
    !> \param[in,out] max_a_y Maximum outward wave speed in y.
    SUBROUTINE accumulate_directional_face_speeds(speeds,j,k,max_a_x,max_a_y)

        !> Reconstructed face-speed arrays.
        CLASS(hyperbolic_workspace_type), INTENT(IN) :: speeds

        !> X index of the active cell.
        INTEGER, INTENT(IN) :: j

        !> Y index of the active cell.
        INTEGER, INTENT(IN) :: k

        !> Maximum outward wave speed in x.
        REAL(wp), INTENT(INOUT) :: max_a_x

        !> Maximum outward wave speed in y.
        REAL(wp), INTENT(INOUT) :: max_a_y

        max_a_x = MAX(max_a_x,                                                                                         &
            speeds%a_interface_xPos(j,k),                                                                              &
            -speeds%a_interface_xNeg(j,k),                                                                             &
            speeds%a_interface_xPos(j+1,k),                                                                            &
            -speeds%a_interface_xNeg(j+1,k))

        max_a_y = MAX(max_a_y,                                                                                         &
            speeds%a_interface_yPos(j,k),                                                                              &
            -speeds%a_interface_yNeg(j,k),                                                                             &
            speeds%a_interface_yPos(j,k+1),                                                                            &
            -speeds%a_interface_yNeg(j,k+1))
    END SUBROUTINE accumulate_directional_face_speeds

    !> \brief Release the reconstruction and KT flux workspace.
    !> @details Report optional cumulative CFL and HP-PCCU phase timings, then release
    !> the owned hyperbolic and reconstruction workspaces. Nested timings are
    !> not independent additive runtime categories.
    !>
    !> \param[in,out] this Spatial operator owning reconstruction and HP-PCCU backend storage.

    SUBROUTINE finalize_spatial_operator( this )

        !> Spatial operator owning reconstruction and HP-PCCU backend storage.
        CLASS(spatial_operator_type), INTENT(INOUT) :: this

        IF (this%profile_enabled) THEN
            WRITE(*,'(A,I0,A,ES15.7)') 'LIE_PROFILE cfl_calls=',this%profile_cfl_calls, &
                ' seconds=',this%profile_cfl_seconds
            WRITE(*,'(A,I0)') 'LIE_PROFILE spatial_calls=',this%hp_pccu%profile_calls
            WRITE(*,'(A,ES15.7)') 'LIE_PROFILE reconstruction_seconds=',this%hp_pccu%profile_reconstruction
            WRITE(*,'(A,ES15.7)') 'LIE_PROFILE flux_and_paths_seconds=',this%hp_pccu%profile_flux
            WRITE(*,'(A,ES15.7)') 'LIE_PROFILE assembly_seconds=',this%hp_pccu%profile_assembly
        END IF
        CALL this%hp_pccu%finalize
        CALL this%reconstruction%finalize

    END SUBROUTINE finalize_spatial_operator

    !> @brief Reuse the HP workset prepared by the active-domain refresh.
    !> @details Forward the active domain's compact HP list to the layer reconstruction
    !> workspace without rebuilding its neighbour membership.
    !> @param[in,out] this Spatial operator and owned reconstruction workset.
    !> @param[in] domain Active-domain worklist supplying HP workset indices.
    SUBROUTINE prepare_spatial_hp_workset(this, domain)

        !> Spatial operator and owned reconstruction workset.
        CLASS(spatial_operator_type), INTENT(INOUT) :: this

        !> Active-domain worklist supplying HP workset indices.
        CLASS(domain_type), INTENT(IN) :: domain
        CALL this%reconstruction%prepare_hp_workset(                                                                   &
            domain%hp_eta_cells, domain%hp_eta_j, domain%hp_eta_k)
    END SUBROUTINE prepare_spatial_hp_workset

END MODULE spatial_operator_2d
