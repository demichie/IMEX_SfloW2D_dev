!> @file init_2d.f90
!> @brief Initial conservative-state construction and temporary raster ownership.
!> @details Connects startup geometry and material configuration to the canonical
!> state conversion API for dry and collapsing-volume configurations.

!********************************************************************************
!> @brief Construct dry and collapsing-volume initial conservative states.
!> @details Own temporary initial-thickness and erodible-layer rasters until
!> the initial conservative state and substrate have been assembled. For a
!> collapsing volume, use the geometry of the circular footprint and the
!> canonical mixture and profile-aware state conversion to initialize layer 1.
!> Restart and raster input processing are coordinated separately by the I/O module.
!********************************************************************************

MODULE init_2d

    USE parameters_2d, ONLY : wp
    USE parameters_2d, ONLY : verbose_level
    USE parameters_2d, ONLY : n_solid , n_add_gas
    USE parameters_2d, ONLY : n_stoch_vars , n_pore_vars
    USE state_fields, ONLY : state_type

    IMPLICIT none


    !> Temporary initial flow thickness raster [m], indexed by computational cell.
    REAL(wp), ALLOCATABLE :: thickness_init(:,:)

    !> Initial thickness of erodible layer (solid+voids)
    REAL(wp), ALLOCATABLE :: erodible_init(:,:)

CONTAINS

    ! Initial raster fields are not used after the conservative state and
    ! erodible substrate have been assembled. Safe for every startup branch.
    !> \brief Release temporary initial-thickness and erodible-layer rasters.
    !>
    !> @details Deallocates thickness_init and erodible_init if allocated. Does not alter the
    !>       conservative state or authoritative bed; repeated calls are safe.

    SUBROUTINE release_initialization_fields

        IF (ALLOCATED(thickness_init)) DEALLOCATE(thickness_init)
        IF (ALLOCATED(erodible_init)) DEALLOCATE(erodible_init)

    END SUBROUTINE release_initialization_fields

    !> \brief Initialize all conservative inventories to their dry-state values.
    !> @details Set the allocated conservative array to zero in every layer and cell.
    !> No primitive-state conversion is needed; dry thermodynamic values are supplied
    !> separately by the canonical state decoding routines.
    !> \param[in,out] state Allocated state whose conservative vector q is initialized to zero.

    SUBROUTINE init_empty(state)
        CLASS(state_type), INTENT(INOUT) :: state

        WRITE(*,*) 'Initialization with zero thickness flow'
        ! The conservative dry state is exactly zero; no qp conversion is needed.
        state%q=0.0_wp
    END SUBROUTINE init_empty

    !******************************************************************************
    !> \brief Build the configured collapsing-volume conservative initial condition.
    !
    !> @details Compute the fraction of each cell covered by the prescribed circular
    !> footprint. Convert the configured constituent volume fractions into mass
    !> fractions at the release temperature. Initialize layer 1 at rest, with
    !> cell-averaged thickness equal to the prescribed depth times the coverage
    !> fraction. Use the canonical profile-aware conservative map for both wet and
    !> dry cells; terminate if that map rejects the initial composition.
    !> \date 2019_12_11
    !
    !> @author
    !> Mattia de' Michieli Vitturi
    !
    !>
    !> \param[in,out] state Allocated conservative state filled with the configured collapsing
    !>                      volume.
    !******************************************************************************

    SUBROUTINE collapsing_volume(state)

    USE state_mixture, ONLY : evaluate_mixture_from_volume
    USE state_conversions, ONLY : primitive_to_conservative
    USE profile_configuration_2d, ONLY : layer_profiles
    USE diagnostics_2d, ONLY : fatal_error

    USE geometry_2d, ONLY : compute_cell_fract

    USE geometry_2d, ONLY : comp_cells_x , comp_cells_y

    USE parameters_2d, ONLY : n_vars

    USE parameters_2d, ONLY : x_collapse , y_collapse , r_collapse , T_collapse ,                                      &
            h_collapse , alphas_collapse , alphag_collapse

    IMPLICIT NONE

        CLASS(state_type), INTENT(INOUT) :: state

        INTEGER :: j,k
        LOGICAL :: converted

        REAL(wp) :: qp_init(n_vars) ,  qp0_init(n_vars)
        REAL(wp) :: xs_collapse(n_solid), xg_collapse(n_add_gas)
        REAL(wp) :: alphas_local(n_solid)
        REAL(wp) :: rho_m, inv_rho_m, rho_c, xc, sp_heat_c, sp_heat_mix

        REAL(wp), ALLOCATABLE :: cell_fract(:,:)

        ! Integrate the circular footprint over the computational grid so that
        ! partly covered cells receive only their share of the initial volume.
        ALLOCATE(cell_fract(comp_cells_x,comp_cells_y))

        CALL compute_cell_fract(x_collapse,y_collapse,r_collapse,r_collapse,0.0_wp,cell_fract)

        ! Prepare the dry primitive template outside the release footprint.
        qp0_init = 0.0_wp
        qp0_init(1) = 0.0_wp                  ! h
        qp0_init(2) = 0.0_wp                  ! u
        qp0_init(3) = 0.0_wp                  ! v
        qp0_init(4) = T_collapse              ! T
        qp0_init(5:4+n_solid) = 0.0_wp        ! solid mass fractions
        qp0_init(4+n_solid+1:4+n_solid+n_add_gas) = 0.0_wp        ! gas mass fractions
        qp0_init(5+n_solid+n_add_gas:4+n_solid+n_add_gas+n_stoch_vars) = 0.0_wp
        qp0_init(5+n_solid+n_add_gas+n_stoch_vars:4+n_solid+n_add_gas+n_stoch_vars+                                    &
            n_pore_vars) =  0.0_wp


        ! Prepare the resting wet primitive template before converting composition.
        qp_init = 0.0_wp
        qp_init(2) = 0.0_wp
        qp_init(3) = 0.0_wp
        qp_init(4) = T_collapse


        ! The input specifies volume fractions; transport uses mass fractions.
        alphas_local = alphas_collapse(1:n_solid)
        CALL evaluate_mixture_from_volume(T_collapse, alphag_collapse(1:n_add_gas), alphas_local,     &
            rho_m, inv_rho_m, rho_c, xs_collapse, xg_collapse, xc, sp_heat_c, sp_heat_mix)

        qp_init(5:4+n_solid) = xs_collapse
        qp_init(4+n_solid+1:4+n_solid+n_add_gas) = xg_collapse

        ! Assign layer-1 conservative inventories using cell-averaged depth.
        ! Both branches use the same canonical conversion and reject invalid states.
        DO j = 1,comp_cells_x

            DO k = 1,comp_cells_y

                IF ( cell_fract(j,k) .GT. 0.0_wp ) THEN

                    qp_init(1) = cell_fract(j,k) * h_collapse

                    qp_init(5+n_solid+n_add_gas:4+n_solid+n_add_gas+n_stoch_vars) =                                    &
                        1.0_wp

                    qp_init(5+n_solid+n_add_gas+n_stoch_vars:4+n_solid+n_add_gas                                       &
                        +n_stoch_vars+n_pore_vars) = 1.0_wp

                    CALL primitive_to_conservative(qp_init(1:n_vars),state%q(1:n_vars,1,j,k),converted,                &
                        profile=layer_profiles(1)%table)
                    IF (.NOT.converted) CALL fatal_error('Invalid collapsing-volume initial composition')

                ELSE

                    CALL primitive_to_conservative(qp0_init(1:n_vars),state%q(1:n_vars,1,j,k),converted,               &
                        profile=layer_profiles(1)%table)
                    IF (.NOT.converted) CALL fatal_error('Invalid dry initial composition')

                END IF

            END DO

        END DO

        RETURN

    END SUBROUTINE collapsing_volume

END MODULE init_2d
