!> @file mass_injection_2d.f90
!> @brief Common dispatcher for volumetric injection sources.
!> @details Accumulates selected circular, fissural and radial source vectors at the
!> same evaluation state. Boundary-trace injection belongs to reconstruction;
!> non-explicit volumetric source methods are unsupported.

!> @brief Assemble complete conservative rates from volumetric injection processes.
!> @details Accumulates selected circular, fissural and radial source vectors at the
!> same evaluation state. Boundary-trace injection belongs to reconstruction;
!> non-explicit volumetric source methods are unsupported.
MODULE mass_injection_2d
    USE parameters_2d, ONLY : wp, n_eqns
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE mass_injection_coefficients_2d, ONLY : injection_material_type,injection_material_set_type
    USE mass_bottom_circular_injection_2d, ONLY : eval_bottom_circular_injection_explicit,                             &
            eval_bottom_circular_injection_semi_implicit, eval_bottom_circular_injection_implicit,                     &
            eval_bottom_circular_injection_analytic
    USE mass_bottom_fissural_injection_2d, ONLY : eval_bottom_fissural_injection_explicit,                             &
            eval_bottom_fissural_injection_semi_implicit, eval_bottom_fissural_injection_implicit,                     &
            eval_bottom_fissural_injection_analytic
    USE mass_radial_injection_2d, ONLY : eval_radial_injection_explicit,                                               &
            eval_radial_injection_semi_implicit, eval_radial_injection_implicit,                                       &
            eval_radial_injection_analytic
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_mass_injection_explicit, eval_mass_injection_semi_implicit
    PUBLIC :: eval_mass_injection_implicit, eval_mass_injection_analytic
CONTAINS
    !> @brief Assemble explicit volumetric injection contributions from selected models.
    !> @details Initialize the conservative vector to zero, evaluate each enabled circular,
    !> fissural and radial process on the same local state and add its vector.
    !> Use prepared common and per-fissure material properties; the caller
    !> supplies geometry and the selected layer's pore-pressure flag.
    !> @param[in] state Local real physical cell state.
    !> @param[in] time Current physical time [s].
    !> @param[in] cell_fract Bottom circular injection coverage of this cell.
    !> @param[in] cell_fissure_fract Cell-local coverage fractions for fissural injection.
    !> @param[in] lat_arc_perim Local lateral arc perimeter.
    !> @param[in] lat_n_x Local lateral inward normal x component.
    !> @param[in] lat_n_y Local lateral inward normal y component.
    !> @param[in] cell_area Horizontal cell area.
    !> @param[in] use_circular Enable bottom circular injection.
    !> @param[in] use_fissural Enable bottom fissural injection.
    !> @param[in] use_radial Enable lateral radial injection.
    !> @param[out] rate Assembled conservative injection source rate.
    !> @param[in] pore_pressure_flag Activate pore-pressure injection for this layer.
    !> @param[in] materials Injection material collection.
    SUBROUTINE eval_mass_injection_explicit(state, time, cell_fract, cell_fissure_fract, lat_arc_perim, lat_n_x,       &
        lat_n_y, cell_area, use_circular, use_fissural, use_radial, rate,materials,pore_pressure_flag)
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time,cell_fract,cell_fissure_fract(:)
        REAL(wp), INTENT(IN) :: lat_arc_perim,lat_n_x,lat_n_y,cell_area
        LOGICAL, INTENT(IN) :: use_circular,use_fissural,use_radial,pore_pressure_flag
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        TYPE(injection_material_set_type), INTENT(IN) :: materials
        REAL(wp) :: process_rate(n_eqns)
        rate=0.0_wp

        IF (use_circular) THEN
        CALL eval_bottom_circular_injection_explicit(state,time,cell_fract,process_rate, &
            materials%common,pore_pressure_flag)
        rate=rate+process_rate

        END IF

        IF (use_fissural) THEN
        CALL eval_bottom_fissural_injection_explicit(state,time,cell_fissure_fract,process_rate, &
            materials%fissure,pore_pressure_flag)
        rate=rate+process_rate

        END IF

        IF (use_radial) THEN
        CALL eval_radial_injection_explicit(state,time,lat_arc_perim,lat_n_x,lat_n_y,cell_area, &
            process_rate,materials%common,pore_pressure_flag)
        rate=rate+process_rate

        END IF
    END SUBROUTINE eval_mass_injection_explicit

    !> Combine active injection processes for the semi_implicit treatment.
    !> Individual models reject configurations for which this treatment is unsupported.
    !> @brief Assemble semi-implicit volumetric injection contributions from selected models.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] state Local real physical cell state.
    !> @param[in] time Current physical time [s].
    !> @param[in] cell_fract Bottom circular injection coverage of this cell.
    !> @param[in] cell_fissure_fract Cell-local coverage fractions for fissural injection.
    !> @param[in] lat_arc_perim Local lateral arc perimeter.
    !> @param[in] lat_n_x Local lateral inward normal x component.
    !> @param[in] lat_n_y Local lateral inward normal y component.
    !> @param[in] cell_area Horizontal cell area.
    !> @param[in] use_circular Enable bottom circular injection.
    !> @param[in] use_fissural Enable bottom fissural injection.
    !> @param[in] use_radial Enable lateral radial injection.
    !> @param[out] rate Assembled conservative injection source rate.
    SUBROUTINE eval_mass_injection_semi_implicit(state, time, cell_fract, cell_fissure_fract, lat_arc_perim, lat_n_x,  &
        lat_n_y, cell_area, use_circular, use_fissural, use_radial, rate)
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time,cell_fract,cell_fissure_fract(:)
        REAL(wp), INTENT(IN) :: lat_arc_perim,lat_n_x,lat_n_y,cell_area
        LOGICAL, INTENT(IN) :: use_circular,use_fissural,use_radial
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        REAL(wp) :: process_rate(n_eqns)
        rate=0.0_wp

        IF (use_circular) THEN
        CALL eval_bottom_circular_injection_semi_implicit(state,time,cell_fract,process_rate)
        rate=rate+process_rate

        END IF

        IF (use_fissural) THEN
        CALL eval_bottom_fissural_injection_semi_implicit(state,time,cell_fissure_fract,process_rate)
        rate=rate+process_rate

        END IF

        IF (use_radial) THEN
        CALL eval_radial_injection_semi_implicit(state, time, lat_arc_perim, lat_n_x, lat_n_y, cell_area, process_rate)
        rate=rate+process_rate

        END IF
    END SUBROUTINE eval_mass_injection_semi_implicit


    !> Combine active injection processes for the implicit treatment.
    !> Individual models reject configurations for which this treatment is unsupported.
    !> @brief Assemble implicit volumetric injection contributions from selected models.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] state Local complex physical cell state.
    !> @param[in] time Current physical time [s].
    !> @param[in] cell_fract Bottom circular injection coverage of this cell.
    !> @param[in] cell_fissure_fract Cell-local coverage fractions for fissural injection.
    !> @param[in] lat_arc_perim Local lateral arc perimeter.
    !> @param[in] lat_n_x Local lateral inward normal x component.
    !> @param[in] lat_n_y Local lateral inward normal y component.
    !> @param[in] cell_area Horizontal cell area.
    !> @param[in] use_circular Enable bottom circular injection.
    !> @param[in] use_fissural Enable bottom fissural injection.
    !> @param[in] use_radial Enable lateral radial injection.
    !> @param[out] rate Assembled conservative injection source rate.
    SUBROUTINE eval_mass_injection_implicit(state, time, cell_fract, cell_fissure_fract, lat_arc_perim, lat_n_x,       &
        lat_n_y, cell_area, use_circular, use_fissural, use_radial, rate)
        TYPE(physical_state_complex), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time,cell_fract,cell_fissure_fract(:)
        REAL(wp), INTENT(IN) :: lat_arc_perim,lat_n_x,lat_n_y,cell_area
        LOGICAL, INTENT(IN) :: use_circular,use_fissural,use_radial
        COMPLEX(wp), INTENT(OUT) :: rate(n_eqns)
        COMPLEX(wp) :: process_rate(n_eqns)
        rate=CMPLX(0.0_wp,0.0_wp,wp)

        IF (use_circular) THEN
        CALL eval_bottom_circular_injection_implicit(state,time,cell_fract,process_rate)
        rate=rate+process_rate

        END IF

        IF (use_fissural) THEN
        CALL eval_bottom_fissural_injection_implicit(state,time,cell_fissure_fract,process_rate)
        rate=rate+process_rate

        END IF

        IF (use_radial) THEN
        CALL eval_radial_injection_implicit(state, time, lat_arc_perim, lat_n_x, lat_n_y, cell_area, process_rate)
        rate=rate+process_rate

        END IF
    END SUBROUTINE eval_mass_injection_implicit


    !> Combine active injection processes for the analytic treatment.
    !> Individual models reject configurations for which this treatment is unsupported.
    !> @brief Assemble analytic volumetric injection contributions from selected models.
    !> @details The dispatcher retains each of the four numerical interfaces;
    !>          unsupported model treatments fail through the model implementation.
    !> @param[in] state Local real physical cell state.
    !> @param[in] time Current physical time [s].
    !> @param[in] cell_fract Bottom circular injection coverage of this cell.
    !> @param[in] cell_fissure_fract Cell-local coverage fractions for fissural injection.
    !> @param[in] lat_arc_perim Local lateral arc perimeter.
    !> @param[in] lat_n_x Local lateral inward normal x component.
    !> @param[in] lat_n_y Local lateral inward normal y component.
    !> @param[in] cell_area Horizontal cell area.
    !> @param[in] use_circular Enable bottom circular injection.
    !> @param[in] use_fissural Enable bottom fissural injection.
    !> @param[in] use_radial Enable lateral radial injection.
    !> @param[out] rate Assembled conservative injection source rate.
    SUBROUTINE eval_mass_injection_analytic(state, time, cell_fract, cell_fissure_fract, lat_arc_perim, lat_n_x,       &
        lat_n_y, cell_area, use_circular, use_fissural, use_radial, rate)
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: time,cell_fract,cell_fissure_fract(:)
        REAL(wp), INTENT(IN) :: lat_arc_perim,lat_n_x,lat_n_y,cell_area
        LOGICAL, INTENT(IN) :: use_circular,use_fissural,use_radial
        REAL(wp), INTENT(OUT) :: rate(n_eqns)
        REAL(wp) :: process_rate(n_eqns)
        rate=0.0_wp

        IF (use_circular) THEN
        CALL eval_bottom_circular_injection_analytic(state,time,cell_fract,process_rate)
        rate=rate+process_rate

        END IF

        IF (use_fissural) THEN
        CALL eval_bottom_fissural_injection_analytic(state,time,cell_fissure_fract,process_rate)
        rate=rate+process_rate

        END IF

        IF (use_radial) THEN
        CALL eval_radial_injection_analytic(state, time, lat_arc_perim, lat_n_x, lat_n_y, cell_area, process_rate)
        rate=rate+process_rate

        END IF
    END SUBROUTINE eval_mass_injection_analytic

END MODULE mass_injection_2d
