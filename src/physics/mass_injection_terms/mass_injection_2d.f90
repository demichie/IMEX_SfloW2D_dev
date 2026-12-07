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
    !> @details Volumetric sources add conservative mass, momentum, sensible heat and constituent rates at the
    !> same local evaluation state. Each geometry retains its own material and forcing law. Boundary
    !> injection is not included because it supplies a spatial reconstruction trace.
    !> @param[in] state Local real physical cell state.
    !> @param[in] time Current physical time [s].
    !> @param[in] cell_fract Bottom circular injection coverage of this cell.
    !> @param[in] cell_fissure_fract Cell-local coverage fractions for fissural injection.
    !> @param[in] lat_arc_perim Local normalized lateral source arc length [m].
    !> @param[in] lat_n_x Local lateral inward normal x component.
    !> @param[in] lat_n_y Local lateral inward normal y component.
    !> @param[in] cell_area Horizontal cell area [m2].
    !> @param[in] use_circular Enable bottom circular injection.
    !> @param[in] use_fissural Enable bottom fissural injection.
    !> @param[in] use_radial Enable lateral radial injection.
    !> @param[out] rate Assembled conservative injection source rate.
    !> @param[in] pore_pressure_flag Activate pore-pressure injection for this layer.
    !> @param[in] materials Injection material collection.
    SUBROUTINE eval_mass_injection_explicit(state, time, cell_fract, cell_fissure_fract, lat_arc_perim, lat_n_x,       &
        lat_n_y, cell_area, use_circular, use_fissural, use_radial, rate,materials,pore_pressure_flag)

        !> Local real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Current physical time [s].
        REAL(wp), INTENT(IN) :: time

        !> Bottom circular injection coverage of this cell.
        REAL(wp), INTENT(IN) :: cell_fract

        !> Cell-local coverage fractions for fissural injection.
        REAL(wp), INTENT(IN) :: cell_fissure_fract(:)

        !> Local normalized lateral source arc length [m].
        REAL(wp), INTENT(IN) :: lat_arc_perim

        !> Local lateral inward normal x component.
        REAL(wp), INTENT(IN) :: lat_n_x

        !> Local lateral inward normal y component.
        REAL(wp), INTENT(IN) :: lat_n_y

        !> Horizontal cell area [m2].
        REAL(wp), INTENT(IN) :: cell_area

        !> Enable bottom circular injection.
        LOGICAL, INTENT(IN) :: use_circular

        !> Enable bottom fissural injection.
        LOGICAL, INTENT(IN) :: use_fissural

        !> Enable lateral radial injection.
        LOGICAL, INTENT(IN) :: use_radial

        !> Activate pore-pressure injection for this layer.
        LOGICAL, INTENT(IN) :: pore_pressure_flag

        !> Assembled conservative injection source rate.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Injection material collection.
        TYPE(injection_material_set_type), INTENT(IN) :: materials

        !> Conservative contribution from one selected injection process.
        REAL(wp) :: process_rate(n_eqns)
        rate=0.0_wp

        ! Add the circular bottom contribution when selected by the source dispatcher.
        IF (use_circular) THEN
            CALL eval_bottom_circular_injection_explicit(state,time,cell_fract,process_rate,                           &
                materials%common,pore_pressure_flag)
            rate=rate+process_rate

        END IF

        ! Add the sum of independently forced fissural contributions.
        IF (use_fissural) THEN
            CALL eval_bottom_fissural_injection_explicit(state,time,cell_fissure_fract,process_rate,                   &
                materials%fissure,pore_pressure_flag)
            rate=rate+process_rate

        END IF

        ! Add lateral radial mass and horizontal momentum using the cell arc geometry.
        IF (use_radial) THEN
            CALL eval_radial_injection_explicit(state,time,lat_arc_perim,lat_n_x,lat_n_y,cell_area,                    &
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
    !> @param[in] lat_arc_perim Local normalized lateral source arc length [m].
    !> @param[in] lat_n_x Local lateral inward normal x component.
    !> @param[in] lat_n_y Local lateral inward normal y component.
    !> @param[in] cell_area Horizontal cell area [m2].
    !> @param[in] use_circular Enable bottom circular injection.
    !> @param[in] use_fissural Enable bottom fissural injection.
    !> @param[in] use_radial Enable lateral radial injection.
    !> @param[out] rate Assembled conservative injection source rate.
    SUBROUTINE eval_mass_injection_semi_implicit(state, time, cell_fract, cell_fissure_fract, lat_arc_perim, lat_n_x,  &
        lat_n_y, cell_area, use_circular, use_fissural, use_radial, rate)

        !> Local real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Current physical time [s].
        REAL(wp), INTENT(IN) :: time

        !> Bottom circular injection coverage of this cell.
        REAL(wp), INTENT(IN) :: cell_fract

        !> Cell-local coverage fractions for fissural injection.
        REAL(wp), INTENT(IN) :: cell_fissure_fract(:)

        !> Local normalized lateral source arc length [m].
        REAL(wp), INTENT(IN) :: lat_arc_perim

        !> Local lateral inward normal x component.
        REAL(wp), INTENT(IN) :: lat_n_x

        !> Local lateral inward normal y component.
        REAL(wp), INTENT(IN) :: lat_n_y

        !> Horizontal cell area [m2].
        REAL(wp), INTENT(IN) :: cell_area

        !> Enable bottom circular injection.
        LOGICAL, INTENT(IN) :: use_circular

        !> Enable bottom fissural injection.
        LOGICAL, INTENT(IN) :: use_fissural

        !> Enable lateral radial injection.
        LOGICAL, INTENT(IN) :: use_radial

        !> Assembled conservative injection source rate.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Conservative contribution from one selected injection process.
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
            CALL eval_radial_injection_semi_implicit(state, time, lat_arc_perim, lat_n_x, lat_n_y, cell_area,          &
                process_rate)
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
    !> @param[in] lat_arc_perim Local normalized lateral source arc length [m].
    !> @param[in] lat_n_x Local lateral inward normal x component.
    !> @param[in] lat_n_y Local lateral inward normal y component.
    !> @param[in] cell_area Horizontal cell area [m2].
    !> @param[in] use_circular Enable bottom circular injection.
    !> @param[in] use_fissural Enable bottom fissural injection.
    !> @param[in] use_radial Enable lateral radial injection.
    !> @param[out] rate Assembled conservative injection source rate.
    SUBROUTINE eval_mass_injection_implicit(state, time, cell_fract, cell_fissure_fract, lat_arc_perim, lat_n_x,       &
        lat_n_y, cell_area, use_circular, use_fissural, use_radial, rate)

        !> Local complex physical cell state.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Current physical time [s].
        REAL(wp), INTENT(IN) :: time

        !> Bottom circular injection coverage of this cell.
        REAL(wp), INTENT(IN) :: cell_fract

        !> Cell-local coverage fractions for fissural injection.
        REAL(wp), INTENT(IN) :: cell_fissure_fract(:)

        !> Local normalized lateral source arc length [m].
        REAL(wp), INTENT(IN) :: lat_arc_perim

        !> Local lateral inward normal x component.
        REAL(wp), INTENT(IN) :: lat_n_x

        !> Local lateral inward normal y component.
        REAL(wp), INTENT(IN) :: lat_n_y

        !> Horizontal cell area [m2].
        REAL(wp), INTENT(IN) :: cell_area

        !> Enable bottom circular injection.
        LOGICAL, INTENT(IN) :: use_circular

        !> Enable bottom fissural injection.
        LOGICAL, INTENT(IN) :: use_fissural

        !> Enable lateral radial injection.
        LOGICAL, INTENT(IN) :: use_radial

        !> Assembled conservative injection source rate.
        COMPLEX(wp), INTENT(OUT) :: rate(n_eqns)

        !> Conservative contribution from one selected injection process.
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
    !> @param[in] lat_arc_perim Local normalized lateral source arc length [m].
    !> @param[in] lat_n_x Local lateral inward normal x component.
    !> @param[in] lat_n_y Local lateral inward normal y component.
    !> @param[in] cell_area Horizontal cell area [m2].
    !> @param[in] use_circular Enable bottom circular injection.
    !> @param[in] use_fissural Enable bottom fissural injection.
    !> @param[in] use_radial Enable lateral radial injection.
    !> @param[out] rate Assembled conservative injection source rate.
    SUBROUTINE eval_mass_injection_analytic(state, time, cell_fract, cell_fissure_fract, lat_arc_perim, lat_n_x,       &
        lat_n_y, cell_area, use_circular, use_fissural, use_radial, rate)

        !> Local real physical cell state.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Current physical time [s].
        REAL(wp), INTENT(IN) :: time

        !> Bottom circular injection coverage of this cell.
        REAL(wp), INTENT(IN) :: cell_fract

        !> Cell-local coverage fractions for fissural injection.
        REAL(wp), INTENT(IN) :: cell_fissure_fract(:)

        !> Local normalized lateral source arc length [m].
        REAL(wp), INTENT(IN) :: lat_arc_perim

        !> Local lateral inward normal x component.
        REAL(wp), INTENT(IN) :: lat_n_x

        !> Local lateral inward normal y component.
        REAL(wp), INTENT(IN) :: lat_n_y

        !> Horizontal cell area [m2].
        REAL(wp), INTENT(IN) :: cell_area

        !> Enable bottom circular injection.
        LOGICAL, INTENT(IN) :: use_circular

        !> Enable bottom fissural injection.
        LOGICAL, INTENT(IN) :: use_fissural

        !> Enable lateral radial injection.
        LOGICAL, INTENT(IN) :: use_radial

        !> Assembled conservative injection source rate.
        REAL(wp), INTENT(OUT) :: rate(n_eqns)

        !> Conservative contribution from one selected injection process.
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
