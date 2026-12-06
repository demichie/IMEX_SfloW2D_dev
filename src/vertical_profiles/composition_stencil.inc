!> @file composition_stencil.inc
!> @brief Shared real cell selection and REAL/COMPLEX simplex weights.
!> @details Included by the REAL and COMPLEX simplex stencil routines. Validate the
!> real composition simplex and choose lattice indices and triangle orientation
!> from real coordinates. Evaluate linear barycentric weights in the caller's
!> arithmetic, preserving complex tangents and sharing vertex ordering.
        ng=SIZE(y)
        vertices=1
        weight=0.0_wp
        accepted=.FALSE.
        IF (simplex_vertex_count(ng,subdivisions)==0) RETURN
        IF (ANY(.NOT.ieee_is_finite(REAL(y,wp)))) RETURN
        IF (ANY(REAL(y,wp)<0.0_wp) .OR. SUM(REAL(y,wp))>1.0_wp+64.0_wp*EPSILON(1.0_wp)) RETURN
        a=0
        b=0
        upper=.FALSE.
        weight(1)=1.0_wp

        IF (ng>0) THEN
            u=y(1)*subdivisions
            a=MIN(subdivisions-1,INT(REAL(u,wp)))
            u=u-a
            weight(:2)=[1.0_wp-u,u]

            IF (ng==2) THEN
                v=y(2)*subdivisions
                b=MIN(subdivisions-a-1,INT(REAL(v,wp)))
                v=v-b
                upper=REAL(u+v,wp)>1.0_wp .AND. a+b<subdivisions-1

                IF (upper) THEN
                    weight=[u+v-1.0_wp,1.0_wp-u,1.0_wp-v]
                ELSE
                    weight=[1.0_wp-u-v,u,v]
                END IF
            END IF
        END IF

        CALL cell_vertices(ng,subdivisions,a,b,upper,vertices)
        accepted=.TRUE.
