!> @file field_value.inc
!> @brief Evaluate a resolved table field using prelocated coordinates on its active axes.
!> @details Included by the REAL and COMPLEX field evaluators. Gather prelocated
!> indices and weights using the field's own ordered dimension identifiers,
!> then interpolate its stored tensor. Scalars need no active coordinates.
        rank=table%fields(field)%rank
        local_lo=1
        local_weight=0.0_wp

        ! Extract only the coordinates on which this field depends.
        DO i=1,rank
            d=table%fields(field)%dims(i)
            local_lo(i)=lo(d)
            local_weight(i)=weight(d)
        END DO

        value=interpolate_tensor(table%fields(field)%values,rank,local_lo,local_weight)
