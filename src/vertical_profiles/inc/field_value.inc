!> @file field_value.inc
!> @brief Evaluate a resolved table field using prelocated coordinates on its active axes.
!> @details Shared REAL/COMPLEX kernel; map table-wide indices and weights to field dimensions.
        rank=table%fields(field)%rank
        local_lo=1
        local_weight=0.0_wp

        DO i=1,rank
            d=table%fields(field)%dims(i)
            local_lo(i)=lo(d)
            local_weight(i)=weight(d)
        END DO

        value=interpolate_tensor(table%fields(field)%values,rank,local_lo,local_weight)
