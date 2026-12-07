!> @file table_sampling.f90
!> @brief Offline tensor sampling and adaptive midpoint checks.
!> @details Samples independent axes at their tensor nodes and compares multilinear
!> midpoint estimates with fresh physical evaluations. Adaptive refinement
!> marks entire axis intervals, preserving a tensor layout and enforcing
!> node, value and pass budgets. Midpoint probes are numerical evidence,
!> not a rigorous global interpolation-error certificate.

!> @brief Offline tensor sampling and directional midpoint refinement.
!> @details Samples independent axes at their tensor nodes and compares multilinear
!> midpoint estimates with fresh physical evaluations. Adaptive refinement
!> marks entire axis intervals, preserving a tensor layout and enforcing
!> node, value and pass budgets. Midpoint probes are numerical evidence,
!> not a rigorous global interpolation-error certificate.
MODULE table_sampling
    USE parameters_2d, ONLY : wp
    USE table_validation, ONLY : compare_sample
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: sample_axis_type,sample_tensor,insert_axis_node

    !> @brief One independent strictly increasing coordinate.
    TYPE :: sample_axis_type
        !> Ordered coordinate nodes, including both physical domain endpoints (axis units).
        REAL(wp), ALLOCATABLE :: nodes(:)
    END TYPE sample_axis_type

    !> @brief Local interval flags for a refinement pass.
    TYPE :: interval_flags_type
        !> One flag per adjacent node pair; true requests midpoint insertion in this pass.
        LOGICAL, ALLOCATABLE :: split(:)
    END TYPE interval_flags_type

    ABSTRACT INTERFACE

        !> @brief Evaluate fields at a physical coordinate.
        !> @details Callback returns all sampled fields at the supplied physical point.
        !> Only the active one to three coordinates are used; the others are zero.
        !> @param[in] point Coordinates; unused dimensions are zero.
        !> @param[out] values Reference moments.
        SUBROUTINE sample_function(point,values)
            IMPORT :: wp

            !> Coordinates; unused dimensions are zero.
            REAL(wp), INTENT(IN) :: point(3)

            !> Reference moments.
            REAL(wp), INTENT(OUT) :: values(:)
        END SUBROUTINE sample_function

    END INTERFACE

CONTAINS

    !> @brief Insert an interior coordinate if not already present.
    !> @details Ignore endpoints, exterior coordinates and near-duplicate nodes within
    !> an eight-epsilon relative threshold. Otherwise insert in sorted order,
    !> rejecting a refinement that exceeds the axis node budget.
    !> @param[in,out] axis Strictly increasing coordinates.
    !> @param[in] value New coordinate.
    !> @param[in] max_nodes Maximum permitted axis length.
    SUBROUTINE insert_axis_node(axis,value,max_nodes)

        !> Strictly increasing coordinates.
        TYPE(sample_axis_type), INTENT(INOUT) :: axis

        !> New coordinate.
        REAL(wp), INTENT(IN) :: value

        !> Maximum permitted axis length.
        INTEGER, INTENT(IN) :: max_nodes
        INTEGER :: i,n

        n=SIZE(axis%nodes)
        IF (value<=axis%nodes(1) .OR. value>=axis%nodes(n)) RETURN

        DO i=1,n
            IF (ABS(value-axis%nodes(i))<=8.0_wp*EPSILON(value)*MAX(ABS(value),ABS(axis%nodes(i)))) RETURN
        END DO

        IF (n>=max_nodes) ERROR STOP 'adaptive axis node limit exceeded'
        i=COUNT(axis%nodes<value)
        axis%nodes=[axis%nodes(:i),value,axis%nodes(i+1:)]

    END SUBROUTINE insert_axis_node

    !> @brief Sample and optionally refine a tensor of one to three independent axes.
    !> @details Validate active rank, controls and axis ordering; allocate the tensor
    !> with unused dimensions of size one. Sample all nodes using the callback.
    !> For adaptive sampling test single-axis midpoints first with tol/rank,
    !> then mixed midpoints with tol; avoid redundant marks already scheduled.
    !> Fixed grids test cell centers. Compare the corner average against a
    !> fresh evaluation and mark failing intervals. Refine whole axes, resample
    !> and repeat until no marks remain, rejecting exhausted budgets or
    !> unrepresentable midpoints. Return the final sampled worst discrepancy.
    !> @param[in,out] axes Coordinates, refined only when adaptive is true.
    !> @param[in] evaluator Family-specific offline callback.
    !> @param[in] nfields Number of simultaneously checked fields.
    !> @param[in] tol Maximum scaled interpolation error.
    !> @param[in] adaptive Enable local midpoint insertion.
    !> @param[in] max_nodes Axis length limit.
    !> @param[in] max_values Limit on number of stored real values in the sampling tensor.
    !> @param[in] max_passes Maximum number of refinement passes.
    !> @param[out] data Field-first tensor; unused dimensions have extent one.
    !> @param[out] worst Worst final scaled probe error.
    !> @param[out] passes Number of completed refinement passes.
    !> @param[in] relative Optional mask of positive fields requiring relative accuracy.
    SUBROUTINE sample_tensor(axes,evaluator,nfields,tol,adaptive,max_nodes,max_values,max_passes,data,worst,passes,    &
        relative)

        !> Coordinates, refined only when adaptive is true.
        TYPE(sample_axis_type), INTENT(INOUT) :: axes(:)

        !> Family-specific offline callback.
        PROCEDURE(sample_function) :: evaluator

        !> Number of simultaneously checked fields.
        INTEGER, INTENT(IN) :: nfields

        !> Axis length limit.
        INTEGER, INTENT(IN) :: max_nodes

        !> Limit on number of stored real values in the sampling tensor.
        INTEGER, INTENT(IN) :: max_values

        !> Maximum number of refinement passes.
        INTEGER, INTENT(IN) :: max_passes

        !> Maximum scaled interpolation error.
        REAL(wp), INTENT(IN) :: tol

        !> Enable local midpoint insertion.
        LOGICAL, INTENT(IN) :: adaptive

        !> Field-first tensor; unused dimensions have extent one.
        REAL(wp), ALLOCATABLE, INTENT(OUT) :: data(:,:,:,:)

        !> Worst final scaled probe error.
        REAL(wp), INTENT(OUT) :: worst

        !> Number of completed refinement passes.
        INTEGER, INTENT(OUT) :: passes

        !> Optional mask of positive fields requiring relative accuracy.
        LOGICAL, INTENT(IN), OPTIONAL :: relative(:)
        TYPE(interval_flags_type) :: flags(3)
        REAL(wp) :: point(3),reference(nfields),estimate(nfields),error,threshold
        REAL(wp), ALLOCATABLE :: refined(:)
        INTEGER :: rank,n(3),p(3),lo(3),hi(3),i,j,k,a,b,c,d,phase,midpoints,idx
        INTEGER :: new_n(3)
        LOGICAL :: selected(3),already_marked

        rank=SIZE(axes)
        IF (rank<1 .OR. rank>3 .OR. nfields<1 .OR. tol<=0.0_wp) ERROR STOP 'invalid tensor sampling configuration'
        IF (max_nodes<2 .OR. max_values<1 .OR. max_passes<0) ERROR STOP 'invalid tensor sampling limits'
        passes=0

        DO
            n=1

            DO d=1,rank
                n(d)=SIZE(axes(d)%nodes)
                IF (n(d)<2 .OR. n(d)>max_nodes) ERROR STOP 'adaptive axis node limit exceeded'
                IF (ANY(axes(d)%nodes(2:)<=axes(d)%nodes(:n(d)-1))) ERROR STOP 'invalid sampling axis'
            END DO

            IF (nfields>max_values/n(1)/n(2)/n(3))                                                                     &
                ERROR STOP 'adaptive tensor value limit exceeded'
            ALLOCATE(data(nfields,n(1),n(2),n(3)))

            DO d=1,rank
                ALLOCATE(flags(d)%split(n(d)-1))
                flags(d)%split=.FALSE.
            END DO

            ! Sample the full tensor at its current coordinate nodes.
            DO k=1,n(3)
                DO j=1,n(2)
                    DO i=1,n(1)
                        p=[i,j,k]
                        point=0.0_wp

                        DO d=1,rank
                            point(d)=axes(d)%nodes(p(d))
                        END DO

                        CALL evaluator(point,data(:,i,j,k))
                    END DO
                END DO
            END DO

            worst=0.0_wp

            ! Check every distinct edge/face/cell midpoint once on the half-index grid.
            ! Fixed grids retain the original cell-center acceptance criterion.
            ! Test directional midpoint errors before mixed-coordinate errors.
            DO phase=1,2
                IF (.NOT.adaptive .AND. phase==1) CYCLE

                DO k=1,2*n(3)-1
                    DO j=1,2*n(2)-1
                        DO i=1,2*n(1)-1
                            p=[i,j,k]
                            selected=MOD(p,2)==0
                            midpoints=COUNT(selected)
                            IF (midpoints==0) CYCLE

                            IF (adaptive) THEN
                                IF (phase==1 .AND. midpoints/=1) CYCLE
                                IF (phase==2 .AND. midpoints==1) CYCLE
                            ELSE
                                IF (midpoints/=rank) CYCLE
                            END IF

                            lo=(p+1)/2
                            hi=lo+MERGE(1,0,selected)
                            point=0.0_wp

                            DO d=1,rank
                                point(d)=0.5_wp*(axes(d)%nodes(lo(d))+axes(d)%nodes(hi(d)))
                            END DO

                            estimate=0.0_wp

                            DO c=lo(3),hi(3)
                                DO b=lo(2),hi(2)
                                    DO a=lo(1),hi(1)
                                        estimate=estimate+data(:,a,b,c)
                                    END DO
                                END DO
                            END DO

                            estimate=estimate/REAL(2**midpoints,wp)
                            CALL evaluator(point,reference)
                            error=0.0_wp
                            CALL compare_sample(estimate,reference,error,relative)
                            worst=MAX(worst,error)
                            IF (.NOT.adaptive) CYCLE
                            threshold=tol

                            IF (phase==1) threshold=tol/REAL(rank,wp)
                            IF (error<=threshold) CYCLE
                            already_marked=.FALSE.

                            DO d=1,rank
                                IF (selected(d)) already_marked=already_marked .OR. flags(d)%split(lo(d))
                            END DO

                            IF (phase==2 .AND. already_marked) CYCLE

                            DO d=1,rank
                                IF (selected(d)) flags(d)%split(lo(d))=.TRUE.
                            END DO
                        END DO
                    END DO
                END DO
            END DO

            ! Check resource limits before inserting the marked interval midpoints.
            new_n=n

            DO d=1,rank
                new_n(d)=n(d)+COUNT(flags(d)%split)
            END DO

            IF (.NOT.adaptive .OR. ALL(new_n==n)) EXIT
            IF (passes>=max_passes) ERROR STOP 'adaptive refinement pass limit exceeded'
            IF (ANY(new_n>max_nodes)) ERROR STOP 'adaptive axis node limit exceeded'
            IF (nfields>max_values/new_n(1)/new_n(2)/new_n(3))                                                         &
                ERROR STOP 'adaptive tensor value limit exceeded'

            DO d=1,rank
                IF (ANY(flags(d)%split)) THEN
                    ALLOCATE(refined(new_n(d)))
                    idx=1

                    DO i=1,n(d)-1
                        refined(idx)=axes(d)%nodes(i)
                        idx=idx+1

                        IF (flags(d)%split(i)) THEN
                            refined(idx)=0.5_wp*(axes(d)%nodes(i)+axes(d)%nodes(i+1))
                            IF (refined(idx)<=axes(d)%nodes(i) .OR. refined(idx)>=axes(d)%nodes(i+1))                  &
                                ERROR STOP 'adaptive interval cannot be represented'
                            idx=idx+1
                        END IF
                    END DO

                    refined(idx)=axes(d)%nodes(n(d))
                    CALL MOVE_ALLOC(refined,axes(d)%nodes)
                END IF

                DEALLOCATE(flags(d)%split)
            END DO

            DEALLOCATE(data)
            passes=passes+1
            WRITE(*,*) 'Adaptive pass:',passes,' axes:',new_n,' previous error:',worst
        END DO

        IF (adaptive .AND. worst>tol) ERROR STOP 'adaptive interpolation tolerance not reached'

    END SUBROUTINE sample_tensor

END MODULE table_sampling
