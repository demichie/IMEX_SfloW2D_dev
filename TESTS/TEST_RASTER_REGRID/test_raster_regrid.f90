!> @brief Verify conservative raster overlap at both edges and on single-cell axes.
PROGRAM test_raster_regrid
    USE parameters_2d, ONLY : wp
    USE geometry_2d, ONLY : regrid_scalar
    IMPLICIT NONE
    REAL(wp), PARAMETER :: x(4)=[0.0_wp,1.0_wp,2.0_wp,3.0_wp],y(3)=[0.0_wp,1.0_wp,2.0_wp]
    REAL(wp), PARAMETER :: raster(3,2)=RESHAPE([1.0_wp,2.0_wp,3.0_wp,4.0_wp,5.0_wp,6.0_wp],[3,2])
    REAL(wp) :: line_x(401),line_y(2),line(400,1),value
    INTEGER :: i,j

    ! Every aligned cell, including the final row and column, must survive regridding.
    DO j=1,2
        DO i=1,3
            CALL regrid_scalar(x,y,raster,x(i),x(i+1),y(j),y(j+1),value)
            IF (value/=raster(i,j)) ERROR STOP 'aligned raster cell lost'
        END DO
    END DO

    CALL regrid_scalar(x,y,raster,0.0_wp,3.0_wp,0.0_wp,2.0_wp,value)
    IF (ABS(value-3.5_wp)>32.0_wp*EPSILON(value)) ERROR STOP 'raster mean not conserved'
    CALL regrid_scalar(x,y,raster,2.5_wp,3.5_wp,1.5_wp,2.5_wp,value)
    IF (value/=1.5_wp) ERROR STOP 'incorrect partial overlap at upper raster corner'
    CALL regrid_scalar(x,y,raster,3.0_wp,4.0_wp,0.0_wp,2.0_wp,value)
    IF (value/=0.0_wp) ERROR STOP 'nonzero overlap outside raster'
    CALL regrid_scalar(x(:2),y(:2),raster(:1,:1),0.0_wp,1.0_wp,0.0_wp,1.0_wp,value)
    IF (value/=1.0_wp) ERROR STOP 'single-cell raster lost'
    CALL regrid_scalar(x(:2),y,raster(:1,:),0.0_wp,1.0_wp,1.0_wp,2.0_wp,value)
    IF (value/=4.0_wp) ERROR STOP 'single-column raster lost'

    ! Reproduce the 400-by-1 closed BW example without the solver or NetCDF.
    DO i=1,401
        line_x(i)=125.0_wp*REAL(i-1,wp)
    END DO

    line_y=[0.0_wp,125.0_wp]

    DO i=1,400
        line(i,1)=20.0_wp+20.0_wp*EXP(-((0.5_wp*(line_x(i)+line_x(i+1))-25000.0_wp)/2500.0_wp)**2)
    END DO

    DO i=1,400
        CALL regrid_scalar(line_x,line_y,line,line_x(i),line_x(i+1),line_y(1),line_y(2),value)
        IF (ABS(value-line(i,1))>32.0_wp*EPSILON(value)*line(i,1))                                                     &
            ERROR STOP 'closed BW raster cell lost'
    END DO

    WRITE(*,*) 'PASS: raster overlap, aligned edges, partial coverage and single-cell axes'
END PROGRAM test_raster_regrid
