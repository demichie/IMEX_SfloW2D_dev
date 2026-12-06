!> @brief Verify shared composition geometry, tangents and local transport enclosures.
PROGRAM test_composition_lookup
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE composition_mesh
    USE constitutive_parameters_2d, ONLY : grav,pres,sp_gas_const_a,sp_gas_const_g,                                    &
        muRef_Suth,Tref_Suth,S_mu,kin_visc_c,gas_viscosity_model
    USE gas_transport_2d, ONLY : carrier_transport_bounds,carrier_kinematic_viscosity
    USE mass_exchange_deposition_2d, ONLY : settling_velocity
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    IMPLICIT NONE

    CALL check_mesh()
    CALL check_bounds()

CONTAINS

    !> @brief Check the packed vertices, affine values and composition derivatives on every cell.
    SUBROUTINE check_mesh()
        INTEGER :: ng,n,nv,ncell,ic,iv,k,level,indices(3),found(3),nvtest,nstencil
        REAL(wp) :: points(2,3),y(2),weight(3),result(2),sample(3),data(3),xi
        COMPLEX(wp) :: cy(2),cw(3),value
        LOGICAL :: ok
        REAL(wp), PARAMETER :: eps=1.0E-25_wp,tol=2.0E-13_wp

        nvtest=0
        nstencil=0
        DO ng=0,2
            DO level=0,5
                n=0
                IF (ng>0) n=2**level
                IF (ng==0 .AND. level>0) CYCLE
                nv=simplex_vertex_count(ng,n)
                ncell=simplex_cell_count(ng,n)

                DO iv=1,nv
                    CALL simplex_vertex(ng,n,iv,y)
                    CALL simplex_stencil(n,y(:ng),indices,weight,ok)
                    IF (.NOT.ok .OR. ANY(indices(:ng+1)<1) .OR. ANY(indices(:ng+1)>nv)) ERROR STOP 'vertex stencil'
                    DO ic=1,ng+1
                        CALL simplex_vertex(ng,n,indices(ic),points(:,ic))
                    END DO
                    IF (MAXVAL(ABS(MATMUL(points(:,:ng+1),weight(:ng+1))-y))>tol) ERROR STOP 'vertex reconstruction'
                    nvtest=nvtest+1
                END DO

                DO ic=1,ncell
                    CALL simplex_cell(ng,n,ic,indices)
                    IF (ANY(indices(:ng+1)<1) .OR. ANY(indices(:ng+1)>nv)) ERROR STOP 'cell vertices'
                    DO iv=1,ng+1
                        CALL simplex_vertex(ng,n,indices(iv),points(:,iv))
                    END DO
                    DO iv=0,9
                        xi=REAL(iv,wp)/10.0_wp
                        sample=0.0_wp
                        SELECT CASE (ng)
                        CASE (0)
                            sample(1)=1.0_wp
                        CASE (1)
                            sample(:2)=[1.0_wp-xi,xi]
                        CASE (2)
                            sample=[(1.0_wp-xi)*0.43_wp,xi,(1.0_wp-xi)*0.57_wp]
                        END SELECT
                        y=MATMUL(points(:,:ng+1),sample(:ng+1))
                        CALL simplex_stencil(n,y(:ng),found,weight,ok)
                        IF (.NOT.ok .OR. ABS(SUM(weight)-1.0_wp)>tol .OR. MINVAL(weight)<-tol)                         &
                            ERROR STOP 'invalid barycentric weights'
                        DO k=1,ng+1
                            CALL simplex_vertex(ng,n,found(k),points(:,k))
                        END DO
                        result=MATMUL(points(:,:ng+1),weight(:ng+1))
                        IF (MAXVAL(ABS(result-y))>tol) ERROR STOP 'cell reconstruction'
                        data=0.0_wp
                        data(:ng+1)=1.0_wp+2.0_wp*points(1,:ng+1)-3.0_wp*points(2,:ng+1)
                        cy=CMPLX(y,[eps,2.0_wp*eps],wp)
                        CALL simplex_stencil(n,cy(:ng),found,cw,ok)
                        IF (.NOT.ok .OR. ANY(REAL(cw,wp)/=weight)) ERROR STOP 'complex stencil recovery'
                        value=SUM(data*cw)
                        IF (ABS(REAL(value,wp)-(1.0_wp+2.0_wp*y(1)-3.0_wp*y(2)))>tol) ERROR STOP 'affine value'
                        SELECT CASE (ng)
                        CASE (0)
                            IF (AIMAG(value)/=0.0_wp) ERROR STOP 'pure air derivative'
                        CASE (1)
                            IF (ABS(AIMAG(value)/eps-2.0_wp)>tol) ERROR STOP 'binary derivative'
                        CASE (2)
                            IF (ABS(AIMAG(value)/eps+4.0_wp)>tol) ERROR STOP 'ternary derivative'
                        END SELECT
                        nstencil=nstencil+1
                        DO k=1,ng+1
                            CALL simplex_vertex(ng,n,indices(k),points(:,k))
                        END DO
                    END DO
                END DO
            END DO
        END DO

        CALL simplex_stencil(10,[0.6_wp,0.5_wp],indices,weight,ok)
        IF (ok) ERROR STOP 'invalid composition accepted'
        CALL simplex_stencil(10,[-0.1_wp],indices,weight,ok)
        IF (ok) ERROR STOP 'negative composition accepted'
        PRINT *, 'PASS: vertices and real/complex stencils',nvtest,nstencil
    END SUBROUTINE check_mesh

    !> @brief Compare every local enclosure with sampled gas states and the full simplex bound.
    SUBROUTINE check_bounds()
        INTEGER :: ng,n,iv,ic,it,mode,k,i,j,nstates,ncells,vertices(3)
        REAL(wp) :: y(2),points(3,3),tlo,thi,t,lo,hi,nlo,nhi,rho,nu,gas(3),w(3),l0,h0,nl0,nh0
        REAL(wp) :: ws,wl,wh,d,rs,max_ratio
        TYPE(mass_exchange_config_type) :: config

        grav=9.81_wp
        pres=101325.0_wp
        sp_gas_const_a=287.05_wp
        muRef_Suth=1.716E-5_wp
        Tref_Suth=273.15_wp
        S_mu=110.4_wp
        kin_visc_c=1.48E-5_wp
        config%deposition%collective_settling_flag=.FALSE.
        nstates=0
        max_ratio=0.0_wp

        DO ng=0,2
            n=MERGE(8,0,ng>0)
            ncells=simplex_cell_count(ng,n)
            sp_gas_const_g=[461.52_wp,188.92_wp]
            gas_viscosity_model=[CHARACTER(16) :: 'H2O','CO2']
            IF (ng<2) THEN
                sp_gas_const_g=sp_gas_const_g(:ng)
                gas_viscosity_model=gas_viscosity_model(:ng)
            END IF
            gas=[sp_gas_const_a,0.0_wp,0.0_wp]
            gas(2:ng+1)=sp_gas_const_g

            DO mode=0,1
                sutherland_flag=mode==1
                DO ic=1,ncells
                    CALL simplex_cell(ng,n,ic,vertices)
                    DO iv=1,ng+1
                        CALL simplex_vertex(ng,n,vertices(iv),y)
                        points(:,iv)=[MAX(0.0_wp,1.0_wp-SUM(y)),y]
                    END DO
                    DO it=0,24
                        tlo=250.0_wp+it*50.0_wp
                        thi=tlo+50.0_wp
                        CALL carrier_transport_bounds(tlo,thi,sp_gas_const_g,gas_viscosity_model,lo,hi,nlo,nhi,        &
                            points(:ng+1,:ng+1))
                        CALL carrier_transport_bounds(tlo,thi,sp_gas_const_g,gas_viscosity_model,l0,h0,nl0,nh0)
                        IF (lo<l0*(1.0_wp-1.0E-13_wp) .OR. hi>h0*(1.0_wp+1.0E-13_wp) .OR.                              &
                            nlo<nl0*(1.0_wp-1.0E-13_wp) .OR. nhi>nh0*(1.0_wp+1.0E-13_wp))                              &
                            ERROR STOP 'cell versus simplex'
                        IF (mode==1) max_ratio=MAX(max_ratio,(nh0/nl0)/(nhi/nlo))
                        DO k=0,4
                            t=tlo+(thi-tlo)*k/4.0_wp
                            DO i=0,4
                                DO j=0,4-i
                                    w=0.0_wp
                                    SELECT CASE (ng)
                                    CASE (0)
                                        w(1)=1.0_wp
                                    CASE (1)
                                        w(:2)=[1.0_wp-i/4.0_wp,i/4.0_wp]
                                    CASE (2)
                                        w=[(4-i-j)/4.0_wp,i/4.0_wp,j/4.0_wp]
                                    END SELECT
                                    y=MATMUL(points(2:3,:ng+1),w(:ng+1))
                                    rho=pres/(t*((1.0_wp-SUM(y))*gas(1)+SUM(y*gas(2:))))
                                    nu=carrier_kinematic_viscosity(t,rho,1.0_wp,y(:ng))
                                    IF (rho<lo*(1.0_wp-1.0E-13_wp) .OR. rho>hi*(1.0_wp+1.0E-13_wp))                    &
                                        ERROR STOP 'density'
                                    IF (nu<nlo*(1.0_wp-1.0E-13_wp) .OR. nu>nhi*(1.0_wp+1.0E-13_wp))                    &
                                        ERROR STOP 'viscosity'
                                    DO iv=1,2
                                        d=MERGE(1.0E-4_wp,4.0E-4_wp,iv==1)
                                        rs=MERGE(1500.0_wp,2500.0_wp,iv==1)
                                        ws=settling_velocity(config,d,rs,rho,1.0_wp/nu)
                                        wl=settling_velocity(config,d,rs,hi,1.0_wp/nhi)
                                        wh=settling_velocity(config,d,rs,lo,1.0_wp/nlo)
                                        IF (ws<wl*(1.0_wp-1.0E-9_wp) .OR. ws>wh*(1.0_wp+1.0E-9_wp))                    &
                                            ERROR STOP 'terminal-speed cell enclosure'
                                    END DO
                                    nstates=nstates+1
                                END DO
                            END DO
                        END DO
                    END DO
                END DO
            END DO
        END DO

        PRINT *, 'PASS: gas states, maximum narrowing factor',nstates,max_ratio
    END SUBROUTINE check_bounds
END PROGRAM test_composition_lookup
