!> @brief Independent column integration tests for the offline profile generator.
PROGRAM test_profiles
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE constitutive_parameters_2d, ONLY : grav,pres,sp_gas_const_a,muRef_Suth,Tref_Suth,S_mu,kin_visc_c
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity
    USE gas_transport_2d, ONLY : carrier_kinematic_viscosity
    USE table_quadrature, ONLY : column_grid
    USE table_moments, ONLY : require_close,assemble_moments,boundary_volume_fractions,                                &
        valid_thickness_domain,thin_layer_weight,blend_profile_moments,blend_boundary_factor,mean_volume_fractions
    USE table_validation, ONLY : basal_volume_bound,compare_sample
    USE table_generation, ONLY : table_options_type,initial_axis
    USE table_sampling, ONLY : sample_axis_type,sample_tensor,insert_axis_node
    USE biagioli_profiles, ONLY : biagioli_moments,biagioli_temperature_integral
    USE cerminara_profiles, ONLY : cerminara_moments
    USE keim_profiles, ONLY : keim_moments,keim_basal_upper_bound
    IMPLICIT NONE

    CALL test_quadrature()
    CALL test_adaptive_sampling()
    CALL test_logarithmic_sampling()
    CALL test_uniform()
    CALL test_thin_layer_blend()
    CALL test_biagioli()
    CALL test_biagioli_contact()
    CALL test_cerminara()
    CALL test_keim()
    CALL test_keim_strong_stratification()
    CALL test_keim_domain_scan()
    WRITE(*,*) 'PASS: independent vertical-profile integration tests'

CONTAINS

    !> @brief Check the smooth thin-layer blend against independently integrated physical profiles.
    SUBROUTINE test_thin_layer_blend()
        REAL(wp), ALLOCATABLE :: z(:),w(:),f(:),theta(:),g(:,:),fw(:),tw(:),gw(:,:),alpha(:,:),partial(:,:)
        REAL(wp) :: bulk(4),solid(4,2),bw(4),sw(4,2),rho(3),cp(3),x(3),am(3),rho_m
        REAL(wp) :: q(6),flux(6),rq(6),rf(6),h,omega,eps,edge(2),edge_w(3)
        REAL(wp), PARAMETER :: h_min=0.1_wp,ratio=2.0_wp
        INTEGER :: i,j

        IF (.NOT.valid_thickness_domain(h_min,1.0_wp,ratio)) ERROR STOP 'valid thickness domain rejected'
        IF (valid_thickness_domain(0.0_wp,1.0_wp,ratio)) ERROR STOP 'zero thickness threshold accepted'
        IF (valid_thickness_domain(h_min,0.15_wp,ratio)) ERROR STOP 'transition beyond domain accepted'
        IF (valid_thickness_domain(h_min,1.0_wp,1.0_wp)) ERROR STOP 'zero width transition accepted'
        IF (thin_layer_weight(0.05_wp,h_min,ratio)/=0.0_wp) ERROR STOP 'thin uniform branch'
        IF (thin_layer_weight(h_min,h_min,ratio)/=0.0_wp) ERROR STOP 'lower threshold'
        IF (thin_layer_weight(2*h_min,h_min,ratio)/=1.0_wp) ERROR STOP 'upper threshold'
        CALL require_close(thin_layer_weight(1.5_wp*h_min,h_min,ratio),0.5_wp,1.0E-14_wp)
        eps=1.0E-6_wp*h_min
        IF (thin_layer_weight(h_min+eps,h_min,ratio)>4.0E-12_wp) ERROR STOP 'lower transition slope'
        IF (1.0_wp-thin_layer_weight(2*h_min-eps,h_min,ratio)>4.0E-12_wp) ERROR STOP 'upper transition slope'

        ! Manufactured positive, unit-mean profiles with nonzero triple correlations.
        CALL column_grid(8,1.0_wp,z,w)
        f=1.0_wp+0.6_wp*(2*z-1)
        theta=1.0_wp-0.3_wp*(2*z-1)+0.2_wp*((2*z-1)**2-1.0_wp/3)
        ALLOCATE(g(SIZE(z),2))
        g(:,1)=1.0_wp+0.4_wp*(2*z-1)+0.5_wp*((2*z-1)**2-1.0_wp/3)
        g(:,2)=1.0_wp-0.2_wp*(2*z-1)-0.3_wp*((2*z-1)**2-1.0_wp/3)
        bulk=[SUM(w*f),SUM(w*f*f),SUM(w*theta),SUM(w*f*theta)]

        DO j=1,2
            solid(:,j)=[SUM(w*g(:,j)*f),SUM(w*g(:,j)*f*f),SUM(w*g(:,j)*theta),SUM(w*g(:,j)*f*theta)]
        END DO

        rho=[1500.0_wp,2500.0_wp,1.0_wp]
        cp=[800.0_wp,900.0_wp,1000.0_wp]
        x=[0.35_wp,0.25_wp,0.4_wp]
        CALL mean_volume_fractions(x,rho,rho_m,am)
        ALLOCATE(alpha(SIZE(z),3),partial(SIZE(z),3))
        edge=[1.0_wp-0.4_wp+0.5_wp*(2.0_wp/3),1.0_wp+0.2_wp-0.3_wp*(2.0_wp/3)]

        DO i=0,12
            h=h_min*(0.9_wp+0.1_wp*i)
            omega=thin_layer_weight(h,h_min,ratio)
            bw=bulk
            sw=solid
            CALL blend_profile_moments(omega,bw,sw)
            IF (omega==0.0_wp .AND. (ANY(bw/=1.0_wp) .OR. ANY(sw/=1.0_wp))) ERROR STOP 'not exact uniform moments'
            IF (omega==1.0_wp .AND. (ANY(bw/=bulk) .OR. ANY(sw/=solid))) ERROR STOP 'original moments changed'
            fw=(1.0_wp-omega)+omega*f
            tw=(1.0_wp-omega)+omega*theta
            gw=(1.0_wp-omega)+omega*g

            DO j=1,2
                alpha(:,j)=am(j)*gw(:,j)
                CALL require_close(sw(1,j),SUM(w*gw(:,j)*fw),1.0E-12_wp)
                CALL require_close(sw(2,j),SUM(w*gw(:,j)*fw*fw),1.0E-12_wp)
                CALL require_close(sw(3,j),SUM(w*gw(:,j)*tw),1.0E-12_wp)
                CALL require_close(sw(4,j),SUM(w*gw(:,j)*fw*tw),1.0E-12_wp)
            END DO

            alpha(:,3)=1.0_wp-SUM(alpha(:,:2),DIM=2)
            IF (ANY(alpha<0.0_wp)) ERROR STOP 'inadmissible blended composition'
            partial=alpha*SPREAD(rho,1,SIZE(z))
            CALL assemble_moments(h,12.0_wp,700.0_wp,x,rho,cp,bw,sw,q,flux)
            CALL direct_integral(h,12.0_wp,w,fw,700.0_wp*tw,partial,cp,rq,rf)

            DO j=1,6
                CALL require_close(q(j),rq(j),1.0E-12_wp)
                CALL require_close(flux(j),rf(j),1.0E-12_wp)
            END DO

            CALL boundary_volume_fractions(x,rho,blend_boundary_factor(omega,edge),edge_w)

            DO j=1,2
                CALL require_close(edge_w(j),am(j)*((1.0_wp-omega)+omega*edge(j)),1.0E-14_wp)
            END DO

            CALL require_close(SUM(edge_w),1.0_wp,1.0E-14_wp)
            CALL require_close(blend_boundary_factor(omega,0.4_wp),(1.0_wp-omega)+0.4_wp*omega,1.0E-14_wp)
        END DO

        WRITE(*,*) 'PASS: smooth thin-layer moment and boundary blending'

    END SUBROUTINE test_thin_layer_blend

    !> @brief Verify polynomial integration and both transition branches.
    SUBROUTINE test_quadrature()
        REAL(wp), ALLOCATABLE :: z(:),w(:)
        INTEGER :: k

        CALL column_grid(8,0.37_wp,z,w)

        DO k=0,5
            CALL require_close(SUM(w*z**k),1.0_wp/REAL(k+1,wp),1.0E-12_wp)
        END DO

        CALL column_grid(8,1.0_wp,z,w)
        CALL require_close(SUM(w),1.0_wp,1.0E-12_wp)
        WRITE(*,*) 'PASS: quadrature normalization'

    END SUBROUTINE test_quadrature

    !> @brief Check logarithmic initial axes and relative errors of small moments.
    SUBROUTINE test_logarithmic_sampling()
        TYPE(table_options_type) :: options
        REAL(wp), ALLOCATABLE :: nodes(:)
        REAL(wp) :: error

        options%adaptive=.TRUE.
        options%max_axis_nodes=257
        nodes=initial_axis(0.001_wp,1000.0_wp,7,options,.TRUE.)
        IF (SIZE(nodes)/=7) ERROR STOP 'invalid logarithmic axis count'
        IF (nodes(1)/=0.001_wp .OR. nodes(7)/=1000.0_wp) ERROR STOP 'log axis endpoint changed'
        CALL require_close(MINVAL(nodes(2:)/nodes(:6)),10.0_wp,1.0E-14_wp)
        CALL require_close(MAXVAL(nodes(2:)/nodes(:6)),10.0_wp,1.0E-14_wp)
        error=0.0_wp
        CALL compare_sample([2.0E-10_wp],[1.0E-10_wp],error,[.TRUE.])
        CALL require_close(error,1.0_wp,1.0E-14_wp)
        WRITE(*,*) 'PASS: logarithmic axes and relative moment accuracy'

    END SUBROUTINE test_logarithmic_sampling

    !> @brief Verify anisotropic refinement and exact multilinear recovery.
    SUBROUTINE test_adaptive_sampling()
        TYPE(sample_axis_type) :: axes(3)
        REAL(wp), ALLOCATABLE :: data(:,:,:,:)
        REAL(wp) :: worst
        INTEGER :: passes,n

        axes(1)%nodes=[0.0_wp,1.0_wp]
        axes(2)%nodes=[0.0_wp,1.0_wp]
        CALL insert_axis_node(axes(1),0.25_wp,129)
        CALL insert_axis_node(axes(1),0.25_wp,129)
        IF (SIZE(axes(1)%nodes)/=3) ERROR STOP 'duplicate transition node'
        CALL sample_tensor(axes(:2),linear_fields,2,1.0E-12_wp,.TRUE.,129,100000,12,data,worst,passes)
        IF (passes/=0 .OR. SIZE(axes(2)%nodes)/=2) ERROR STOP 'unnecessary linear refinement'
        CALL require_close(worst,0.0_wp,1.0E-14_wp)
        CALL require_close(data(2,2,2,1),1.25_wp,1.0E-14_wp)
        axes(1)%nodes=[0.0_wp,1.0_wp]
        CALL sample_tensor(axes(:2),curved_fields,1,1.0E-3_wp,.TRUE.,129,100000,12,data,worst,passes)
        n=SIZE(axes(1)%nodes)
        IF (passes<1 .OR. n<3 .OR. SIZE(axes(2)%nodes)/=2) ERROR STOP 'incorrect directional refinement'
        IF (MAXVAL(axes(1)%nodes(2:)-axes(1)%nodes(:n-1)) <=                                                           &
            MINVAL(axes(1)%nodes(2:)-axes(1)%nodes(:n-1))) ERROR STOP 'expected nonuniform axis'
        IF (worst>1.0E-3_wp) ERROR STOP 'adaptive manufactured error'
        axes(1)%nodes=[0.0_wp,1.0_wp]
        axes(3)%nodes=[0.0_wp,1.0_wp]
        CALL sample_tensor(axes,cubic_fields,1,1.0E-3_wp,.TRUE.,129,100000,12,data,worst,passes)
        IF (passes<1 .OR. SIZE(axes(1)%nodes)/=2 .OR. SIZE(axes(2)%nodes)/=2)                                          &
            ERROR STOP 'incorrect rank-three directional refinement'
        IF (worst>1.0E-3_wp) ERROR STOP 'adaptive rank-three error'
        WRITE(*,*) 'PASS: anisotropic adaptive tensor sampling'

    END SUBROUTINE test_adaptive_sampling

    !> @brief Manufactured multilinear fields with exact interpolants.
    !> @param[in] point Coordinates of the sample.
    !> @param[out] values Exact test fields.
    SUBROUTINE linear_fields(point,values)
        REAL(wp), INTENT(IN) :: point(3)
        REAL(wp), INTENT(OUT) :: values(:)

        values=[point(1)+2.0_wp*point(2),1.0_wp+point(1)*point(2)]

    END SUBROUTINE linear_fields

    !> @brief Manufactured curvature in the first direction only.
    !> @param[in] point Coordinates of the sample.
    !> @param[out] values Exact test field.
    SUBROUTINE curved_fields(point,values)
        REAL(wp), INTENT(IN) :: point(3)
        REAL(wp), INTENT(OUT) :: values(:)

        values(1)=point(1)**4+0.5_wp*point(2)

    END SUBROUTINE curved_fields

    !> @brief Manufactured curvature in the third direction only.
    !> @param[in] point Coordinates of the sample.
    !> @param[out] values Exact test field.
    SUBROUTINE cubic_fields(point,values)
        REAL(wp), INTENT(IN) :: point(3)
        REAL(wp), INTENT(OUT) :: values(:)

        values(1)=point(1)+point(2)+point(3)**3

    END SUBROUTINE cubic_fields

    !> @brief Independent composite midpoint rule with a graded mesh.
    !> @param[in] split Transition height normalized by thickness.
    !> @param[out] z Evaluation points.
    !> @param[out] w Cell widths.
    SUBROUTINE midpoint_grid(split,z,w)
        REAL(wp), INTENT(IN) :: split
        REAL(wp), ALLOCATABLE, INTENT(OUT) :: z(:),w(:)
        INTEGER, PARAMETER :: n=40000
        REAL(wp) :: a,b,left,right
        INTEGER :: i,j,k,ns
        REAL(wp) :: edge(3)

        edge=[0.0_wp,split,1.0_wp]
        ns=2
        IF (split==1.0_wp) ns=1
        ALLOCATE(z(ns*n),w(ns*n))
        k=0

        DO j=1,ns
            a=edge(j)
            b=edge(j+1)

            DO i=1,n
                left=a+(b-a)*(REAL(i-1,wp)/REAL(n,wp))**4
                right=a+(b-a)*(REAL(i,wp)/REAL(n,wp))**4
                k=k+1
                w(k)=right-left
                z(k)=0.5_wp*(left+right)
            END DO
        END DO

    END SUBROUTINE midpoint_grid

    !> @brief Independently integrate physical partial densities and fluxes.
    !> @param[in] h Layer thickness [m].
    !> @param[in] speed Depth-averaged speed [m/s].
    !> @param[in] w Integration weights.
    !> @param[in] f Normalized speed profile.
    !> @param[in] t Local temperature [K].
    !> @param[in] partial Partial mass densities, vertical coordinate by constituent [kg/m3].
    !> @param[in] cp Constituent specific heats [J/(kg K)].
    !> @param[out] q Reference conservative components.
    !> @param[out] flux Reference advective components.
    SUBROUTINE direct_integral(h,speed,w,f,t,partial,cp,q,flux)
        REAL(wp), INTENT(IN) :: h,speed,w(:),f(:),t(:),partial(:,:),cp(:)
        REAL(wp), INTENT(OUT) :: q(:),flux(:)
        REAL(wp) :: density(SIZE(w)),heat(SIZE(w))
        INTEGER :: i

        density=SUM(partial,DIM=2)
        heat=MATMUL(partial,cp)*t
        q(1)=h*SUM(w*density)
        q(2)=h*speed*SUM(w*density*f)
        q(3)=h*SUM(w*heat)
        flux(1)=h*speed*SUM(w*density*f)
        flux(2)=h*speed**2*SUM(w*density*f*f)
        flux(3)=h*speed*SUM(w*heat*f)

        DO i=1,SIZE(cp)
            q(i+3)=h*SUM(w*partial(:,i))
            flux(i+3)=h*speed*SUM(w*partial(:,i)*f)
        END DO

    END SUBROUTINE direct_integral

    !> @brief Compare common algebraic assembly against an independent integration.
    !> @param[in] h Layer thickness.
    !> @param[in] speed Unweighted mean speed.
    !> @param[in] tmean Unweighted mean temperature.
    !> @param[in] rho Constant constituent densities.
    !> @param[in] cp Constituent specific heats.
    !> @param[in] bulk Whole-volume moments.
    !> @param[in] solid Normalized solid moments.
    !> @param[in] reference_q Independently integrated conservative components.
    !> @param[in] reference_flux Independently integrated advective components.
    SUBROUTINE compare_assembly(h,speed,tmean,rho,cp,bulk,solid,reference_q,reference_flux)
        REAL(wp), INTENT(IN) :: h,speed,tmean,rho(:),cp(:),bulk(4),solid(:,:),reference_q(:),reference_flux(:)
        REAL(wp) :: q(SIZE(reference_q)),flux(SIZE(reference_flux)),x(SIZE(rho))
        INTEGER :: i

        x=reference_q(4:)/reference_q(1)
        CALL assemble_moments(h,speed,tmean,x,rho,cp,bulk,solid,q,flux)

        DO i=1,SIZE(q)
            CALL require_close(q(i),reference_q(i),2.0E-7_wp)
            CALL require_close(flux(i),reference_flux(i),2.0E-7_wp)
        END DO

        CALL require_close(q(1),SUM(q(4:)),1.0E-12_wp)
        CALL require_close(flux(1),SUM(flux(4:)),1.0E-12_wp)
        CALL require_close(flux(1),q(2),1.0E-12_wp)

    END SUBROUTINE compare_assembly

    !> @brief Recover the uniform map including absent solids and zero velocity.
    SUBROUTINE test_uniform()
        REAL(wp), PARAMETER :: rho(3)=[1500.0_wp,2500.0_wp,1.0_wp],cp(3)=[800.0_wp,900.0_wp,1000.0_wp]
        REAL(wp), PARAMETER :: x(3)=[0.0_wp,0.4_wp,0.6_wp],h=2.0_wp,speed=10.0_wp,t=400.0_wp
        REAL(wp) :: q(6),flux(6),mass,bulk(4),solid(4,2),boundary(3)
        INTEGER :: i

        bulk=1.0_wp
        solid=1.0_wp
        mass=h/SUM(x/rho)
        CALL assemble_moments(h,speed,t,x,rho,cp,bulk,solid,q,flux)
        CALL require_close(q(1),mass,1.0E-12_wp)
        CALL require_close(q(2),mass*speed,1.0E-12_wp)
        CALL require_close(q(3),mass*t*SUM(x*cp),1.0E-12_wp)

        DO i=1,3
            CALL require_close(q(i+3),mass*x(i),1.0E-12_wp)
        END DO

        DO i=1,6
            CALL require_close(flux(i),speed*q(i),1.0E-12_wp)
        END DO

        CALL boundary_volume_fractions(x,rho,[1.0_wp,1.0_wp],boundary)
        CALL require_close(SUM(boundary),1.0_wp,1.0E-15_wp)
        CALL require_close(boundary(2),mass*x(2)/(h*rho(2)),1.0E-15_wp)
        CALL require_close(boundary(1),0.0_wp,1.0E-15_wp)
        CALL assemble_moments(h,0.0_wp,t,x,rho,cp,bulk,solid,q,flux)
        IF (ANY(ABS(flux)>0.0_wp)) ERROR STOP 'zero-speed flux'
        WRITE(*,*) 'PASS: uniform conservative and flux identities'

    END SUBROUTINE test_uniform

    !> @brief Compare exact lava moments against an independent temperature/velocity integral.
    SUBROUTINE test_biagioli()
        REAL(wp), PARAMETER :: h=3.0_wp,u=2.0_wp,tm=1200.0_wp,ts=300.0_wp,n=2.0_wp,m=2.0_wp
        REAL(wp), PARAMETER :: k_fl=2.0_wp,k_soil=0.83_wp
        REAL(wp), PARAMETER :: rho(2)=[2800.0_wp,2600.0_wp],cp(2)=[900.0_wp,1100.0_wp]
        REAL(wp), PARAMETER :: x(2)=[0.25_wp,0.75_wp]
        REAL(wp), ALLOCATABLE :: z(:),w(:),f(:),t(:),partial(:,:)
        REAL(wp) :: bulk(4),ends(4),solid(4,1),delta,tb,tt,q(5),flux(5),density,basal_flux
        INTEGER :: i
        LOGICAL :: ok

        CALL biagioli_moments(h,tm,0.0_wp,0.0_wp,ts,n,m,k_fl,k_soil,1.0_wp,bulk,ends,basal_flux,ok)
        IF (.NOT.ok) ERROR STOP 'fixed-ground analytic profile rejected'
        CALL midpoint_grid(1.0_wp/n,z,w)
        delta=(tm-ts)/(n*m*k_fl/k_soil+1.0_wp-1.0_wp/(2.0_wp*n))
        tb=ts+n*m*k_fl/k_soil*delta
        tt=tb+delta
        f=1.5_wp*z*(2.0_wp-z)
        t=tb+delta*MIN(n*z,1.0_wp)
        CALL require_close(SUM(w*t),tm,1.0E-8_wp)
        CALL require_close(ends(3)*tm,tb,1.0E-12_wp)
        CALL require_close(ends(4)*tm,tt,1.0E-12_wp)
        CALL require_close(bulk(2),1.2_wp,1.0E-12_wp)
        CALL require_close(bulk(4),SUM(w*f*t)/tm,1.0E-8_wp)
        density=1.0_wp/SUM(x/rho)
        ALLOCATE(partial(SIZE(z),2))

        DO i=1,2
            partial(:,i)=x(i)*density
        END DO

        solid(:,1)=bulk
        CALL direct_integral(h,u,w,f,t,partial,cp,q,flux)
        CALL compare_assembly(h,u,tm,rho,cp,bulk,solid,q,flux)
        WRITE(*,*) 'PASS: Biagioli analytic thermal and velocity profiles'

    END SUBROUTINE test_biagioli

    !> @brief Compare dynamic contact moments and partial integrals with direct column integration.
    SUBROUTINE test_biagioli_contact()
        REAL(wp), PARAMETER :: n=2.0_wp,m=2.0_wp,kl=2.0_wp,kg=0.83_wp,tg=300.0_wp,tm=1200.0_wp
        REAL(wp), PARAMETER :: h_min=0.1_wp,ratio=2.0_wp,eps=1.0E-6_wp,cs=1.0E-20_wp
        REAL(wp), PARAMETER :: depths(5)=[0.05_wp,0.1_wp,0.15_wp,0.2_wp,1.0_wp]
        REAL(wp), PARAMETER :: removal(5)=[0.0_wp,0.25_wp,0.5_wp,0.75_wp,1.0_wp]
        REAL(wp), ALLOCATABLE :: z(:),w(:),f(:),t(:),zp(:),wp_part(:)
        REAL(wp) :: h,hd,td,omega,bulk(4),ends(4),flux,rl,rext,te,ref_flux,tb,tt,d,integral
        REAL(wp) :: bp(4),bm(4),ep(4),em(4),qp,qm,ip,im
        COMPLEX(wp) :: hc,tc,oc,bc(4),ec(4),qc,ic
        INTEGER :: i,j,k
        LOGICAL :: ok

        CALL midpoint_grid(1.0_wp/n,z,w)
        ALLOCATE(zp(SIZE(z)),wp_part(SIZE(z)))

        DO i=1,SIZE(depths)
            h=depths(i)
            omega=thin_layer_weight(h,h_min,ratio)

            DO j=1,3
                hd=0.0_wp
                td=0.0_wp
                te=tg
                rext=m*h/kg

                IF (j>1) THEN
                    hd=0.3_wp
                    td=850.0_wp
                    IF (j==3) td=1400.0_wp
                    te=td
                    rext=hd/(2.0_wp*kl)
                END IF

                rl=h/(n*kl)*(1.0_wp-0.5_wp/n)
                ref_flux=(tm-te)/(rl+rext)
                tb=tm-ref_flux*rl
                tt=tb+ref_flux*h/(n*kl)
                f=1.0_wp+omega*(1.5_wp*z*(2.0_wp-z)-1.0_wp)
                t=tm+omega*(tb+(tt-tb)*MIN(n*z,1.0_wp)-tm)

                CALL biagioli_moments(h,tm,hd,td,tg,n,m,kl,kg,omega,bulk,ends,flux,ok)
                IF (.NOT.ok) ERROR STOP 'dynamic Biagioli contact rejected'
                CALL require_close(flux,ref_flux,1.0E-13_wp)
                CALL require_close(SUM(w*t),tm,1.0E-8_wp)
                CALL require_close(bulk(2),SUM(w*f*f),1.0E-8_wp)
                CALL require_close(bulk(4),SUM(w*f*t)/tm,1.0E-8_wp)
                CALL require_close(ends(3)*tm,tm+omega*(tb-tm),1.0E-12_wp)
                CALL require_close(ends(4)*tm,tm+omega*(tt-tm),1.0E-12_wp)
                IF (omega==0.0_wp .AND. (ANY(bulk/=1.0_wp) .OR. ANY(ends/=1.0_wp)))                                    &
                    ERROR STOP 'analytic uniform branch not exact'

                DO k=1,SIZE(removal)
                    d=h*removal(k)
                    CALL biagioli_temperature_integral(h,d,tm,n,ends,integral,ok)
                    IF (.NOT.ok) ERROR STOP 'partial temperature integral rejected'
                    zp=z*d/h
                    wp_part=w*d
                    CALL require_close(integral,SUM(wp_part*(tm+omega*                                                 &
                        (tb+(tt-tb)*MIN(n*zp,1.0_wp)-tm))),1.0E-7_wp)
                    IF (d==h .AND. integral/=tm*h) ERROR STOP 'full immobilization not exact'
                END DO
            END DO
        END DO

        ! Complex-step derivatives through the blend and local contact, away from branch boundaries.
        h=0.15_wp
        hd=0.3_wp
        td=850.0_wp
        hc=CMPLX(h,cs,wp)
        tc=CMPLX(tm,0.0_wp,wp)
        oc=thin_layer_weight(hc,h_min,ratio)
        CALL biagioli_moments(hc,tc,hd,td,tg,n,m,kl,kg,oc,bc,ec,qc,ok)
        IF (.NOT.ok) ERROR STOP 'complex contact rejected'
        CALL biagioli_moments(h+eps,tm,hd,td,tg,n,m,kl,kg,thin_layer_weight(h+eps,h_min,ratio),bp,ep,qp,ok)
        IF (.NOT.ok) ERROR STOP 'positive thickness perturbation rejected'
        CALL biagioli_moments(h-eps,tm,hd,td,tg,n,m,kl,kg,thin_layer_weight(h-eps,h_min,ratio),bm,em,qm,ok)
        IF (.NOT.ok) ERROR STOP 'negative thickness perturbation rejected'

        DO i=1,4
            CALL require_close(AIMAG(bc(i))/cs,(bp(i)-bm(i))/(2.0_wp*eps),1.0E-7_wp)
            CALL require_close(AIMAG(ec(i))/cs,(ep(i)-em(i))/(2.0_wp*eps),1.0E-7_wp)
        END DO
        CALL require_close(AIMAG(qc)/cs,(qp-qm)/(2.0_wp*eps),1.0E-7_wp)
        d=0.025_wp
        CALL biagioli_temperature_integral(hc,CMPLX(d,0.0_wp,wp),tc,n,ec,ic,ok)
        IF (.NOT.ok) ERROR STOP 'complex partial integral rejected'
        CALL biagioli_temperature_integral(h+eps,d,tm,n,ep,ip,ok)
        IF (.NOT.ok) ERROR STOP 'positive integral perturbation rejected'
        CALL biagioli_temperature_integral(h-eps,d,tm,n,em,im,ok)
        IF (.NOT.ok) ERROR STOP 'negative integral perturbation rejected'
        CALL require_close(AIMAG(ic)/cs,(ip-im)/(2.0_wp*eps),1.0E-7_wp)

        omega=thin_layer_weight(h,h_min,ratio)
        CALL biagioli_moments(CMPLX(h,0.0_wp,wp),CMPLX(tm,cs,wp),hd,td,tg,n,m,kl,kg,                                   &
            CMPLX(omega,0.0_wp,wp),bc,ec,qc,ok)
        IF (.NOT.ok) ERROR STOP 'complex temperature perturbation rejected'
        CALL biagioli_moments(h,tm+0.01_wp,hd,td,tg,n,m,kl,kg,omega,bp,ep,qp,ok)
        IF (.NOT.ok) ERROR STOP 'positive temperature perturbation rejected'
        CALL biagioli_moments(h,tm-0.01_wp,hd,td,tg,n,m,kl,kg,omega,bm,em,qm,ok)
        IF (.NOT.ok) ERROR STOP 'negative temperature perturbation rejected'

        DO i=1,4
            CALL require_close(AIMAG(bc(i))/cs,(bp(i)-bm(i))/0.02_wp,1.0E-9_wp)
            CALL require_close(AIMAG(ec(i))/cs,(ep(i)-em(i))/0.02_wp,1.0E-9_wp)
        END DO
        CALL require_close(AIMAG(qc)/cs,(qp-qm)/0.02_wp,1.0E-9_wp)

        CALL biagioli_moments(0.0_wp,tm,hd,td,tg,n,m,kl,kg,0.0_wp,bulk,ends,flux,ok)
        IF (ok) ERROR STOP 'dry contact accepted'
        CALL biagioli_moments(h,tm,hd,0.0_wp,tg,n,m,kl,kg,omega,bulk,ends,flux,ok)
        IF (ok) ERROR STOP 'nonpositive deposit temperature accepted'
        CALL biagioli_moments(h,tm,0.0_wp,0.0_wp,tg,n,m,0.0_wp,kg,omega,bulk,ends,flux,ok)
        IF (ok) ERROR STOP 'zero conductivity accepted'
        CALL biagioli_temperature_integral(h,2*h,tm,n,ends,integral,ok)
        IF (ok) ERROR STOP 'excessive removal depth accepted'
        WRITE(*,*) 'PASS: dynamic Biagioli contact, blended moments and partial-depth integrals'

    END SUBROUTINE test_biagioli_contact

    !> @brief Validate Cerminara against a known amplitude and a polydisperse density integral.
    SUBROUTINE test_cerminara()
        REAL(wp), PARAMETER :: a=0.2374_wp,chi=3.6_wp,phi=0.0498_wp,zeta=1.74_wp,amp=0.65_wp
        REAL(wp), PARAMETER :: rho(3)=[1500.0_wp,2500.0_wp,0.8_wp],cp(3)=[800.0_wp,900.0_wp,1000.0_wp]
        REAL(wp), PARAMETER :: r(2)=[0.25_wp,0.75_wp],h=4.0_wp,u=12.0_wp,tm=500.0_wp
        REAL(wp), ALLOCATABLE :: z(:),w(:),eta(:),f(:),g(:),density(:),partial(:,:),t(:)
        REAL(wp) :: b,xs,bulk(4),ends(4),single(4),solid(4,2),factors(2),q(6),flux(6),alpha_mean,alpha_b
        INTEGER :: i

        b=1.0_wp-rho(3)*SUM(r/rho(:2))
        CALL midpoint_grid(1.0_wp,z,w)
        eta=(1.0_wp+chi)*z
        f=eta**a*EXP(-((eta-1.0_wp)/chi)**2-a*(eta-1.0_wp))
        f=f/SUM(w*f)
        g=amp*EXP(-phi*eta**zeta)
        density=rho(3)/(1.0_wp-b*g)
        xs=SUM(w*density*g)/SUM(w*density)
        ALLOCATE(partial(SIZE(z),3),t(SIZE(z)))
        t=tm

        DO i=1,2
            partial(:,i)=r(i)*density*g
        END DO

        partial(:,3)=density*(1.0_wp-g)
        CALL cerminara_moments(xs,b,a,chi,phi,zeta,32,1.0E-8_wp,bulk,ends,single,factors)
        solid(:,1)=single
        solid(:,2)=single
        alpha_mean=SUM(w*density*g)*SUM(r/rho(:2))
        alpha_b=rho(3)*amp/(1.0_wp-b*amp)*SUM(r/rho(:2))
        CALL require_close(factors(1),alpha_b/alpha_mean,1.0E-8_wp)
        CALL direct_integral(h,u,w,f,t,partial,cp,q,flux)
        CALL compare_assembly(h,u,tm,rho,cp,bulk,solid,q,flux)
        CALL cerminara_moments(0.0_wp,b,a,chi,phi,zeta,32,1.0E-8_wp,bulk,ends,single,factors)
        IF (factors(1)<1.0_wp) ERROR STOP 'invalid absent-solid limit'
        CALL cerminara_moments(xs,b,a,chi,0.0_wp,zeta,32,1.0E-8_wp,bulk,ends,single,factors)
        CALL require_close(factors(1),1.0_wp,1.0E-12_wp)
        CALL require_close(single(1),1.0_wp,1.0E-12_wp)
        WRITE(*,*) 'PASS: Cerminara integrated mass normalization and polydisperse fluxes'

    END SUBROUTINE test_cerminara

    !> @brief Validate the Keim split and full-depth branches and shared terminal speed.
    SUBROUTINE test_keim()
        REAL(wp), PARAMETER :: h=5.0_wp,u=20.0_wp,ks=0.02_wp,d=0.42_wp,kappa=0.4_wp,beta=1.0_wp,tm=500.0_wp
        REAL(wp), PARAMETER :: rho(3)=[1500.0_wp,2500.0_wp,0.9_wp],cp(3)=[800.0_wp,900.0_wp,1000.0_wp]
        REAL(wp), PARAMETER :: alpha(2)=[0.0001_wp,0.0002_wp],diam(2)=[0.00005_wp,0.0002_wp],nu=2.0E-5_wp
        TYPE(mass_exchange_config_type) :: config
        REAL(wp), ALLOCATABLE :: z(:),w(:),f(:),g(:),partial(:,:),t(:)
        REAL(wp) :: a,cf,norm,ws,eps_s,bulk(4),ends(4),solid(4,2),factors(2),q(6),flux(6),bound(2),b3,s3
        INTEGER :: i

        grav=9.81_wp
        pres=101325.0_wp
        sp_gas_const_a=287.0_wp
        muRef_Suth=1.716E-5_wp
        Tref_Suth=273.15_wp
        S_mu=110.4_wp
        kin_visc_c=nu
        sutherland_flag=.FALSE.
        CALL require_close(carrier_kinematic_viscosity(tm,pres/(sp_gas_const_a*tm),1.0_wp,[REAL(wp) ::])/nu,           &
            1.0_wp,1.0E-15_wp)
        sutherland_flag=.TRUE.
        CALL require_close(carrier_kinematic_viscosity(Tref_Suth,pres/(sp_gas_const_a*Tref_Suth),                      &
            1.0_wp,[REAL(wp) ::])/(muRef_Suth/(pres/(sp_gas_const_a*Tref_Suth))),1.0_wp,1.0E-15_wp)
        sutherland_flag=.FALSE.
        config%deposition%collective_settling_flag=.FALSE.
        a=30.0_wp*h/ks
        norm=(1.0_wp+1.0_wp/a)*LOG(1.0_wp+a*d)-d
        cf=(kappa/norm)**2
        CALL midpoint_grid(d,z,w)
        f=LOG(1.0_wp+a*MIN(z,d))/norm
        eps_s=beta*kappa*u*SQRT(cf)*(h*d/6.0_wp+ks/60.0_wp)
        ALLOCATE(partial(SIZE(z),3),t(SIZE(z)))
        t=tm
        partial(:,3)=1.0_wp

        DO i=1,2
            ws=settling_velocity(config,diam(i),rho(i),rho(3),1.0_wp/nu)
            g=EXP(-ws*h*MIN(z,d)/eps_s)
            g=g/SUM(w*g)
            partial(:,i)=rho(i)*alpha(i)*g
            partial(:,3)=partial(:,3)-alpha(i)*g
            CALL keim_moments(h,ws/u,ks,cf,kappa,beta,32,1.0E-8_wp,bulk,ends,solid(:,i),factors,b3,s3)
            CALL require_close(b3,SUM(w*f**3),1.0E-8_wp)
            CALL require_close(s3,SUM(w*g*f**3),1.0E-8_wp)
            CALL require_close(factors(2),EXP(-ws*h*d/eps_s)*factors(1),1.0E-12_wp)
            CALL require_close(ends(2),LOG(1.0_wp+a*d)/norm,1.0E-12_wp)
            CALL require_close(solid(1,i),SUM(w*g*f),1.0E-8_wp)
            bound(i)=keim_basal_upper_bound(h,h,ws/u,ks,cf,kappa,beta)
            IF (factors(1)>bound(i)) ERROR STOP 'invalid local basal bound'
        END DO

        IF (MINVAL(partial(:,3))<0.0_wp) ERROR STOP 'invalid test column'
        partial(:,3)=rho(3)*partial(:,3)
        CALL direct_integral(h,u,w,f,t,partial,cp,q,flux)
        CALL compare_assembly(h,u,tm,rho,cp,bulk,solid,q,flux)
        IF (basal_volume_bound(q(4:5)/q(1),rho(:2),rho(3),bound)<SUM(alpha)) ERROR STOP 'invalid basal bound'
        CALL keim_moments(0.01_wp,0.0_wp,0.1_wp,0.004_wp,kappa,beta,32,1.0E-8_wp,bulk,ends,solid(:,1),factors)
        CALL require_close(factors(1),1.0_wp,1.0E-12_wp)
        CALL require_close(solid(1,1),1.0_wp,1.0E-12_wp)
        CALL require_close(solid(2,1),bulk(2),1.0E-12_wp)
        ! Nonzero settling on the full-depth branch must use the actual normalized gradient.
        a=30.0_wp*0.01_wp/0.1_wp
        norm=(1.0_wp+1.0_wp/a)*LOG(1.0_wp+a)-1.0_wp
        cf=0.004_wp
        ws=1.0_wp
        eps_s=beta*cf*u*norm*(0.01_wp/6.0_wp+0.1_wp/60.0_wp)
        CALL keim_moments(0.01_wp,ws/u,0.1_wp,cf,kappa,beta,32,1.0E-8_wp,bulk,ends,solid(:,1),factors)
        CALL require_close(factors(2)/factors(1),EXP(-ws*0.01_wp/eps_s),1.0E-12_wp)
        CALL require_close(factors(1)*eps_s/(ws*0.01_wp)*(1.0_wp-EXP(-ws*0.01_wp/eps_s)),1.0_wp,1.0E-12_wp)
        IF (factors(1)>keim_basal_upper_bound(0.009_wp,0.011_wp,ws/u,0.1_wp,cf,kappa,beta))                            &
            ERROR STOP 'invalid corrected full-depth basal bound'
        ws=settling_velocity(config,1.0E-7_wp,rho(1),rho(3),1.0_wp/nu)
        CALL require_close(ws/((rho(1)/rho(3)-1.0_wp)*grav*1.0E-14_wp/(18.0_wp*nu)),1.0_wp,1.0E-5_wp)
        WRITE(*,*) 'PASS: Keim split, full-depth and settling reference limits'

    END SUBROUTINE test_keim

    !> @brief Independently integrate an extreme Keim basal layer and check a cell bound.
    SUBROUTINE test_keim_strong_stratification()
        REAL(wp), PARAMETER :: h=500.0_wp,u=0.001_wp,ks=0.1_wp,d=0.0004_wp,kappa=0.4_wp,beta=1.0_wp,ws=5.0_wp
        REAL(wp), ALLOCATABLE :: z(:),w(:),f(:),g(:)
        REAL(wp) :: a,norm,cf,decay,gnorm,top,plateau,bulk(4),ends(4),solid(4),factors(2),ref(2),bound
        INTEGER :: i

        ! Choose the friction coefficient from an independently specified log-layer thickness.
        a=30.0_wp*h/ks
        norm=(1.0_wp+1.0_wp/a)*LOG(1.0_wp+a*d)-d
        cf=(kappa/norm)**2
        decay=ws*h*d/(beta*kappa*u*SQRT(cf)*(h*d/6.0_wp+ks/60.0_wp))
        gnorm=d*(1.0_wp-EXP(-decay))/decay+(1.0_wp-d)*EXP(-decay)
        CALL midpoint_grid(16.0_wp/decay,z,w)
        f=LOG(1.0_wp+a*d*z)/norm
        g=EXP(-decay*z)/gnorm
        top=LOG(1.0_wp+a*d)/norm
        plateau=(1.0_wp-d)*EXP(-decay)/gnorm
        ref=[d*SUM(w*g*f)+plateau*top,d*SUM(w*g*f*f)+plateau*top*top]
        CALL keim_moments(h,ws/u,ks,cf,kappa,beta,32,1.0E-8_wp,bulk,ends,solid,factors)
        CALL require_close(factors(1)*gnorm,1.0_wp,1.0E-10_wp)

        DO i=1,2
            CALL require_close(solid(i)/ref(i),1.0_wp,2.0E-7_wp)
        END DO

        bound=keim_basal_upper_bound(490.0_wp,h,ws/u,ks,cf,kappa,beta)

        DO i=0,4
            CALL keim_moments(490.0_wp+2.5_wp*i,ws/(u*(1.0_wp+0.1_wp*i)),ks,cf,kappa,beta,32,1.0E-8_wp,                &
                bulk,ends,solid,factors)
            IF (factors(1)>bound) ERROR STOP 'invalid extreme local basal bound'
        END DO

        ! At the same depth, a fast current must not inherit the low-speed global limit.
        IF (keim_basal_upper_bound(490.0_wp,h,ws/200.0_wp,ks,cf,kappa,beta)>=bound)                                    &
            ERROR STOP 'local bound did not respond to speed'
        WRITE(*,*) 'PASS: strongly stratified Keim moments and local basal bounds'

    END SUBROUTINE test_keim_strong_stratification

    !> @brief Scan local bounds and quadrature across the full extreme coordinate box.
    SUBROUTINE test_keim_domain_scan()
        REAL(wp) :: h(17),u(17),ws(5),bulk(4),ends(4),solid(4),factors(2),bound
        REAL(wp) :: hp,up,sp
        INTEGER :: i,j,k,m,n

        DO i=1,17
            h(i)=EXP(LOG(0.001_wp)+(i-1)*(LOG(500.0_wp)-LOG(0.001_wp))/16)
            u(i)=EXP(LOG(0.001_wp)+(i-1)*(LOG(300.0_wp)-LOG(0.001_wp))/16)
        END DO

        ws=[0.1_wp,0.5_wp,1.0_wp,3.0_wp,5.0_wp]
        n=0

        DO k=1,4
            DO j=1,16
                DO i=1,16
                    bound=keim_basal_upper_bound(h(i),h(i+1),ws(k+1)/u(j),0.1_wp,0.01_wp,0.4_wp,1.0_wp)

                    DO m=0,2
                        hp=h(i)+(h(i+1)-h(i))*REAL(m,wp)/2
                        up=u(j)+(u(j+1)-u(j))*REAL(2-m,wp)/2
                        sp=0.5_wp*(ws(k)+ws(k+1))
                        CALL keim_moments(hp,sp/up,0.1_wp,0.01_wp,0.4_wp,1.0_wp,32,1.0E-8_wp,bulk,ends,solid,factors)
                        IF (factors(1)>bound) ERROR STOP 'invalid local enclosure'
                        n=n+1
                    END DO
                END DO
            END DO
        END DO

        WRITE(*,*) 'PASS: full-range prescribed-settling scan:',n,' states'

    END SUBROUTINE test_keim_domain_scan

END PROGRAM test_profiles
