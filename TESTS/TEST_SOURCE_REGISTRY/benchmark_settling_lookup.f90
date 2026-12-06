!> @brief Test-only triangular composition lookup versus the production terminal-speed law.
PROGRAM benchmark_settling_lookup
    USE omp_lib, ONLY : omp_get_wtime,omp_set_num_threads,omp_get_num_threads,omp_set_dynamic
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE constitutive_parameters_2d, ONLY : grav,pres,sp_gas_const_a,sp_gas_const_g,                                    &
        muRef_Suth,Tref_Suth,S_mu,gas_viscosity_model
    USE gas_transport_2d, ONLY : carrier_kinematic_viscosity
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity
    USE table_inversion, ONLY : solve_inverse,inversion_stats_type
    USE table_moments, ONLY : assemble_moments
    USE keim_profiles, ONLY : keim_moments
    IMPLICIT NONE

    INTEGER, PARAMETER :: ns=32768,nc=2,nrep=5,passes=4
    REAL(wp), PARAMETER :: t_min=250.0_wp,t_max=1500.0_wp
    REAL(wp), PARAMETER :: diam(nc)=[1.0E-4_wp,4.0E-4_wp],density(nc)=[1500.0_wp,2500.0_wp]
    REAL(wp), PARAMETER :: dt=1.0E-3_wp,dy=1.0E-6_wp
    INTEGER, PARAMETER :: ni=4096,nh=33,nq=129
    REAL(wp), PARAMETER :: h_min=0.5_wp,h_max=0.8_wp,q_min=0.001_wp,q_max=1.0_wp
    REAL(wp), PARAMETER :: cp(5)=[800.0_wp,900.0_wp,1850.0_wp,850.0_wp,1005.0_wp]
    TYPE(mass_exchange_config_type) :: config
    REAL(wp) :: moments(2,nh,nq),states(3,ni),composition(5,ni),targets(8,ni),seeds(3,ni)
    REAL(wp) :: inv_reference(3,ni,2),inv_output(3,ni),inverse_error(2),physical_error(2)
    INTEGER :: inv_work(ni,2),work(ni),failures
    LOGICAL :: accepted
    REAL(wp), ALLOCATABLE :: table(:,:,:),samples(:,:),reference(:,:),output(:,:),lookup_reference(:,:)
    REAL(wp) :: t,y(2),w(nc),grad(nc,3),fd(nc,3),plus(nc),minus(nc),q(3),err(4),sumerr
    REAL(wp) :: start,build_time,elapsed,checksum,step
    INTEGER :: n,nt,nvertices,level,it,iw,ic,k,i,j,thread,rep,pass,method,actual_threads

    grav=9.81_wp
    pres=101325.0_wp
    sp_gas_const_a=287.05_wp
    sp_gas_const_g=[461.52_wp,188.92_wp]
    gas_viscosity_model=[CHARACTER(16) :: 'H2O','CO2']
    muRef_Suth=1.716E-5_wp
    Tref_Suth=273.15_wp
    S_mu=110.4_wp
    sutherland_flag=.TRUE.
    config%deposition%collective_settling_flag=.FALSE.
    CALL omp_set_dynamic(.FALSE.)
    ALLOCATE(samples(3,ns),reference(nc,ns),output(nc,ns),lookup_reference(nc,ns))

    ! Deterministic off-grid samples; reflection maps the square to the gas simplex.
    DO i=1,ns
        q=REAL([MOD(7919*i,104729),MOD(1049*i,65521),MOD(3011*i,65519)],wp)                                            &
            /[104729.0_wp,65521.0_wp,65519.0_wp]
        IF (SUM(q(2:))>1.0_wp) q(2:)=1.0_wp-q(2:)
        samples(:,i)=[t_min+(t_max-t_min)*q(1),q(2:)]
        CALL direct(samples(:,i),reference(:,i))
    END DO

    CALL prepare_inverse_samples()
    PRINT '(A)', 'kind,n,nt,bytes,threads,repeat,seconds,checksum,max_relative,rms_relative,dT_scaled,dY_scaled,'//    &
        'calls,map_evaluations,primitive_error,direct_map_residual'

    DO level=0,3
        n=10*2**level
        nt=25*2**level+1
        nvertices=(n+1)*(n+2)/2
        ALLOCATE(table(nc,nvertices,nt))
        start=omp_get_wtime()

        DO it=1,nt
            t=t_min+(t_max-t_min)*REAL(it-1,wp)/REAL(nt-1,wp)

            DO iw=0,n
                DO ic=0,n-iw
                    y=REAL([iw,ic],wp)/REAL(n,wp)
                    CALL direct([t,y],table(:,vertex(iw,ic),it))
                END DO
            END DO
        END DO

        build_time=omp_get_wtime()-start
        err=0.0_wp
        sumerr=0.0_wp

        DO i=1,ns
            q=samples(:,i)
            CALL lookup(q,lookup_reference(:,i))
            CALL lookup(q,w,grad)
            IF (MAXVAL(ABS(w/lookup_reference(:,i)-1.0_wp))>8.0_wp*EPSILON(1.0_wp))                                    &
                ERROR STOP 'lookup derivative path changed value'
            w=lookup_reference(:,i)
            err(1)=MAX(err(1),MAXVAL(ABS(w/reference(:,i)-1.0_wp)))
            sumerr=sumerr+SUM((w/reference(:,i)-1.0_wp)**2)

            ! Centered derivatives at interior states, scaled by the local speed.
            IF (MIN(q(2),q(3),1.0_wp-SUM(q(2:)))<=2.0_wp*dy) CYCLE
            IF (MIN(q(1)-t_min,t_max-q(1))<=2.0_wp*dt) CYCLE

            DO j=1,3
                step=dy
                IF (j==1) step=dt
                q=samples(:,i)
                q(j)=q(j)+step
                CALL direct(q,plus)
                q(j)=q(j)-2.0_wp*step
                CALL direct(q,minus)
                fd(:,j)=(plus-minus)/(2.0_wp*step)
            END DO

            err(2)=MAX(err(2),MAXVAL(ABS(grad(:,1)-fd(:,1))/reference(:,i))*samples(1,i))
            DO j=2,3
                err(3)=MAX(err(3),MAXVAL(ABS(grad(:,j)-fd(:,j))/reference(:,i)))
            END DO
        END DO

        ! Explicitly check all three vertices of the simplex at a table temperature.
        DO k=0,2
            y=0.0_wp
            IF (k>0) y(k)=1.0_wp
            CALL direct([t_min,y],plus)
            CALL lookup([t_min,y],minus)
            IF (MAXVAL(ABS(minus/plus-1.0_wp))>1.0E-13_wp) ERROR STOP 'lookup vertex recovery'
        END DO

        err(4)=SQRT(sumerr/REAL(ns*nc,wp))
        CALL emit('build',0,0,build_time,0.0_wp,err,0,0,0.0_wp,0.0_wp)
        CALL inverse_preflight()

        DO thread=1,4,3
            CALL omp_set_num_threads(thread)
            !$OMP PARALLEL DEFAULT(SHARED)
            !$OMP SINGLE
            actual_threads=omp_get_num_threads()
            !$OMP END SINGLE
            !$OMP END PARALLEL

            DO rep=0,nrep
                ! Interleave timing order; repetition zero is a warm-up.
                DO method=0,1
                    k=MOD(method+rep,2)
                    start=omp_get_wtime()

                    DO pass=1,passes
                        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i) SCHEDULE(STATIC)
                        DO i=1,ns
                            IF (k==0) THEN
                                CALL direct(samples(:,i),output(:,i))
                            ELSE
                                CALL lookup(samples(:,i),output(:,i))
                            END IF
                        END DO
                        !$OMP END PARALLEL DO
                    END DO

                    elapsed=omp_get_wtime()-start
                    checksum=SUM(output)
                    IF (k==0) THEN
                        IF (ANY(output/=reference)) ERROR STOP 'direct thread-dependent output'
                        IF (rep>0)                                                                                     &
                            CALL emit('direct',actual_threads,rep,elapsed,checksum,err,ns*passes,0,0.0_wp,0.0_wp)
                    ELSE
                        IF (ANY(output/=lookup_reference)) ERROR STOP 'lookup thread-dependent output'
                        IF (rep>0)                                                                                     &
                            CALL emit('lookup',actual_threads,rep,elapsed,checksum,err,ns*passes,0,0.0_wp,0.0_wp)
                    END IF
                END DO
            END DO

            DO rep=0,nrep
                DO method=0,1
                    k=MOD(method+rep,2)
                    start=omp_get_wtime()
                    failures=0

                    DO pass=1,passes
                        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,accepted) REDUCTION(+:failures) SCHEDULE(STATIC)
                        DO i=1,ni
                            CALL inverse_cell(i,k,inv_output(:,i),work(i),accepted)
                            IF (.NOT.accepted) failures=failures+1
                        END DO
                        !$OMP END PARALLEL DO
                    END DO

                    elapsed=omp_get_wtime()-start
                    IF (failures/=0) ERROR STOP 'inverse benchmark failed'
                    IF (ANY(inv_output/=inv_reference(:,:,k+1)) .OR. ANY(work/=inv_work(:,k+1)))                       &
                        ERROR STOP 'inverse thread-dependent output or work'
                    checksum=SUM(inv_output)

                    IF (rep>0) THEN
                        IF (k==0) THEN
                            CALL emit('inverse_direct',actual_threads,rep,elapsed,checksum,err,ni*passes,              &
                                SUM(work)*passes,inverse_error(k+1),physical_error(k+1))
                        ELSE
                            CALL emit('inverse_lookup',actual_threads,rep,elapsed,checksum,err,ni*passes,              &
                                SUM(work)*passes,inverse_error(k+1),physical_error(k+1))
                        END IF
                    END IF
                END DO
            END DO
        END DO

        DEALLOCATE(table)
    END DO

CONTAINS

    !> @brief Evaluate both classes with one local mixture viscosity.
    !> @param[in] state Temperature [K] and water/CO2 gas mass fractions.
    !> @param[out] speed Two terminal speeds [m/s].
    SUBROUTINE direct(state,speed)
        REAL(wp), INTENT(IN) :: state(3)
        REAL(wp), INTENT(OUT) :: speed(nc)
        REAL(wp) :: rho,inv_nu,r
        INTEGER :: c

        r=(1.0_wp-SUM(state(2:)))*sp_gas_const_a+SUM(state(2:)*sp_gas_const_g)
        rho=pres/(state(1)*r)
        inv_nu=1.0_wp/carrier_kinematic_viscosity(state(1),rho,1.0_wp,state(2:))
        DO c=1,nc
            speed(c)=settling_velocity(config,diam(c),density(c),rho,inv_nu)
        END DO
    END SUBROUTINE direct

    !> @brief Packed index of one triangular composition-grid vertex.
    !> @param[in] a Integer water coordinate, from zero to n.
    !> @param[in] b Integer CO2 coordinate, from zero to n-a.
    !> @return One-based index into the read-only packed table.
    INTEGER FUNCTION vertex(a,b) RESULT(index)
        INTEGER, INTENT(IN) :: a,b
        index=1+a*(n+1)-a*(a-1)/2+b
    END FUNCTION vertex

    !> @brief Linear interpolation in T and barycentric interpolation on a composition triangle.
    !> @param[in] state Temperature [K] and water/CO2 gas mass fractions.
    !> @param[out] speed Interpolated terminal speeds [m/s].
    !> @param[out] derivative Optional local derivative with respect to T, water and CO2.
    SUBROUTINE lookup(state,speed,derivative)
        REAL(wp), INTENT(IN) :: state(3)
        REAL(wp), INTENT(OUT) :: speed(nc)
        REAL(wp), INTENT(OUT), OPTIONAL :: derivative(nc,3)
        REAL(wp) :: a,b,f,ta,wgt(3),lo(nc),hi(nc),da(nc,2),db(nc,2)
        INTEGER :: ia,ib,jt,v(3),j

        a=state(2)*n
        b=state(3)*n
        ia=MIN(n-1,INT(a))
        ib=MIN(n-ia-1,INT(b))
        a=a-ia
        b=b-ib
        ta=(state(1)-t_min)*REAL(nt-1,wp)/(t_max-t_min)
        jt=MIN(nt-1,INT(ta)+1)
        f=ta-REAL(jt-1,wp)

        IF (a+b<=1.0_wp .OR. ia+ib==n-1) THEN
            v=[vertex(ia,ib),vertex(ia+1,ib),vertex(ia,ib+1)]
            wgt=[1.0_wp-a-b,a,b]
        ELSE
            v=[vertex(ia+1,ib+1),vertex(ia,ib+1),vertex(ia+1,ib)]
            wgt=[a+b-1.0_wp,1.0_wp-a,1.0_wp-b]
        END IF

        lo=table(:,v(1),jt)*wgt(1)+table(:,v(2),jt)*wgt(2)+table(:,v(3),jt)*wgt(3)
        hi=table(:,v(1),jt+1)*wgt(1)+table(:,v(2),jt+1)*wgt(2)+table(:,v(3),jt+1)*wgt(3)
        speed=(1.0_wp-f)*lo+f*hi

        IF (PRESENT(derivative)) THEN
            derivative(:,1)=(hi-lo)*REAL(nt-1,wp)/(t_max-t_min)
            DO j=1,2
                IF (a+b<=1.0_wp .OR. ia+ib==n-1) THEN
                    da(:,j)=table(:,v(2),jt+j-1)-table(:,v(1),jt+j-1)
                    db(:,j)=table(:,v(3),jt+j-1)-table(:,v(1),jt+j-1)
                ELSE
                    da(:,j)=table(:,v(1),jt+j-1)-table(:,v(2),jt+j-1)
                    db(:,j)=table(:,v(1),jt+j-1)-table(:,v(3),jt+j-1)
                END IF
            END DO
            derivative(:,2)=n*((1.0_wp-f)*da(:,1)+f*da(:,2))
            derivative(:,3)=n*((1.0_wp-f)*db(:,1)+f*db(:,2))
        END IF
    END SUBROUTINE lookup

    !> @brief Prepare a common reduced moment grid and direct-map conservative targets.
    SUBROUTINE prepare_inverse_samples()
        REAL(wp) :: h,ratio,bulk(4),solid(4),ends(4),factors(2),y(2)
        INTEGER :: ih,iq,i,j
        LOGICAL :: ok

        DO iq=1,nq
            ratio=q_min*(q_max/q_min)**(REAL(iq-1,wp)/REAL(nq-1,wp))
            DO ih=1,nh
                h=h_min+(h_max-h_min)*REAL(ih-1,wp)/REAL(nh-1,wp)
                CALL keim_moments(h,ratio,0.1_wp,0.01_wp,0.4_wp,1.0_wp,32,1.0E-8_wp,bulk,ends,solid,factors)
                moments(:,ih,iq)=[solid(1),factors(1)]
            END DO
        END DO

        DO i=1,ni
            j=1+MOD(7*i,ns)
            y=samples(2:,j)
            states(:,i)=[0.6_wp+0.1_wp*y(1),15.0_wp+5.0_wp*y(2),                                                       &
                400.0_wp+800.0_wp*(samples(1,j)-t_min)/(t_max-t_min)]
            composition(:,i)=[0.04_wp,0.06_wp,0.9_wp*y,0.9_wp*(1.0_wp-SUM(y))]
            CALL inverse_map(0,states(:,i),composition(:,i),targets(:,i),ok)
            IF (.NOT.ok) ERROR STOP 'invalid direct inverse reference'
            seeds(:,i)=[states(1,i),targets(2,i)/targets(1,i),states(3,i)]
        END DO
    END SUBROUTINE prepare_inverse_samples

    !> @brief Conservative-only test map; both strategies share the same moment grid and assembly.
    !> @details Restricted dilute test domain; not the production table reader or a packing certificate.
    !> @param[in] context Integer zero for direct terminal speeds, one for the candidate lookup.
    !> @param[in] state Thickness [m], speed [m/s], temperature [K].
    !> @param[in] x Integrated mass fractions of solids, additional gases and residual air.
    !> @param[out] target Conservative quantities in the generic moment layout.
    !> @param[out] ok True for an accepted dilute test state.
    SUBROUTINE inverse_map(context,state,x,target,ok)
        CLASS(*), INTENT(IN) :: context
        REAL(wp), INTENT(IN) :: state(3),x(:)
        REAL(wp), INTENT(OUT) :: target(:)
        LOGICAL, INTENT(OUT) :: ok
        REAL(wp) :: y(2),ws(nc),rho(5),bulk(4),solid(4,nc),a,b,q,ht,qt,m(2),alpha(5),limit
        INTEGER :: c,ih,iq

        ok=.FALSE.
        IF (state(1)<h_min .OR. state(1)>h_max .OR. state(2)<=0.0_wp .OR.                                              &
            state(3)<t_min .OR. state(3)>t_max) RETURN
        y=x(3:4)/SUM(x(3:))
        SELECT TYPE (context)
        TYPE IS (INTEGER)
            IF (context==0) THEN
                CALL direct([state(3),y],ws)
            ELSE
                CALL lookup([state(3),y],ws)
            END IF
        CLASS DEFAULT
            ERROR STOP 'invalid benchmark inverse context'
        END SELECT
        rho=[density,pres/(state(3)*sp_gas_const_g),pres/(state(3)*sp_gas_const_a)]
        alpha=x/rho/SUM(x/rho)
        bulk=[1.0_wp,0.0_wp,1.0_wp,0.0_wp]
        solid=0.0_wp
        ht=(state(1)-h_min)*REAL(nh-1,wp)/(h_max-h_min)
        ih=MIN(nh-1,INT(ht)+1)
        a=ht-REAL(ih-1,wp)
        limit=0.0_wp

        DO c=1,nc
            q=ws(c)/state(2)
            IF (q<q_min .OR. q>q_max) RETURN
            qt=LOG(q/q_min)*REAL(nq-1,wp)/LOG(q_max/q_min)
            iq=MIN(nq-1,INT(qt)+1)
            ! Interpolate linearly in the physical ratio, as the production reader does.
            q=q_min*(q_max/q_min)**(REAL(iq-1,wp)/REAL(nq-1,wp))
            b=(ws(c)/state(2)-q)/(q*((q_max/q_min)**(1.0_wp/REAL(nq-1,wp))-1.0_wp))
            m=(1.0_wp-b)*((1.0_wp-a)*moments(:,ih,iq)+a*moments(:,ih+1,iq))+                                           &
                b*((1.0_wp-a)*moments(:,ih,iq+1)+a*moments(:,ih+1,iq+1))
            solid(1,c)=m(1)
            solid(3,c)=1.0_wp
            limit=limit+alpha(c)*m(2)
        END DO

        IF (limit>0.005_wp) RETURN
        CALL assemble_moments(state(1),state(2),state(3),x,rho,cp,bulk,solid,target)
        ok=.TRUE.
    END SUBROUTINE inverse_map

    !> @brief Run the production Gauss-Seidel/Aitken inverse for a single test target.
    !> @param[in] index Sample index.
    !> @param[in] method Direct (0) or lookup (1) terminal speed.
    !> @param[out] recovered Recovered primitives.
    !> @param[out] evaluations Number of conservative map evaluations.
    !> @param[out] ok True if the requested inverse converged.
    SUBROUTINE inverse_cell(index,method,recovered,evaluations,ok)
        INTEGER, INTENT(IN) :: index,method
        REAL(wp), INTENT(OUT) :: recovered(3)
        INTEGER, INTENT(OUT) :: evaluations
        LOGICAL, INTENT(OUT) :: ok
        TYPE(inversion_stats_type) :: stats
        REAL(wp) :: x(5)

        CALL solve_inverse(inverse_map,method,targets(:,index),seeds(:,index),1.0E-10_wp,200,.TRUE.,                   &
            recovered,x,ok,stats)
        evaluations=stats%evaluations
    END SUBROUTINE inverse_cell

    !> @brief Check both inverse paths against identical direct-map targets before timing.
    SUBROUTINE inverse_preflight()
        REAL(wp) :: q(8),scale(8)
        INTEGER :: i,method
        LOGICAL :: ok

        inverse_error=0.0_wp
        physical_error=0.0_wp
        DO method=0,1
            DO i=1,ni
                CALL inverse_cell(i,method,inv_reference(:,i,method+1),inv_work(i,method+1),ok)
                IF (.NOT.ok) ERROR STOP 'inverse preflight rejected sample'
                inverse_error(method+1)=MAX(inverse_error(method+1),                                                   &
                    MAXVAL(ABS(inv_reference(:,i,method+1)/states(:,i)-1.0_wp)))
                CALL inverse_map(0,inv_reference(:,i,method+1),composition(:,i),q,ok)
                IF (.NOT.ok) ERROR STOP 'recovered inverse outside direct-map domain'
                scale=MAX(ABS(targets(:,i)),EPSILON(1.0_wp)*targets(1,i))
                physical_error(method+1)=MAX(physical_error(method+1),MAXVAL(ABS(q-targets(:,i))/scale))
            END DO
        END DO
    END SUBROUTINE inverse_preflight

    !> @brief Write one machine-readable timing or build row outside the measured region.
    !> @param[in] kind Operation label.
    !> @param[in] threads Observed OpenMP team size (zero for serial setup).
    !> @param[in] iteration Timed repetition number.
    !> @param[in] seconds Wall-clock duration.
    !> @param[in] check_value Deterministic output sum.
    !> @param[in] errors Maximum value, T slope, composition slope and RMS errors.
    !> @param[in] calls Number of timed cells.
    !> @param[in] evaluations Number of timed inverse map calls.
    !> @param[in] primitive_error Maximum scaled inverse primitive error against the reference.
    !> @param[in] map_residual Maximum direct-map residual at recovered primitives.
    SUBROUTINE emit(kind,threads,iteration,seconds,check_value,errors,calls,evaluations,primitive_error,map_residual)
        CHARACTER(*), INTENT(IN) :: kind
        INTEGER, INTENT(IN) :: threads,iteration,calls,evaluations
        REAL(wp), INTENT(IN) :: seconds,check_value,errors(4),primitive_error,map_residual
        PRINT '(A,5(A,I0),6(A,ES24.16E3),2(A,I0),2(A,ES24.16E3))',kind,',',n,',',nt,',',                               &
            SIZE(table,KIND=8)*STORAGE_SIZE(0.0_wp)/8,',',threads,',',iteration,',',seconds,',',check_value,',',       &
            errors(1),',',errors(4),',',errors(2),',',errors(3),',',calls,',',evaluations,',',                         &
            primitive_error,',',map_residual
    END SUBROUTINE emit
END PROGRAM benchmark_settling_lookup
