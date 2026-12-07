PROGRAM test_gas_transport
    USE parameters_2d, ONLY : wp,sutherland_flag,gas_flag,n_solid,n_add_gas,mass_exchange_rates_type
    USE constitutive_parameters_2d, ONLY : kin_visc_c,sp_gas_const_a,sp_gas_const_g,gas_viscosity_model,               &
        muRef_Suth,Tref_Suth,S_mu,grav,vonK,rho_a_amb,alphastot_min,pres
    USE solid_transport_parameters_2d, ONLY : rho_s,diam_s,sp_heat_s,maximum_solid_packing
    USE gas_transport_2d, ONLY : sutherland_viscosity,wilke_viscosity,water_vapour_viscosity,carrier_kinematic_viscosity
    USE gas_transport_2d, ONLY : carrier_transport_bounds
    USE state_types, ONLY : physical_state_real,initialize_physical_state_real
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE interlayer_mass_exchange_parameters_2d, ONLY : interlayer_mass_exchange_config_type
    USE mass_exchange_deposition_2d, ONLY : settling_velocity,eval_mass_exchange_deposition_explicit
    USE interlayer_settling_2d, ONLY : eval_interlayer_settling_explicit
    USE interlayer_elutriation_2d, ONLY : eval_interlayer_elutriation_explicit
    IMPLICIT NONE

    REAL(wp), PARAMETER :: r(3)=[287.05_wp,188.92_wp,461.52_wp]
    REAL(wp), PARAMETER :: mu0(3)=[1.716E-5_wp,1.370E-5_wp,1.12E-5_wp]
    REAL(wp), PARAMETER :: t0(3)=[273.0_wp,273.0_wp,350.0_wp],s(3)=[111.0_wp,222.0_wp,1064.0_wp]
    REAL(wp), PARAMETER :: t=600.0_wp,eps=1.0E-20_wp,dt=0.01_wp,dy=1.0E-5_wp
    REAL(wp) :: y(3),mu(3),mix,fd,upper,lower,direction(3)
    COMPLEX(wp) :: cmu(3),cmix
    INTEGER :: i

    mu=sutherland_viscosity(t,mu0,t0,s)
    IF (MAXVAL(ABS(sutherland_viscosity(t0,mu0,t0,s)/mu0-1.0_wp))>1.0E-14_wp)                                          &
        ERROR STOP 'Sutherland reference point'

    ! Independent numerical reference: mole fractions (0.50,0.25,0.25),
    ! molecular-mass form of Wilke at 600 K using the tabulated coefficients.
    y=[0.5_wp,0.25_wp,0.25_wp]/r
    y=y/SUM(y)
    mix=wilke_viscosity(y,r,mu)
    IF (ABS(mix/2.747842343717147E-5_wp-1.0_wp)>1.0E-13_wp) ERROR STOP 'Wilke ternary reference'
    IF (ABS(wilke_viscosity(0.01_wp*y,r,mu)/mix-1.0_wp)>1.0E-14_wp) ERROR STOP 'mass-scale invariance'
    IF (ABS(wilke_viscosity(y(3:1:-1),r(3:1:-1),mu(3:1:-1))/mix-1.0_wp)>1.0E-14_wp)                                    &
        ERROR STOP 'species permutation invariance'

    DO i=1,3
        y=0.0_wp
        y(i)=1.0_wp
        IF (ABS(wilke_viscosity(y,r,mu)/mu(i)-1.0_wp)>1.0E-14_wp) ERROR STOP 'pure-component recovery'
        IF (wilke_viscosity(y(i:i),r(i:i),mu(i:i))/=mu(i)) ERROR STOP 'single-component recovery'
    END DO

    y=[0.4_wp,0.35_wp,0.25_wp]
    cmu=sutherland_viscosity(CMPLX(t,eps,wp),mu0,t0,s)
    cmix=wilke_viscosity(CMPLX(y,0.0_wp,wp),r,cmu)
    mix=wilke_viscosity(y,r,mu)
    IF (ABS(REAL(cmix,wp)/mix-1.0_wp)>1.0E-13_wp) ERROR STOP 'REAL/COMPLEX value'
    upper=wilke_viscosity(y,r,sutherland_viscosity(t+dt,mu0,t0,s))
    lower=wilke_viscosity(y,r,sutherland_viscosity(t-dt,mu0,t0,s))
    fd=(upper-lower)/(2.0_wp*dt)
    IF (ABS(AIMAG(cmix)/eps-fd)>1.0E-7_wp*ABS(fd)) ERROR STOP 'temperature derivative'

    ! Include an absent species, whose first-order contribution must not be discarded.
    y=[1.0_wp,0.0_wp,0.0_wp]
    direction=[-1.0_wp,1.0_wp,0.0_wp]
    cmix=wilke_viscosity(CMPLX(y,eps*direction,wp),r,CMPLX(mu,0.0_wp,wp))
    mix=wilke_viscosity(y,r,mu)
    upper=wilke_viscosity(y+dy*direction,r,mu)
    lower=wilke_viscosity(y+0.5_wp*dy*direction,r,mu)
    fd=(4.0_wp*lower-upper-3.0_wp*mix)/dy
    IF (ABS(AIMAG(cmix)/eps-fd)>1.0E-6_wp*ABS(fd)) ERROR STOP 'trace-species derivative'
    PRINT *, 'PASS: Sutherland-Wilke values, limits and complex-step derivatives'
    CALL check_water_and_carrier
    CALL check_transport_bounds
    CALL check_settling_derivatives
    CALL check_source_consumers

CONTAINS

    !> @brief Verify IAPWS reference values and the configured carrier law.
    SUBROUTINE check_water_and_carrier
        REAL(wp), PARAMETER :: temps(6)=[280.0_wp,300.0_wp,350.0_wp,600.0_wp,1000.0_wp,1173.0_wp]
        REAL(wp), PARAMETER :: reference(6)=[9.147960478421636E-6_wp,9.768413427846745E-6_wp,                          &
            1.148616328947829E-5_wp,2.143336428423508E-5_wp,3.761075450343471E-5_wp,4.418808744830784E-5_wp]
        REAL(wp) :: masses(3),rc,nu,derivative,nu_plus,nu_minus
        COMPLEX(wp) :: cnu,ct
        CHARACTER(LEN=512) :: record
        INTEGER :: ios
        NAMELIST /gas_transport_parameters/ gas_viscosity_model

        IF (MAXVAL(ABS(water_vapour_viscosity(temps)/reference-1.0_wp))>1.0E-13_wp)                                    &
            ERROR STOP 'IAPWS dilute gas reference'
        derivative=(water_vapour_viscosity(t+dt)-water_vapour_viscosity(t-dt))/(2.0_wp*dt)
        IF (ABS(AIMAG(water_vapour_viscosity(CMPLX(t,eps,wp)))/eps/derivative-1.0_wp)>1.0E-7_wp)                       &
            ERROR STOP 'IAPWS temperature derivative'

        sp_gas_const_a=r(1)
        sp_gas_const_g=r(2:3)
        ALLOCATE(gas_viscosity_model(2))
        gas_viscosity_model=''
        record="&gas_transport_parameters gas_viscosity_model='CO2','H2O' /"
        READ(record,NML=gas_transport_parameters,IOSTAT=ios)
        IF (ios/=0) ERROR STOP 'gas viscosity namelist read'
        IF (ANY(gas_viscosity_model/=[CHARACTER(16) :: 'CO2','H2O'])) ERROR STOP 'gas viscosity namelist values'
        muRef_Suth=mu0(1)
        Tref_Suth=t0(1)
        S_mu=s(1)
        kin_visc_c=1.48E-5_wp
        sutherland_flag=.TRUE.
        masses=[0.5_wp,0.25_wp,0.25_wp]/r
        masses=masses/SUM(masses)
        rc=101325.0_wp/(t*SUM(masses*r))
        masses=0.2_wp*masses
        nu=carrier_kinematic_viscosity(t,rc,SUM(masses),masses(2:3))
        IF (ABS(nu/4.514216990311706E-5_wp-1.0_wp)>1.0E-13_wp) ERROR STOP 'configured ternary viscosity'

        ct=CMPLX(t,eps,wp)
        cnu=carrier_kinematic_viscosity(ct,rc*t/ct,CMPLX(SUM(masses),0.0_wp,wp),CMPLX(masses(2:3),0.0_wp,wp))
        nu_plus=carrier_kinematic_viscosity(t+dt,rc*t/(t+dt),SUM(masses),masses(2:3))
        nu_minus=carrier_kinematic_viscosity(t-dt,rc*t/(t-dt),SUM(masses),masses(2:3))
        derivative=(nu_plus-nu_minus)/(2.0_wp*dt)
        IF (ABS(REAL(cnu,wp)/nu-1.0_wp)>1.0E-13_wp) ERROR STOP 'configured REAL/COMPLEX viscosity'
        IF (ABS(AIMAG(cnu)/eps/derivative-1.0_wp)>1.0E-7_wp) ERROR STOP 'configured viscosity derivative'

        rc=101325.0_wp/(r(1)*t)
        nu=carrier_kinematic_viscosity(t,rc,0.3_wp,[0.0_wp,0.0_wp])
        IF (ABS(nu/(sutherland_viscosity(t,mu0(1),t0(1),s(1))/rc)-1.0_wp)>1.0E-14_wp)                                  &
            ERROR STOP 'configured pure air'
        IF (carrier_kinematic_viscosity(t,rc,0.0_wp,[0.0_wp,0.0_wp])/=                                                 &
            carrier_kinematic_viscosity(t,rc,1.0_wp,[REAL(wp) ::])) ERROR STOP 'vanishing carrier continuation'
        rc=101325.0_wp/(r(3)*t)
        nu=carrier_kinematic_viscosity(t,rc,0.2_wp,[0.0_wp,0.2_wp])
        IF (ABS(nu/(reference(4)/rc)-1.0_wp)>1.0E-14_wp) ERROR STOP 'configured pure steam'
        rc=101325.0_wp/(r(2)*t)
        nu=carrier_kinematic_viscosity(t,rc,0.2_wp,[0.2_wp,0.0_wp])
        IF (ABS(nu/(sutherland_viscosity(t,mu0(2),t0(2),s(2))/rc)-1.0_wp)>1.0E-14_wp)                                  &
            ERROR STOP 'configured pure CO2'

        sutherland_flag=.FALSE.
        IF (carrier_kinematic_viscosity(t,0.0_wp,0.0_wp,[0.0_wp,0.0_wp])/=kin_visc_c)                                  &
            ERROR STOP 'constant viscosity must not evaluate density or composition'
        DEALLOCATE(gas_viscosity_model)
        ALLOCATE(gas_viscosity_model(0))
        WRITE(record,NML=gas_transport_parameters,IOSTAT=ios)
        IF (ios/=0) ERROR STOP 'zero-species viscosity namelist write'
        READ(record,NML=gas_transport_parameters,IOSTAT=ios)
        IF (ios/=0) ERROR STOP 'zero-species viscosity namelist read'
        gas_viscosity_model=[CHARACTER(16) :: 'CO2','H2O']
        sutherland_flag=.TRUE.
        PRINT *, 'PASS: IAPWS, configured mixture, pure-gas limits, constant mode and namelist'
    END SUBROUTINE check_water_and_carrier

    !> @brief Check analytical density/viscosity enclosures with independent simplex samples.
    SUBROUTINE check_transport_bounds
        REAL(wp) :: tl,th,temp,yw,yc,ya,rc,nu,rlo,rhi,nlo,nhi,lo,hi
        REAL(wp) :: d,rs,ws
        TYPE(mass_exchange_config_type) :: config
        INTEGER :: mode,it,iw,ic,k,id

        pres=101325.0_wp
        grav=9.81_wp
        rs=2500.0_wp
        config%deposition%collective_settling_flag=.FALSE.

        DO mode=0,1
            sutherland_flag=mode==1

            DO it=0,24
                tl=250.0_wp+50.0_wp*it
                th=tl+50.0_wp
                CALL carrier_transport_bounds(tl,th,sp_gas_const_g,gas_viscosity_model,rlo,rhi,nlo,nhi)

                DO k=0,4
                    temp=tl+(th-tl)*k/4.0_wp

                    DO ic=0,10
                        yc=ic/10.0_wp

                        DO iw=0,10-ic
                            yw=iw/10.0_wp
                            ya=1.0_wp-yc-yw
                            rc=pres/(temp*(ya*r(1)+yc*r(2)+yw*r(3)))
                            nu=carrier_kinematic_viscosity(temp,rc,1.0_wp,[yc,yw])
                            IF (rc<rlo*(1.0_wp-1.0E-13_wp) .OR. rc>rhi*(1.0_wp+1.0E-13_wp))                            &
                                ERROR STOP 'carrier density enclosure'
                            IF (nu<nlo*(1.0_wp-1.0E-13_wp) .OR. nu>nhi*(1.0_wp+1.0E-13_wp))                            &
                                ERROR STOP 'carrier viscosity enclosure'

                            DO id=0,4
                                d=10.0_wp**(-6.0_wp+id)
                                lo=settling_velocity(config,d,rs,rhi,1.0_wp/nhi)
                                hi=settling_velocity(config,d,rs,rlo,1.0_wp/nlo)
                                ws=settling_velocity(config,d,rs,rc,1.0_wp/nu)
                                IF (ws<lo*(1.0_wp-1.0E-9_wp) .OR. ws>hi*(1.0_wp+1.0E-9_wp))                            &
                                    ERROR STOP 'terminal speed enclosure'
                            END DO
                        END DO
                    END DO
                END DO
            END DO
        END DO

        sutherland_flag=.TRUE.
        CALL carrier_transport_bounds(400.0_wp,500.0_wp,[REAL(wp) ::],[CHARACTER(16) ::],rlo,rhi,nlo,nhi)
        IF (ABS(nlo/(sutherland_viscosity(400.0_wp,muRef_Suth,Tref_Suth,S_mu)/rhi)-1.0_wp)>1.0E-14_wp)                 &
            ERROR STOP 'pure air lower viscosity bound'
        IF (ABS(nhi/(sutherland_viscosity(500.0_wp,muRef_Suth,Tref_Suth,S_mu)/rlo)-1.0_wp)>1.0E-14_wp)                 &
            ERROR STOP 'pure air upper viscosity bound'
        PRINT *, 'PASS: gas transport and terminal-speed enclosures'
    END SUBROUTINE check_transport_bounds

    !> @brief Test the terminal-speed tangent in both drag branches with independent residuals.
    SUBROUTINE check_settling_derivatives
        TYPE(mass_exchange_config_type) :: config
        REAL(wp), PARAMETER :: step=1.0E-5_wp,rs=2500.0_wp,transition_re=1000.0_wp
        REAL(wp) :: rc,inv_nu,d,ws,plus,minus,fd,re,cd0,scale,max_error
        COMPLEX(wp) :: cw,cr,ci,cre,cd,residual
        INTEGER :: id,ir,iv,mode,n_sub,n_high

        grav=9.81_wp
        max_error=0.0_wp
        n_sub=0
        n_high=0
        config%deposition%A_drag=0.005_wp
        config%deposition%B_drag=0.5_wp

        DO mode=0,1
            config%deposition%collective_settling_flag=mode==1

            DO ir=0,8
                rc=0.2_wp+0.2_wp*ir

                DO iv=0,7
                    inv_nu=1.0E4_wp*2.0_wp**(iv/2.0_wp)

                    DO id=0,40
                        d=10.0_wp**(-6.0_wp+id/10.0_wp)
                        ws=settling_velocity(config,d,rs,rc,inv_nu)
                        re=ws*d*inv_nu
                        cr=CMPLX(rc,eps*rc,wp)
                        ci=CMPLX(inv_nu,eps*inv_nu*0.37_wp,wp)
                        cw=settling_velocity(config,d,rs,cr,ci)
                        IF (ABS(REAL(cw,wp)/ws-1.0_wp)>4.0_wp*EPSILON(ws)) ERROR STOP 'settling REAL recovery'

                        plus=settling_velocity(config,d,rs,rc*(1.0_wp+step),inv_nu*(1.0_wp+0.37_wp*step))
                        minus=settling_velocity(config,d,rs,rc*(1.0_wp-step),inv_nu*(1.0_wp-0.37_wp*step))
                        fd=(plus-minus)/(2.0_wp*step)
                        max_error=MAX(max_error,ABS(AIMAG(cw)/eps-fd)/ws)
                        IF (ABS(AIMAG(cw)/eps-fd)>2.0E-6_wp*ws) ERROR STOP 'settling centered derivative'

                        ! Independent differentiation of the spherical drag force balance.
                        cre=cw*d*ci

                        IF (re<transition_re) THEN
                            n_sub=n_sub+1
                            cd=24.0_wp*(1.0_wp+0.15_wp*cre**0.687_wp)/cre
                            IF (mode==1) cd=cd+config%deposition%A_drag*(LOG(cre)-config%deposition%B_drag)
                        ELSE
                            n_high=n_high+1
                            cd0=24.0_wp*(1.0_wp+0.15_wp*transition_re**0.687_wp)/transition_re
                            IF (mode==1) cd0=cd0+config%deposition%A_drag*(LOG(transition_re)-config%deposition%B_drag)
                            cd=CMPLX(cd0,0.0_wp,wp)
                        END IF

                        residual=cd*cw*cw-(4.0_wp/3.0_wp)*(rs/cr-1.0_wp)*d*grav
                        scale=(4.0_wp/3.0_wp)*(rs/rc-1.0_wp)*d*grav
                        IF (ABS(AIMAG(residual)/eps)>5.0E-10_wp*scale) ERROR STOP 'settling force derivative'
                    END DO
                END DO
            END DO
        END DO

        IF (n_sub==0 .OR. n_high==0) ERROR STOP 'missing settling branch coverage'
        cw=settling_velocity(config,1.0E-4_wp,rs,CMPLX(rs,eps,wp),CMPLX(1.0E4_wp,0.0_wp,wp))
        IF (cw/=CMPLX(0.0_wp,0.0_wp,wp)) ERROR STOP 'neutral buoyancy branch'
        PRINT *, 'PASS: terminal-speed complex-step, subcritical/plateau cases:',n_sub,n_high,' max error:',max_error
    END SUBROUTINE check_settling_derivatives

    !> @brief Verify basal and paired settling and elutriation use local gas viscosity.
    SUBROUTINE check_source_consumers
        TYPE(physical_state_real) :: l1,l2
        TYPE(mass_exchange_config_type) :: mass
        TYPE(rheology_config_type) :: rheology
        TYPE(interlayer_mass_exchange_config_type) :: pair
        TYPE(mass_exchange_rates_type) :: rates
        REAL(wp), PARAMETER :: dt_local=0.01_wp,nu_ref=4.514216990311706E-5_wp
        REAL(wp) :: masses(3),down(1),up(1),expected,ws,rep,cd,gate,slip,tau,ustar,rouse,availability

        n_solid=1
        n_add_gas=2
        gas_flag=.TRUE.
        grav=9.81_wp
        vonK=0.41_wp
        rho_a_amb=101325.0_wp/(r(1)*300.0_wp)
        maximum_solid_packing=0.6_wp
        alphastot_min=0.0_wp
        rho_s=[2500.0_wp]
        diam_s=[1.0E-4_wp]
        sp_heat_s=[900.0_wp]
        CALL initialize_physical_state_real(l1)
        CALL initialize_physical_state_real(l2)
        masses=[0.5_wp,0.25_wp,0.25_wp]/r
        masses=masses/SUM(masses)
        l2%T=t
        l2%h=1.0_wp
        l2%u=1.0_wp
        l2%rho_c=101325.0_wp/(t*SUM(masses*r))
        l2%alpha_s=0.01_wp
        l2%rho_m=SUM(rho_s*l2%alpha_s)+l2%rho_c*(1.0_wp-SUM(l2%alpha_s))
        l2%x_s=rho_s*l2%alpha_s/l2%rho_m
        l2%x_g=(1.0_wp-SUM(l2%x_s))*masses(2:3)
        l2%cp_c=1200.0_wp
        l1=l2
        l1%alpha_s=0.15_wp
        l1%rho_c=101325.0_wp/(r(1)*t)
        l1%rho_m=SUM(rho_s*l1%alpha_s)+l1%rho_c*(1.0_wp-SUM(l1%alpha_s))
        l1%x_s=rho_s*l1%alpha_s/l1%rho_m
        l1%x_g=0.0_wp
        l1%u=20.0_wp

        mass%deposition%settling_flag=.TRUE.
        rheology%rheology_model='quadratic'
        pair%settling_flag=.TRUE.
        pair%elutriation_flag=.TRUE.
        pair%rouse_critical=10.0_wp
        ws=settling_velocity(mass,diam_s(1),rho_s(1),l2%rho_c,1.0_wp/nu_ref)
        rep=ws*diam_s(1)/nu_ref
        cd=24.0_wp*(1.0_wp+0.15_wp*rep**0.687_wp)/rep
        expected=4.0_wp*grav*diam_s(1)*(rho_s(1)/l2%rho_c-1.0_wp)/3.0_wp
        IF (ABS(cd*ws*ws/expected-1.0_wp)>1.0E-9_wp) ERROR STOP 'terminal drag balance'
        expected=l2%alpha_s(1)*ws*(1.0_wp-l2%alpha_s(1)/0.6_wp)**4.65_wp
        CALL eval_mass_exchange_deposition_explicit(rheology,mass,l2,dt_local,rates)
        CALL eval_interlayer_settling_explicit(pair,rheology,mass,l2,dt_local,down)
        IF (ABS(rates%solid_deposition_rate(1)/expected-1.0_wp)>1.0E-11_wp) ERROR STOP 'mixture basal settling'
        IF (ABS(down(1)/expected-1.0_wp)>1.0E-11_wp) ERROR STOP 'mixture interlayer settling'

        gate=l2%h/(l2%h+pair%upper_depth_gate)
        slip=l1%u-gate*l2%u
        tau=pair%shear_interlayer*l2%rho_m*slip**2+pair%shear_surface*l1%rho_m*l1%u**2
        ustar=SQRT(tau/l2%rho_m)
        rouse=ws*(1.0_wp-l2%alpha_s(1))**4.65_wp/(vonK*pair%sediment_diffusivity_ratio*ustar)
        availability=1.0_wp-(l1%alpha_s(1)/maximum_solid_packing)**pair%bed_availability_exponent
        expected=pair%elutriation_efficiency*l1%alpha_s(1)*ustar*availability*                                          &
            (1.0_wp-(rouse/pair%rouse_critical)**pair%rouse_exponent)
        CALL eval_interlayer_elutriation_explicit(pair,mass,l1,l2,dt_local,up)
        IF (expected<=0.0_wp) ERROR STOP 'inactive wet Rouse test'
        IF (ABS(up(1)/expected-1.0_wp)>1.0E-11_wp) ERROR STOP 'mixture wet Rouse filter'

        ! Dry L2 uses the existing L1 carrier state, not dry-state ambient viscosity.
        l2%h=0.0_wp
        l2%T=300.0_wp
        ws=settling_velocity(mass,diam_s(1),rho_s(1),l1%rho_c,                                                         &
            l1%rho_c/sutherland_viscosity(t,mu0(1),t0(1),s(1)))
        tau=pair%shear_interlayer*rho_a_amb*l1%u**2+pair%shear_surface*l1%rho_m*l1%u**2
        ustar=SQRT(tau/rho_a_amb)
        rouse=ws/(vonK*pair%sediment_diffusivity_ratio*ustar)
        expected=pair%elutriation_efficiency*l1%alpha_s(1)*ustar*availability*                                          &
            (1.0_wp-(rouse/pair%rouse_critical)**pair%rouse_exponent)
        CALL eval_interlayer_elutriation_explicit(pair,mass,l1,l2,dt_local,up)
        IF (expected<=0.0_wp) ERROR STOP 'inactive dry Rouse test'
        IF (ABS(up(1)/expected-1.0_wp)>1.0E-11_wp) ERROR STOP 'mixture dry Rouse filter'
        PRINT *, 'PASS: local viscosity in basal/interlayer settling and wet/dry Rouse filtering'
    END SUBROUTINE check_source_consumers
END PROGRAM test_gas_transport
