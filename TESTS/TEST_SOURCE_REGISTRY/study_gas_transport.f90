!> @brief Offline sensitivity sweep using production gas transport and terminal settling kernels.
PROGRAM study_gas_transport
    USE parameters_2d, ONLY : wp,sutherland_flag
    USE constitutive_parameters_2d, ONLY : grav,pres,inv_pres,sp_gas_const_a,sp_gas_const_g,                           &
        muRef_Suth,Tref_Suth,S_mu,gas_viscosity_model
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE gas_transport_2d, ONLY : carrier_kinematic_viscosity,sutherland_viscosity
    USE mass_exchange_deposition_2d, ONLY : settling_velocity
    USE state_mixture, ONLY : evaluate_gas_specific_volume
    IMPLICIT NONE

    TYPE(mass_exchange_config_type) :: config
    REAL(wp) :: t,yw,yc,rho,rhoa,nu,mu,mua,d,rs,ws,wa,wr,wm,re,cd,res,gas_constant
    INTEGER :: it,iw,ic,id,ir

    grav=9.81_wp
    pres=101325.0_wp
    inv_pres=1.0_wp/pres
    sp_gas_const_a=287.05_wp
    sp_gas_const_g=[461.52_wp,188.92_wp]
    gas_viscosity_model=[CHARACTER(16) :: 'H2O','CO2']
    muRef_Suth=1.716E-5_wp
    Tref_Suth=273.15_wp
    S_mu=110.4_wp
    sutherland_flag=.TRUE.
    config%deposition%collective_settling_flag=.FALSE.
    PRINT '(A)', 'T,Yw,Yc,d,rhos,rho,mu,nu,ws,wa,wr,wm,Re,drag_residual'

    DO it=0,46
        t=280.0_wp+20.0_wp*it
        rhoa=1.0_wp/evaluate_gas_specific_volume(t,sp_gas_const_a)
        mua=sutherland_viscosity(t,muRef_Suth,Tref_Suth,S_mu)

        DO iw=0,10
            yw=iw/10.0_wp

            DO ic=0,10-iw
                yc=ic/10.0_wp
                gas_constant=(1.0_wp-yw-yc)*sp_gas_const_a+yw*sp_gas_const_g(1)+yc*sp_gas_const_g(2)
                rho=1.0_wp/evaluate_gas_specific_volume(t,gas_constant)
                nu=carrier_kinematic_viscosity(t,rho,1.0_wp,[yw,yc])
                mu=nu*rho

                DO ir=1,3
                    rs=1000.0_wp+500.0_wp*ir

                    DO id=0,40
                        d=10.0_wp**(-6.0_wp+id/10.0_wp)
                        ws=settling_velocity(config,d,rs,rho,1.0_wp/nu)
                        wa=settling_velocity(config,d,rs,rhoa,rhoa/mua)
                        ! Counterfactuals: change only density or only dynamic viscosity.
                        wr=settling_velocity(config,d,rs,rho,rho/mua)
                        wm=settling_velocity(config,d,rs,rhoa,rhoa/mu)
                        re=ws*d/nu
                        ! Independent force-balance check with the prescribed high-Re plateau.
                        cd=24.0_wp*(1.0_wp+0.15_wp*MIN(re,1000.0_wp)**0.687_wp)/MIN(re,1000.0_wp)
                        res=ABS(cd*ws**2/((4.0_wp/3.0_wp)*(rs/rho-1.0_wp)*d*grav)-1.0_wp)
                        PRINT '(13(ES24.16E3,A),ES24.16E3)', t,',',yw,',',yc,',',d,',',rs,',',rho,',',mu,',',          &
                            nu,',',ws,',',wa,',',wr,',',wm,',',re,',',res
                    END DO
                END DO
            END DO
        END DO
    END DO
END PROGRAM study_gas_transport
