PROGRAM test_lava_cooling

  USE parameters_2d, ONLY : wp
  USE thermal_cooling_2d, ONLY : eval_thermal_cooling_analytic, &
       eval_thermal_cooling_implicit, eval_thermal_cooling_explicit, &
       eval_thermal_cooling_semi_implicit
  USE state_types, ONLY : physical_state_real, physical_state_complex
    USE biagioli_profiles, ONLY : biagioli_contact,biagioli_moments
    USE thermal_cooling_2d, ONLY : eval_thermal_cooling_profile_analytic
    USE thermal_basal_conduction_2d, ONLY : eval_thermal_basal_conduction_explicit,                                    &
        eval_thermal_basal_conduction_implicit,eval_thermal_basal_conduction_analytic,                                 &
        eval_thermal_basal_conduction_semi_implicit,advance_deposit_thermal_energy

  IMPLICIT NONE

  REAL(wp), PARAMETER :: ambient = 300.0_wp
  REAL(wp), PARAMETER :: initial_temperature = 1200.0_wp
  REAL(wp), PARAMETER :: areal_heat_capacity = 1.0E6_wp
  REAL(wp), PARAMETER :: radiative_coefficient = 5.103E-8_wp
  REAL(wp), PARAMETER :: convective_coefficient = 9.0_wp
  REAL(wp) :: after_first, after_second, after_full, after_short
  REAL(wp) :: expected_derivative, measured_derivative, expected_temperature
  REAL(wp) :: explicit_rate,semi_rate,complex_step_derivative
  TYPE(physical_state_real) :: real_state
  TYPE(physical_state_complex) :: complex_state
  COMPLEX(wp) :: complex_rate
  REAL(wp), PARAMETER :: step_cs=1.0E-20_wp

  ! Explicit = semi-implicit REAL + shared implicit REAL; complex-step derivative.
  real_state%T=initial_temperature
  complex_state%T=CMPLX(initial_temperature,0.0_wp,wp)
  CALL eval_thermal_cooling_explicit(real_state,radiative_coefficient, &
       convective_coefficient,ambient,explicit_rate)
  CALL eval_thermal_cooling_semi_implicit(real_state,semi_rate)
  CALL eval_thermal_cooling_implicit(complex_state,radiative_coefficient, &
       convective_coefficient,ambient,complex_rate)
  CALL assert_close(explicit_rate,semi_rate+REAL(complex_rate,wp),1.0E-14_wp, &
       'thermal REAL/COMPLEX rate mismatch')
  complex_state%T=CMPLX(initial_temperature,step_cs,wp)
  CALL eval_thermal_cooling_implicit(complex_state,radiative_coefficient, &
       convective_coefficient,ambient,complex_rate)
  complex_step_derivative=AIMAG(complex_rate)/step_cs
  expected_derivative=-4.0_wp*radiative_coefficient*initial_temperature**3 &
       -convective_coefficient
  CALL assert_close(complex_step_derivative,expected_derivative,1.0E-13_wp, &
       'thermal complex-step derivative mismatch')

  CALL test_cooling_analytic(initial_temperature, 0.0_wp,        &
       areal_heat_capacity, radiative_coefficient, convective_coefficient,   &
       ambient, after_full)
  CALL assert_close(after_full, initial_temperature, 0.0_wp,               &
       'zero-duration cooling changed the temperature')

  CALL test_cooling_analytic(initial_temperature, 10.0_wp,       &
       areal_heat_capacity, radiative_coefficient,                           &
       convective_coefficient, ambient, after_first)
  CALL test_cooling_analytic(after_first, 15.0_wp,                &
       areal_heat_capacity, radiative_coefficient,                           &
       convective_coefficient, ambient, after_second)
  CALL test_cooling_analytic(initial_temperature, 25.0_wp,        &
       areal_heat_capacity, radiative_coefficient,                           &
       convective_coefficient, ambient, after_full)
  CALL assert_close(after_second, after_full, 2.0E-11_wp,                    &
       'combined radiative-convective flow violates the semigroup property')
  CALL test_cooling_analytic(initial_temperature, 25.0_wp,         &
       areal_heat_capacity, radiative_coefficient, convective_coefficient,    &
       ambient, expected_temperature)
  CALL assert_close(after_full, expected_temperature, 0.0_wp,                &
       'legacy and canonical exact-flow names return different temperatures')

  CALL test_cooling_analytic(initial_temperature, 10.0_wp,       &
       areal_heat_capacity, radiative_coefficient, 0.0_wp, ambient,          &
       after_first)
  CALL test_cooling_analytic(after_first, 15.0_wp,                &
       areal_heat_capacity, radiative_coefficient, 0.0_wp, ambient,          &
       after_second)
  CALL test_cooling_analytic(initial_temperature, 25.0_wp,        &
       areal_heat_capacity, radiative_coefficient, 0.0_wp, ambient,          &
       after_full)
  CALL assert_close(after_second, after_full, 2.0E-11_wp,                    &
       'radiation-only flow violates the semigroup property')

  CALL test_cooling_analytic(initial_temperature, 0.01_wp,        &
       areal_heat_capacity, radiative_coefficient,                           &
       convective_coefficient, ambient, after_short)
  expected_derivative = REAL(test_cooling_implicit(                  &
       CMPLX(initial_temperature, 0.0_wp, wp), radiative_coefficient,         &
       convective_coefficient, ambient), wp) / areal_heat_capacity
  measured_derivative = (after_short - initial_temperature) / 0.01_wp
  CALL assert_close(measured_derivative, expected_derivative, 2.0E-5_wp,     &
       'combined cooling flow does not match the cooling ODE derivative')

  CALL test_cooling_analytic(initial_temperature, 25.0_wp,        &
       areal_heat_capacity, 0.0_wp, convective_coefficient, ambient,         &
       after_full)
  expected_temperature = ambient + (initial_temperature - ambient) *         &
       EXP(-convective_coefficient * 25.0_wp / areal_heat_capacity)
  CALL assert_close(after_full, expected_temperature, 2.0E-14_wp,            &
       'convection-only cooling does not match its exact exponential solution')

  CALL test_cooling_analytic(ambient - 100.0_wp, 25.0_wp,        &
       areal_heat_capacity, radiative_coefficient,                           &
       convective_coefficient, ambient, after_full)
  IF (after_full .LE. ambient - 100.0_wp .OR. after_full .GE. ambient) THEN
     ERROR STOP 'sub-ambient cooling flow did not approach ambient temperature'
  END IF

  CALL test_cooling_analytic(ambient, 25.0_wp,                   &
       areal_heat_capacity, radiative_coefficient, convective_coefficient,   &
       ambient, after_full)
  CALL assert_close(after_full, ambient, 0.0_wp,                             &
       'ambient equilibrium was not preserved')

  CALL test_cooling_analytic(initial_temperature, 1.0E9_wp,      &
       areal_heat_capacity, 0.0_wp, convective_coefficient, ambient,        &
       after_full)
  CALL assert_close(after_full, ambient, 2.0E-14_wp,                         &
       'long-time convection limit did not reach ambient temperature')

  CALL test_cooling_analytic(initial_temperature, 10.0_wp,       &
       areal_heat_capacity, 0.0_wp, 0.0_wp, ambient, after_full)
  CALL assert_close(after_full, initial_temperature, 0.0_wp,                  &
       'zero cooling coefficients changed the temperature')

    CALL test_profile_thermal_sources()
    CALL test_deposit_thermal_energy()

  WRITE(*,*) 'All exact lava cooling checks passed.'

CONTAINS

    !> @brief Verify frozen-contact thermal laws and surface-temperature transformation.
    SUBROUTINE test_profile_thermal_sources()
        REAL(wp), PARAMETER :: h=0.15_wp,tm=1200.0_wp,tg=300.0_wp,n=2.0_wp,m=2.0_wp,kl=2.0_wp,kg=0.83_wp
        REAL(wp), PARAMETER :: capacity=2600.0_wp*1150.0_wp*h,omega=0.5_wp,dt=100.0_wp
        REAL(wp) :: hd,td,r,rl,rt,te,rate,basal,bulk(4),ends(4),after,expected,a,semi,cs_rate
        REAL(wp) :: t1,t2,surface,instantaneous
        COMPLEX(wp) :: cr
        LOGICAL :: ok
        INTEGER :: j

        DO j=1,3
            hd=0.0_wp
            td=0.0_wp
            IF (j>1) hd=0.3_wp
            IF (j==2) td=850.0_wp
            IF (j==3) td=1400.0_wp
            CALL biagioli_contact(h,hd,td,tg,n,m,kl,kg,r,rl,rt,te,ok)
            IF (.NOT.ok) ERROR STOP 'invalid thermal contact'
            CALL biagioli_moments(h,tm,hd,td,tg,n,m,kl,kg,omega,bulk,ends,basal,ok)
            IF (.NOT.ok) ERROR STOP 'invalid profiled thermal state'
            CALL eval_thermal_basal_conduction_explicit(tm,r,te,rate,ok)
            IF (.NOT.ok) ERROR STOP 'explicit basal source rejected'
            CALL assert_close(rate,-basal,1.0E-14_wp,'basal source/profile inconsistency')
            instantaneous=rate
            CALL eval_thermal_basal_conduction_semi_implicit(semi)
            CALL assert_close(semi,0.0_wp,0.0_wp,'unexpected semi-implicit conduction')
            CALL eval_thermal_basal_conduction_implicit(CMPLX(tm,step_cs,wp),CMPLX(r,0.0_wp,wp),te,cr,ok)
            IF (.NOT.ok) ERROR STOP 'complex basal source rejected'
            cs_rate=AIMAG(cr)/step_cs
            CALL assert_close(REAL(cr,wp),rate,1.0E-14_wp,'basal real/complex rate')
            CALL assert_close(cs_rate,-1.0_wp/r,1.0E-13_wp,'basal complex-step derivative')
            CALL eval_thermal_basal_conduction_implicit(tm,r,te,rate,ok)
            IF (.NOT.ok) ERROR STOP 'real Newton basal source rejected'
            CALL assert_close(rate,instantaneous,0.0_wp,'basal explicit/Newton rate')

            CALL eval_thermal_basal_conduction_analytic(tm,r,te,capacity,dt,rate,ok)
            IF (.NOT.ok) ERROR STOP 'analytic basal source rejected'
            after=tm+dt*rate/capacity
            expected=te+(tm-te)*EXP(-dt/(r*capacity))
            CALL assert_close(after,expected,1.0E-13_wp,'exact basal temperature')
            CALL eval_thermal_basal_conduction_analytic(tm,r,te,capacity,1.0E-12_wp,rate,ok)
            IF (.NOT.ok) ERROR STOP 'small-step basal source rejected'
            CALL assert_close(rate,instantaneous,1.0E-13_wp,'small-step basal rate cancellation')
            CALL eval_thermal_basal_conduction_analytic(tm,r,te,capacity,0.0_wp,rate,ok)
            IF (.NOT.ok) ERROR STOP 'zero-duration basal source rejected'
            CALL assert_close(rate,0.0_wp,0.0_wp,'zero-duration basal rate')

            a=omega*rt/r
            surface=tm+a*(tm-te)
            CALL assert_close(surface,tm*ends(4),1.0E-13_wp,'affine surface temperature')
            CALL eval_thermal_cooling_profile_analytic(tm,dt,capacity,0.0_wp,convective_coefficient,                   &
                ambient,a,te,after)
            expected=(ambient+a*te)/(1.0_wp+a)
            expected=expected+(tm-expected)*EXP(-convective_coefficient*(1.0_wp+a)*dt/capacity)
            CALL assert_close(after,expected,1.0E-13_wp,'profiled convection exact solution')

            CALL eval_thermal_cooling_profile_analytic(tm,dt,capacity,radiative_coefficient,                           &
                convective_coefficient,ambient,a,te,t1)
            CALL eval_thermal_cooling_profile_analytic(tm,dt/2.0_wp,capacity,radiative_coefficient,                    &
                convective_coefficient,ambient,a,te,t2)
            CALL eval_thermal_cooling_profile_analytic(t2,dt/2.0_wp,capacity,radiative_coefficient,                    &
                convective_coefficient,ambient,a,te,after)
            CALL assert_close(after,t1,2.0E-11_wp,'profiled atmosphere semigroup')

            CALL eval_thermal_cooling_profile_analytic(tm,dt,capacity,radiative_coefficient,                           &
                convective_coefficient,ambient,0.0_wp,te,after)
            CALL eval_thermal_cooling_analytic(tm,dt,capacity,radiative_coefficient,                                   &
                convective_coefficient,ambient,expected)
            CALL assert_close(after,expected,0.0_wp,'exact uniform atmospheric limit')
        END DO

        WRITE(*,*) 'PASS: shared Biagioli basal and atmospheric thermal source laws'

    END SUBROUTINE test_profile_thermal_sources

    !> @brief Verify the forced deposit update, including dry mobile cells and reverse transfer.
    SUBROUTINE test_deposit_thermal_energy()
        REAL(wp), PARAMETER :: rho_cp=2600.0_wp*1150.0_wp,tg=300.0_wp,kl=2.0_wp,kg=0.83_wp,m=2.0_wp
        REAL(wp), PARAMETER :: hd=0.2_wp,dt=10000.0_wp,td=850.0_wp
        REAL(wp) :: h,capacity,resistance,entry,forcing,after,loss,expected,eq,half,loss1,loss2
        LOGICAL :: ok
        INTEGER :: j,k

        capacity=rho_cp*hd
        entry=capacity*td

        DO j=1,2
            h=REAL(j-1,wp)*0.3_wp
            resistance=0.5_wp*hd/kl+m*(h+hd)/kg

            DO k=-1,1
                forcing=REAL(k,wp)*200.0_wp*dt
                eq=tg+forcing*resistance/dt
                expected=capacity*(eq+(td-eq)*EXP(-dt/(resistance*capacity)))
                CALL advance_deposit_thermal_energy(h,hd,entry,forcing,rho_cp,tg,m,kl,kg,dt,after,loss,ok)
                IF (.NOT.ok) ERROR STOP 'admissible forced deposit update rejected'
                CALL assert_close(after,expected,2.0E-14_wp,'forced deposit exact solution')
                CALL assert_close(after-entry+loss,forcing,1.0E-12_wp,'deposit heat budget')
                CALL advance_deposit_thermal_energy(h,hd,entry,forcing/2.0_wp,rho_cp,tg,m,kl,kg,                       &
                    dt/2.0_wp,half,loss1,ok)
                IF (.NOT.ok) ERROR STOP 'first deposit half step rejected'
                CALL advance_deposit_thermal_energy(h,hd,half,forcing/2.0_wp,rho_cp,tg,m,kl,kg,                        &
                    dt/2.0_wp,expected,loss2,ok)
                IF (.NOT.ok) ERROR STOP 'second deposit half step rejected'
                CALL assert_close(after,expected,2.0E-14_wp,'forced deposit semigroup')
                CALL assert_close(loss,loss1+loss2,2.0E-12_wp,'integrated deposit ground loss')
            END DO
        END DO

        CALL advance_deposit_thermal_energy(0.0_wp,0.0_wp,0.0_wp,0.0_wp,rho_cp,tg,m,kl,kg,dt,after,loss,ok)
        IF (.NOT.ok .OR. after/=0.0_wp .OR. loss/=0.0_wp) ERROR STOP 'empty deposit changed'
        CALL advance_deposit_thermal_energy(0.0_wp,0.0_wp,0.0_wp,1.0_wp,rho_cp,tg,m,kl,kg,dt,after,loss,ok)
        IF (ok) ERROR STOP 'heat accepted without a deposit'
        CALL advance_deposit_thermal_energy(0.0_wp,hd,entry,0.0_wp,rho_cp,tg,m,kl,kg,0.0_wp,after,loss,ok)
        IF (.NOT.ok .OR. after/=entry .OR. loss/=0.0_wp) ERROR STOP 'zero-duration deposit changed'
        CALL advance_deposit_thermal_energy(0.0_wp,hd,entry,-2.0_wp*entry,rho_cp,tg,m,kl,kg,1.0_wp,after,loss,ok)
        IF (ok .OR. after/=entry .OR. loss/=0.0_wp) ERROR STOP 'negative deposit inventory accepted'

        capacity=rho_cp*1.0E-8_wp
        CALL advance_deposit_thermal_energy(0.0_wp,1.0E-8_wp,capacity*td,0.0_wp,rho_cp,tg,m,kl,kg,dt,after,loss,ok)
        IF (.NOT.ok) ERROR STOP 'thin deposit relaxation rejected'
        CALL assert_close(after,capacity*tg,1.0E-14_wp,'thin deposit equilibrium')

        capacity=rho_cp*hd
        entry=capacity*tg
        CALL advance_deposit_thermal_energy(0.0_wp,hd,entry,0.01_wp,rho_cp,tg,m,kl,kg,1.0E-8_wp,after,loss,ok)
        IF (.NOT.ok) ERROR STOP 'short forced deposit step rejected'
        CALL assert_close(after-entry,0.01_wp,1.0E-7_wp,'small-step deposit forcing')

        WRITE(*,*) 'PASS: signed forced deposit thermal energy and integrated ground budget'

    END SUBROUTINE test_deposit_thermal_energy

  SUBROUTINE test_cooling_analytic(temperature,step,capacity,radiative,convective,ambient,result)
    REAL(wp), INTENT(IN) :: temperature,step,capacity,radiative,convective,ambient
    REAL(wp), INTENT(OUT) :: result
    CALL eval_thermal_cooling_analytic(temperature,step,capacity,radiative,convective,ambient,result)
  END SUBROUTINE test_cooling_analytic
  FUNCTION test_cooling_implicit(temperature,radiative,convective,ambient) RESULT(result)
    USE state_types, ONLY : physical_state_complex
    COMPLEX(wp), INTENT(IN) :: temperature
    REAL(wp), INTENT(IN) :: radiative,convective,ambient
    COMPLEX(wp) :: result
    TYPE(physical_state_complex) :: state
    state%T=temperature
    CALL eval_thermal_cooling_implicit(state,radiative,convective,ambient,result)
  END FUNCTION test_cooling_implicit


  SUBROUTINE assert_close(actual, expected, relative_tolerance, message)

    REAL(wp), INTENT(IN) :: actual, expected, relative_tolerance
    CHARACTER(LEN=*), INTENT(IN) :: message
    REAL(wp) :: tolerance

    tolerance = relative_tolerance * MAX(1.0_wp, ABS(expected))
    IF (ABS(actual - expected) .GT. tolerance) THEN
       WRITE(*,*) 'FAIL: ', TRIM(message)
       WRITE(*,*) 'actual, expected, tolerance:', actual, expected, tolerance
       ERROR STOP 'exact lava cooling test failed'
    END IF

  END SUBROUTINE assert_close

END PROGRAM test_lava_cooling
