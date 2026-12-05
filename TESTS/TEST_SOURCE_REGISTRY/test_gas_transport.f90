PROGRAM test_gas_transport
    USE parameters_2d, ONLY : wp
    USE gas_transport_2d, ONLY : sutherland_viscosity,wilke_viscosity
    IMPLICIT NONE

    REAL(wp), PARAMETER :: r(3)=[287.05_wp,188.92_wp,461.52_wp]
    REAL(wp), PARAMETER :: mu0(3)=[1.716E-5_wp,1.370E-5_wp,1.12E-5_wp]
    REAL(wp), PARAMETER :: t0(3)=[273.0_wp,273.0_wp,350.0_wp],s(3)=[111.0_wp,222.0_wp,1064.0_wp]
    REAL(wp), PARAMETER :: t=600.0_wp,eps=1.0E-20_wp,dt=0.01_wp,dy=1.0E-5_wp
    REAL(wp) :: y(3),mu(3),mix,fd,upper,lower,direction(3)
    COMPLEX(wp) :: cmu(3),cmix
    INTEGER :: i

    mu=sutherland_viscosity(t,mu0,t0,s)
    IF (MAXVAL(ABS(sutherland_viscosity(t0,mu0,t0,s)/mu0-1.0_wp))>1.0E-14_wp) &
        ERROR STOP 'Sutherland reference point'

    ! Independent numerical reference: mole fractions (0.50,0.25,0.25),
    ! molecular-mass form of Wilke at 600 K using the tabulated coefficients.
    y=[0.5_wp,0.25_wp,0.25_wp]/r
    y=y/SUM(y)
    mix=wilke_viscosity(y,r,mu)
    IF (ABS(mix/2.747842343717147E-5_wp-1.0_wp)>1.0E-13_wp) ERROR STOP 'Wilke ternary reference'
    IF (ABS(wilke_viscosity(0.01_wp*y,r,mu)/mix-1.0_wp)>1.0E-14_wp) ERROR STOP 'mass-scale invariance'
    IF (ABS(wilke_viscosity(y(3:1:-1),r(3:1:-1),mu(3:1:-1))/mix-1.0_wp)>1.0E-14_wp) &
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
END PROGRAM test_gas_transport
