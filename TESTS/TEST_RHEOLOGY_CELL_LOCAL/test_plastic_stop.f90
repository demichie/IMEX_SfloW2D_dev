!> Compare the three production source updates against an independent impulse.
!> Argument 0 selects liquid, 1 air and 2 air plus an additional gas.
program check_plastic
 use parameters_2d
 use constitutive_parameters_2d
 use solid_transport_parameters_2d
 use rheology_parameters_2d, only:rheology_config_type
 use rheology_plastic_2d, only: eval_rheology_plastic_implicit_real,eval_rheology_plastic_analytic
 use rheology_2d, only:eval_rheology_explicit
 use source_registry_2d, only:source_group_type,source_registry_type
 use source_catalog_2d, only:source_method_explicit,source_method_newton,source_method_analytic, &
     rheology_name_has_role,source_role_semi_implicit,source_role_implicit
 use profile_configuration_2d, only:read_layer_profiles
 use source_terms_2d, only:assemble_lie_explicit_transaction,source_cell_context_type, &
     eval_source_analytic,eval_source_semi_implicit
 use nonlinear_solver_2d, only:solve_backward_euler_group
 use thermal_parameters_2d, only:thermal_l1
 use mass_injection_coefficients_2d, only:injection_material_set_type
 use mass_exchange_parameters_2d, only:mass_exchange_config_type
 use pore_pressure_parameters_2d, only:pore_pressure_config_type,pore_pressure_cache_type
 use state_physical, only: build_physical_state_from_q
 use state_types, only: physical_state_real,initialize_physical_state_real
 use ieee_arithmetic
 implicit none
 type(physical_state_real):: st
 type(rheology_config_type):: law
 real(wp):: q(6),m,temp,xs,xg,cap,dir(2),slope(2),ratio,dt,J,p0,c,density,err,drift,f(2),ref,derr
 integer:: phase,im,it,ix,ig,id,ib,k,n
 logical:: ok
 type(source_registry_type):: registry
 type(source_group_type):: groups(2),ga,ge
 type(source_group_type),allocatable:: g(:)
 type(source_cell_context_type)::ctx
 type(mass_exchange_rates_type)::transfer
 type(mass_exchange_config_type)::mass
 type(injection_material_set_type)::materials
 type(pore_pressure_config_type)::pc
 type(pore_pressure_cache_type)::cache
 character(256)::reason
 integer::unit,iters,info,status,zero_count,threshold_count
 real(wp):: qn(6),qe(6),pa(2),re(6),ra(6),qp(6),dz,de,rate,actual_p,target,raw_err,mean_err,ua,raw_rate
 logical::exchange,failed
 character(1)::arg
 call get_command_argument(1,arg)
 read(arg,*)phase
 gas_flag=phase>0
 liquid_flag=.not.gas_flag
 lava_flag=.false.
 n_layers=1;n_solid=1;n_add_gas=max(0,phase-1);n_stoch_vars=0;n_pore_vars=0
 n_vars=5+n_add_gas;n_eqns=n_vars
 call configure_canonical_state_indices()
 allocate(sp_heat_s(1),rho_s(1),inv_rho_s(1),diam_s(1),sp_heat_g(n_add_gas),sp_gas_const_g(n_add_gas))
 sp_heat_s=900;sp_heat_l=4100;sp_heat_a=1005;sp_heat_g=1100
 rho_s=2600;inv_rho_s=1/rho_s;rho_l=1000;inv_rho_l=1/rho_l
 diam_s=.001_wp;rho_a_amb=1.2_wp;T_ambient=300;grav=9.81_wp;inv_grav=1/grav
 pres=101325;inv_pres=1/pres;sp_gas_const_a=287;sp_gas_const_g=190
 eps_sing=1.e-10_wp;eps_sing4=eps_sing**4;curvature_term_flag=.false.
 call initialize_physical_state_real(st)
 open(newunit=unit,status='scratch',form='formatted')
 call read_layer_profiles(unit)
 close(unit)
 groups(1)%id=0
 groups(1)%method=source_method_explicit
 allocate(groups(1)%source_names(0))
 groups(1)%equation_ids=[(k,k=1,n_eqns)]
 groups(2)%id=1
 groups(2)%method=source_method_newton
 groups(2)%source_names=[character(64)::'rheology_plastic']
 groups(2)%equation_ids=[2,3]
 law%rheology_model='plastic'
 call registry%initialize(n_eqns,idx_poreEqn,groups,reason)
 if(len_trim(reason)>0)error stop trim(reason)
 g=registry%groups()
 if(g(2)%rheology_implicit.or.rheology_name_has_role('rheology_plastic',source_role_implicit))error stop 'implicit'
 if(.not.rheology_name_has_role('rheology_plastic',source_role_semi_implicit))error stop 'not frozen'
 ga=g(2);ga%method=source_method_analytic
 ge=g(2);ge%method=source_method_explicit
 zero_count=0;threshold_count=0;raw_err=0;mean_err=0
 qp=0
 law%tau=.1_wp;dt=.1_wp;err=0;drift=0;derr=0;n=0
 do im=1,3
 m=10._wp**(6*im-18)
 do it=1,3
 temp=200._wp*it
 do ix=0,2
 xs=ix*.2_wp
 do ig=0,n_add_gas
 xg=ig*.15_wp
 if(gas_flag)then
 cap=xs*900+(1-xs-xg)*1005+xg*1100
 ref=1/(xs/2600+((1-xs-xg)*287+xg*190)*temp/101325)
 else
 cap=xs*900+(1-xs)*4100
 ref=1/(xs/2600+(1-xs)/1000)
 endif
 do id=1,3
 dir=[1._wp,0._wp]
 if(id==2)dir=[0._wp,-1._wp]
 if(id==3)dir=[-.6_wp,.8_wp]
 do ib=0,1
 slope_correction_flag=ib==1
 slope=[.7_wp,-.4_wp]
 ratio=hypot(1._wp,ib*dot_product(dir,slope))
 q=[m,0._wp,0._wp,m*cap*temp,m*xs,m*xg]
 call decode()
 density=st%rho_m
 derr=max(derr,abs(density/ref-1))
 J=dt*density*law%tau/ratio
 do k=0,6
 select case(k)
 case(0)
 p0=0
 case(1)
 p0=.5_wp*J
 case(2)
 p0=nearest(J,-1._wp)
 case(3)
 p0=J
 case(4)
 p0=nearest(J,1._wp)
 case(5)
 p0=2*J
 case(6)
 p0=1.e-250_wp
 end select
 q(2:3)=p0*dir
 call decode()
 drift=max(drift,abs(st%rho_m/density-1))
 n=n+1
 ctx%Bprime_x=slope(1);ctx%Bprime_y=slope(2)
 call eval_source_semi_implicit(g(2),q(:n_vars),slope(1),slope(2),1._wp,0._wp,c, &
     rheology=law,pore_enabled=.false.,stochastic_enabled=.false.)
 call eval_rheology_explicit(law,ge%rheology_id,st,1._wp,.false.,.false.,0._wp,raw_rate)
 call eval_rheology_plastic_implicit_real(law,st,rate)
 if(rate/=0.or.raw_rate/=c)error stop 'partition'
 if(st%mod_vel_tot>0)then
    f=c*[st%u,st%v]
    err=max(err,norm2(dt*f+J*dir)/J)
 endif
 ! Compare all three conservative entry points, including the accepted mean rates.
 call assemble_lie_explicit_transaction(qp(:n_vars),q(:n_vars),dt,0._wp,ge,[0._wp],re(:n_eqns),transfer, &
    exchange,ok,0._wp,0,ctx,0._wp,[0._wp],0._wp,0._wp,0._wp,1._wp,ge%source_mask,.false., &
    materials=materials,thermal=thermal_l1,rheology=law,mass_config=mass,transport_stochastic=.false., &
    pore_enabled=.false.,stochastic_enabled=.false.,terrain_exposed=.true.,atmosphere_exposed=.true., &
    q_after=qe(:n_eqns),lava_depth_increment=dz,lava_energy_increment=de)
 if(.not.ok.or.exchange)error stop 'explicit'
 call eval_source_analytic(ga,q(:n_vars),ctx,dt,ra(:n_eqns),status,thermal=thermal_l1,rheology=law, &
     pore_pressure=pc,pore_cache=cache,pore_enabled=.false.,stochastic_enabled=.false.,momentum_after=pa)
 if(status/=0)error stop 'analytic'
 qn=q
 call solve_backward_euler_group(g(2),qn(:n_vars),dt,slope(1),slope(2),1._wp,0._wp,iters,ok,info,failed, &
     thermal=thermal_l1,rheology=law,pore_enabled=.false.,stochastic_enabled=.false.,failure_reason=reason)
 if(.not.ok.or.failed.or.iters/=0.or.info/=0)error stop 'Newton'
 if(any(qe(:n_vars)/=qn(:n_vars)).or.any(pa/=qn(2:3)))error stop 'methods differ'
 ! Optimized division by dt can use a reciprocal in the vectorized loop.
 ! Check both impulse budgets independently, keeping the exact state check above.
 mean_err=max(mean_err,norm2(re(:n_eqns)-ra(:n_eqns))*dt/J, &
     norm2(dt*re(:n_eqns)-(qn(:n_eqns)-q(:n_eqns)))/J, &
     norm2(dt*ra(:n_eqns)-(qn(:n_eqns)-q(:n_eqns)))/J)
 if(mean_err>8*epsilon(dt))error stop 'mean impulse budget'
 if(any(qn([1,4,5,6])/=q([1,4,5,6])))error stop 'inventories'
 actual_p=hypot(q(2),q(3))
 target=max(0._wp,actual_p-J)
 raw_err=max(raw_err,norm2(qn(2:3)-target*dir)/J)
 if(all(qn(2:3)==0))then
    zero_count=zero_count+1
 else
    if(dot_product(qn(2:3),dir)<=0)error stop 'reversal'
 endif
 ! For axis-aligned input the prescribed momentum is exactly representable.
 if(id<3.and.ib==0.and.k>=2.and.k<=4)then
    threshold_count=threshold_count+1
    if((k<=3).neqv.all(pa==0))error stop 'threshold'
 endif
 ! Independent exact speed map outside the regularized mass branch.
 if(m>eps_sing)then
    call eval_rheology_plastic_analytic(law,dt,st,ratio,st%mod_vel_hor,ua)
    raw_err=max(raw_err,abs(m*ua-target)/J)
 endif
 enddo
 enddo
 enddo
 enddo
 enddo
 enddo
 enddo
 print *,phase,n,zero_count,threshold_count,drift,derr,err,raw_err,mean_err
 if(.not.all(ieee_is_finite([drift,derr,err,raw_err])).or.max(drift,derr,err,raw_err)>1e-13_wp)error stop 'mismatch'
contains
 subroutine decode()
 call build_physical_state_from_q(q(:n_vars),st,slope(1),slope(2),0._wp,0._wp,0._wp,accepted=ok)
 if(.not.ok)error stop 'decode'
 end subroutine
end program
