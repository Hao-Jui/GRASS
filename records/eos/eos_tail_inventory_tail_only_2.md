# Tail-only API inventory, matches 181-336

src/theory/spin_updates_mod.f90:326:        if (.not. (h > enthalpy_min)) h = enthalpy_min
src/theory/spin_updates_mod.f90:327:        call pe_at_h(h, p, e, eos_idx_hint)  ! Hint carries forward within meridian m
src/theory/spin_updates_mod.f90:60:    r_e_new_sq = ( 2.0_wp * ( h_center - enthalpy_min ) ) / grgr
src/theory/spin_updates_mod.f90:78:      write(*,"(a,es22.14)") " enthalpy_min   :", enthalpy_min
src/tool/exporter_mod.f90:48:                          enthalpy_min, velocity_sq, omg, sphi, B_coup
src/tool/exporter_mod.f90:49:    use eos_mod, only: n0_at_e
src/tool/exporter_mod.f90:75:        if (enthalpy(s,m) > enthalpy_min) then
src/tool/exporter_mod.f90:76:          rho_0_val = n0_at_e(energy(s,m)) * MB
src/utilities/MRcurve_mod.f90:24:  rho0 = n0_at_h(h_center); mass_prev = mass
src/utilities/MRcurve_mod.f90:39:    rho0 = n0_at_h(h_center)
src/utilities/MRcurve_mod.f90:40:    ee   = e_at_h (h_center)
src/utilities/MRcurve_mod.f90:41:    pp   = p_at_e (ee)
src/utilities/MRcurve_mod.f90:7:  use eos_mod, only: p_at_e, n0_at_h, e_at_h
src/utilities/constantJ_mod.f90:27:    write(*,"(A,I5,7es18.9)") "constJ:", it, e_at_h(h_center)/(C*C*KSCALE), r_ratio, &
src/utilities/constantJ_mod.f90:8:  use eos_mod, only: e_at_h
src/utilities/shoot_mod.f90:164:    rho0 = n0_at_h(h_center)
src/utilities/shoot_mod.f90:165:    ee   = e_at_h(h_center)
src/utilities/shoot_mod.f90:177:    use eos_mod, only: p_at_e
src/utilities/shoot_mod.f90:181:    pp   = p_at_e(ee)
src/utilities/shoot_mod.f90:76:    use eos_mod, only: n0_at_h, e_at_h
tests/CI/para_panel.f90:88:  real(wp) :: enthalpy_min = 0.0_wp
tests/integration/test_gr_constj.f90:2:  use eos_mod, only: loadEos
tests/integration/test_gr_constj.f90:30:  call loadEos
tests/integration/test_gr_uniform.f90:2:  use eos_mod, only: loadEos
tests/integration/test_gr_uniform.f90:30:  call loadEos
tests/integration/test_gr_uryu.f90:39:  call loadEos
tests/integration/test_gr_uryu.f90:46:  p_center = p_at_e(e_center)
tests/integration/test_gr_uryu.f90:47:  h_center = h_at_p(p_center)
tests/integration/test_gr_uryu.f90:4:  use eos_mod, only: loadEos, p_at_e, h_at_p, n0_at_h, e_at_h
tests/integration/test_gr_uryu.f90:54:  rho0 = n0_at_h(h_center)
tests/integration/test_gr_uryu.f90:55:  ee   = e_at_h(h_center)
tests/integration/test_restart.f90:31:  call loadEos
tests/integration/test_restart.f90:5:  use eos_mod, only: loadEos
tests/integration/test_st_spherical.f90:2:  use eos_mod, only: loadEos
tests/integration/test_st_spherical.f90:36:  call loadEos
tests/integration/test_st_uniform.f90:2:  use eos_mod, only: loadEos
tests/integration/test_st_uniform.f90:36:  call loadEos
tests/neutral/physical_f_mode_driver.f90:3:  use eos_mod, only: loadEos,e_at_h
tests/neutral/physical_f_mode_driver.f90:43:  call loadEos
tests/neutral/physical_f_mode_driver.f90:81:  write(*,'(A,9ES24.15)') 'PHYSICAL_RESULT ',e_at_h(h_center)*K_code**N_poly,r_ratio,Omega_e*K_code**(N_poly/2._wp), &
tests/neutral/test_m0_radial.f90:169:    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_m0_radial.f90:175:    call pe_at_h(h, p, e)
tests/neutral/test_m0_radial.f90:49:  call loadEos
tests/neutral/test_m0_radial.f90:9:  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h
tests/neutral/test_m0_rotating.f90:10:  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h, p_at_e_dual, n0_at_h
tests/neutral/test_m0_rotating.f90:136:    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_m0_rotating.f90:145:      call pe_at_h(h(i), p, e)
tests/neutral/test_m0_rotating.f90:146:      pd = p_at_e_dual(dual_var(e))
tests/neutral/test_m0_rotating.f90:154:    call pe_at_h(h, p, e)
tests/neutral/test_m0_rotating.f90:197:      n0_at_h(h)*MB*G**3*MSUN**2/C**6, '  T/|W|, M, M_b [Msun], J ', T_kin/abs(mass_p-mass+T_kin), mass/MSUN, &
tests/neutral/test_m0_rotating.f90:60:  call loadEos
tests/neutral/test_m0_tangent.f90:44:  call loadEos
tests/neutral/test_m0_tangent.f90:45:  e_center = central_energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_m0_tangent.f90:8:  use eos_mod, only: loadEos, p_at_e, h_at_p
tests/neutral/test_neutral_dispatch.f90:51:    call loadEos
tests/neutral/test_neutral_dispatch.f90:7:  use eos_mod, only: loadEos
tests/neutral/test_static_tide.f90:145:        dp = p_at_e_dual(dual_var(energy(i,1)))
tests/neutral/test_static_tide.f90:5:  use eos_mod, only: loadEos, p_at_e, h_at_p, p_at_e_dual
tests/neutral/test_static_tide.f90:85:    call loadEos
tests/neutral/test_static_tide.f90:87:    p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/unit/test_eos.f90:101:  ! 14. n0_at_h positive
tests/unit/test_eos.f90:102:  n0_h = n0_at_h(h_mid)
tests/unit/test_eos.f90:103:  call assert_true("n0_at_h positive", n0_h > 0.0_wp)
tests/unit/test_eos.f90:107:  ! 15. pressure_derivative_n order 1 vs finite difference
tests/unit/test_eos.f90:109:  dp_fd = (p_at_e(e_mid + delta) - p_at_e(e_mid - delta)) / (2.0_wp * delta)
tests/unit/test_eos.f90:110:  call pressure_derivative_n(e_mid, 1, dp_pdn)
tests/unit/test_eos.f90:116:  call assert_true("p_at_e low-e finite", &
tests/unit/test_eos.f90:117:    ieee_is_finite(p_at_e(exp(log_e(2)))))
tests/unit/test_eos.f90:120:  call assert_true("p_at_e high-e finite", &
tests/unit/test_eos.f90:121:    ieee_is_finite(p_at_e(exp(log_e(num_tab - 1)))))
tests/unit/test_eos.f90:124:  call assert_true("e_at_h low-h finite", &
tests/unit/test_eos.f90:125:    ieee_is_finite(e_at_h(exp(log_h(2)))))
tests/unit/test_eos.f90:143:    call loadEos
tests/unit/test_eos.f90:148:    join_error(1) = abs(p_at_h(left)-p_at_h(right))/p1
tests/unit/test_eos.f90:149:    join_error(2) = abs(n0_at_h(left)-n0_at_h(right))/n1
tests/unit/test_eos.f90:152:    join_error(3) = abs(h_at_p(nearest(p1,-1._wp))-h_at_p(nearest(p1,1._wp)))/abs(h1)
tests/unit/test_eos.f90:153:    join_error(4) = abs(e_at_h(h1)-et)/et
tests/unit/test_eos.f90:154:    pd = p_at_e_dual(dual(nearest(et,-1._wp),1._wp))
tests/unit/test_eos.f90:155:    ng = n0_at_e(nearest(et,-1._wp),dl)
tests/unit/test_eos.f90:157:    pd = p_at_e_dual(dual(nearest(max(e1,et),1._wp),1._wp))
tests/unit/test_eos.f90:158:    ng = n0_at_e(nearest(max(e1,et),1._wp),dr)
tests/unit/test_eos.f90:165:    call assert_rel_near('printed-energy join interval pressure',p1,p_at_e(0.5_wp*(et+e1)),1.e-12_wp)
tests/unit/test_eos.f90:166:    call assert_rel_near('printed-energy join interval density',n1,n0_at_e(0.5_wp*(et+e1)),1.e-12_wp)
tests/unit/test_eos.f90:173:      h = enthalpy_min+factors(i)*(h1-enthalpy_min)
tests/unit/test_eos.f90:174:      call pe_at_h(h,p,e)
tests/unit/test_eos.f90:175:      n = n0_at_h(h)
tests/unit/test_eos.f90:176:      round_trip_error = abs(p_at_e(e_at_p(p))/p-1._wp)
tests/unit/test_eos.f90:182:      inverse_error(2) = max(inverse_error(2),abs(p_at_h(h_at_p(p))/p-1._wp))
tests/unit/test_eos.f90:183:      call eos_tail_state(n,'n',pt,em,nt,h_back,cs)
tests/unit/test_eos.f90:186:      dp = (p_at_e(e+step)-p_at_e(e-step))/(2._wp*step)
tests/unit/test_eos.f90:188:      if (factors(i) == 1._wp) dp = (3._wp*p_at_e(e)-4._wp*p_at_e(e-step)+p_at_e(e-2._wp*step))/(2._wp*step)
tests/unit/test_eos.f90:189:      pd = p_at_e_dual(dual(e,1._wp))
tests/unit/test_eos.f90:191:      call pressure_derivative_n(e,1,cs,status)
tests/unit/test_eos.f90:195:        nt = n0_at_e(e,dn)
tests/unit/test_eos.f90:211:    h_small = enthalpy_min+(h1-enthalpy_min)*[1.e-3_wp,1.e-4_wp,1.e-5_wp]
tests/unit/test_eos.f90:213:      call pe_at_h(h_small(i),pt,em)
tests/unit/test_eos.f90:216:    exponent = log(powers(:,3)/powers(:,1))/log((h_small(3)-enthalpy_min)/(h_small(1)-enthalpy_min))
tests/unit/test_eos.f90:220:    call pe_at_h(enthalpy_min,pt,em)
tests/unit/test_eos.f90:221:    call assert_true('at surface', pt == 0._wp .and. em == 0._wp .and. n0_at_h(enthalpy_min) == 0._wp)
tests/unit/test_eos.f90:222:    call pe_at_h(nearest(enthalpy_min,-1._wp),pt,em)
tests/unit/test_eos.f90:224:    call assert_true('negative energy and pressure', p_at_e(-1._wp) == 0._wp .and. e_at_p(-1._wp) == 0._wp)
tests/unit/test_eos.f90:225:    call assert_true('negative enthalpy below surface', e_at_h(enthalpy_min-1._wp) == 0._wp)
tests/unit/test_eos.f90:226:    pd = p_at_e_dual(dual(0._wp,1._wp))
tests/unit/test_eos.f90:229:    call assert_true('NaN energy', .not. ieee_is_finite(p_at_e(qnan)))
tests/unit/test_eos.f90:230:    call assert_true('NaN pressure', .not. ieee_is_finite(e_at_p(qnan)))
tests/unit/test_eos.f90:231:    call assert_true('NaN enthalpy', .not. ieee_is_finite(e_at_h(qnan)))
tests/unit/test_eos.f90:232:    call assert_true('infinite energy', .not. ieee_is_finite(p_at_e(inf)))
tests/unit/test_eos.f90:233:    call pressure_derivative_n(qnan,1,dp,status)
tests/unit/test_eos.f90:235:    call pressure_derivative_n(et,-1,dp,status)
tests/unit/test_eos.f90:240:    pd = p_at_e_dual(dual(nearest(max(e1,et),1._wp),1._wp))
tests/unit/test_eos.f90:242:    call eos_tail_state(n1,'n',pt,em,nt,ht,cs,[wrong_gamma, &
tests/unit/test_eos.f90:249:      h = enthalpy_min+0.5_wp*(h1-enthalpy_min)
tests/unit/test_eos.f90:250:      call pe_at_h(h,p,e)
tests/unit/test_eos.f90:266:      call eos_tail_state(density/(MB*C*C*KSCALE),'n',p,e,n,h,cs,[2._wp,100._wp,1._wp])
tests/unit/test_eos.f90:269:      call eos_tail_state(h,'h',pt,et,nt,ht,ct,[2._wp,100._wp,1._wp])
tests/unit/test_eos.f90:271:      call eos_tail_state(p,'p',pt,et,nt,ht,ct,[2._wp,100._wp,1._wp])
tests/unit/test_eos.f90:273:      call eos_tail_state(e,'e',pt,et,nt,ht,ct,[2._wp,100._wp,1._wp])
tests/unit/test_eos.f90:280:      call eos_tail_state(0._wp,'h',p,e,n,h,cs,[gamma,100._wp,1._wp],response,number_response)
tests/unit/test_eos.f90:288:      call eos_tail_state(-1._wp,'h',p,e,n,h,cs,[gamma,100._wp,1._wp],response,number_response)
tests/unit/test_eos.f90:28:  call loadEos
tests/unit/test_eos.f90:290:      call eos_tail_state(1.e-4_wp,'h',p,e,n,h,cs,[gamma,100._wp,1._wp],response,number_response)
tests/unit/test_eos.f90:314:      call loadEos
tests/unit/test_eos.f90:33:  p_mid = p_at_e(e_mid)
tests/unit/test_eos.f90:41:  ! 2. p_at_e at midpoint is finite
tests/unit/test_eos.f90:42:  call assert_true("p_at_e midpoint is finite", ieee_is_finite(p_mid))
tests/unit/test_eos.f90:44:  ! 3. p_at_e at midpoint is positive
tests/unit/test_eos.f90:45:  call assert_true("p_at_e midpoint is positive", p_mid > 0.0_wp)
tests/unit/test_eos.f90:4:  use para_mod, only: num_tab, eos_file, log_e, log_h, log_p, log_n0, enthalpy_min, &
tests/unit/test_eos.f90:50:  e_rt = e_at_p(p_mid)
tests/unit/test_eos.f90:51:  p_rt = p_at_e(e_rt)
tests/unit/test_eos.f90:55:  p_rt = p_at_e(e_mid)
tests/unit/test_eos.f90:56:  e_rt = e_at_p(p_rt)
tests/unit/test_eos.f90:59:  ! 6. e_at_h is finite and positive
tests/unit/test_eos.f90:60:  e_from_h = e_at_h(h_mid)
tests/unit/test_eos.f90:61:  call assert_true("e_at_h finite+positive", &
tests/unit/test_eos.f90:64:  ! 7. p_at_h matches p_at_e(e_at_h(h))
tests/unit/test_eos.f90:65:  p_from_h = p_at_h(h_mid)
tests/unit/test_eos.f90:66:  call assert_rel_near("p_at_h consistency", p_at_e(e_at_h(h_mid)), p_from_h, 1e-10_wp)
tests/unit/test_eos.f90:69:  h_rt = h_at_p(p_at_h(h_mid))
tests/unit/test_eos.f90:6:  use eos_mod, only: loadEos, p_at_e, e_at_p, p_at_e_dual, &
tests/unit/test_eos.f90:74:  ! 9-10. pe_at_h matches individual lookups
tests/unit/test_eos.f90:75:  call pe_at_h(h_mid, pe_p, pe_e)
tests/unit/test_eos.f90:76:  call assert_rel_near("pe_at_h pressure", p_at_h(h_mid), pe_p, 1e-12_wp)
tests/unit/test_eos.f90:77:  call assert_rel_near("pe_at_h energy", e_at_h(h_mid), pe_e, 1e-12_wp)
tests/unit/test_eos.f90:7:                     n0_at_e, n0_at_h, e_at_h, p_at_h, h_at_p, &
tests/unit/test_eos.f90:85:  p_dual = p_at_e_dual(e_dual)
tests/unit/test_eos.f90:86:  call assert_rel_near("dual real part", p_at_e(e_off), p_dual%val, 1e-14_wp)
tests/unit/test_eos.f90:8:                     pe_at_h, pressure_derivative_n, eos_tail_state, tail_gamma, tail_a, tail_k
tests/unit/test_eos.f90:90:  dp_fd = (p_at_e(e_off + delta) - p_at_e(e_off - delta)) / (2.0_wp * delta)
tests/unit/test_eos.f90:92:  p_dual = p_at_e_dual(e_dual)
tests/unit/test_eos.f90:97:  ! 13. n0_at_e positive
tests/unit/test_eos.f90:98:  n0_e = n0_at_e(e_mid)
tests/unit/test_eos.f90:99:  call assert_true("n0_at_e positive", n0_e > 0.0_wp)
tests/unit/test_tov_love.f90:23:  call loadEos
tests/unit/test_tov_love.f90:26:    p_center = p_at_e(e_center)
tests/unit/test_tov_love.f90:6:  use eos_mod, only: loadEos, p_at_e
