# Final API inventory, lines 1–180

tests/neutral/test_neutral_dispatch.f90:7:  use eos_mod, only: loadEos
tests/neutral/test_neutral_dispatch.f90:51:    call loadEos
src/tool/exporter_mod.f90:48:                          enthalpy_min, velocity_sq, omg, sphi, B_coup
src/tool/exporter_mod.f90:49:    use eos_mod, only: n0_at_e
src/tool/exporter_mod.f90:75:        if (enthalpy(s,m) > enthalpy_min) then
src/tool/exporter_mod.f90:76:          rho_0_val = n0_at_e(energy(s,m)) * MB
tests/neutral/test_m0_tangent.f90:8:  use eos_mod, only: loadEos, p_at_e, h_at_p
tests/neutral/test_m0_tangent.f90:44:  call loadEos
tests/neutral/test_m0_tangent.f90:45:  e_center = central_energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_m0_rotating.f90:10:  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h, p_at_e_dual, n0_at_h
tests/neutral/test_m0_rotating.f90:60:  call loadEos
tests/neutral/test_m0_rotating.f90:136:    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_m0_rotating.f90:145:      call pe_at_h(h(i), p, e)
tests/neutral/test_m0_rotating.f90:146:      pd = p_at_e_dual(dual_var(e))
tests/neutral/test_m0_rotating.f90:154:    call pe_at_h(h, p, e)
tests/neutral/test_m0_rotating.f90:197:      n0_at_h(h)*MB*G**3*MSUN**2/C**6, '  T/|W|, M, M_b [Msun], J ', T_kin/abs(mass_p-mass+T_kin), mass/MSUN, &
src/main.f90:3:  use eos_mod, only: loadEos, eos_energy_surface
src/main.f90:35:  call loadEos
tests/neutral/test_static_tide.f90:5:  use eos_mod, only: loadEos, p_at_e, h_at_p, p_at_e_dual
tests/neutral/test_static_tide.f90:85:    call loadEos
tests/neutral/test_static_tide.f90:87:    p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_static_tide.f90:145:        dp = p_at_e_dual(dual_var(energy(i,1)))
src/utilities/MRcurve_mod.f90:7:  use eos_mod, only: p_at_e, n0_at_h, e_at_h
src/utilities/MRcurve_mod.f90:24:  rho0 = n0_at_h(h_center); mass_prev = mass
src/utilities/MRcurve_mod.f90:39:    rho0 = n0_at_h(h_center)
src/utilities/MRcurve_mod.f90:40:    ee   = e_at_h (h_center)
src/utilities/MRcurve_mod.f90:41:    pp   = p_at_e (ee)
tests/neutral/test_m0_radial.f90:9:  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h, n0_at_e, eos_energy_surface
tests/neutral/test_m0_radial.f90:50:  call loadEos
tests/neutral/test_m0_radial.f90:172:    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_m0_radial.f90:178:    call pe_at_h(h, p, e)
tests/neutral/test_m0_radial.f90:209:      if (energy(s,1) > eos_energy_surface) n0 = n0_at_e(energy(s,1))*MB*KSCALE*C**2
tests/neutral/physical_f_mode_driver.f90:3:  use eos_mod, only: loadEos,e_at_h
tests/neutral/physical_f_mode_driver.f90:43:  call loadEos
tests/neutral/physical_f_mode_driver.f90:81:  write(*,'(A,9ES24.15)') 'PHYSICAL_RESULT ',e_at_h(h_center)*K_code**N_poly,r_ratio,Omega_e*K_code**(N_poly/2._wp), &
src/utilities/shoot_mod.f90:76:    use eos_mod, only: n0_at_h, e_at_h
src/utilities/shoot_mod.f90:164:    rho0 = n0_at_h(h_center)
src/utilities/shoot_mod.f90:165:    ee   = e_at_h(h_center)
src/utilities/shoot_mod.f90:177:    use eos_mod, only: p_at_e
src/utilities/shoot_mod.f90:181:    pp   = p_at_e(ee)
src/utilities/constantJ_mod.f90:8:  use eos_mod, only: e_at_h
src/utilities/constantJ_mod.f90:27:    write(*,"(A,I5,7es18.9)") "constJ:", it, e_at_h(h_center)/(C*C*KSCALE), r_ratio, &
src/neutral/axisymmetric/radial_neutral_mod.f90:5:    n_PT, enthalpy_min, MB, KSCALE, C, KAPPA, G, PI
src/neutral/axisymmetric/radial_neutral_mod.f90:8:  use eos_mod, only: pe_at_h, p_at_e_dual, n0_at_e, eos_has_tail
src/neutral/axisymmetric/radial_neutral_mod.f90:21:  ! Surface enthalpy offset allowed on the surface node, relative to h_center - enthalpy_min.
src/neutral/axisymmetric/radial_neutral_mod.f90:185:      log_h = max(x(4*nb+i), enthalpy_min)
src/neutral/axisymmetric/radial_neutral_mod.f90:186:      call pe_at_h(log_h, pres, ep)
src/neutral/axisymmetric/radial_neutral_mod.f90:187:      pressure_dual = p_at_e_dual(dual_var(ep))
src/neutral/axisymmetric/radial_neutral_mod.f90:189:      n0 = n0_at_e(ep)*MB*KSCALE*C**2
src/neutral/axisymmetric/radial_neutral_mod.f90:231:    if (x(4*nb+1) <= enthalpy_min) return
src/neutral/axisymmetric/radial_neutral_mod.f90:232:    if (abs(x(4*nb+n_fluid)-enthalpy_min) > SURFACE_TOL*(x(4*nb+1)-enthalpy_min)) return
src/core/sphere_mod.f90:22:  use eos_mod, only: p_at_h, e_at_h, eos_has_tail
src/core/sphere_mod.f90:27:                      enthalpy, enthalpy_min, mu, velocity_sq, disk_present
src/core/sphere_mod.f90:65:          if (eos_has_tail) e_s = e_at_h(enthalpy_min)
src/core/sphere_mod.f90:94:          if ( enthalpy(s,m) <= enthalpy_min ) then
src/core/sphere_mod.f90:98:            pressure(s,m) = p_at_h(enthalpy(s,m))
src/core/sphere_mod.f90:99:            energy  (s,m) = e_at_h(enthalpy(s,m))
src/core/sphere_mod.f90:119:    use eos_mod, only: h_at_p, p_at_e, e_at_p, n0_at_e, eos_has_tail, &
src/core/sphere_mod.f90:122:                        e_surface, p_surface, p_center, e_center, pi, enthalpy_min
src/core/sphere_mod.f90:164:      e_d = e_at_p(p)
src/core/sphere_mod.f90:179:      surface_energy = e_at_p(p, surface=.true.)
src/core/sphere_mod.f90:247:            rho_0 = n0_at_e(e_d_gp(i))
src/core/sphere_mod.f90:250:          p = p_at_e(e_d_gp(i))
src/core/sphere_mod.f90:251:          hh = h_at_p(p)
src/core/sphere_mod.f90:252:          if (eos_has_tail) hh = hh-enthalpy_min
src/core/sphere_mod.f90:253:          rho_0 = n0_at_e(e_d_gp(i))
src/core/sphere_mod.f90:274:  use eos_mod, only: e_at_p, eos_pressure_surface, eos_has_tail
src/core/sphere_mod.f90:283:      e_d = e_at_p(p)
src/core/sphere_mod.f90:295:  use eos_mod, only: e_at_p, eos_pressure_surface, eos_has_tail
src/core/sphere_mod.f90:304:    e_d = e_at_p(p)
src/core/sphere_mod.f90:332:  use eos_mod, only: e_at_p, p_at_e_dual, eos_pressure_surface, eos_has_tail
src/core/sphere_mod.f90:345:    if (eos_has_tail) e_d = e_at_p(p)
src/core/sphere_mod.f90:348:    e_d = e_at_p(p)
src/core/sphere_mod.f90:349:    p_dual = p_at_e_dual(dual_var(e_d))
src/neutral/neutral_constraint_mod.f90:69:    use eos_mod, only: e_at_h, p_at_e_dual
src/neutral/neutral_constraint_mod.f90:83:    central_pressure = p_at_e_dual(dual_var(e_at_h(h_center)))
src/core/set_disk.f90:3:  use eos_mod, only: p_at_h, e_at_h, eos_has_tail
src/core/set_disk.f90:8:                      enthalpy, enthalpy_min, pressure, energy, velocity_sq
src/core/set_disk.f90:44:            enthalpy(s,m) = enthalpy_min
src/core/set_disk.f90:47:          if ( enthalpy(s,m) <= enthalpy_min ) then
src/core/set_disk.f90:60:            pressure(s,m) = p_at_h( enthalpy(s,m) )
src/core/set_disk.f90:61:            energy  (s,m) = e_at_h( enthalpy(s,m) )
src/core/set_disk.f90:65:      if ( enthalpy(s,1) > enthalpy_min ) then 
src/core/set_disk.f90:72:  !if ( set .and. enthalpy(SDIV,1) == enthalpy_min ) write(*,*) "Disk bestowed!"
src/core/starting_model_mod.f90:5:  use eos_mod, only: p_at_e, h_at_p, n0_at_h, e_at_h
src/core/starting_model_mod.f90:33:      p_center = p_at_e(e_center)
src/core/starting_model_mod.f90:34:      h_center = h_at_p(p_center)
src/core/starting_model_mod.f90:41:      p_center = p_at_e(e_center)
src/core/starting_model_mod.f90:42:      h_center = h_at_p(p_center)
src/core/starting_model_mod.f90:71:          rho0 = n0_at_h(h_center)
src/core/starting_model_mod.f90:72:          ee   = e_at_h(h_center)
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:6:    h_center, enthalpy_min, rho, gama, alpha, ww, enthalpy, omg, MB, KSCALE, C
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:10:  use eos_mod, only: pe_at_h, p_at_e_dual, n0_at_e
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:188:    h_scale = SURFACE_MARGIN*(h_center-enthalpy_min)
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:193:        if (enthalpy(i,j) <= enthalpy_min) cycle
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:194:        if (enthalpy(i,j)-enthalpy_min <= h_scale) then
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:204:    if (enthalpy(1,MDIV) <= enthalpy_min+h_scale) return
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:423:        if (enthalpy(ii,MDIV)-enthalpy_min <= h_scale) cycle
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:436:        if (x(4*nb+ii) <= enthalpy_min) cycle
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:437:        if (eps_step*abs(dir(4*nb+ii)) >= x(4*nb+ii)-enthalpy_min) result%crossing_nodes = result%crossing_nodes+1
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:790:    call pe_at_h(max(log_h, enthalpy_min), pres, ep)
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:791:    pressure_dual = p_at_e_dual(dual_var(ep))
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:793:    maps%n = n0_at_e(ep)*MB*KSCALE*C**2
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:794:    maps%h = exp(max(log_h, enthalpy_min))
src/core/analysis_mod.f90:231:  use eos_mod, only: p_at_e_dual, pressure_derivative_n
src/core/analysis_mod.f90:280:      pressure_dual = p_at_e_dual(energy_dual)
src/core/analysis_mod.f90:286:      call pressure_derivative_n(energy(s,1), 2, susceptibility(s), ifail, susceptibility_idx_hint)
src/core/analysis_mod.f90:386:  use eos_mod, only: n0_at_e, eos_energy_surface
src/core/analysis_mod.f90:409:          n0_val = n0_at_e(energy(s_,m_))
tests/CI/para_panel.f90:89:  real(wp) :: enthalpy_min = 0.0_wp
tests/unit/test_eos.f90:4:  use para_mod, only: num_tab, eos_file, log_e, log_h, log_p, log_n0, enthalpy_min, &
tests/unit/test_eos.f90:6:  use eos_mod, only: loadEos, p_at_e, e_at_p, p_at_e_dual, &
tests/unit/test_eos.f90:7:                     n0_at_e, n0_at_h, e_at_h, p_at_h, h_at_p, &
tests/unit/test_eos.f90:8:                     pe_at_h, pressure_derivative_n, eos_tail_state, tail_gamma, tail_a, tail_k
tests/unit/test_eos.f90:28:  call loadEos
tests/unit/test_eos.f90:33:  p_mid = p_at_e(e_mid)
tests/unit/test_eos.f90:41:  ! 2. p_at_e at midpoint is finite
tests/unit/test_eos.f90:42:  call assert_true("p_at_e midpoint is finite", ieee_is_finite(p_mid))
tests/unit/test_eos.f90:44:  ! 3. p_at_e at midpoint is positive
tests/unit/test_eos.f90:45:  call assert_true("p_at_e midpoint is positive", p_mid > 0.0_wp)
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
tests/unit/test_eos.f90:74:  ! 9-10. pe_at_h matches individual lookups
tests/unit/test_eos.f90:75:  call pe_at_h(h_mid, pe_p, pe_e)
tests/unit/test_eos.f90:76:  call assert_rel_near("pe_at_h pressure", p_at_h(h_mid), pe_p, 1e-12_wp)
tests/unit/test_eos.f90:77:  call assert_rel_near("pe_at_h energy", e_at_h(h_mid), pe_e, 1e-12_wp)
tests/unit/test_eos.f90:85:  p_dual = p_at_e_dual(e_dual)
tests/unit/test_eos.f90:86:  call assert_rel_near("dual real part", p_at_e(e_off), p_dual%val, 1e-14_wp)
tests/unit/test_eos.f90:90:  dp_fd = (p_at_e(e_off + delta) - p_at_e(e_off - delta)) / (2.0_wp * delta)
tests/unit/test_eos.f90:92:  p_dual = p_at_e_dual(e_dual)
tests/unit/test_eos.f90:97:  ! 13. n0_at_e positive
tests/unit/test_eos.f90:98:  n0_e = n0_at_e(e_mid)
tests/unit/test_eos.f90:99:  call assert_true("n0_at_e positive", n0_e > 0.0_wp)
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
tests/unit/test_eos.f90:169:      h = enthalpy_min+factors(i)*(h1-enthalpy_min)
tests/unit/test_eos.f90:170:      call pe_at_h(h,p,e)
tests/unit/test_eos.f90:171:      n = n0_at_h(h)
tests/unit/test_eos.f90:172:      inverse_error(1) = max(inverse_error(1),abs(p_at_e(e_at_p(p))/p-1._wp))
tests/unit/test_eos.f90:173:      inverse_error(2) = max(inverse_error(2),abs(p_at_h(h_at_p(p))/p-1._wp))
tests/unit/test_eos.f90:177:      dp = (p_at_e(e+step)-p_at_e(e-step))/(2._wp*step)
tests/unit/test_eos.f90:179:      if (factors(i) == 1._wp) dp = (3._wp*p_at_e(e)-4._wp*p_at_e(e-step)+p_at_e(e-2._wp*step))/(2._wp*step)
tests/unit/test_eos.f90:180:      pd = p_at_e_dual(dual(e,1._wp))
tests/unit/test_eos.f90:182:      call pressure_derivative_n(e,1,cs,status)
tests/unit/test_eos.f90:186:        nt = n0_at_e(e,dn)
tests/unit/test_eos.f90:199:    h_small = enthalpy_min+(h1-enthalpy_min)*[1.e-3_wp,1.e-4_wp,1.e-5_wp]
tests/unit/test_eos.f90:201:      call pe_at_h(h_small(i),pt,em)
tests/unit/test_eos.f90:204:    exponent = log(powers(:,3)/powers(:,1))/log((h_small(3)-enthalpy_min)/(h_small(1)-enthalpy_min))
tests/unit/test_eos.f90:208:    call pe_at_h(enthalpy_min,pt,em)
tests/unit/test_eos.f90:209:    call assert_true('at surface', pt == 0._wp .and. em == 0._wp .and. n0_at_h(enthalpy_min) == 0._wp)
tests/unit/test_eos.f90:210:    call pe_at_h(nearest(enthalpy_min,-1._wp),pt,em)
tests/unit/test_eos.f90:212:    call assert_true('negative energy and pressure', p_at_e(-1._wp) == 0._wp .and. e_at_p(-1._wp) == 0._wp)
