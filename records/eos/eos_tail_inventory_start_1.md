tests/neutral/test_neutral_dispatch.f90:7:  use eos_mod, only: loadEos
tests/neutral/test_neutral_dispatch.f90:51:    call loadEos
tests/neutral/physical_f_mode_driver.f90:3:  use eos_mod, only: loadEos,e_at_h
tests/neutral/physical_f_mode_driver.f90:43:  call loadEos
tests/neutral/physical_f_mode_driver.f90:81:  write(*,'(A,9ES24.15)') 'PHYSICAL_RESULT ',e_at_h(h_center)*K_code**N_poly,r_ratio,Omega_e*K_code**(N_poly/2._wp), &
src/main.f90:3:  use eos_mod, only: loadEos
src/main.f90:35:  call loadEos
tests/neutral/test_static_tide.f90:5:  use eos_mod, only: loadEos, p_at_e, h_at_p, p_at_e_dual
tests/neutral/test_static_tide.f90:85:    call loadEos
tests/neutral/test_static_tide.f90:87:    p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_static_tide.f90:145:        dp = p_at_e_dual(dual_var(energy(i,1)))
src/tool/exporter_mod.f90:48:                          enthalpy_min, velocity_sq, omg, sphi, B_coup
src/tool/exporter_mod.f90:49:    use eos_mod, only: n0_at_e
src/tool/exporter_mod.f90:75:        if (enthalpy(s,m) > enthalpy_min) then
src/tool/exporter_mod.f90:76:          rho_0_val = n0_at_e(energy(s,m)) * MB
tests/neutral/test_m0_tangent.f90:8:  use eos_mod, only: loadEos, p_at_e, h_at_p
tests/neutral/test_m0_tangent.f90:44:  call loadEos
tests/neutral/test_m0_tangent.f90:45:  e_center = central_energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/integration/test_gr_constj.f90:2:  use eos_mod, only: loadEos
tests/integration/test_gr_constj.f90:30:  call loadEos
tests/integration/test_st_spherical.f90:2:  use eos_mod, only: loadEos
tests/integration/test_st_spherical.f90:36:  call loadEos
tests/integration/test_gr_uniform.f90:2:  use eos_mod, only: loadEos
tests/integration/test_gr_uniform.f90:30:  call loadEos
tests/integration/test_st_uniform.f90:2:  use eos_mod, only: loadEos
tests/integration/test_st_uniform.f90:36:  call loadEos
src/utilities/MRcurve_mod.f90:7:  use eos_mod, only: p_at_e, n0_at_h, e_at_h
src/utilities/MRcurve_mod.f90:24:  rho0 = n0_at_h(h_center); mass_prev = mass
src/utilities/MRcurve_mod.f90:39:    rho0 = n0_at_h(h_center)
src/utilities/MRcurve_mod.f90:40:    ee   = e_at_h (h_center)
src/utilities/MRcurve_mod.f90:41:    pp   = p_at_e (ee)
tests/neutral/test_m0_radial.f90:9:  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h, n0_at_e
tests/neutral/test_m0_radial.f90:50:  call loadEos
tests/neutral/test_m0_radial.f90:172:    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_m0_radial.f90:178:    call pe_at_h(h, p, e)
tests/neutral/test_m0_radial.f90:209:      if (energy(s,1) > e_surface) n0 = n0_at_e(energy(s,1))*MB*KSCALE*C**2
tests/CI/para_panel.f90:88:  real(wp) :: enthalpy_min = 0.0_wp
tests/neutral/test_m0_rotating.f90:10:  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h, p_at_e_dual, n0_at_h
tests/neutral/test_m0_rotating.f90:60:  call loadEos
tests/neutral/test_m0_rotating.f90:136:    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
tests/neutral/test_m0_rotating.f90:145:      call pe_at_h(h(i), p, e)
tests/neutral/test_m0_rotating.f90:146:      pd = p_at_e_dual(dual_var(e))
tests/neutral/test_m0_rotating.f90:154:    call pe_at_h(h, p, e)
tests/neutral/test_m0_rotating.f90:197:      n0_at_h(h)*MB*G**3*MSUN**2/C**6, '  T/|W|, M, M_b [Msun], J ', T_kin/abs(mass_p-mass+T_kin), mass/MSUN, &
src/utilities/shoot_mod.f90:76:    use eos_mod, only: n0_at_h, e_at_h
src/utilities/shoot_mod.f90:164:    rho0 = n0_at_h(h_center)
src/utilities/shoot_mod.f90:165:    ee   = e_at_h(h_center)
src/utilities/shoot_mod.f90:177:    use eos_mod, only: p_at_e
src/utilities/shoot_mod.f90:181:    pp   = p_at_e(ee)
tests/unit/test_eos.f90:5:  use eos_mod, only: loadEos, p_at_e, e_at_p, p_at_e_dual, &
tests/unit/test_eos.f90:6:                     n0_at_e, n0_at_h, e_at_h, p_at_h, h_at_p, &
tests/unit/test_eos.f90:7:                     pe_at_h, pressure_derivative_n
tests/unit/test_eos.f90:23:  call loadEos
tests/unit/test_eos.f90:28:  p_mid = p_at_e(e_mid)
tests/unit/test_eos.f90:36:  ! 2. p_at_e at midpoint is finite
tests/unit/test_eos.f90:37:  call assert_true("p_at_e midpoint is finite", ieee_is_finite(p_mid))
tests/unit/test_eos.f90:39:  ! 3. p_at_e at midpoint is positive
tests/unit/test_eos.f90:40:  call assert_true("p_at_e midpoint is positive", p_mid > 0.0_wp)
tests/unit/test_eos.f90:45:  e_rt = e_at_p(p_mid)
tests/unit/test_eos.f90:46:  p_rt = p_at_e(e_rt)
tests/unit/test_eos.f90:50:  p_rt = p_at_e(e_mid)
tests/unit/test_eos.f90:51:  e_rt = e_at_p(p_rt)
tests/unit/test_eos.f90:54:  ! 6. e_at_h is finite and positive
tests/unit/test_eos.f90:55:  e_from_h = e_at_h(h_mid)
tests/unit/test_eos.f90:56:  call assert_true("e_at_h finite+positive", &
tests/unit/test_eos.f90:59:  ! 7. p_at_h matches p_at_e(e_at_h(h))
tests/unit/test_eos.f90:60:  p_from_h = p_at_h(h_mid)
tests/unit/test_eos.f90:61:  call assert_rel_near("p_at_h consistency", p_at_e(e_at_h(h_mid)), p_from_h, 1e-10_wp)
tests/unit/test_eos.f90:64:  h_rt = h_at_p(p_at_h(h_mid))
tests/unit/test_eos.f90:69:  ! 9-10. pe_at_h matches individual lookups
tests/unit/test_eos.f90:70:  call pe_at_h(h_mid, pe_p, pe_e)
tests/unit/test_eos.f90:71:  call assert_rel_near("pe_at_h pressure", p_at_h(h_mid), pe_p, 1e-12_wp)
tests/unit/test_eos.f90:72:  call assert_rel_near("pe_at_h energy", e_at_h(h_mid), pe_e, 1e-12_wp)
tests/unit/test_eos.f90:81:  p_dual = p_at_e_dual(e_dual)
tests/unit/test_eos.f90:82:  call assert_rel_near("dual real part", p_at_e(e_off), p_dual%val, 1e-14_wp)
tests/unit/test_eos.f90:86:  dp_fd = (p_at_e(e_off + delta) - p_at_e(e_off - delta)) / (2.0_wp * delta)
tests/unit/test_eos.f90:88:  p_dual = p_at_e_dual(e_dual)
tests/unit/test_eos.f90:93:  ! 13. n0_at_e positive
tests/unit/test_eos.f90:94:  n0_e = n0_at_e(e_mid)
tests/unit/test_eos.f90:95:  call assert_true("n0_at_e positive", n0_e > 0.0_wp)
tests/unit/test_eos.f90:97:  ! 14. n0_at_h positive
tests/unit/test_eos.f90:98:  n0_h = n0_at_h(h_mid)
tests/unit/test_eos.f90:99:  call assert_true("n0_at_h positive", n0_h > 0.0_wp)
tests/unit/test_eos.f90:103:  ! 15. pressure_derivative_n order 1 vs finite difference
tests/unit/test_eos.f90:105:  dp_fd = (p_at_e(e_mid + delta) - p_at_e(e_mid - delta)) / (2.0_wp * delta)
tests/unit/test_eos.f90:106:  call pressure_derivative_n(e_mid, 1, dp_pdn)
tests/unit/test_eos.f90:112:  call assert_true("p_at_e low-e finite", &
tests/unit/test_eos.f90:113:    ieee_is_finite(p_at_e(exp(log_e(2)))))
tests/unit/test_eos.f90:116:  call assert_true("p_at_e high-e finite", &
tests/unit/test_eos.f90:117:    ieee_is_finite(p_at_e(exp(log_e(num_tab - 1)))))
tests/unit/test_eos.f90:120:  call assert_true("e_at_h low-h finite", &
tests/unit/test_eos.f90:121:    ieee_is_finite(e_at_h(exp(log_h(2)))))
src/utilities/constantJ_mod.f90:8:  use eos_mod, only: e_at_h
src/utilities/constantJ_mod.f90:27:    write(*,"(A,I5,7es18.9)") "constJ:", it, e_at_h(h_center)/(C*C*KSCALE), r_ratio, &
tests/integration/test_gr_uryu.f90:4:  use eos_mod, only: loadEos, p_at_e, h_at_p, n0_at_h, e_at_h
tests/integration/test_gr_uryu.f90:39:  call loadEos
tests/integration/test_gr_uryu.f90:46:  p_center = p_at_e(e_center)
tests/integration/test_gr_uryu.f90:47:  h_center = h_at_p(p_center)
tests/integration/test_gr_uryu.f90:54:  rho0 = n0_at_h(h_center)
tests/integration/test_gr_uryu.f90:55:  ee   = e_at_h(h_center)
tests/integration/test_restart.f90:5:  use eos_mod, only: loadEos
tests/integration/test_restart.f90:31:  call loadEos
src/neutral/axisymmetric/radial_neutral_mod.f90:5:    n_PT, enthalpy_min, MB, KSCALE, C, KAPPA, G, PI
src/neutral/axisymmetric/radial_neutral_mod.f90:8:  use eos_mod, only: pe_at_h, p_at_e_dual, n0_at_e
src/neutral/axisymmetric/radial_neutral_mod.f90:21:  ! Surface enthalpy offset allowed on the surface node, relative to h_center - enthalpy_min.
src/neutral/axisymmetric/radial_neutral_mod.f90:185:      log_h = max(x(4*nb+i), enthalpy_min)
src/neutral/axisymmetric/radial_neutral_mod.f90:186:      call pe_at_h(log_h, pres, ep)
src/neutral/axisymmetric/radial_neutral_mod.f90:187:      pressure_dual = p_at_e_dual(dual_var(ep))
src/neutral/axisymmetric/radial_neutral_mod.f90:189:      n0 = n0_at_e(ep)*MB*KSCALE*C**2
src/neutral/axisymmetric/radial_neutral_mod.f90:230:    if (x(4*nb+1) <= enthalpy_min) return
src/neutral/axisymmetric/radial_neutral_mod.f90:231:    if (abs(x(4*nb+n_fluid)-enthalpy_min) > SURFACE_TOL*(x(4*nb+1)-enthalpy_min)) return
src/theory/spin_integration_mod.f90:8:                      r_ratio, r_e, enthalpy_min, s_e, SMAX, &
src/theory/spin_integration_mod.f90:13:  use eos_mod, only: n0_at_e
src/theory/spin_integration_mod.f90:656:          n0_val = n0_at_e(energy(s_, m_))
src/theory/spin_integration_mod.f90:675:    rho_0 = n0_at_e(energy(1,1)) * MB
src/core/shoot_solver_1d_r_ratio_mod.f90:106:  use eos_mod, only: n0_at_h, e_at_h
src/core/shoot_solver_1d_r_ratio_mod.f90:123:    rho0 = n0_at_h(h_center)
src/core/shoot_solver_1d_r_ratio_mod.f90:124:    ee   = e_at_h (h_center)
src/core/shoot_solver_1d_hc_mod.f90:165:  use eos_mod, only: n0_at_h, e_at_h
src/core/shoot_solver_1d_hc_mod.f90:183:    rho0 = n0_at_h(h_center)
src/core/shoot_solver_1d_hc_mod.f90:184:    ee   = e_at_h (h_center)
src/theory/spin_updates_mod.f90:28:                         sphi, gama, rho, ww, has_scalar, B_coup, h_center, enthalpy_min
src/theory/spin_updates_mod.f90:60:    r_e_new_sq = ( 2.0_wp * ( h_center - enthalpy_min ) ) / grgr
src/theory/spin_updates_mod.f90:78:      write(*,"(a,es22.14)") " enthalpy_min   :", enthalpy_min
src/theory/spin_updates_mod.f90:252:                         s_gp, has_scalar, B_coup, A_diff, solver_type, enthalpy_min, s_e, timing
src/theory/spin_updates_mod.f90:254:    use eos_mod, only : pe_at_h
src/theory/spin_updates_mod.f90:288:      if (.not. keep_enthalpy) enthalpy = barotropic_enthalpy(enthalpy_min,re2 * &
src/theory/spin_updates_mod.f90:293:      if (.not. keep_enthalpy) enthalpy = barotropic_enthalpy(enthalpy_min, &
src/theory/spin_updates_mod.f90:320:    if (s_active_max < SDIV) enthalpy(s_active_max+1:SDIV,:) = enthalpy_min
src/theory/spin_updates_mod.f90:326:        if (h > enthalpy_min) then
src/theory/spin_updates_mod.f90:327:          call pe_at_h(h, p, e, eos_idx_hint)  ! Hint carries forward within meridian m
src/theory/spin_updates_mod.f90:329:          h = enthalpy_min
tests/unit/test_tov_love.f90:6:  use eos_mod, only: loadEos, p_at_e
tests/unit/test_tov_love.f90:23:  call loadEos
tests/unit/test_tov_love.f90:26:    p_center = p_at_e(e_center)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:58:      gama, rho, alpha, ww, h_center, r_ratio, enthalpy_min, mass, mass_0, T_kin, mass_p, eos_file, &
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:60:    use eos_mod, only: pe_at_h, p_at_e_dual
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:101:    call pe_at_h(enthalpy_min, p_floor, ep_floor)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:102:    call pe_at_h(h_center, p_center, ep_center)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:132:          if (log_h > enthalpy_min) then
