# Final API inventory, lines 181–325

tests/unit/test_eos.f90:213:    call assert_true('negative enthalpy below surface', e_at_h(enthalpy_min-1._wp) == 0._wp)
tests/unit/test_eos.f90:214:    pd = p_at_e_dual(dual(0._wp,1._wp))
tests/unit/test_eos.f90:217:    call assert_true('NaN energy', .not. ieee_is_finite(p_at_e(qnan)))
tests/unit/test_eos.f90:218:    call assert_true('NaN pressure', .not. ieee_is_finite(e_at_p(qnan)))
tests/unit/test_eos.f90:219:    call assert_true('NaN enthalpy', .not. ieee_is_finite(e_at_h(qnan)))
tests/unit/test_eos.f90:220:    call assert_true('infinite energy', .not. ieee_is_finite(p_at_e(inf)))
tests/unit/test_eos.f90:221:    call pressure_derivative_n(qnan,1,dp,status)
tests/unit/test_eos.f90:223:    call pressure_derivative_n(et,-1,dp,status)
tests/unit/test_eos.f90:228:    pd = p_at_e_dual(dual(nearest(max(e1,et),1._wp),1._wp))
tests/unit/test_eos.f90:237:      h = enthalpy_min+0.5_wp*(h1-enthalpy_min)
tests/unit/test_eos.f90:238:      call pe_at_h(h,p,e)
tests/unit/test_eos.f90:297:      call loadEos
tests/unit/test_eos.f90:300:      call loadEos
tests/unit/test_eos.f90:303:      call loadEos
tests/unit/test_eos.f90:306:      call loadEos
tests/unit/test_eos.f90:309:      call loadEos
tests/integration/test_gr_constj.f90:2:  use eos_mod, only: loadEos
tests/integration/test_gr_constj.f90:30:  call loadEos
src/core/shoot_solver_1d_hc_mod.f90:165:  use eos_mod, only: n0_at_h, e_at_h
src/core/shoot_solver_1d_hc_mod.f90:183:    rho0 = n0_at_h(h_center)
src/core/shoot_solver_1d_hc_mod.f90:184:    ee   = e_at_h (h_center)
src/core/shoot_solver_2d_mod.f90:188:  use eos_mod, only: n0_at_h, e_at_h
src/core/shoot_solver_2d_mod.f90:208:    rho0 = n0_at_h(h_center)
src/core/shoot_solver_2d_mod.f90:209:    ee   = e_at_h (h_center)
src/core/shoot_solver_1d_r_ratio_mod.f90:106:  use eos_mod, only: n0_at_h, e_at_h
src/core/shoot_solver_1d_r_ratio_mod.f90:123:    rho0 = n0_at_h(h_center)
src/core/shoot_solver_1d_r_ratio_mod.f90:124:    ee   = e_at_h (h_center)
src/core/eos_mod.f90:13:  ! Slopes are precomputed once in loadEos for every direction used by
src/core/eos_mod.f90:31:  public :: e_at_p, p_at_e, p_at_e_dual, n0_at_e, n0_at_h, e_at_h, p_at_h, h_at_p
src/core/eos_mod.f90:32:  public :: loadEos, pressure_derivative_n, pe_at_h
src/core/eos_mod.f90:40:  subroutine loadEos
src/core/eos_mod.f90:43:                        enthalpy_min, C, KSCALE, model_family, MODEL_NS, run_mode, MODE_REGRID, disk_present
src/core/eos_mod.f90:59:      error stop 'loadEos: eos_low_density_mode must be floor or tail'
src/core/eos_mod.f90:64:      if (model_family /= MODEL_NS) error stop 'loadEos: tail unavailable for bh_toroid EOS'
src/core/eos_mod.f90:65:      if (run_mode == MODE_REGRID) error stop 'loadEos: tail restart/regrid lacks EOS mode provenance'
src/core/eos_mod.f90:66:      if (disk_present) error stop 'loadEos: tail unavailable for set_disk'
src/core/eos_mod.f90:76:    if (ios /= 0) error stop "loadEos: failed to open EOS table"
src/core/eos_mod.f90:79:    if (ios /= 0) error stop "loadEos: failed to read table size"
src/core/eos_mod.f90:80:    if (eos_has_tail .and. num_tab < 3) error stop 'loadEos: tail requires at least three rows'
src/core/eos_mod.f90:84:    if (ios /= 0) error stop "loadEos: malformed EOS row"
src/core/eos_mod.f90:85:    enthalpy_min = log(log_h(1))
src/core/eos_mod.f90:86:    if (log_h(1) <= 1._wp) error stop "loadEos: first enthalpy h(1) <= 1, log(log(h)) undefined"
src/core/eos_mod.f90:90:      if (ios /= 0) error stop "loadEos: malformed EOS row"
src/core/eos_mod.f90:129:      if (any(p_at_PT <= 3)) error stop 'loadEos: tail first rows lie in a detected phase transition'
src/core/eos_mod.f90:134:        error stop 'loadEos: tail Gamma must be > 1'
src/core/eos_mod.f90:139:      if (.not. ieee_is_finite(tail_a) .or. tail_a <= 0._wp) error stop 'loadEos: tail a must be > 0'
src/core/eos_mod.f90:143:      enthalpy_min = tail_surface_h
src/core/eos_mod.f90:168:    write(output_unit, *) "EOS data is in with log(h_min) =", enthalpy_min
src/core/eos_mod.f90:171:      error stop "loadEos: wrong table"
src/core/eos_mod.f90:172:  end subroutine loadEos
src/core/eos_mod.f90:443:        call pe_at_h(hh, pp, ee)
src/core/eos_mod.f90:445:        pd = p_at_e_dual(dual(ee,1._wp))
src/core/eos_mod.f90:501:  real(wp) function e_at_p(pp, surface)
src/core/eos_mod.f90:511:        call eos_tail_state(value, 'p', p, e_at_p, n, h, cs)
src/core/eos_mod.f90:515:    e_at_p = interp_eos(pp, log_p, log_e, m_e_of_p)
src/core/eos_mod.f90:516:  end function e_at_p
src/core/eos_mod.f90:518:  real(wp) function p_at_e(ee)
src/core/eos_mod.f90:523:        call eos_tail_state(ee, 'e', p_at_e, e, n, h, cs)
src/core/eos_mod.f90:526:      p_at_e = interp_eos(ee, log_p, log_e, m_e_of_p, inverse=.true.)
src/core/eos_mod.f90:529:    p_at_e = interp_eos(ee, log_e, log_p, m_p_of_e)
src/core/eos_mod.f90:530:  end function p_at_e
src/core/eos_mod.f90:532:  function p_at_e_dual(ee) result(res)
src/core/eos_mod.f90:543:      res%val = p_at_e(ee%val)
src/core/eos_mod.f90:549:  end function p_at_e_dual
src/core/eos_mod.f90:551:  real(wp) function n0_at_e(ee, dn_de)
src/core/eos_mod.f90:558:        call eos_tail_state(ee, 'e', p, e, n0_at_e, h, cs)
src/core/eos_mod.f90:563:    n0_at_e = interp_eos(ee, log_e, log_n0, m_n0_of_e)
src/core/eos_mod.f90:568:  end function n0_at_e
src/core/eos_mod.f90:570:  real(wp) function n0_at_h(hh)
src/core/eos_mod.f90:575:        call eos_tail_state(hh, 'h', p, e, n0_at_h, h, cs)
src/core/eos_mod.f90:579:    n0_at_h = interp_eos(hh, log_h, log_n0, m_n0_of_h)
src/core/eos_mod.f90:580:  end function n0_at_h
src/core/eos_mod.f90:582:  real(wp) function e_at_h(hh)
src/core/eos_mod.f90:586:      call pe_at_h(hh, p, e_at_h)
src/core/eos_mod.f90:589:    e_at_h = interp_eos(hh, log_h, log_e, m_e_of_h)
src/core/eos_mod.f90:590:  end function e_at_h
src/core/eos_mod.f90:592:  real(wp) function p_at_h(hh)
src/core/eos_mod.f90:596:      call pe_at_h(hh, p_at_h, e)
src/core/eos_mod.f90:599:    p_at_h = interp_eos(hh, log_h, log_p, m_p_of_h)
src/core/eos_mod.f90:600:  end function p_at_h
src/core/eos_mod.f90:602:  real(wp) function h_at_p(pp)
src/core/eos_mod.f90:607:        call eos_tail_state(pp, 'p', p, e, n, h_at_p, cs)
src/core/eos_mod.f90:610:      h_at_p = interp_eos(pp, log_h, log_p, m_p_of_h, inverse=.true.)
src/core/eos_mod.f90:613:    h_at_p = interp_eos(pp, log_p, log_h, m_h_of_p)
src/core/eos_mod.f90:614:  end function h_at_p
src/core/eos_mod.f90:616:  subroutine pe_at_h(hh, pp, ee, idx_hint)
src/core/eos_mod.f90:630:  end subroutine pe_at_h
src/core/eos_mod.f90:639:  subroutine pressure_derivative_n(ee, n, derivative, status, idx_hint)
src/core/eos_mod.f90:665:        derivative = p_at_e(ee)
src/core/eos_mod.f90:669:        pressure_dual = p_at_e_dual(dual(ee, 1._wp))
src/core/eos_mod.f90:701:        samples_p(j) = p_at_e(samples_e(j))
src/core/eos_mod.f90:791:  end subroutine pressure_derivative_n
src/theory/spin_integration_mod.f90:8:                      r_ratio, r_e, enthalpy_min, s_e, SMAX, &
src/theory/spin_integration_mod.f90:13:  use eos_mod, only: n0_at_e, eos_has_tail
src/theory/spin_integration_mod.f90:656:          n0_val = n0_at_e(energy(s_, m_))
src/theory/spin_integration_mod.f90:675:    rho_0 = n0_at_e(energy(1,1)) * MB
tests/integration/test_restart.f90:5:  use eos_mod, only: loadEos
tests/integration/test_restart.f90:31:  call loadEos
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:58:      gama, rho, alpha, ww, h_center, r_ratio, enthalpy_min, mass, mass_0, T_kin, mass_p, eos_file, &
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:60:    use eos_mod, only: pe_at_h, p_at_e_dual
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:101:    call pe_at_h(enthalpy_min, p_floor, ep_floor)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:102:    call pe_at_h(h_center, p_center, ep_center)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:132:          if (log_h > enthalpy_min) then
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:133:            call pe_at_h(log_h, p(i,j), e(i,j))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:134:            p_dual = p_at_e_dual(dual_var(e(i,j)))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:388:  ! where the first integral reaches enthalpy_min, Gauss-Legendre nodes x(i,j) = s_* gx(i) for
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:390:  ! at the first-integral enthalpy (log_enthalpy, floored at enthalpy_min) and volume weights
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:393:    use para_mod, only: r_e, Omega_e, enthalpy_min
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:396:    use eos_mod, only: pe_at_h, p_at_e_dual
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:429:        log_h = max(enthalpy_min, uniform_background_enthalpy(rr, mu(j), q(:,1,i,j)))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:431:        call pe_at_h(log_h, p(i,j), e(i,j))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:432:        p_dual = p_at_e_dual(dual_var(e(i,j)))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:451:      if (norm_u > 0._wp) fx = uniform_background_enthalpy(rr, mu(j), v)-enthalpy_min
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:545:      enthalpy_min, mass, G, C, KAPPA
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:546:    use eos_mod, only: pe_at_h, p_at_e_dual
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:613:          if (abs(s(i)-0.5_wp) < 1.e-4_wp*(s(2)-s(1))) log_h = max(log_h, nearest(enthalpy_min, 1._wp))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:614:          if (log_h > enthalpy_min) then
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:615:            call pe_at_h(log_h, pres, ep)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:616:            p_dual = p_at_e_dual(dual_var(ep))
tests/unit/test_tov_love.f90:6:  use eos_mod, only: loadEos, p_at_e
tests/unit/test_tov_love.f90:31:  call loadEos
tests/unit/test_tov_love.f90:34:    p_center = p_at_e(e_center)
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
tests/integration/test_gr_uryu.f90:4:  use eos_mod, only: loadEos, p_at_e, h_at_p, n0_at_h, e_at_h
tests/integration/test_gr_uryu.f90:39:  call loadEos
tests/integration/test_gr_uryu.f90:46:  p_center = p_at_e(e_center)
tests/integration/test_gr_uryu.f90:47:  h_center = h_at_p(p_center)
tests/integration/test_gr_uryu.f90:54:  rho0 = n0_at_h(h_center)
tests/integration/test_gr_uryu.f90:55:  ee   = e_at_h(h_center)
tests/integration/test_gr_uniform.f90:2:  use eos_mod, only: loadEos
tests/integration/test_gr_uniform.f90:39:  call loadEos
tests/integration/test_st_spherical.f90:2:  use eos_mod, only: loadEos
tests/integration/test_st_spherical.f90:36:  call loadEos
tests/integration/test_st_uniform.f90:2:  use eos_mod, only: loadEos
tests/integration/test_st_uniform.f90:36:  call loadEos
