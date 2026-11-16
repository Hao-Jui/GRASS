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
src/core/analysis_mod.f90:386:  use eos_mod, only: n0_at_e
src/core/analysis_mod.f90:409:          n0_val = n0_at_e(energy(s_,m_))
src/core/shoot_solver_2d_mod.f90:188:  use eos_mod, only: n0_at_h, e_at_h
src/core/shoot_solver_2d_mod.f90:208:    rho0 = n0_at_h(h_center)
src/core/shoot_solver_2d_mod.f90:209:    ee   = e_at_h (h_center)
src/core/set_disk.f90:3:  use eos_mod, only: p_at_h, e_at_h
src/core/set_disk.f90:8:                      enthalpy, enthalpy_min, pressure, energy, velocity_sq
src/core/set_disk.f90:42:            enthalpy(s,m) = enthalpy_min
src/core/set_disk.f90:45:          if ( enthalpy(s,m) <= enthalpy_min ) then
src/core/set_disk.f90:58:            pressure(s,m) = p_at_h( enthalpy(s,m) )
src/core/set_disk.f90:59:            energy  (s,m) = e_at_h( enthalpy(s,m) )
src/core/set_disk.f90:63:      if ( enthalpy(s,1) > enthalpy_min ) then
src/core/set_disk.f90:70:  !if ( set .and. enthalpy(SDIV,1) == enthalpy_min ) write(*,*) "Disk bestowed!"
src/neutral/neutral_constraint_mod.f90:69:    use eos_mod, only: e_at_h, p_at_e_dual
src/neutral/neutral_constraint_mod.f90:83:    central_pressure = p_at_e_dual(dual_var(e_at_h(h_center)))
src/core/sphere_mod.f90:22:  use eos_mod, only: p_at_h, e_at_h
src/core/sphere_mod.f90:27:                      enthalpy, enthalpy_min, mu, velocity_sq, disk_present
src/core/sphere_mod.f90:93:          if ( enthalpy(s,m) <= enthalpy_min ) then
src/core/sphere_mod.f90:97:            pressure(s,m) = p_at_h(enthalpy(s,m))
src/core/sphere_mod.f90:98:            energy  (s,m) = e_at_h(enthalpy(s,m))
src/core/sphere_mod.f90:118:    use eos_mod, only: h_at_p, p_at_e, e_at_p, n0_at_e
src/core/sphere_mod.f90:160:      e_d = e_at_p(p)
src/core/sphere_mod.f90:237:          p = p_at_e(e_d_gp(i))
src/core/sphere_mod.f90:238:          hh = h_at_p(p)
src/core/sphere_mod.f90:239:          rho_0 = n0_at_e(e_d_gp(i))
src/core/sphere_mod.f90:260:  use eos_mod, only: e_at_p
src/core/sphere_mod.f90:269:      e_d = e_at_p(p)
src/core/sphere_mod.f90:281:  use eos_mod, only: e_at_p
src/core/sphere_mod.f90:290:    e_d = e_at_p(p)
src/core/sphere_mod.f90:318:  use eos_mod, only: e_at_p, p_at_e_dual
src/core/sphere_mod.f90:333:    e_d = e_at_p(p)
src/core/sphere_mod.f90:334:    p_dual = p_at_e_dual(dual_var(e_d))
src/core/starting_model_mod.f90:5:  use eos_mod, only: p_at_e, h_at_p, n0_at_h, e_at_h
src/core/starting_model_mod.f90:33:      p_center = p_at_e(e_center)
src/core/starting_model_mod.f90:34:      h_center = h_at_p(p_center)
src/core/starting_model_mod.f90:41:      p_center = p_at_e(e_center)
src/core/starting_model_mod.f90:42:      h_center = h_at_p(p_center)
src/core/starting_model_mod.f90:71:          rho0 = n0_at_h(h_center)
src/core/starting_model_mod.f90:72:          ee   = e_at_h(h_center)
src/core/eos_mod.f90:11:  ! Slopes are precomputed once in loadEos for every direction used by
src/core/eos_mod.f90:24:  public :: e_at_p, p_at_e, p_at_e_dual, n0_at_e, n0_at_h, e_at_h, p_at_h, h_at_p
src/core/eos_mod.f90:25:  public :: loadEos, pressure_derivative_n, pe_at_h
src/core/eos_mod.f90:32:  subroutine loadEos
src/core/eos_mod.f90:35:                        enthalpy_min, C, KSCALE
src/core/eos_mod.f90:52:    if (ios /= 0) error stop "loadEos: failed to open EOS table"
src/core/eos_mod.f90:55:    if (ios /= 0) error stop "loadEos: failed to read table size"
src/core/eos_mod.f90:59:    if (ios /= 0) error stop "loadEos: malformed EOS row"
src/core/eos_mod.f90:60:    enthalpy_min = log(log_h(1))
src/core/eos_mod.f90:61:    if (log_h(1) <= 1._wp) error stop "loadEos: first enthalpy h(1) <= 1, log(log(h)) undefined"
src/core/eos_mod.f90:65:      if (ios /= 0) error stop "loadEos: malformed EOS row"
src/core/eos_mod.f90:111:    write(output_unit, *) "EOS data is in with log(h_min) =", enthalpy_min
src/core/eos_mod.f90:114:      error stop "loadEos: wrong table"
src/core/eos_mod.f90:115:  end subroutine loadEos
src/core/eos_mod.f90:344:  real(wp) function e_at_p(pp)
src/core/eos_mod.f90:346:    e_at_p = interp_eos(pp, log_p, log_e, m_e_of_p)
src/core/eos_mod.f90:347:  end function e_at_p
src/core/eos_mod.f90:349:  real(wp) function p_at_e(ee)
src/core/eos_mod.f90:351:    p_at_e = interp_eos(ee, log_e, log_p, m_p_of_e)
src/core/eos_mod.f90:352:  end function p_at_e
src/core/eos_mod.f90:354:  function p_at_e_dual(ee) result(res)
src/core/eos_mod.f90:358:  end function p_at_e_dual
src/core/eos_mod.f90:360:  real(wp) function n0_at_e(ee)
src/core/eos_mod.f90:362:    n0_at_e = interp_eos(ee, log_e, log_n0, m_n0_of_e)
src/core/eos_mod.f90:363:  end function n0_at_e
src/core/eos_mod.f90:365:  real(wp) function n0_at_h(hh)
src/core/eos_mod.f90:367:    n0_at_h = interp_eos(hh, log_h, log_n0, m_n0_of_h)
src/core/eos_mod.f90:368:  end function n0_at_h
src/core/eos_mod.f90:370:  real(wp) function e_at_h(hh)
src/core/eos_mod.f90:372:    e_at_h = interp_eos(hh, log_h, log_e, m_e_of_h)
src/core/eos_mod.f90:373:  end function e_at_h
src/core/eos_mod.f90:375:  real(wp) function p_at_h(hh)
src/core/eos_mod.f90:377:    p_at_h = interp_eos(hh, log_h, log_p, m_p_of_h)
src/core/eos_mod.f90:378:  end function p_at_h
src/core/eos_mod.f90:380:  real(wp) function h_at_p(pp)
src/core/eos_mod.f90:382:    h_at_p = interp_eos(pp, log_p, log_h, m_h_of_p)
src/core/eos_mod.f90:383:  end function h_at_p
src/core/eos_mod.f90:385:  subroutine pe_at_h(hh, pp, ee, idx_hint)
src/core/eos_mod.f90:391:  end subroutine pe_at_h
src/core/eos_mod.f90:400:  subroutine pressure_derivative_n(ee, n, derivative, status, idx_hint)
src/core/eos_mod.f90:515:  end subroutine pressure_derivative_n
