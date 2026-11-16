# Tail-only API inventory, matches 1-180

src/core/analysis_mod.f90:234:! min(k,9) fluid nodes reaches enthalpy_min, with a zero integrand there. A surface within
src/core/analysis_mod.f90:237:  use para_mod, only: wp, s_gp, DS, enthalpy, enthalpy_min
src/core/analysis_mod.f90:256:    call cheb_std_base(n_fit-1, n_fit, s_gp(k-n_fit+1:k), enthalpy(k-n_fit+1:k,j) - enthalpy_min, &
src/core/analysis_mod.f90:281:  use eos_mod, only: p_at_e_dual, pressure_derivative_n
src/core/analysis_mod.f90:330:      pressure_dual = p_at_e_dual(energy_dual)
src/core/analysis_mod.f90:336:      call pressure_derivative_n(energy(s,1), 2, susceptibility(s), ifail, susceptibility_idx_hint)
src/core/analysis_mod.f90:436:  use eos_mod, only: n0_at_e
src/core/analysis_mod.f90:458:        n0_val = n0_at_e(energy(s_,m_))
src/core/eos_mod.f90:110:    if (any(p_at_PT <= 3)) error stop 'loadEos: tail first rows lie in a detected phase transition'
src/core/eos_mod.f90:115:      error stop 'loadEos: tail Gamma must be > 1'
src/core/eos_mod.f90:116:    if (tail_gamma > 2._wp) error stop 'loadEos: tail Gamma > 2 has divergent surface density responses'
src/core/eos_mod.f90:121:    if (.not. ieee_is_finite(tail_a) .or. tail_a <= 0._wp) error stop 'loadEos: tail a must be > 0'
src/core/eos_mod.f90:125:    enthalpy_min = tail_surface_h
src/core/eos_mod.f90:12:  ! Slopes are precomputed once in loadEos for every direction used by
src/core/eos_mod.f90:147:    write(output_unit, *) "EOS data is in with log(h_min) =", enthalpy_min
src/core/eos_mod.f90:150:      error stop "loadEos: wrong table"
src/core/eos_mod.f90:151:  end subroutine loadEos
src/core/eos_mod.f90:29:  public :: e_at_p, p_at_e, p_at_e_dual, n0_at_e, n0_at_h, e_at_h, p_at_h, h_at_p
src/core/eos_mod.f90:30:  public :: loadEos, pressure_derivative_n, pe_at_h
src/core/eos_mod.f90:31:  public :: eos_tail_state
src/core/eos_mod.f90:38:  subroutine loadEos
src/core/eos_mod.f90:409:  recursive subroutine eos_tail_state(value, variable, pp, ee, nn, hh, cs2, parameters, &
src/core/eos_mod.f90:41:                        enthalpy_min, C, KSCALE
src/core/eos_mod.f90:421:      if (k <= 0._wp) error stop 'eos_tail_state: load a tail EOS first'
src/core/eos_mod.f90:424:        call pe_at_h(hh, pp, ee)
src/core/eos_mod.f90:426:        pd = p_at_e_dual(dual(ee,1._wp))
src/core/eos_mod.f90:435:      if (gamma <= 1._wp) error stop 'eos_tail_state: Gamma must be > 1'
src/core/eos_mod.f90:436:      if (a <= 0._wp .or. k <= 0._wp) error stop 'eos_tail_state: a and K must be > 0'
src/core/eos_mod.f90:476:      error stop 'eos_tail_state: unknown independent variable'
src/core/eos_mod.f90:495:      call eos_tail_state(x*n_ref/number_density_scale, 'n', p, e, n, h, cs, [gamma,k,a])
src/core/eos_mod.f90:498:  end subroutine eos_tail_state
src/core/eos_mod.f90:500:  real(wp) function e_at_p(pp, density_response)
src/core/eos_mod.f90:506:      call eos_tail_state(pp, 'p', p, e_at_p, n, h, cs, density_response=density_response)
src/core/eos_mod.f90:509:    e_at_p = interp_eos(pp, log_p, log_e, m_e_of_p)
src/core/eos_mod.f90:511:      pd = p_at_e_dual(dual(e_at_p,1._wp))
src/core/eos_mod.f90:512:      density_response = (e_at_p+pp)/pd%der
src/core/eos_mod.f90:514:  end function e_at_p
src/core/eos_mod.f90:516:  real(wp) function p_at_e(ee)
src/core/eos_mod.f90:520:      call eos_tail_state(ee, 'e', p_at_e, e, n, h, cs)
src/core/eos_mod.f90:525:      p_at_e = p_tab(1)
src/core/eos_mod.f90:528:    p_at_e = interp_eos(ee, log_p, log_e, m_e_of_p, inverse=.true.)
src/core/eos_mod.f90:529:  end function p_at_e
src/core/eos_mod.f90:531:  function p_at_e_dual(ee) result(res)
src/core/eos_mod.f90:541:      call eos_tail_state(value, 'e', res%val, e, n, h, cs)
src/core/eos_mod.f90:546:    res%val = p_at_e(ee%val)
src/core/eos_mod.f90:549:  end function p_at_e_dual
src/core/eos_mod.f90:551:  real(wp) function n0_at_e(ee, dn_de)
src/core/eos_mod.f90:557:      call eos_tail_state(ee, 'e', p, e, n0_at_e, h, cs)
src/core/eos_mod.f90:562:      n0_at_e = exp(log_n0(1))
src/core/eos_mod.f90:566:    n0_at_e = interp_eos(ee, log_e, log_n0, m_n0_of_e)
src/core/eos_mod.f90:571:  end function n0_at_e
src/core/eos_mod.f90:573:  real(wp) function n0_at_h(hh)
src/core/eos_mod.f90:577:      call eos_tail_state(hh, 'h', p, e, n0_at_h, h, cs)
src/core/eos_mod.f90:580:    n0_at_h = interp_eos(hh, log_h, log_n0, m_n0_of_h)
src/core/eos_mod.f90:581:  end function n0_at_h
src/core/eos_mod.f90:583:  real(wp) function e_at_h(hh)
src/core/eos_mod.f90:586:    call pe_at_h(hh, p, e_at_h)
src/core/eos_mod.f90:587:  end function e_at_h
src/core/eos_mod.f90:589:  real(wp) function p_at_h(hh)
src/core/eos_mod.f90:592:    call pe_at_h(hh, p_at_h, e)
src/core/eos_mod.f90:593:  end function p_at_h
src/core/eos_mod.f90:595:  real(wp) function h_at_p(pp)
src/core/eos_mod.f90:599:      call eos_tail_state(pp, 'p', p, e, n, h_at_p, cs)
src/core/eos_mod.f90:59:    if (ios /= 0) error stop "loadEos: failed to open EOS table"
src/core/eos_mod.f90:602:    h_at_p = interp_eos(pp, log_h, log_p, m_p_of_h, inverse=.true.)
src/core/eos_mod.f90:603:  end function h_at_p
src/core/eos_mod.f90:605:  subroutine pe_at_h(hh, pp, ee, idx_hint, density_response, number_response)
src/core/eos_mod.f90:613:      call eos_tail_state(hh, 'h', pp, ee, n, h, cs, &
src/core/eos_mod.f90:621:      pd = p_at_e_dual(dual(ee,1._wp))
src/core/eos_mod.f90:623:      if (present(number_response)) number_response = n0_at_e(ee)/pd%der
src/core/eos_mod.f90:625:  end subroutine pe_at_h
src/core/eos_mod.f90:62:    if (ios /= 0) error stop "loadEos: failed to read table size"
src/core/eos_mod.f90:634:  subroutine pressure_derivative_n(ee, n, derivative, status, idx_hint)
src/core/eos_mod.f90:63:    if (num_tab < 3) error stop 'loadEos: tail requires at least three rows'
src/core/eos_mod.f90:659:      derivative = p_at_e(ee)
src/core/eos_mod.f90:663:      pressure_dual = p_at_e_dual(dual(ee, 1._wp))
src/core/eos_mod.f90:67:    if (ios /= 0) error stop "loadEos: malformed EOS row"
src/core/eos_mod.f90:68:    if (log_h(1) <= 1._wp) error stop "loadEos: first enthalpy h(1) <= 1, log(log(h)) undefined"
src/core/eos_mod.f90:693:        samples_p(j) = p_at_e(samples_e(j))
src/core/eos_mod.f90:72:      if (ios /= 0) error stop "loadEos: malformed EOS row"
src/core/eos_mod.f90:783:  end subroutine pressure_derivative_n
src/core/set_disk.f90:39:          enthalpy (s,m) = enthalpy_min + log( sqrt(hh) )
src/core/set_disk.f90:3:  use eos_mod, only: pe_at_h
src/core/set_disk.f90:41:          if ( (enthalpy(s,m) < enthalpy_min) .or. ieee_is_nan(enthalpy(s,m)) ) then
src/core/set_disk.f90:42:            enthalpy(s,m) = enthalpy_min
src/core/set_disk.f90:45:          if ( enthalpy(s,m) <= enthalpy_min ) then
src/core/set_disk.f90:58:          call pe_at_h(enthalpy(s,m), pressure(s,m), energy(s,m))
src/core/set_disk.f90:60:      if ( enthalpy(s,1) > enthalpy_min ) then 
src/core/set_disk.f90:67:  !if ( set .and. enthalpy(SDIV,1) == enthalpy_min ) write(*,*) "Disk bestowed!"
src/core/set_disk.f90:8:                      enthalpy, enthalpy_min, pressure, energy, velocity_sq
src/core/shoot_solver_1d_hc_mod.f90:165:  use eos_mod, only: n0_at_h, e_at_h
src/core/shoot_solver_1d_hc_mod.f90:183:    rho0 = n0_at_h(h_center)
src/core/shoot_solver_1d_hc_mod.f90:184:    ee   = e_at_h (h_center)
src/core/shoot_solver_1d_r_ratio_mod.f90:106:  use eos_mod, only: n0_at_h, e_at_h
src/core/shoot_solver_1d_r_ratio_mod.f90:123:    rho0 = n0_at_h(h_center)
src/core/shoot_solver_1d_r_ratio_mod.f90:124:    ee   = e_at_h (h_center)
src/core/shoot_solver_2d_mod.f90:188:  use eos_mod, only: n0_at_h, e_at_h
src/core/shoot_solver_2d_mod.f90:208:    rho0 = n0_at_h(h_center)
src/core/shoot_solver_2d_mod.f90:209:    ee   = e_at_h (h_center)
src/core/sphere_mod.f90:112:    use eos_mod, only: h_at_p, p_at_e, e_at_p, n0_at_e, eos_pressure_surface
src/core/sphere_mod.f90:114:                        p_center, e_center, pi, enthalpy_min
src/core/sphere_mod.f90:154:      e_d = e_at_p(p)
src/core/sphere_mod.f90:227:        p = p_at_e(e_d_gp(i))
src/core/sphere_mod.f90:228:        hh = h_at_p(p)-enthalpy_min
src/core/sphere_mod.f90:229:        rho_0 = n0_at_e(e_d_gp(i))
src/core/sphere_mod.f90:22:  use eos_mod, only: pe_at_h, e_at_h
src/core/sphere_mod.f90:249:  use eos_mod, only: e_at_p
src/core/sphere_mod.f90:255:  e_d = e_at_p(p)
src/core/sphere_mod.f90:266:  use eos_mod, only: e_at_p
src/core/sphere_mod.f90:272:  e_d = e_at_p(p)
src/core/sphere_mod.f90:27:                      enthalpy, enthalpy_min, mu, velocity_sq, disk_present
src/core/sphere_mod.f90:298:  use eos_mod, only: e_at_p
src/core/sphere_mod.f90:308:  e_d = e_at_p(p, density_response=response)
src/core/sphere_mod.f90:64:          e_s = e_at_h(enthalpy_min)
src/core/sphere_mod.f90:93:          call pe_at_h(enthalpy(s,m), pressure(s,m), energy(s,m))
src/core/starting_model_mod.f90:33:      p_center = p_at_e(e_center)
src/core/starting_model_mod.f90:34:      h_center = h_at_p(p_center)
src/core/starting_model_mod.f90:41:      p_center = p_at_e(e_center)
src/core/starting_model_mod.f90:42:      h_center = h_at_p(p_center)
src/core/starting_model_mod.f90:5:  use eos_mod, only: p_at_e, h_at_p, n0_at_h, e_at_h
src/core/starting_model_mod.f90:71:          rho0 = n0_at_h(h_center)
src/core/starting_model_mod.f90:72:          ee   = e_at_h(h_center)
src/main.f90:35:  call loadEos
src/main.f90:3:  use eos_mod, only: loadEos, eos_energy_surface
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:10:  use eos_mod, only: pe_at_h, p_at_e_dual, n0_at_e
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:188:    h_scale = SURFACE_MARGIN*(h_center-enthalpy_min)
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:193:        if (enthalpy(i,j) <= enthalpy_min) cycle
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:194:        if (enthalpy(i,j)-enthalpy_min <= h_scale) then
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:204:    if (enthalpy(1,MDIV) <= enthalpy_min+h_scale) return
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:423:        if (enthalpy(ii,MDIV)-enthalpy_min <= h_scale) cycle
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:436:        if (x(4*nb+ii) <= enthalpy_min) cycle
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:437:        if (eps_step*abs(dir(4*nb+ii)) >= x(4*nb+ii)-enthalpy_min) result%crossing_nodes = result%crossing_nodes+1
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:6:    h_center, enthalpy_min, rho, gama, alpha, ww, enthalpy, omg, MB, KSCALE, C
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:790:    call pe_at_h(max(log_h, enthalpy_min), pres, ep)
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:791:    pressure_dual = p_at_e_dual(dual_var(ep))
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:793:    maps%n = n0_at_e(ep)*MB*KSCALE*C**2
src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:794:    maps%h = exp(max(log_h, enthalpy_min))
src/neutral/axisymmetric/radial_neutral_mod.f90:185:      log_h = max(x(4*nb+i), enthalpy_min)
src/neutral/axisymmetric/radial_neutral_mod.f90:186:      call pe_at_h(log_h, pres, ep, number_response=dn_dH)
src/neutral/axisymmetric/radial_neutral_mod.f90:187:      pressure_dual = p_at_e_dual(dual_var(ep))
src/neutral/axisymmetric/radial_neutral_mod.f90:189:      n0 = n0_at_e(ep)*MB*KSCALE*C**2
src/neutral/axisymmetric/radial_neutral_mod.f90:21:  ! Surface enthalpy offset allowed on the surface node, relative to h_center - enthalpy_min.
src/neutral/axisymmetric/radial_neutral_mod.f90:232:    if (x(4*nb+1) <= enthalpy_min) return
src/neutral/axisymmetric/radial_neutral_mod.f90:233:    if (abs(x(4*nb+n_fluid)-enthalpy_min) > SURFACE_TOL*(x(4*nb+1)-enthalpy_min)) return
src/neutral/axisymmetric/radial_neutral_mod.f90:5:    n_PT, enthalpy_min, MB, KSCALE, C, KAPPA, G, PI
src/neutral/axisymmetric/radial_neutral_mod.f90:8:  use eos_mod, only: pe_at_h, p_at_e_dual, n0_at_e
src/neutral/neutral_constraint_mod.f90:69:    use eos_mod, only: e_at_h, p_at_e_dual
src/neutral/neutral_constraint_mod.f90:83:    central_pressure = p_at_e_dual(dual_var(e_at_h(h_center)))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:101:    call pe_at_h(enthalpy_min, p_surface, ep_surface)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:102:    call pe_at_h(h_center, p_center, ep_center)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:133:          if (log_h > enthalpy_min) then
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:134:            call pe_at_h(log_h, p(i,j), e(i,j), density_response=response)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:135:            p_dual = p_at_e_dual(dual_var(e(i,j)))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:391:  ! where the first integral reaches enthalpy_min, Gauss-Legendre nodes x(i,j) = s_* gx(i) for
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:396:    use para_mod, only: r_e, Omega_e, enthalpy_min
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:399:    use eos_mod, only: pe_at_h, p_at_e_dual
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:434:        log_h = max(enthalpy_min, uniform_background_enthalpy(rr, mu(j), q(:,1,i,j)))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:435:        if (i == ns+1) log_h = enthalpy_min
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:438:          call pe_at_h(log_h, p(i,j), e(i,j), density_response=density_response(i,j))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:440:          call pe_at_h(log_h, p(i,j), e(i,j))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:442:        p_dual = p_at_e_dual(dual_var(e(i,j)))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:461:      if (norm_u > 0._wp) fx = uniform_background_enthalpy(rr, mu(j), v)-enthalpy_min
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:555:      enthalpy_min, mass, G, C, KAPPA
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:556:    use eos_mod, only: pe_at_h, p_at_e_dual
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:58:      gama, rho, alpha, ww, h_center, r_ratio, enthalpy_min, mass, mass_0, T_kin, mass_p, eos_file, &
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:60:    use eos_mod, only: pe_at_h, p_at_e_dual
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:622:          if (log_h > enthalpy_min) then
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:623:            call pe_at_h(log_h, pres, ep, density_response=response)
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:624:            p_dual = p_at_e_dual(dual_var(ep))
src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:630:          call pe_at_h(enthalpy_min, pres, ep, density_response=response)
src/theory/spin_integration_mod.f90:13:  use eos_mod, only: n0_at_e
src/theory/spin_integration_mod.f90:656:          n0_val = n0_at_e(energy(s_, m_))
src/theory/spin_integration_mod.f90:675:    rho_0 = n0_at_e(energy(1,1)) * MB
src/theory/spin_integration_mod.f90:8:                      r_ratio, r_e, enthalpy_min, s_e, SMAX, &
src/theory/spin_updates_mod.f90:252:                         s_gp, has_scalar, B_coup, A_diff, solver_type, enthalpy_min, s_e, timing
src/theory/spin_updates_mod.f90:254:    use eos_mod, only : pe_at_h
src/theory/spin_updates_mod.f90:288:      if (.not. keep_enthalpy) enthalpy = barotropic_enthalpy(enthalpy_min,re2 * &
src/theory/spin_updates_mod.f90:28:                         sphi, gama, rho, ww, has_scalar, B_coup, h_center, enthalpy_min
src/theory/spin_updates_mod.f90:293:      if (.not. keep_enthalpy) enthalpy = barotropic_enthalpy(enthalpy_min, &
src/theory/spin_updates_mod.f90:320:    if (s_active_max < SDIV) enthalpy(s_active_max+1:SDIV,:) = enthalpy_min
