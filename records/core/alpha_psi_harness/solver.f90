module rotation_solver_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
  use analysis_mod, only: mass_radius
  use precision_mod, only: wp
  use JFNK_mod, only: pack_relaxation_fields, unpack_relaxation_fields, relaxation_vector_size
  use para_mod, only: active_theory, THEORY_GR, &
                      rho, gama, alpha, ww, omg, sphi, &
                      enthalpy, pressure, energy, velocity_sq, &
                      r_e, r_ratio, h_center, SDIV, MDIV, &
                      B_coup, mphi_r, F_j, &
                      sphi_c, sphi_m, Omega_c, Omega_e, &
                      Fmax_h, n_of_relaxation_steps, timing, solver_type, shooting, SHOOT_2D, FIX2, neutral_equilibrium_tol
  use spin_workspace_mod, only: dif, &
    target_rho, target_gama, target_ww, target_sphi, &
    metric_method, scalar_method, &
    dg_s_cache, dg_m_cache, dr_s_cache, dr_m_cache, &
    dww_s_cache, dww_m_cache, ds_s_cache, ds_m_cache, &
    d2g_ss_cache, d2g_mm_cache, e_rsm_cache, &
    sgp_term_2d_cache, sin_theta_2d_cache, sgp_2d_cache, &
    D2_metric_rho, D2_metric_omega, D2_metric_gama, &
    allocate_workspace, deallocate_workspace
  use spin_integration_mod, only: get_all_targets, update_alpha_potential, output_helper
  use bench_shim_mod, only: wall_now, bench_no_sphere_shortcut
  use spin_relaxation_mod, only: relaxation
  use spin_updates_mod, only: reset_uryu_peak_cache, &
    update_equatorial_radius, update_angular_velocity, update_eos_and_velocity
  implicit none

  real(wp) :: bench_tol = -1.0_wp
  real(wp) :: bench_field_tol = -1.0_wp
  integer  :: last_n_it = 0
  real(wp) :: last_wall_s = 0.0_wp
  real(wp) :: last_final_dif = 0.0_wp

contains

subroutine rotation_solver
  implicit none
  integer :: n_of_it
  real(wp) :: r_e_old, r_e_new, r_e_new_sq, tw_start
  real(wp) :: gama_pole_h, gama_center_h, gama_equator_h
  real(wp) :: rho_pole_h, rho_center_h, rho_equator_h, ww_equator_h
  real(wp) :: sphi_pole_h, sphi_center_h, sphi_equator_h
  real(wp) :: root_mphi_re, sqrt_B_coup
  logical :: zero_scalar_mode, neutral_active, use_sphere_shortcut
  real(wp) :: convergence_tol, field_dif

  tw_start = wall_now()
  call reset_uryu_peak_cache()
  zero_scalar_mode = merge(.true., .false., active_theory == THEORY_GR)
  sqrt_B_coup = sqrt(B_coup)
  dif = 1._wp
  field_dif = 1._wp
  n_of_it = 0
  neutral_active = shooting == SHOOT_2D .and. trim(FIX2) == 'neutral'
  convergence_tol = 1.e-7_wp
  if (neutral_active) convergence_tol = neutral_equilibrium_tol
  if (bench_tol > 0.0_wp) convergence_tol = bench_tol
  r_e_new = r_e
  r_e_new_sq = r_e_new**2

  if ( maxval(sphi*sqrt_B_coup) < 1.e-3_wp ) sphi = sphi * 10._wp
  if (zero_scalar_mode) sphi = 0._wp
  if ( any(ieee_is_nan(sphi)) ) stop "NaN found in sphi"

  call allocate_workspace
  if (trim(solver_type) == "uryu") call reset_uryu_peak_cache()

  iteration: block
    real(wp), allocatable :: rho_prev_iter(:,:), gama_prev_iter(:,:)
    real(wp), allocatable :: ww_prev_iter(:,:), sphi_prev_iter(:,:), alpha_prev_iter(:,:)
    real(wp) :: drho_norm, dgama_norm, dww_norm, dsphi_norm, dalpha_norm

    allocate(rho_prev_iter(SDIV,MDIV), source=rho)
    allocate(gama_prev_iter(SDIV,MDIV), source=gama)
    allocate(ww_prev_iter(SDIV,MDIV), source=ww)
    allocate(sphi_prev_iter(SDIV,MDIV), source=sphi)
    allocate(alpha_prev_iter(SDIV,MDIV), source=alpha)

    do while( dif > convergence_tol .or. (bench_field_tol > 0.0_wp .and. field_dif > bench_field_tol) .or. n_of_it < 2 )
      if (zero_scalar_mode) sphi = 0._wp
      sphi_m = maxval( sphi(:,1) * sqrt_B_coup )
      call rescale_metric(r_e_new_sq)

      r_e_old = r_e_new
      call update_equatorial_radius( r_e_old, &
        r_e_new, dif, &
        sphi_pole_h, gama_pole_h, rho_pole_h, &
        gama_equator_h, rho_equator_h, ww_equator_h, sphi_equator_h, &
        sphi_center_h, gama_center_h, rho_center_h )
      r_e_new_sq = r_e_new**2

      call update_angular_velocity(r_e_new, gama_pole_h, rho_pole_h, gama_equator_h, rho_equator_h, &
        sphi_pole_h, sphi_equator_h, ww_equator_h)

      call update_eos_and_velocity(r_e_new, gama_pole_h, rho_pole_h, sphi_pole_h, &
                                   sgp_term_2d_cache, sin_theta_2d_cache, sgp_2d_cache)
      root_mphi_re = sqrt(mphi_r * r_e_new_sq)

      call get_all_targets(r_e_new, root_mphi_re, &
        target_rho, target_gama, target_ww, target_sphi)

      call relaxation(target_rho, target_gama, target_ww, target_sphi, root_mphi_re, n_of_it, dif)

      use_sphere_shortcut = (.not. bench_no_sphere_shortcut) .and. (abs(r_ratio - 1._wp) < epsilon(r_ratio))
      if (use_sphere_shortcut) then
        call impose_rigid_rotation()
      else
        call update_alpha_potential(r_e_new)
      endif

      omg = omg / r_e_new; ww = ww / r_e_new

      drho_norm   = field_update_norm(rho,   rho_prev_iter)
      dgama_norm  = field_update_norm(gama,  gama_prev_iter)
      dww_norm    = field_update_norm(ww,    ww_prev_iter)
      dsphi_norm  = field_update_norm(sphi,  sphi_prev_iter)
      dalpha_norm = field_update_norm(alpha, alpha_prev_iter)
      field_dif   = max(drho_norm, dgama_norm, dww_norm, dsphi_norm, dalpha_norm)
      if (neutral_active) then
        dif = max(dif, drho_norm/max(field_update_norm(rho,0._wp*rho),tiny(1._wp)), &
          dgama_norm/max(field_update_norm(gama,0._wp*gama),tiny(1._wp)), &
          dww_norm/max(field_update_norm(ww,0._wp*ww),tiny(1._wp)))
      end if

      rho_prev_iter   = rho
      gama_prev_iter  = gama
      ww_prev_iter    = ww
      sphi_prev_iter  = sphi
      alpha_prev_iter = alpha

      n_of_it = n_of_it + 1
      if (n_of_it > 2000) then
        write(*,'(A,I0,2ES14.5)') 'WARNING: hit 2000 iter, dif/field_dif = ', n_of_it, dif, field_dif
        exit
      end if
    enddo

    deallocate(rho_prev_iter, gama_prev_iter, ww_prev_iter, sphi_prev_iter, alpha_prev_iter)
  end block iteration

  last_n_it = n_of_it
  last_final_dif = max(dif, field_dif)
  n_of_relaxation_steps = n_of_relaxation_steps + n_of_it

  Omega_c = Omega_c / r_e_new
  Omega_e = Omega_e / r_e_new
  r_e     = r_e_new
  Fmax_h  = maxval(F_j(:,1))
  if (zero_scalar_mode) then
    sphi = 0._wp; sphi_c = 0._wp; sphi_m = 0._wp
  else
    sphi_c = sphi(1,1) * sqrt_B_coup
    sphi_m = maxval( sphi(:,1) * sqrt_B_coup )
  end if
  last_wall_s = wall_now() - tw_start

  call mass_radius()
  call output_helper(D2_metric_rho, D2_metric_omega, D2_metric_gama)
  call deallocate_workspace

contains

  pure real(wp) function field_update_norm(a, b) result(val)
    real(wp), intent(in) :: a(:,:), b(:,:)
    val = sqrt(sum((a - b)**2) / real(size(a), wp))
  end function field_update_norm

end subroutine rotation_solver

subroutine rescale_metric(factor)
  implicit none
  real(wp), intent(in) :: factor
  real(wp) :: inv_factor, sqrt_factor
  inv_factor = 1._wp / factor
  sqrt_factor = sqrt(factor)

  rho   = rho   * inv_factor
  gama  = gama  * inv_factor
  alpha = alpha * inv_factor
  ww    = ww    * sqrt_factor
  omg   = omg   * sqrt_factor
  sphi  = sphi  / sqrt_factor
end subroutine rescale_metric

subroutine impose_rigid_rotation()
  rho  = spread(rho(:,1),  dim=2, ncopies=MDIV)
  sphi = spread(sphi(:,1), dim=2, ncopies=MDIV)
  gama = spread(gama(:,1), dim=2, ncopies=MDIV)
  ww   = spread(ww(:,1),   dim=2, ncopies=MDIV)
  omg  = spread(omg(:,1),  dim=2, ncopies=MDIV)
  alpha= spread( (gama(:,1) - rho(:,1)) * 0.5_wp, dim=2, ncopies=MDIV )
end subroutine impose_rigid_rotation

end module rotation_solver_mod
