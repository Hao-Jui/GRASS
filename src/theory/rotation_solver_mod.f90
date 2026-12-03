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
  use spin_relaxation_mod, only: relaxation
  use green_evaluation_mod, only: green_state_reset
  use spin_updates_mod, only: reset_uryu_peak_cache, &
    update_equatorial_radius, update_angular_velocity, update_eos_and_velocity
  implicit none
contains

  pure logical function neutral_route_active()
    use para_mod, only: FIX1

    neutral_route_active = .false.
    if (shooting /= SHOOT_2D) return
    if (FIX1 == 'neutral') then
      neutral_route_active = FIX2 == 'J_goal'
    else
      neutral_route_active = FIX2 == 'neutral'
    end if
  end function neutral_route_active

subroutine rotation_solver
  implicit none
  integer :: n_of_it
  real(wp) :: r_e_old, r_e_new, r_e_new_sq
  real(wp) :: gama_pole_h, gama_center_h, gama_equator_h
  real(wp) :: rho_pole_h, rho_center_h, rho_equator_h, ww_equator_h
  real(wp) :: sphi_pole_h, sphi_center_h, sphi_equator_h
  real(wp) :: root_mphi_re, sqrt_B_coup
  logical :: zero_scalar_mode, neutral_active, omega_missing
  real(wp) :: convergence_tol

  ! ---------------------------------------------------------------
  ! Setup phase
  ! ---------------------------------------------------------------
  call reset_uryu_peak_cache()
  zero_scalar_mode = merge(.true., .false., active_theory == THEORY_GR)
  sqrt_B_coup = sqrt(B_coup)
  dif = 1._wp
  n_of_it = 0
  neutral_active = neutral_route_active()
  convergence_tol=1.e-9_wp
  if (neutral_active) convergence_tol=neutral_equilibrium_tol
  r_e_new = r_e
  r_e_new_sq = r_e_new**2

  if ( maxval(sphi*sqrt_B_coup) < 1.e-3_wp ) sphi = sphi * 10._wp
  if (zero_scalar_mode) sphi = 0._wp
  if ( any(ieee_is_nan(sphi)) ) stop "NaN found in sphi"

  call allocate_workspace
  if (trim(solver_type) == "uryu") call reset_uryu_peak_cache()
  ! A solve starts without a Green representation: its first radius update reads the nodes.
  call green_state_reset()
  !write(*,*) h_center, r_ratio
  ! ---------------------------------------------------------------
  ! Main iteration loop
  ! ---------------------------------------------------------------
  iteration: block
    real(wp), allocatable :: rho_prev_iter(:,:), gama_prev_iter(:,:)
    real(wp), allocatable :: ww_prev_iter(:,:), sphi_prev_iter(:,:)
    real(wp) :: drho_prev, dgama_prev, dww_prev, dsphi_prev, dre_prev

    allocate(rho_prev_iter(SDIV,MDIV), source=rho)
    allocate(gama_prev_iter(SDIV,MDIV), source=gama)
    allocate(ww_prev_iter(SDIV,MDIV), source=ww)
    allocate(sphi_prev_iter(SDIV,MDIV), source=sphi)
    drho_prev = -1._wp; dgama_prev = -1._wp; dww_prev = -1._wp
    dsphi_prev = -1._wp; dre_prev = -1._wp

    omega_missing = .false.
    ! dif is the maximum relative change in r_e, rho, gama, ww and, when active, sphi.
    ! A rotating iterate also needs a real Omega to end the iteration.
    do while( dif > convergence_tol .or. n_of_it < 2 .or. omega_missing )
      if (zero_scalar_mode) sphi = 0._wp
      sphi_m = maxval( sphi(:,1) * sqrt_B_coup )
      call rescale_metric(r_e_new_sq)

      ! --- Update equatorial radius ---
      r_e_old = r_e_new
      call update_equatorial_radius( r_e_old, &
        r_e_new, dif, &
        sphi_pole_h, gama_pole_h, rho_pole_h, &
        gama_equator_h, rho_equator_h, ww_equator_h, sphi_equator_h, &
        sphi_center_h, gama_center_h, rho_center_h )
      r_e_new_sq = r_e_new**2

      ! --- Solve for metric and scalar field targets ---
      call update_angular_velocity(r_e_new, gama_pole_h, rho_pole_h, gama_equator_h, rho_equator_h, &
        sphi_pole_h, sphi_equator_h, ww_equator_h)
      omega_missing = abs(r_ratio - 1._wp) >= epsilon(r_ratio) .and. Omega_e == 0._wp

      ! Also rescale back metric potentials here (except for omega / ww)
      call update_eos_and_velocity(r_e_new, gama_pole_h, rho_pole_h, sphi_pole_h, &
                                   sgp_term_2d_cache, sin_theta_2d_cache, sgp_2d_cache)
      root_mphi_re = sqrt(mphi_r * r_e_new_sq)

      call get_all_targets(r_e_new, root_mphi_re, &
        target_rho, target_gama, target_ww, target_sphi)

      ! --- Relaxation iteration ---
      call relaxation(target_rho, target_gama, target_ww, target_sphi, root_mphi_re, n_of_it, dif)

      ! --- Update metric potential (alpha) ---
      if (abs(r_ratio - 1._wp) < epsilon(r_ratio)) then
        call impose_rigid_rotation()
      else
        call update_alpha_potential(r_e_new)
      endif
      if (timing .and. n_of_it==5-1) stop "profiling window complete"
      ! Rescale back omega / ww
      omg= omg / r_e_new; ww = ww / r_e_new
      
      ! --- Diagnostics and contraction ratios ---
      diagnostics: block
        real(wp) :: drho_norm, dgama_norm, dww_norm, dsphi_norm, dre_norm
        real(wp) :: q_rho, q_gama, q_ww, q_sphi, q_re

        drho_norm  = field_update_norm(rho,  rho_prev_iter)
        dgama_norm = field_update_norm(gama, gama_prev_iter)
        dww_norm   = field_update_norm(ww,   ww_prev_iter)
        dsphi_norm = field_update_norm(sphi, sphi_prev_iter)
        dre_norm   = abs(r_e_new - r_e_old)
        ! Convergence requires the radius and all active fields to settle.
        ! The relaxation controller above uses the radius change alone.
        dif=max(dif,drho_norm/max(field_update_norm(rho,0._wp*rho),tiny(1._wp)), &
          dgama_norm/max(field_update_norm(gama,0._wp*gama),tiny(1._wp)), &
          dww_norm/max(field_update_norm(ww,0._wp*ww),tiny(1._wp)))
        if (.not. zero_scalar_mode) &
          dif=max(dif,dsphi_norm/max(field_update_norm(sphi,0._wp*sphi),tiny(1._wp)))

        q_rho  = contraction_ratio(drho_norm,  drho_prev)
        q_gama = contraction_ratio(dgama_norm, dgama_prev)
        q_ww   = contraction_ratio(dww_norm,   dww_prev)
        q_sphi = contraction_ratio(dsphi_norm, dsphi_prev)
        q_re   = contraction_ratio(dre_norm,   dre_prev)

        if ( n_of_it > 50 .and. mod(n_of_it,50)==0 ) then
          write(*,'(A,i4,A,es10.3,A,2es12.4,A,1X,A,1X,A,A,5es12.4)') &
            'it= ', n_of_it, ', dif:', dif, &
            ' sphi:', sphi_center_h*r_e_old*sqrt_B_coup, sphi_m, &
            ' ', trim(metric_method), trim(scalar_method), &
            '  |', q_rho, q_gama, q_re, q_ww, q_sphi
        endif

        drho_prev  = drho_norm
        dgama_prev = dgama_norm
        dww_prev   = dww_norm
        dsphi_prev = dsphi_norm
        dre_prev   = dre_norm
      end block diagnostics

      ! --- Update previous-iteration state ---
      rho_prev_iter  = rho
      gama_prev_iter = gama
      ww_prev_iter   = ww
      sphi_prev_iter = sphi

      n_of_it = n_of_it + 1
      if (n_of_it>2000) then
        if (omega_missing) then
          write(*,"('Solving for axis ratio: ', es22.14)") r_ratio
          write(*,"(10A15)") "gama_pole", "rho_pole", "gama_equator", "rho_equator", "sphi_pole", "sphi_equator"
          write(*,"(10es15.3)") gama_pole_h, rho_pole_h, gama_equator_h, rho_equator_h, sphi_pole_h, sphi_equator_h
          error stop "Omega can't be found"
        end if
        if (neutral_active) error stop 'neutral: equilibrium iteration limit reached'
        error stop "Probably won't converge"
      end if
    enddo

    deallocate(rho_prev_iter, gama_prev_iter, ww_prev_iter, sphi_prev_iter)
  end block iteration
  !write(*,*) n_of_it
  n_of_relaxation_steps = n_of_relaxation_steps + n_of_it

  ! ---------------------------------------------------------------
  ! Finalization and output
  ! ---------------------------------------------------------------
  Omega_c  = Omega_c / r_e_new
  Omega_e  = Omega_e / r_e_new
  r_e      = r_e_new
  Fmax_h   = maxval(F_j(:,1))
  if (zero_scalar_mode) then
    sphi = 0._wp
    sphi_c = 0._wp
    sphi_m = 0._wp
  else
    sphi_c = sphi(1,1) * sqrt_B_coup
    sphi_m = maxval( sphi(:,1) * sqrt_B_coup )
  end if
  call mass_radius()

  call output_helper(D2_metric_rho, D2_metric_omega, D2_metric_gama)
  
  call deallocate_workspace

contains

  pure real(wp) function field_update_norm(a, b) result(val)
    real(wp), intent(in) :: a(:,:), b(:,:)
    val = sqrt(sum((a - b)**2) / real(size(a), wp))
  end function field_update_norm

  pure real(wp) function contraction_ratio(curr, prev) result(val)
    real(wp), intent(in) :: curr, prev
    if (prev > 0._wp) then
      val = curr / prev
    else
      val = -1._wp
    end if
  end function contraction_ratio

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

! R = T(x) - x on the metric block, T one unrelaxed iteration of rotation_solver with
! r_e, enthalpy and angular velocity frozen. x = [rho, gama, alpha, ww, enthalpy, omg | r_e]
! in the variables rotation_solver returns; fx = [rho, gama, alpha, ww]. Refusals give
! fx = NaN. The para_mod fields and the workspace allocation are left as found. Under the cell rule the
! matter integrates the given enthalpy and the Green representation of the last solve is kept.
subroutine evaluate_axisymmetric_equilibrium_residual(x, fx)
  real(wp), intent(in) :: x(:)
  real(wp), intent(out) :: fx(:)
  real(wp), allocatable :: state(:,:,:), saved(:,:,:)
  real(wp), allocatable :: map_rho(:,:), map_gama(:,:), map_ww(:,:), map_sphi(:,:)
  real(wp) :: r_frozen
  logical :: own_workspace, spherical
  integer :: n_state

  n_state = relaxation_vector_size(6)
  if (size(x) /= n_state + 1 .or. size(fx) /= relaxation_vector_size(4)) &
    error stop "evaluate_axisymmetric_equilibrium_residual: size mismatch"
  fx = ieee_value(1._wp, ieee_quiet_nan)
  if (active_theory /= THEORY_GR .or. .not. all(ieee_is_finite(x))) return
  r_frozen = x(n_state + 1)
  if (r_frozen <= 0._wp) return
  allocate(state(SDIV,MDIV,6))
  call unpack_relaxation_fields(x(1:n_state), state)
  ! The spherical map zeroes the velocity and dragging sources: a rotation input would be lost.
  spherical = abs(r_ratio - 1._wp) < epsilon(r_ratio)
  if (spherical .and. any(state(:,:,6) /= 0._wp)) return

  allocate(saved(SDIV,MDIV,10))
  saved(:,:,1) = rho; saved(:,:,2) = gama; saved(:,:,3) = alpha; saved(:,:,4) = ww
  saved(:,:,5) = omg; saved(:,:,6) = enthalpy; saved(:,:,7) = pressure
  saved(:,:,8) = energy; saved(:,:,9) = velocity_sq; saved(:,:,10) = sphi
  rho = state(:,:,1); gama = state(:,:,2); alpha = state(:,:,3); ww = state(:,:,4)
  enthalpy = state(:,:,5); omg = state(:,:,6); sphi = 0._wp
  own_workspace = .not. allocated(target_rho)
  if (own_workspace) call allocate_workspace
  allocate(map_rho(SDIV,MDIV), map_gama(SDIV,MDIV), map_ww(SDIV,MDIV), map_sphi(SDIV,MDIV))

  call rescale_metric(r_frozen**2)
  call update_eos_and_velocity(r_frozen, 0._wp, 0._wp, 0._wp, &
                               sgp_term_2d_cache, sin_theta_2d_cache, sgp_2d_cache, frozen_enthalpy=.true.)
  call get_all_targets(r_frozen, sqrt(mphi_r * r_frozen**2), map_rho, map_gama, map_ww, map_sphi, &
                       frozen_enthalpy=.true.)
  rho = map_rho; gama = map_gama; ww = map_ww
  if (spherical) then
    call impose_rigid_rotation()
  else
    call update_alpha_potential(r_frozen)
  endif
  ww = ww / r_frozen

  state(:,:,1) = rho - state(:,:,1)
  state(:,:,2) = gama - state(:,:,2)
  state(:,:,3) = alpha - state(:,:,3)
  state(:,:,4) = ww - state(:,:,4)
  call pack_relaxation_fields(state(:,:,1:4), fx)

  rho = saved(:,:,1); gama = saved(:,:,2); alpha = saved(:,:,3); ww = saved(:,:,4)
  omg = saved(:,:,5); enthalpy = saved(:,:,6); pressure = saved(:,:,7)
  energy = saved(:,:,8); velocity_sq = saved(:,:,9); sphi = saved(:,:,10)
  if (own_workspace) call deallocate_workspace
end subroutine evaluate_axisymmetric_equilibrium_residual

end module rotation_solver_mod
