module spin_updates_mod
  use precision_mod, only: wp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  implicit none
  private
  public :: update_equatorial_radius, update_angular_velocity, update_eos_and_velocity, reset_uryu_peak_cache
  public :: barotropic_enthalpy

  ! Persistent state for narrow peak search in uryu_rotation
  real(wp), allocatable, save :: omg_mu_0_saved(:)
  integer, save :: s_peak_prev = 0

contains

  pure elemental real(wp) function barotropic_enthalpy(h_reference,metric_difference,velocity_sq) result(h)
    real(wp), intent(in) :: h_reference,metric_difference,velocity_sq
    h=h_reference+0.5_wp*(metric_difference-log(max(1.e-30_wp,1._wp-velocity_sq)))
  end function barotropic_enthalpy

  subroutine reset_uryu_peak_cache()
    s_peak_prev = 0
  end subroutine reset_uryu_peak_cache

  subroutine update_equatorial_radius(r_e_old, r_e_new, dif, sphi_pole_h, gama_pole_h, rho_pole_h, &
                                      gama_equator_h, rho_equator_h, ww_equator_h, sphi_equator_h, &
                                      sphi_center_h, gama_center_h, rho_center_h)
    use para_mod, only : wp, SDIV, MDIV, s_gp, s_e, s_pwr, r_ratio, &
                         sphi, gama, rho, ww, has_scalar, B_coup, h_center, enthalpy_min, &
                         green_rule, GREEN_CELL
    use toolkit_mod, only : interp, n_order
    use green_evaluation_mod, only : green_state_ready, green_evaluate
    real(wp), intent(in)    :: r_e_old
    real(wp), intent(out)   :: r_e_new, dif
    real(wp), intent(out)   :: sphi_pole_h, gama_pole_h, rho_pole_h
    real(wp), intent(out)   :: gama_equator_h, rho_equator_h, ww_equator_h, sphi_equator_h
    real(wp), intent(out)   :: sphi_center_h, gama_center_h, rho_center_h
    real(wp) :: r_e_new_sq, grgr
    real(wp), allocatable :: axis_s(:), axis_mu(:), axis_fields(:,:), axis_scalar(:,:)
    real(wp) :: axis_gama(SDIV), axis_rho(SDIV), axis_sphi(SDIV), nodal_gama, nodal_rho, nodal_sphi
    integer :: status, near, lo, hi
    real(wp), save :: s_p_cached = -1.0_wp
    real(wp), save :: r_ratio_prev = -1.0_wp

    if (r_ratio /= r_ratio_prev) then
      r_ratio_prev = r_ratio
      s_p_cached = r_ratio**(1.0_wp/real(s_pwr, wp)) / (1.0_wp + r_ratio**(1.0_wp/real(s_pwr, wp)))
    end if

    call interp(s_gp, sphi(:,MDIV), SDIV, s_p_cached, sphi_pole_h   )
    call interp(s_gp, gama(:,MDIV), SDIV, s_p_cached, gama_pole_h   )
    call interp(s_gp, rho(:,MDIV),  SDIV, s_p_cached, rho_pole_h    )
    ! Cell rule: the polar surface lies off the nodes. The interpolation defect of the previous targets there, their
    ! Green representation at s_p less its nodal interpolant, corrects the interpolated fields; the relaxation
    ! increment stays interpolated. The first radius update of a solve has no representation and reads the nodes.
    if (green_rule == GREEN_CELL) then
      if (green_state_ready()) then
        ! interp reads 2 n_order+1 nodes within 2 n_order+1 of the nearest one; the fields stand in elsewhere.
        near = minloc(abs(s_gp - s_p_cached), 1)
        lo = max(1, near-2*n_order-1)
        hi = min(SDIV, near+2*n_order+1)
        allocate(axis_s(hi-lo+2), axis_mu(hi-lo+2), axis_fields(hi-lo+2,4), axis_scalar(hi-lo+2,2))
        axis_s(:hi-lo+1) = s_gp(lo:hi)
        axis_s(hi-lo+2) = s_p_cached
        axis_mu = 1.0_wp
        call green_evaluate(axis_s, axis_mu, axis_fields, status, scalar=axis_scalar)
        if (status == 0) then
          axis_gama = gama(:,MDIV) * r_e_old**2
          axis_rho  = rho(:,MDIV)  * r_e_old**2
          axis_gama(lo:hi) = axis_fields(:hi-lo+1,2)
          axis_rho(lo:hi)  = axis_fields(:hi-lo+1,1)
          call interp(s_gp, axis_gama, SDIV, s_p_cached, nodal_gama)
          call interp(s_gp, axis_rho,  SDIV, s_p_cached, nodal_rho)
          gama_pole_h = gama_pole_h + (axis_fields(hi-lo+2,2) - nodal_gama) / r_e_old**2
          rho_pole_h  = rho_pole_h  + (axis_fields(hi-lo+2,1) - nodal_rho)  / r_e_old**2
          ! The scalar the same way; it is scaled by r_e (rescale_metric).
          if (has_scalar) then
            axis_sphi = sphi(:,MDIV) * r_e_old
            axis_sphi(lo:hi) = axis_scalar(:hi-lo+1,1)
            call interp(s_gp, axis_sphi, SDIV, s_p_cached, nodal_sphi)
            sphi_pole_h = sphi_pole_h + (axis_scalar(hi-lo+2,1) - nodal_sphi) / r_e_old
          end if
        end if
      end if
    end if
    call interp(s_gp, gama(:,1),    SDIV, s_e,        gama_equator_h)
    call interp(s_gp, rho(:,1),     SDIV, s_e,        rho_equator_h )
    call interp(s_gp, ww(:,1),      SDIV, s_e,        ww_equator_h  )
    call interp(s_gp, sphi(:,1),    SDIV, s_e,        sphi_equator_h)
    sphi_center_h = sphi(1,1)
    gama_center_h = gama(1,1)
    rho_center_h  = rho(1,1)

    grgr = gama_pole_h + rho_pole_h - gama_center_h - rho_center_h
    if (has_scalar) then
      grgr = grgr + B_coup / 2.0_wp * ( sphi_center_h**2 - sphi_pole_h**2 )
    end if

    r_e_new_sq = ( 2.0_wp * ( h_center - enthalpy_min ) ) / grgr
    r_e_new = sqrt( r_e_new_sq )
    dif = abs(r_e_old - r_e_new) / r_e_new

    if (r_e_new / r_e_old > 2 .or. ieee_is_nan(r_e_new) ) then
      write(*,"(a,es22.14)") " r_e_old        :", r_e_old
      write(*,"(a,es22.14)") " r_e_new        :", r_e_new
      write(*,"(a,es22.14)") " grgr           :", grgr
      write(*,"(a,es22.14)") " r_e_new_sq     :", r_e_new_sq
      write(*,"(a,es22.14)") " gama_pole_h    :", gama_pole_h
      write(*,"(a,es22.14)") " rho_pole_h     :", rho_pole_h
      write(*,"(a,es22.14)") " gama_center_h  :", gama_center_h
      write(*,"(a,es22.14)") " rho_center_h   :", rho_center_h
      write(*,"(a,es22.14)") " gama_equator_h :", gama_equator_h
      write(*,"(a,es22.14)") " rho_equator_h  :", rho_equator_h
      write(*,"(a,es22.14)") " sphi_pole_h    :", sphi_pole_h
      write(*,"(a,es22.14)") " sphi_center_h  :", sphi_center_h
      write(*,"(a,es22.14)") " h_center       :", h_center
      write(*,"(a,es22.14)") " enthalpy_min   :", enthalpy_min
      write(*,"(a,es22.14)") " s_e            :", s_e
      write(*,"(a,es22.14)") " s_p_cached     :", s_p_cached
      write(*,"(a,es22.14)") " r_ratio        :", r_ratio
      if (has_scalar) write(*,"(a,es22.14)") " B_coup         :", B_coup
      error stop 'r_e cannot be found.'
    endif
  end subroutine update_equatorial_radius

  subroutine update_angular_velocity(r_e_new, gama_pole_h, rho_pole_h, gama_equator_h, rho_equator_h, &
                                    sphi_pole_h, sphi_equator_h, ww_equator_h)
    use para_mod, only : wp, SDIV, MDIV, s_gp, mu, rho, ww, omg, r_ratio, &
                         Omega_c, Omega_e, Omg, F_j, has_scalar, B_coup, A_diff, solver_type, &
                         lambda1, lambda2, Fmax_h, F_equator_h, timing
    use rotation_law_mod, only: diff_rotation_const_j, rotation_law_const_j, &
                                diff_rotation_uryu, rotation_law_uryu, &
                                cache_uryu_ab, ctx_exp2re2rho, law_omega_c, law_specific_momentum
    use brent_mod, only : find_omega_e, zbrent_rot
    use toolkit_mod, only : cell_cubic_maximum
    real(wp), intent(in) :: r_e_new, gama_pole_h, rho_pole_h, gama_equator_h, rho_equator_h
    real(wp), intent(in) :: sphi_pole_h, sphi_equator_h, ww_equator_h
    real(wp) :: metric_diff, term_in_Omega_h
    real(wp), parameter :: GUESS_FACTOR = 0.8_wp
    real(wp), parameter :: TOLERANCE_ROOT = 1.e-5_wp
    real(wp), parameter :: TOLERANCE_FMAX = 1.e-7_wp
    real(wp), parameter :: FMAX_INITIAL = 1.0e-2_wp
    real(wp), parameter :: FMAX_STEP = 1.e-2_wp
    real(wp), parameter :: SPEED_LINEAR = 0.1_wp
    integer :: s, m

    if (abs(r_ratio - 1.0_wp) < epsilon(r_ratio)) then
      Omega_c = 0.0_wp; Omega_e = 0.0_wp; Omg = 0.0_wp
      return
    end if

    associate(re2_val => r_e_new**2)
      metric_diff = gama_pole_h + rho_pole_h - gama_equator_h - rho_equator_h &
                  + B_coup / 2.0_wp * ( sphi_equator_h**2 - sphi_pole_h**2 )
      term_in_Omega_h = 1.0_wp - exp( re2_val * metric_diff )
      if (term_in_Omega_h >= 0.0_wp) then
        Omega_e = ww_equator_h + exp(re2_val * rho_equator_h) * sqrt(term_in_Omega_h)
      else if (term_in_Omega_h < 0.0_wp) then
        call skip_iterate_without_omega()
        return
      else
        write(*,"('Solving for axis ratio: ', f12.5)") r_ratio
        write(*,"(10A15)") "gama_pole", "rho_pole", "gama_equator", "rho_equator", "sphi_pole", "sphi_equator"
        write(*,"(10es15.3)") gama_pole_h, rho_pole_h, gama_equator_h, rho_equator_h, sphi_pole_h, sphi_equator_h
        error stop "Omega can't be found; Line 99 of spin helper"
      endif

      select case(trim(solver_type))
      case("uniform")
        Omega_c = Omega_e; Omg = Omega_e
      case("const_j")
        call const_j_rotation(re2_val)
      case("uryu")
        call uryu_rotation(re2_val)
      case default
        error stop "Unknown solver type"
      end select
    end associate
  contains
    ! As in RNS equil.c, an iterate without a real Omega is not fatal; rotation_solver checks the converged one.
    subroutine skip_iterate_without_omega()
      Omega_c = 0.0_wp; Omega_e = 0.0_wp; Omg = 0.0_wp; F_j = 0.0_wp
    end subroutine skip_iterate_without_omega
    subroutine const_j_rotation(re2_val)
      real(wp), intent(in) :: re2_val
      real(wp) :: guess, term_omega_diff
      logical :: found

      guess = Omega_e * GUESS_FACTOR
      call find_omega_e(guess, r_e_new, rho_equator_h, gama_equator_h, &
                      ww_equator_h, rho_pole_h, gama_pole_h, TOLERANCE_ROOT, Omega_e, diff_rotation_const_j, found)
      if (.not. found) then
        call skip_iterate_without_omega()
        return
      end if

      term_omega_diff = abs(Omega_e - ww_equator_h)
      term_in_Omega_h = term_omega_diff * exp(-2.0_wp * re2_val * rho_equator_h)
      Omega_c = Omega_e + term_in_Omega_h / (1.0_wp - term_in_Omega_h * term_omega_diff) / A_diff**2
      law_omega_c = Omega_c

      Omg(1,:) = Omega_c
      Omg(1:2*SDIV/3,MDIV) = Omega_c
      do s = 2, 2*SDIV/3
        do m = 1, MDIV-1
          associate(sg => s_gp(s), mum_loc => mu(m), &
                    rsm_loc => rho(s,m), wwsm_loc => ww(s,m), o => omg(s,m))
            ctx_exp2re2rho = exp(2.0_wp * re2_val * rsm_loc)
            call zbrent_rot(Omg(s-1,m) * GUESS_FACTOR, r_e_new, rsm_loc, wwsm_loc, sg, mum_loc, TOLERANCE_ROOT, o, rotation_law_const_j)
            F_j(s,m) = law_specific_momentum(o, wwsm_loc, ctx_exp2re2rho, sg, mum_loc)
          end associate
        end do
      end do
    end subroutine const_j_rotation
    subroutine uryu_rotation(re2_val)
      real(wp), intent(in) :: re2_val
      real(wp) :: diff_Fmax, guess, Fa, omg_max_h, exp_term_eq, mum, e2rr
      real(wp) :: rotation_scale, root_tolerance
      integer :: s_lo, s_hi, s_peak
      integer, parameter :: DELTA_PEAK = 3
      logical :: found

      if (.not. allocated(omg_mu_0_saved)) allocate(omg_mu_0_saved(SDIV), source=0.0_wp)
      exp_term_eq = exp(2.0_wp * re2_val * rho_equator_h)

      diff_Fmax = 1.0_wp
      ! Omega and F are linear in the equatorial speed as it tends to zero, so their start, step and tolerance follow it.
      rotation_scale = min(1.0_wp, sqrt(term_in_Omega_h) / SPEED_LINEAR)
      root_tolerance = TOLERANCE_ROOT * rotation_scale
      Fmax_h = FMAX_INITIAL * rotation_scale
      do while(abs(diff_Fmax) > TOLERANCE_FMAX)
        guess = Omega_e
        call find_omega_e(guess, r_e_new, rho_equator_h, gama_equator_h, ww_equator_h, &
                        rho_pole_h, gama_pole_h, root_tolerance, Fa, diff_rotation_uryu, found)
        if (.not. found) then
          call skip_iterate_without_omega()
          return
        end if
        Omega_e = Fa
        F_equator_h = (Omega_e - ww_equator_h) / ( exp_term_eq - (Omega_e - ww_equator_h)**2 )
        if ( F_equator_h < 0.0_wp ) stop "negative F_equator_h; L120 in uryu"

        Omega_c = Omega_e / lambda2
        law_omega_c = Omega_c
        call cache_uryu_ab()
        mum = 0.0_wp
        if (s_peak_prev == 0) then
          omg_mu_0_saved(1) = Omega_c
          omg_max_h = Omega_c
          s_peak = 1
          do s = 2, (SDIV-1)/2
            associate(o => omg_mu_0_saved(s), o_prev => omg_mu_0_saved(s-1), sg => s_gp(s), &
                      rsm_loc => rho(s,1), wwsm_loc => ww(s,1))
              guess = o_prev
              ctx_exp2re2rho = exp(2.0_wp * re2_val * rsm_loc)
              call zbrent_rot(guess, r_e_new, rsm_loc, wwsm_loc, sg, mum, root_tolerance, o, rotation_law_uryu)
              if (o > omg_max_h) then
                omg_max_h = o
                s_peak = s
              else if (s >= s_peak + 2) then
                exit
              end if
            end associate
          end do
          s_lo = 1
          s_hi = min(s, (SDIV-1)/2)
          s_peak_prev = s_peak
        else
          s_lo = max(2, s_peak_prev - DELTA_PEAK)
          s_hi = min((SDIV-1)/2, s_peak_prev + DELTA_PEAK)
          omg_max_h = Omega_c
          s_peak = 1
          do s = s_lo, s_hi
            associate(o => omg_mu_0_saved(s), sg => s_gp(s), &
                      rsm_loc => rho(s,1), wwsm_loc => ww(s,1))
              guess = o
              ctx_exp2re2rho = exp(2.0_wp * re2_val * rsm_loc)
              call zbrent_rot(guess, r_e_new, rsm_loc, wwsm_loc, sg, mum, root_tolerance, o, rotation_law_uryu)
              if (o > omg_max_h) then
                omg_max_h = o
                s_peak = s
              end if
            end associate
          end do
          s_peak_prev = s_peak
        end if
        ! The lambda1 condition at the maximum between the nodes solved in this pass.
        if (s_peak >= s_lo) omg_max_h = cell_cubic_maximum(s_gp(s_lo:s_hi), omg_mu_0_saved(s_lo:s_hi), s_peak-s_lo+1)
        diff_Fmax = ( lambda1 - omg_max_h / Omega_c )
        Fmax_h = Fmax_h - diff_Fmax * FMAX_STEP * rotation_scale
      end do

      Omg(1,:) = Omega_c
      Omg(1:3*SDIV/4,MDIV) = Omega_c
      do s = 2, SDIV*3/4
        e2rr = exp(2.0_wp * re2_val * rho(s,1))
        do m = 1, MDIV-1
          associate(sg => s_gp(s), mum_loc => mu(m), &
                    rsm_loc => rho(s,m), wwsm_loc => ww(s,m), o => omg(s,m))
            guess = Omg(s-1,m)
            ctx_exp2re2rho = exp(2.0_wp * re2_val * rsm_loc)
            call zbrent_rot(guess, r_e_new, rsm_loc, wwsm_loc, sg, mum_loc, root_tolerance, o, rotation_law_uryu)
            F_j(s,m) = law_specific_momentum(o, wwsm_loc, ctx_exp2re2rho, sg, mum_loc)
          end associate
        end do
      end do
    end subroutine uryu_rotation
  end subroutine update_angular_velocity

  ! frozen_enthalpy keeps the enthalpy field as given (velocity, EOS and rescaling only).
  subroutine update_eos_and_velocity(r_e_new, gama_pole_h, rho_pole_h, sphi_pole_h, &
                                     sgp_term_2d_cache_arg, sin_theta_2d_cache_arg, sgp_2d_cache_arg, &
                                     frozen_enthalpy)
    use para_mod, only : wp, SDIV, MDIV, r_ratio, h_center, &
                         rho, gama, alpha, sphi, velocity_sq, enthalpy, pressure, energy, &
                         Omg, ww, Omega_c, omg, F_j, &
                         s_gp, has_scalar, B_coup, solver_type, enthalpy_min, s_e, timing
    use rotation_law_mod, only: rotation_law_enthalpy, law_omega_c
    use eos_mod, only : pe_at_h
    real(wp), intent(in) :: r_e_new, gama_pole_h, rho_pole_h, sphi_pole_h
    real(wp), intent(in) :: sgp_term_2d_cache_arg(:,:), sin_theta_2d_cache_arg(:,:), sgp_2d_cache_arg(:,:)
    logical, intent(in), optional :: frozen_enthalpy
    integer :: s, m, eos_idx_hint, s_active_max
    logical :: keep_enthalpy
    real(wp) :: re2
    real(wp) :: t0, t1, dt_hydro, dt_rotlaw, dt_eos, dt_rescale
    integer, parameter :: timing_calls = 5
    integer, save :: eos_update_call_count = 0
    real(wp), save :: sum_dt_hydro = 0.0_wp, sum_dt_rotlaw = 0.0_wp
    real(wp), save :: sum_dt_eos = 0.0_wp, sum_dt_rescale = 0.0_wp

    if (timing) then
      if (eos_update_call_count == 0) then
        sum_dt_hydro = 0.0_wp
        sum_dt_rotlaw = 0.0_wp
        sum_dt_eos = 0.0_wp
        sum_dt_rescale = 0.0_wp
      end if
      eos_update_call_count = eos_update_call_count + 1
      dt_hydro = 0.0_wp
      dt_rotlaw = 0.0_wp
      dt_eos = 0.0_wp
      dt_rescale = 0.0_wp
      call cpu_time(t0)
    end if

    re2 = r_e_new**2
    ! The law term of the first integral reads Omega_c in the iteration's units.
    law_omega_c = Omega_c
    keep_enthalpy = .false.
    if (present(frozen_enthalpy)) keep_enthalpy = frozen_enthalpy

    if (abs(r_ratio - 1.0_wp) < epsilon(r_ratio)) then
      velocity_sq = 0.0_wp
      if (.not. keep_enthalpy) enthalpy = barotropic_enthalpy(enthalpy_min,re2 * &
               ( gama_pole_h + rho_pole_h - gama - rho + ( sphi**2 - sphi_pole_h**2 ) * B_coup / 2.0_wp ),velocity_sq)
    else
      velocity_sq = ((Omg - ww) * sgp_term_2d_cache_arg * sin_theta_2d_cache_arg * exp(-rho * re2))**2
      where (velocity_sq > 1.0_wp) velocity_sq = 0.0_wp
      if (.not. keep_enthalpy) enthalpy = barotropic_enthalpy(enthalpy_min, &
            re2 * ( gama_pole_h + rho_pole_h - gama - rho + ( sphi**2 - sphi_pole_h**2 ) * B_coup / 2.0_wp ),velocity_sq)
    end if

    if (timing) then
      call cpu_time(t1); dt_hydro = t1 - t0; call cpu_time(t0)
    end if

    s_active_max = count(s_gp <= s_e)

    if ( .not. keep_enthalpy .and. trim(solver_type) == "const_j" ) then
      enthalpy = rotation_law_enthalpy(enthalpy, Omg, F_j)
    elseif ( .not. keep_enthalpy .and. trim(solver_type) == "uryu" ) then
      if (s_active_max < SDIV) F_j(s_active_max+1:SDIV,:) = 0.0_wp
      do m = 1, MDIV
        do s = 1, s_active_max
          enthalpy(s,m) = rotation_law_enthalpy(enthalpy(s,m), omg(s,m), F_j(s,m))
        end do
      end do
    endif

    if (timing) then
      call cpu_time(t1); dt_rotlaw = t1 - t0; call cpu_time(t0)
    end if

    pressure = 0.0_wp
    energy = 0.0_wp
    if (s_active_max < SDIV) enthalpy(s_active_max+1:SDIV,:) = enthalpy_min

    do m = 1, MDIV
      eos_idx_hint = 1
      do s = 1, s_active_max
        associate( h => enthalpy(s,m), p => pressure(s,m), e => energy(s,m) )
        if (.not. (h > enthalpy_min)) h = enthalpy_min
        call pe_at_h(h, p, e, eos_idx_hint)  ! Hint carries forward within meridian m
        end associate
      end do
    end do

    if (timing) then
      call cpu_time(t1); dt_eos = t1 - t0; call cpu_time(t0)
    end if

    rho   = rho   * re2
    gama  = gama  * re2
    alpha = alpha * re2
    sphi  = sphi  * r_e_new

    if (timing) then
      call cpu_time(t1); dt_rescale = t1 - t0
      sum_dt_hydro = sum_dt_hydro + dt_hydro
      sum_dt_rotlaw = sum_dt_rotlaw + dt_rotlaw
      sum_dt_eos = sum_dt_eos + dt_eos
      sum_dt_rescale = sum_dt_rescale + dt_rescale
      if (eos_update_call_count >= timing_calls) then
        write(*,'(A,I0,A)') 'update_eos_and_velocity avg over ', timing_calls, ':'
        write(*,'(A,1X,ES12.5)') '  hydro', sum_dt_hydro / timing_calls
        write(*,'(A,1X,ES12.5)') '  rotation_law', sum_dt_rotlaw / timing_calls
        write(*,'(A,1X,ES12.5)') '  eos_loop', sum_dt_eos / timing_calls
        write(*,'(A,1X,ES12.5)') '  rescale', sum_dt_rescale / timing_calls
        write(*,'(A,1X,ES12.5)') '  total', &
          (sum_dt_hydro + sum_dt_rotlaw + sum_dt_eos + sum_dt_rescale) / timing_calls
      end if
    end if
  end subroutine update_eos_and_velocity

end module spin_updates_mod
