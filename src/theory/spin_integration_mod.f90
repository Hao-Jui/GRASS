module spin_integration_mod
  use precision_mod, only: wp
  use iso_fortran_env, only: int32
  use para_mod, only: wp, SDIV, MDIV, LMAX, s_gp, mu, sin_theta, s_pwr, &
                      rho, gama, alpha, ww, omg, sphi, &
                      energy, pressure, enthalpy, velocity_sq, &
                      P_2n, P1_2n_1, l_uni, KAPPA, C, G, MSUN, MB, pi, KSCALE, &
                      r_ratio, r_e, enthalpy_min, s_e, SMAX, &
                      Omega_c, Omega_e, sphi_m, &
                      B_coup, mphi_r, mass, mass_0, ang_mom, &
                      A_diff, lambda1, lambda2, solver_type, output, timing, eos_file, &
                      h_center, active_theory, THEORY_GR, green_rule, GREEN_CELL, log_h, has_scalar
  use cheb_mod, only: cheb_fit_stats, cheb_std_base, cheb_get_deriv_point
  use eos_mod, only: n0_at_e
  use exporter_mod, only: initial_data_for_sacra_aei
  use export_paths_mod, only: SACRA_EXPORT_DIR
  use toolkit_mod, only: bessel_even_tables, prepare_eos_product_rule, EOS_PRODUCT_PRESSURE, EOS_PRODUCT_NODES
  use cell_green_mod
  use green_evaluation_mod, only: green_state_save
  use spin_derivatives_mod, only: deriv_s_sub, deriv_m_sub
  use spin_workspace_mod
  use lapack_interfaces_mod, only: dgemm, dpbsv
  implicit none
  private
  public :: get_all_targets, update_alpha_potential, virial_grv2, output_helper, write_restart_file

contains

  pure logical function is_massive_scalar()
    is_massive_scalar = mphi_r > (mphi_tran / l_uni)**2 * KAPPA / 1.e10_wp
  end function

  ! The scalar solved as U = e^(gama/2) sphi with the Yukawa source: above the native mass switch, and at every mass
  ! on the cell rule.
  pure logical function transformed_scalar()
    transformed_scalar = is_massive_scalar() .or. (green_rule == GREEN_CELL .and. has_scalar)
  end function

  pure logical function is_spherical()
    is_spherical = abs(r_ratio - 1.0_wp) < epsilon(r_ratio)
  end function

  elemental real(wp) function pade_exp(x) result(y)
    real(wp), intent(in) :: x
    real(wp) :: t, t2
    t = x * 0.00390625_wp
    t2 = t * t
    y = (12.0_wp + 6.0_wp * t + t2) / (12.0_wp - 6.0_wp * t + t2)
    y = y*y; y = y*y; y = y*y; y = y*y
    y = y*y; y = y*y; y = y*y; y = y*y
  end function

  subroutine precompute(r_e_new, root_mphi_re)
    real(wp), intent(in) :: r_e_new, root_mphi_re
    integer :: s, m
    real(wp) :: r2, t0, t1
    real(wp) :: dt_bessel, dt_ds, dt_dm, dt_d2s, dt_d2m, dt_exp
    integer, parameter :: NT = 5
    integer, save :: nc = 0
    real(wp), save :: st(6) = 0.0_wp

    if (timing) then
      nc = nc + 1
      if (nc == 1) st = 0.0_wp
      call cpu_time(t0)
    end if

    if (is_massive_scalar() .and. green_rule /= GREEN_CELL) then
      mr_cache(:) = root_mphi_re * s_gp(:) / (1.0_wp - s_gp(:))
      do s = 1, SDIV
        call bessel_even_tables(mr_cache(s), LMAX, besseli_cache(:,s), besselk_cache(:,s))
      end do
    end if
    if (timing) then; call cpu_time(t1); dt_bessel = t1 - t0; call cpu_time(t0); end if

    call deriv_s_sub(gama, dg_s_cache)
    call deriv_s_sub(rho,  dr_s_cache)
    call deriv_s_sub(ww,   dww_s_cache)
    call deriv_s_sub(sphi, ds_s_cache)
    if (timing) then; call cpu_time(t1); dt_ds = t1 - t0; call cpu_time(t0); end if

    call deriv_m_sub(gama, dg_m_cache)
    call deriv_m_sub(rho,  dr_m_cache)
    call deriv_m_sub(ww,   dww_m_cache)
    call deriv_m_sub(sphi, ds_m_cache)
    if (timing) then; call cpu_time(t1); dt_dm = t1 - t0; call cpu_time(t0); end if

    ! Only the massive-scalar source reads second derivatives.
    if (transformed_scalar()) then
      call deriv_s_sub(dg_s_cache, d2g_ss_cache)
      do m = 1, MDIV
        d2g_ss_cache(:,m) = s1_geom * d2g_ss_cache(:,m) + (1.0_wp - 2.0_wp * s_gp) * dg_s_cache(:,m)
      end do
    end if
    if (timing) then; call cpu_time(t1); dt_d2s = t1 - t0; call cpu_time(t0); end if

    if (transformed_scalar()) then
      call deriv_m_sub(dg_m_cache, d2g_mm_cache)
      do m = 1, MDIV
        d2g_mm_cache(:,m) = m1_geom(m) * d2g_mm_cache(:,m) - 2.0_wp * mu(m) * dg_m_cache(:,m)
      end do
    end if
    if (timing) then; call cpu_time(t1); dt_d2m = t1 - t0; call cpu_time(t0); end if

    r2 = r_e_new * r_e_new
    do m = 1, MDIV
      do s = 1, SDIV
        e_gsm_cache(s,m)      = pade_exp(0.5_wp * gama(s,m))
        e_rsm_cache(s,m)      = pade_exp(-rho(s,m))
        e2alpha_r2_cache(s,m) = pade_exp(2.0_wp * alpha(s,m)) * r2
        Acoup4_cache(s,m)     = pade_exp(-sphi(s,m)**2 * B_coup)
      end do
    end do
    if (timing) then; call cpu_time(t1); dt_exp = t1 - t0; end if

    if (timing) then
      st = st + [dt_bessel, dt_ds, dt_dm, dt_d2s, dt_d2m, dt_exp]
      if (nc >= NT) then
        write(*,'(A,I0,A)') 'precompute avg over ', NT, ':'
        write(*,'(A,1X,ES12.5)') '  bessel',       st(1)/NT
        write(*,'(A,1X,ES12.5)') '  first_deriv_s', st(2)/NT
        write(*,'(A,1X,ES12.5)') '  first_deriv_m', st(3)/NT
        write(*,'(A,1X,ES12.5)') '  second_deriv_s',st(4)/NT
        write(*,'(A,1X,ES12.5)') '  second_deriv_m',st(5)/NT
        write(*,'(A,1X,ES12.5)') '  exp_tables',    st(6)/NT
        write(*,'(A,1X,ES12.5)') '  total', sum(st)/NT
      end if
    end if
  end subroutine precompute

  subroutine build_source_terms(r_e_new, psi_fluid)
    real(wp), intent(in) :: r_e_new
    real(wp), intent(out), optional :: psi_fluid(SDIV,MDIV) ! fluid part of S_metric_psi, for GRV2
    integer :: m
    real(wp) :: mum, m1
    real(wp), dimension(SDIV) :: esm, psm, vphi, scal_p
    real(wp), dimension(SDIV) :: vel_fac, matter_sum, matter_trace
    real(wp), dimension(SDIV) :: e2alpha_s2, src_common, e_rsm2
    real(wp), dimension(SDIV) :: dg_s_sc, dg_m_sc, rho_bracket
    real(wp), dimension(SDIV) :: omega_matter, omega_bracket, sphi_src
    real(wp), dimension(SDIV) :: vsq, one_plus_vsq, twist_rho

    do m = 1, MDIV
      mum = mu(m)
      m1 = m1_geom(m)

      associate( gs => dg_s_cache(:,m), gm => dg_m_cache(:,m), &
                 rs => dr_s_cache(:,m), rm => dr_m_cache(:,m), &
                 wws => dww_s_cache(:,m), wwm => dww_m_cache(:,m), &
                 ss => ds_s_cache(:,m), sm => ds_m_cache(:,m), &
                 gss => d2g_ss_cache(:,m), gmm => d2g_mm_cache(:,m), &
                 egsm => e_gsm_cache(:,m), ersm => e_rsm_cache(:,m), &
                 e2ar2 => e2alpha_r2_cache(:,m), Ac4 => Acoup4_cache(:,m), &
                 ww_col => ww(:,m), omg_col => omg(:,m), &
                 rho_col => rho(:,m), gama_col => gama(:,m), sphi_col => sphi(:,m) )

      esm = energy(:,m) * Ac4
      psm = pressure(:,m) * Ac4
      vphi = sphi_col**2 * mphi_r * 0.5_wp * e2ar2
      scal_p = sphi_col * egsm
      vsq = velocity_sq(:,m)
      one_plus_vsq = 1.0_wp + vsq
      vel_fac = 1.0_wp / (1.0_wp - vsq)
      matter_sum = esm + psm
      matter_trace = esm - 3.0_wp * psm
      e_rsm2 = ersm**2
      e2alpha_s2 = e2ar2 * s2_geom
      src_common = 16.0_wp * pi * e2alpha_s2 * psm - 4.0_wp * vphi * s2_geom
      dg_s_sc = s1_geom * gs
      dg_m_sc = m1 * gm

      rho_bracket = src_common &
        - dg_s_sc * (0.5_wp * dg_s_sc + 1.0_wp) &
        - gm * (0.5_wp * dg_m_sc - mum)

      twist_rho = s2_geom * m1 * e_rsm2 * (s1_sq_geom * wws**2 + m1 * wwm**2)
      S_metric_rho(:,m) = egsm * ( &
          8.0_wp * pi * e2alpha_s2 * matter_sum * one_plus_vsq * vel_fac &
        + twist_rho &
        + dg_s_sc - mum * gm &
        + rho_col * 0.5_wp * rho_bracket )

      S_metric_gama(:,m) = egsm * (src_common &
        + gama_col * 0.5_wp * (src_common - 0.5_wp * dg_s_sc**2 &
        - 0.5_wp * dg_m_sc * gm) )

      if (present(psi_fluid)) psi_fluid(:,m) = 8.0_wp * pi * e2alpha_s2 * (psm + matter_sum * vsq * vel_fac)
      if (present(psi_fluid) .or. .not. is_spherical()) then
        ! r^2 Lap_2 psi, psi = alpha + (gama + rho)/2: the (phi)(phi) Einstein equation
        ! (wolfram/verify_psi_equation.wls).
        S_metric_psi(:,m) = 0.5_wp * src_common &
          + 8.0_wp * pi * e2alpha_s2 * matter_sum * vsq * vel_fac &
          + 0.75_wp * twist_rho &
          - 0.25_wp * (s1_sq_geom * (gs + rs)**2 + m1 * (gm + rm)**2) &
          - (s1_sq_geom * ss**2 + m1 * sm**2)
      end if

      if (is_spherical()) then
        S_metric_omega(:,m) = 0.0_wp
      else
        omega_matter = (one_plus_vsq * esm + 2.0_wp * vsq * psm) * vel_fac
        omega_bracket = -8.0_wp * pi * e2alpha_s2 * omega_matter &
          - s1_geom * (2.0_wp * rs + 0.5_wp * gs) &
          + mum * (2.0_wp * rm + 0.5_wp * gm) &
          + 0.25_wp * s1_sq_geom * (4.0_wp * rs**2 - gs**2) &
          + 0.25_wp * m1 * (4.0_wp * rm**2 - gm**2) &
          - m1 * e_rsm2 * (sgp4_geom * wws**2 + s2_geom * m1 * wwm**2) &
          - 2.0_wp * vphi * s2_geom

        S_metric_omega(:,m) = egsm * ersm * ( &
          -16.0_wp * pi * e2alpha_s2 * (omg_col - ww_col) * matter_sum * vel_fac &
          + ww_col * omega_bracket )
      endif

      if (transformed_scalar()) then
        sphi_src = -2.0_wp * pi * B_coup * matter_trace + mphi_r
        ! psi = sphi e^(gama/2): r^2 (lap gama / 2 + |grad gama|^2 / 4); gss, gmm hold
        ! d_s(s1 g_s), d_mu(m1 g_mu) (wolfram/verify_massive_scalar_source.wls).
        S_metric_sphi(:,m) = -r_e_new**2 * s2_geom * scal_p * mphi_r &
          + e2alpha_s2 * scal_p * sphi_src &
          + scal_p * (0.5_wp * (s1_geom(:) * gss + s1_geom(:) * gs + gmm) &
          + 0.25_wp * (s1_sq_geom * gs**2 + m1 * gm**2))
      else
        sphi_src = -2.0_wp * pi * B_coup * matter_trace
        S_metric_sphi(:,m) = -s1_sq_geom * gs * ss - dg_m_sc * sm &
          + sphi_col * sphi_src * e2alpha_s2
      endif
      end associate
    end do
  end subroutine build_source_terms

  subroutine project_integrate(r_e_new, root_mphi_re, frozen_enthalpy)
    real(wp), intent(in) :: r_e_new, root_mphi_re
    logical, intent(in) :: frozen_enthalpy
    integer, parameter :: TILE = 8
    integer :: ncols, c1, c2, ic, n
    real(wp) :: f2n(SDIV), lp(SDIV), rs(SDIV), mscale(SDIV), unit_ratio(SDIV)

    ncols = min(TILE, max(1, LMAX+1))

    D2_metric_gama(:,1) = 0.0_wp
    D2_metric_omega(:,1) = 0.0_wp
    if (is_massive_scalar()) mscale = radial_quad_weights * wfac_cache * root_mphi_re

    if (green_rule /= GREEN_CELL) then
      f2n = 1.0_wp
      do c1 = 1, LMAX+1, ncols
        c2 = min(LMAX+1, c1 + ncols - 1)
        call dgemm('N', 'N', SDIV, c2-c1+1, MDIV, 1.0_wp, S_metric_rho, SDIV, &
                   weighted_even_basis(:,c1:c2), MDIV, 0.0_wp, proj_work(:,1:c2-c1+1), SDIV)
        do ic = 1, c2 - c1 + 1
          n = c1 + ic - 2
          call green_rho(n, f2n, proj_work(:,ic), radial_quad_weights, rad_left_rho, rad_ratio_s, &
                         D2_metric_rho(:,c1+ic-1), lp, rs)
          f2n(2:) = f2n(2:) * rad_ratio_g(2:)
        end do
      end do
    end if

    if (green_rule == GREEN_CELL .and. has_scalar) then
      ! The scalar is route 5 of cell_green_targets.
    else if (is_massive_scalar()) then
      do c1 = 1, LMAX+1, ncols
        c2 = min(LMAX+1, c1 + ncols - 1)
        call dgemm('N', 'N', SDIV, c2-c1+1, MDIV, 1.0_wp, S_metric_sphi, SDIV, &
                   weighted_even_basis(:,c1:c2), MDIV, 0.0_wp, proj_work(:,1:c2-c1+1), SDIV)
        do ic = 1, c2 - c1 + 1
          call green_bessel(c1+ic-1, proj_work(:,ic), mscale, D2_metric_sphi(:,c1+ic-1), lp, rs)
        end do
      end do
    else
      f2n = 1.0_wp
      do c1 = 1, LMAX+1, ncols
        c2 = min(LMAX+1, c1 + ncols - 1)
        call dgemm('N', 'N', SDIV, c2-c1+1, MDIV, 1.0_wp, S_metric_sphi, SDIV, &
                   weighted_even_basis(:,c1:c2), MDIV, 0.0_wp, proj_work(:,1:c2-c1+1), SDIV)
        do ic = 1, c2 - c1 + 1
          n = c1 + ic - 2
          call green_rho(n, f2n, proj_work(:,ic), radial_quad_weights, rad_left_rho, rad_ratio_s, &
                         D2_metric_sphi(:,c1+ic-1), lp, rs)
          f2n(2:) = f2n(2:) * rad_ratio_g(2:)
        end do
      end do
    end if

    if (LMAX > 0 .and. green_rule /= GREEN_CELL) then
      f2n(1) = 1.0_wp
      f2n(2:) = rad_ratio_g(2:)
      do c1 = 1, LMAX, ncols
        c2 = min(LMAX, c1 + ncols - 1)
        call dgemm('N', 'N', SDIV, c2-c1+1, MDIV, 1.0_wp, S_metric_gama, SDIV, &
                   weighted_gama_basis(:,c1:c2), MDIV, 0.0_wp, proj_work(:,1:c2-c1+1), SDIV)
        do ic = 1, c2 - c1 + 1
          n = c1 + ic - 1
          call green_multipole(n, f2n, proj_work(:,ic), radial_quad_weights, &
                               rad_inv_s1, .false., D2_metric_gama(:,n+1), lp, rs)
          f2n(2:) = f2n(2:) * rad_ratio_g(2:)
        end do
      end do

      f2n(1) = 1.0_wp
      f2n(2:) = rad_ratio_g(2:)
      do c1 = 1, LMAX, ncols
        c2 = min(LMAX, c1 + ncols - 1)
        call dgemm('N', 'N', SDIV, c2-c1+1, MDIV, 1.0_wp, S_metric_omega, SDIV, &
                   weighted_omega_basis(:,c1:c2), MDIV, 0.0_wp, proj_work(:,1:c2-c1+1), SDIV)
        do ic = 1, c2 - c1 + 1
          n = c1 + ic - 1
          call green_multipole(n, f2n, proj_work(:,ic), radial_quad_weights, &
                               rad_left_rho, .true., D2_metric_omega(:,n+1), lp, rs)
          f2n(2:) = f2n(2:) * rad_ratio_g(2:)
        end do
      end do

      ! psi has the scalar kernel without the 1/r of three dimensions; n = 0 is fixed on the axis instead.
      if (.not. is_spherical()) then
        unit_ratio = 1.0_wp
        f2n(1) = 1.0_wp
        f2n(2:) = rad_ratio_g(2:)
        call dgemm('N', 'N', SDIV, LMAX, MDIV, 1.0_wp, S_metric_psi, SDIV, &
                   weighted_psi_basis, MDIV, 0.0_wp, proj_work(:,1:LMAX), SDIV)
        do n = 1, LMAX
          call green_rho(n, f2n, proj_work(:,n), radial_quad_weights, rad_inv_s1, unit_ratio, &
                         D2_metric_psi(:,n), lp, rs)
          f2n(2:) = f2n(2:) * rad_ratio_g(2:)
        end do
        D2_metric_psi(SDIV,:) = 0.0_wp
      end if
    end if

    if (green_rule == GREEN_CELL) call cell_green_targets(r_e_new, root_mphi_re, frozen_enthalpy)

  contains

    subroutine green_rho(n_phys, f2n, src, wgt, lp_coeff, lp_ratio, out, lp, rs)
      integer, intent(in) :: n_phys
      real(wp), intent(in) :: f2n(SDIV), src(SDIV), wgt(SDIV), lp_coeff(SDIV), lp_ratio(SDIV)
      real(wp), intent(out) :: out(SDIV)
      real(wp), intent(inout) :: lp(SDIV), rs(SDIV)
      integer :: k
      real(wp) :: wv

      lp(1) = 0.0_wp
      if (n_phys == 0) then
        do k = 2, SDIV
          wv = wgt(k) * src(k)
          lp(k) = lp(k-1) + lp_coeff(k) * wv
        end do
        rs(SDIV) = rad_inv_s1(SDIV) * wgt(SDIV) * src(SDIV)
        do k = SDIV-1, 2, -1
          rs(k) = rs(k+1) + rad_inv_s1(k) * wgt(k) * src(k)
        end do
        rs(1) = rs(2)
        out(1) = rs(1)
        do k = 2, SDIV
          out(k) = lp_ratio(k) * lp(k-1) + rs(k)
        end do
      else
        do k = 2, SDIV
          wv = wgt(k) * src(k)
          lp(k) = lp(k-1) + lp_coeff(k) * wv / f2n(k)
        end do
        rs(SDIV) = rad_inv_s1(SDIV) * f2n(SDIV) * wgt(SDIV) * src(SDIV)
        do k = SDIV-1, 2, -1
          rs(k) = rs(k+1) + rad_inv_s1(k) * f2n(k) * wgt(k) * src(k)
        end do
        rs(1) = rs(2)
        out(1) = 0.0_wp
        do k = 2, SDIV
          out(k) = f2n(k) * lp_ratio(k) * lp(k-1) + rs(k) / f2n(k)
        end do
      end if
    end subroutine green_rho

    subroutine green_multipole(n_phys, f2n, src, wgt, lp_coeff, use_ratio_s, out, lp, rs)
      integer, intent(in) :: n_phys
      real(wp), intent(in) :: f2n(SDIV), src(SDIV), wgt(SDIV), lp_coeff(SDIV)
      logical, intent(in) :: use_ratio_s
      real(wp), intent(out) :: out(SDIV)
      real(wp), intent(inout) :: lp(SDIV), rs(SDIV)
      integer :: k
      real(wp) :: boundary_sum, wv

      lp(1) = 0.0_wp
      if (n_phys == 1) then
        boundary_sum = 0.0_wp
        do k = 2, SDIV
          wv = wgt(k) * src(k)
          lp(k) = lp(k-1) + lp_coeff(k) * wv / f2n(k)
          boundary_sum = boundary_sum + rad_inv_s1(k) * wv
        end do
      else
        do k = 2, SDIV
          wv = wgt(k) * src(k)
          lp(k) = lp(k-1) + lp_coeff(k) * wv / f2n(k)
        end do
      end if
      rs(SDIV) = rad_right_gama(SDIV) * f2n(SDIV) * wgt(SDIV) * src(SDIV)
      do k = SDIV-1, 2, -1
        rs(k) = rs(k+1) + rad_right_gama(k) * f2n(k) * wgt(k) * src(k)
      end do
      rs(1) = rs(2)

      out(1) = merge(boundary_sum, 0.0_wp, n_phys == 1)
      do k = 2, SDIV
        if (use_ratio_s) then
          out(k) = f2n(k) * rad_ratio_s(k) * lp(k-1) + rad_ratio_g(k) * rs(k) / f2n(k)
        else
          out(k) = real(s_pwr, wp) * f2n(k) * lp(k-1) + rad_ratio_g(k) * rs(k) / f2n(k)
        end if
      end do
    end subroutine green_multipole

    subroutine green_bessel(n_idx, src, wgt, out, lp, rs)
      integer, intent(in) :: n_idx
      real(wp), intent(in) :: src(SDIV), wgt(SDIV)
      real(wp), intent(out) :: out(SDIV)
      real(wp), intent(inout) :: lp(SDIV), rs(SDIV)
      integer :: s
      real(wp) :: wv

      lp(1) = wgt(1) * src(1) * besseli_cache(n_idx,1)
      do s = 2, SDIV
        wv = wgt(s) * src(s)
        lp(s) = lp(s-1) + wv * besseli_cache(n_idx,s)
      end do

      rs(SDIV) = wgt(SDIV) * src(SDIV) * besselk_cache(n_idx,SDIV)
      do s = SDIV-1, 1, -1
        wv = wgt(s) * src(s)
        rs(s) = rs(s+1) + wv * besselk_cache(n_idx,s)
      end do

      out(1) = besseli_cache(n_idx,1) * rs(1)
      do s = 2, SDIV
        out(s) = besselk_cache(n_idx,s) * lp(s-1) + besseli_cache(n_idx,s) * rs(s)
      end do
    end subroutine green_bessel

  end subroutine project_integrate

  ! Green targets with one cubic per radial cell for every source on each ray, used by both kernels and all evaluation
  ! nodes. Inside the star (cells left of the first outward root of the unclamped first integral) and in the centre
  ! cell the source over r**2 is integrated against r dr; in the cells outside it the source itself against dr/r. The
  ! matter terms are prefactor x (e+p) and prefactor x p with the EOS at the cubic of the first integral
  ! (eos_cell_products). Per ray the cell moments, then the angular projection, then the cumulative sums. The sources,
  ! pieces, node sums and weights are kept as the representation of green_evaluation_mod (r_e_new of the sources).
  ! frozen_enthalpy: the matter integrates the stored enthalpy as an independent unknown (ray_first_integral), and the
  ! representation of the last solve is kept. With a scalar field, route 5 is U = e^(gama/2) sphi on the even
  ! multipoles with the Yukawa kernel at root_mphi_re = m r_e (records/core/scalar_cell_rule.md).
  subroutine cell_green_targets(r_e_new, root_mphi_re, frozen_enthalpy)
    real(wp), intent(in) :: r_e_new, root_mphi_re
    logical, intent(in) :: frozen_enthalpy
    integer, parameter :: np = EOS_PRODUCT_NODES, routes = CELL_ROUTES
    real(wp), allocatable :: reduced(:,:,:), bounded(:,:,:), prefactor(:,:,:)
    real(wp), allocatable :: acc_in(:,:,:), acc_out(:,:,:), m_in(:,:,:), m_out(:,:,:)
    real(wp), allocatable :: raw_all(:,:), projected(:)
    real(wp), allocatable :: prefix_all(:,:,:), suffix_all(:,:,:), weight_all(:,:,:)
    type(ray_roots), allocatable :: roots(:)
    real(wp) :: raw_h(SDIV), column(SDIV), smooth(4,2*routes), weight
    real(wp), allocatable :: out_width(:), out_x(:,:,:), out_w(:,:,:,:)
    integer, allocatable :: out_cell(:)
    integer :: n_out
    integer :: last_ray(MDIV), band_lo, band_hi, m
    integer :: n_lo(routes), n_hi(routes), ray, cell, last, i, route, n, p, q, form, k, status
    integer :: p_tab(0:LMAX,routes), q_tab(0:LMAX,routes)

    cell_green_calls = cell_green_calls+1
    call prepare_cell_rule()
    if (any(cell_matter_table /= [real(size(log_h),wp), log_h(1), log_h(size(log_h))])) then
      call prepare_eos_product_rule(EOS_PRODUCT_PRESSURE, cell_matter_rule, status, structural=.true., &
        gauss_points=EOS_PRODUCT_NODES)
      if (status /= 0) error stop 'cell Green rule: EOS without a usable tail'
      cell_matter_table = [real(size(log_h),wp), log_h(1), log_h(size(log_h))]
    end if
    n_lo = [0, 1, 1, 1, 0]
    n_hi = [LMAX, LMAX, LMAX, LMAX, merge(LMAX, -1, has_scalar)]
    if (is_spherical()) n_hi(3:4) = 0
    do route = 1, routes
      do n = n_lo(route), n_hi(route)
        call cell_route_powers(route, n, p_tab(n,route), q_tab(n,route))
      end do
    end do
    allocate(reduced(SDIV,MDIV,routes), bounded(SDIV,MDIV,routes), prefactor(SDIV,MDIV,2*routes))
    allocate(acc_in(SDIV-1,0:LMAX,routes), acc_out(SDIV-1,0:LMAX,routes), &
      m_in(0:LMAX,routes,SDIV-1), m_out(0:LMAX,routes,SDIV-1))
    call cell_sources(reduced, bounded, prefactor)

    ! The unclamped first integral on every ray; the fluid runs from the centre to its first outward root.
    allocate(raw_all(SDIV,MDIV), projected(SDIV))
    allocate(out_cell(3*SDIV), out_width(3*SDIV), out_x(np,2,3*SDIV), out_w(np,2,2,3*SDIV))
    allocate(roots(MDIV), prefix_all(SDIV,0:LMAX,routes), suffix_all(SDIV,0:LMAX,routes), weight_all(MDIV,0:LMAX,routes))
    prefix_all = 0._wp; suffix_all = 0._wp; weight_all = 0._wp
    do ray = 1, MDIV
      call ray_first_integral(ray, .not. frozen_enthalpy, 1._wp, raw_h, last, frozen_enthalpy)
      raw_all(:,ray) = raw_h
      last_ray(ray) = last
    end do

    ! Cells inside the fluid on every ray (1..band_lo) and outside it on every ray (band_hi+1..): the non-matter
    ! moments of the projected sources, once; the band between is done per ray.
    band_lo = minval(last_ray)
    band_hi = maxval(last_ray)
    if (has_scalar) call prepare_cell_rule(root_mphi_re, [band_lo, band_hi])
    acc_in = 0._wp
    acc_out = 0._wp
    do route = 1, routes
      do n = n_lo(route), n_hi(route)
        call cell_route_powers(route, n, p, q)
        projected = 0._wp
        do m = 1, MDIV
          projected = projected+cell_angular_weight(route, n, m)*reduced(:,m,route)
        end do
        do cell = 1, band_lo
          i = cell_first(cell)
          if (route == CELL_ROUTES) then
            acc_in(cell,n,route) = dot_product(scalar_inner(:,cell,n,1), projected(i:i+3))
            acc_out(cell,n,route) = dot_product(scalar_outer(:,cell,n,1), projected(i:i+3))
          else
            acc_in(cell,n,route) = dot_product(cell_inner(:,cell,p,1), projected(i:i+3))
            acc_out(cell,n,route) = dot_product(cell_outer(:,cell,q,1), projected(i:i+3))
          end if
        end do
        projected = 0._wp
        do m = 1, MDIV
          projected = projected+cell_angular_weight(route, n, m)*bounded(:,m,route)
        end do
        do cell = band_hi+1, SDIV-1
          i = cell_first(cell)
          if (route == CELL_ROUTES) then
            acc_in(cell,n,route) = dot_product(scalar_inner(:,cell,n,2), projected(i:i+3))
            acc_out(cell,n,route) = dot_product(scalar_outer(:,cell,n,2), projected(i:i+3))
          else
            acc_in(cell,n,route) = dot_product(cell_inner(:,cell,p,2), projected(i:i+3))
            acc_out(cell,n,route) = dot_product(cell_outer(:,cell,q,2), projected(i:i+3))
          end if
        end do
      end do
    end do

    do ray = 1, MDIV
      raw_h = raw_all(:,ray)
      last = last_ray(ray)

      m_in = 0._wp
      m_out = 0._wp
      do cell = band_lo+1, band_hi
        form = merge(1, 2, cell <= last)
        i = cell_first(cell)
        do route = 1, routes
          do n = n_lo(route), n_hi(route)
            p = p_tab(n,route); q = q_tab(n,route)
            if (route == CELL_ROUTES) then
              if (form == 1) then
                m_in(n,route,cell) = dot_product(scalar_inner(:,cell,n,1), reduced(i:i+3,ray,route))
                m_out(n,route,cell) = dot_product(scalar_outer(:,cell,n,1), reduced(i:i+3,ray,route))
              else
                m_in(n,route,cell) = dot_product(scalar_inner(:,cell,n,2), bounded(i:i+3,ray,route))
                m_out(n,route,cell) = dot_product(scalar_outer(:,cell,n,2), bounded(i:i+3,ray,route))
              end if
            else if (form == 1) then
              m_in(n,route,cell) = dot_product(cell_inner(:,cell,p,1), reduced(i:i+3,ray,route))
              m_out(n,route,cell) = dot_product(cell_outer(:,cell,q,1), reduced(i:i+3,ray,route))
            else
              m_in(n,route,cell) = dot_product(cell_inner(:,cell,p,2), bounded(i:i+3,ray,route))
              m_out(n,route,cell) = dot_product(cell_outer(:,cell,q,2), bounded(i:i+3,ray,route))
            end if
          end do
        end do
      end do

      ! Matter of every wet piece of the ray into the cell moments.
      call ray_matter_pieces(raw_h, last, cell_matter_rule, ray, n_out, out_cell, out_width, out_x, out_w, roots(ray))
      cell = 0
      do k = 1, n_out
        if (out_cell(k) /= cell) then
          cell = out_cell(k)
          i = cell_first(cell)
          smooth = matmul(cell_cardinal(:,:,cell), prefactor(i:i+3,ray,:))
        end if
        call matter_piece_moments(cell, out_width(k), out_x(:,:,k), out_w(:,:,:,k), smooth, n_lo, n_hi, &
          m_in(:,:,cell), m_out(:,:,cell), scalar_mass=root_mphi_re)
      end do

      do route = 1, routes
        do n = n_lo(route), n_hi(route)
          weight = cell_angular_weight(route, n, ray)
          weight_all(ray,n,route) = weight
          acc_in(:,n,route) = acc_in(:,n,route)+weight*m_in(n,route,:)
          acc_out(:,n,route) = acc_out(:,n,route)+weight*m_out(n,route,:)
        end do
      end do
    end do

    do route = 1, routes
      do n = n_lo(route), n_hi(route)
        call cell_route_powers(route, n, p, q)
        if (route == CELL_ROUTES) then
          call cell_green_column(p, q, acc_in(:,n,route), acc_out(:,n,route), column, prefix_all(:,n,route), &
            suffix_all(:,n,route), scalar_transfer(:,n,1), scalar_transfer(:,n,2))
        else
          call cell_green_column(p, q, acc_in(:,n,route), acc_out(:,n,route), column, prefix_all(:,n,route), &
            suffix_all(:,n,route))
        end if
        select case (route)
        case (1)
          D2_metric_rho(:,n+1) = column
        case (2)
          D2_metric_gama(:,n+1) = column
        case (3)
          D2_metric_omega(:,n+1) = column
        case (4)
          column(SDIV) = 0._wp
          D2_metric_psi(:,n) = column
        case default
          D2_metric_sphi(:,n+1) = column
        end select
      end do
    end do
    if (.not. frozen_enthalpy) call green_state_save(r_e_new, is_spherical(), n_lo, n_hi, reduced, bounded, &
      prefactor, last_ray, roots, prefix_all, suffix_all, weight_all, root_mphi_re)
  end subroutine cell_green_targets

  real(wp) function cell_angular_weight(route, n, ray) result(weight)
    integer, intent(in) :: route, n, ray
    select case (route)
    case (1, 5)
      weight = weighted_even_basis(ray,n+1)
    case (2)
      weight = weighted_gama_basis(ray,n)
    case (3)
      weight = weighted_omega_basis(ray,n)
    case default
      weight = weighted_psi_basis(ray,n)
    end select
  end function cell_angular_weight

  ! Sources of the routes (1 rho, 2 gama, 3 omega, 4 psi, 5 the scalar) on every ray, from build_source_terms: the
  ! matter prefactors of e+p and p over r**2 (prefactor(:,:,2 route-1) and (:,:,2 route)), the rest
  ! T = S - r**2 (A (e+p) + B p) as is (bounded) and T/r**2 (reduced), whose centre value is its limit T''(0)/2, taken
  ! with the radial derivative of precompute applied twice. The scalar's matter is -2 pi B A**4 (e - 3p) U e**(2 alpha),
  ! e - 3p = (e+p) - 4p.
  subroutine cell_sources(reduced, bounded, prefactor)
    real(wp), intent(out) :: reduced(:,:,:), bounded(:,:,:), prefactor(:,:,:)
    real(wp) :: first(SDIV,MDIV), second(SDIV,MDIV), base(SDIV), vel_fac(SDIV), matter_sum(SDIV)
    integer :: m, route

    prefactor = 0._wp
    bounded = 0._wp
    do m = 1, MDIV
      vel_fac = 1._wp/(1._wp-velocity_sq(:,m))
      base = 8._wp*pi*e2alpha_r2_cache(:,m)*Acoup4_cache(:,m)
      prefactor(:,m,1) = e_gsm_cache(:,m)*base*(1._wp+velocity_sq(:,m))*vel_fac
      prefactor(:,m,2) = e_gsm_cache(:,m)*rho(:,m)*base
      prefactor(:,m,4) = e_gsm_cache(:,m)*base*(2._wp+gama(:,m))
      bounded(:,m,1) = S_metric_rho(:,m)
      bounded(:,m,2) = S_metric_gama(:,m)
      if (.not. is_spherical()) then
        prefactor(:,m,5) = -e_gsm_cache(:,m)*e_rsm_cache(:,m)*base*vel_fac* &
          (2._wp*(omg(:,m)-ww(:,m))+ww(:,m)*(1._wp+velocity_sq(:,m)))
        prefactor(:,m,6) = e_gsm_cache(:,m)*e_rsm_cache(:,m)*base*ww(:,m)
        prefactor(:,m,7) = base*velocity_sq(:,m)*vel_fac
        prefactor(:,m,8) = base
        bounded(:,m,3) = S_metric_omega(:,m)
        bounded(:,m,4) = S_metric_psi(:,m)
      end if
      if (has_scalar) then
        prefactor(:,m,9) = -0.25_wp*B_coup*base*e_gsm_cache(:,m)*sphi(:,m)
        prefactor(:,m,10) = B_coup*base*e_gsm_cache(:,m)*sphi(:,m)
        bounded(:,m,5) = S_metric_sphi(:,m)
      end if
      matter_sum = energy(:,m)+pressure(:,m)
      do route = 1, merge(5, 4, has_scalar)
        bounded(:,m,route) = bounded(:,m,route) &
          -s2_geom*(prefactor(:,m,2*route-1)*matter_sum+prefactor(:,m,2*route)*pressure(:,m))
      end do
    end do
    reduced(:,:,5) = 0._wp
    do route = 1, merge(5, 4, has_scalar)
      call deriv_s_sub(bounded(:,:,route), first)
      call deriv_s_sub(first, second)
      reduced(1,:,route) = 0.5_wp*second(1,:)
      do m = 1, MDIV
        reduced(2:,m,route) = bounded(2:,m,route)/s2_geom(2:)
      end do
    end do
  end subroutine cell_sources

  subroutine reconstruct()
    call dgemm('N','T', SDIV, MDIV, LMAX+1, 1.0_wp, D2_metric_rho, SDIV, P_2n, MDIV, &
               0.0_wp, target_rho, SDIV)

    if (transformed_scalar()) then
      call dgemm('N','T', SDIV, MDIV, LMAX+1, -1.0_wp, D2_metric_sphi, SDIV, &
                 recon_even_massive_basis, MDIV, 0.0_wp, target_sphi, SDIV)
    else
      call dgemm('N','T', SDIV, MDIV, LMAX+1, -1.0_wp, D2_metric_sphi, SDIV, P_2n, MDIV, &
                 0.0_wp, target_sphi, SDIV)
    endif

    if (is_spherical()) then
      call dgemm('N','T', SDIV, MDIV, 1, -(2.0_wp/pi), D2_metric_gama(:,2:2), SDIV, &
                 recon_gama_basis(:,1:1), MDIV, 0.0_wp, target_gama, SDIV)
      target_rho = -target_rho / e_gsm_cache
      target_gama = target_gama / e_gsm_cache
      if (transformed_scalar()) then
        target_sphi = target_sphi / e_gsm_cache
      end if
      target_ww = 0.0_wp
      return
    endif

    call dgemm('N','T', SDIV, MDIV, LMAX, 1.0_wp, D2_metric_omega(:,2:LMAX+1), SDIV, &
               recon_omega_basis, MDIV, 0.0_wp, target_ww, SDIV)
    call dgemm('N','T', SDIV, MDIV, LMAX, -(2.0_wp/pi), D2_metric_gama(:,2:LMAX+1), SDIV, &
               recon_gama_basis, MDIV, 0.0_wp, target_gama, SDIV)

    target_rho = -target_rho / e_gsm_cache
    target_gama = target_gama / e_gsm_cache
    target_ww = target_ww / (e_gsm_cache * e_rsm_cache)
    if (transformed_scalar()) then
      target_sphi = target_sphi / e_gsm_cache
    end if
  end subroutine reconstruct

  ! frozen_enthalpy: the stored enthalpy is an independent unknown (cell rule only; cell_green_targets).
  subroutine get_all_targets(r_e_new, root_mphi_re, &
                            out_target_rho, out_target_gama, out_target_ww, out_target_sphi, frozen_enthalpy)
    real(wp), intent(in) :: r_e_new, root_mphi_re
    real(wp), intent(out) :: out_target_rho(SDIV,MDIV), out_target_gama(SDIV,MDIV)
    real(wp), intent(out) :: out_target_ww(SDIV,MDIV), out_target_sphi(SDIV,MDIV)
    logical, intent(in), optional :: frozen_enthalpy
    logical :: frozen
    real(wp) :: t0, t1, dt(4)
    integer, parameter :: NT = 5
    integer, save :: nc = 0
    real(wp), save :: st(4) = 0.0_wp

    if (timing) then
      nc = nc + 1
      if (nc == 1) st = 0.0_wp
      dt = 0.0_wp
      call cpu_time(t0)
    end if

    call precompute(r_e_new, root_mphi_re)
    if (timing) then; call cpu_time(t1); dt(1) = t1 - t0; call cpu_time(t0); end if

    call build_source_terms(r_e_new)
    if (timing) then; call cpu_time(t1); dt(2) = t1 - t0; call cpu_time(t0); end if

    frozen = .false.
    if (present(frozen_enthalpy)) frozen = frozen_enthalpy
    call project_integrate(r_e_new, root_mphi_re, frozen)
    if (timing) then; call cpu_time(t1); dt(3) = t1 - t0; call cpu_time(t0); end if

    call reconstruct()
    if (timing) then; call cpu_time(t1); dt(4) = t1 - t0; end if

    out_target_rho  = target_rho
    out_target_gama = target_gama
    out_target_ww   = target_ww
    out_target_sphi = target_sphi

    if (timing) then
      st = st + dt
      if (nc >= NT) then
        write(*,'(A,I0,A)') 'get_all_targets avg over ', NT, ':'
        write(*,'(A,1X,ES12.5)') '  precompute',          st(1)/NT
        write(*,'(A,1X,ES12.5)') '  build_source_terms',  st(2)/NT
        write(*,'(A,1X,ES12.5)') '  project_integrate',   st(3)/NT
        write(*,'(A,1X,ES12.5)') '  reconstruct',         st(4)/NT
        write(*,'(A,1X,ES12.5)') '  total',               sum(st)/NT
      end if
    end if
  end subroutine get_all_targets

  ! alpha = psi - (gama + rho)/2. The zero mode of psi, the only logarithmic one, is not solved:
  ! elementary flatness gives psi = gama on the axis. Uses the psi modes of the last get_all_targets.
  subroutine update_alpha_potential(r_e_new)
    real(wp), intent(in) :: r_e_new
    integer :: m
    real(wp) :: t0, t1, dt(2)
    integer, save :: nc = 0
    real(wp), save :: st(2) = 0.0_wp

    if (timing) then
      nc = nc + 1
      if (nc == 1) st = 0.0_wp
      dt = 0.0_wp
      call cpu_time(t0)
    end if

    if (is_spherical()) then
      alpha(:,:) = 0.0_wp
      return
    end if

    call dgemm('N', 'T', SDIV, MDIV, LMAX, 1.0_wp, D2_metric_psi, SDIV, &
               recon_psi_basis, MDIV, 0.0_wp, alpha, SDIV)
    if (timing) then; call cpu_time(t1); dt(1) = t1 - t0; call cpu_time(t0); end if

    do m = 1, MDIV
      alpha(:,m) = gama(:,MDIV) - 0.5_wp * (gama(:,m) + rho(:,m)) + alpha(:,m)
    end do
    if (timing) then; call cpu_time(t1); dt(2) = t1 - t0; end if

    if (timing) then
      st = st + dt
      if (nc >= 4) then
        write(*,'(A,I0,A,3(1X,ES12.5))') 'update_alpha_potential call ', nc, ':', dt, sum(dt)
        write(*,'(A,I0,A)') 'update_alpha_potential running avg over ', nc, ':'
        write(*,'(A,1X,ES12.5)') '  reconstruct_psi',   st(1)/nc
        write(*,'(A,1X,ES12.5)') '  axis_flatness',     st(2)/nc
        write(*,'(A,1X,ES12.5)') '  total',             sum(st)/nc
      end if
    end if
    if (any(alpha .ge. 300.0)) then
      write(*,*) "Error: Alpha fails in at least one row."
      error stop "alpha fails"
    end if
  end subroutine update_alpha_potential

  ! GRV2 = |1 - lambda_2| of the fields rotation_solver returns: the meridional integral of S_metric_psi, which the
  ! axis condition does not impose, over its field part (Bonazzola & Gourgoulhon 1994). Not finite without a field.
  real(wp) function virial_grv2() result(grv2)
    real(wp) :: psi_fluid(SDIV,MDIV), ww_saved(SDIV,MDIV), radial(SDIV), total, fluid
    logical :: own_workspace

    own_workspace = .not. allocated(target_rho)
    if (own_workspace) call allocate_workspace
    ww_saved = ww
    ww = ww * r_e ! the sources take r_e omega
    call precompute(r_e, sqrt(mphi_r * r_e**2))
    call build_source_terms(r_e, psi_fluid)
    ww = ww_saved
    radial(1) = 0.0_wp ! the integrand vanishes at the centre
    radial(2:) = radial_quad_weights(2:) * rad_inv_s1(2:)
    total = dot_product(radial, matmul(S_metric_psi, weighted_psi_mean))
    fluid = dot_product(radial, matmul(psi_fluid, weighted_psi_mean))
    grv2 = abs(total / (total - fluid))
    if (own_workspace) call deallocate_workspace
  end function virial_grv2

  function cheb_r_coeff(D2_col, n_pow) result(coeff)
    real(wp), intent(in) :: D2_col(SDIV)
    integer,  intent(in) :: n_pow
    real(wp) :: coeff
    integer :: s0, n_ext, n_deg, deriv_order
    real(wp) :: R0
    real(wp), allocatable :: coeffs(:)
    type(cheb_fit_stats) :: stats
    integer, parameter :: orders = 31

    s0 = min(SDIV, count(s_gp < s_e) + 1)
    n_ext = SDIV - s0 + 1
    n_deg = min(n_ext - 1, orders)
    deriv_order = s_pwr * n_pow
    R0 = r_e * sqrt(KAPPA)
    allocate(coeffs(0:n_deg))

    call cheb_std_base(n_deg, n_ext, s_gp(s0:SDIV), D2_col(s0:SDIV), s_e, SMAX, coeffs, stats)
    if (.false.) then
      write(*,'(A,I0,A,I0,A,I0)') ' cheb_r_coeff: n_pow=', n_pow, ', deriv_order=', deriv_order, &
                                  ', n_deg=', stats%n_deg
      write(*,'(A,1X,ES12.5)') ' fitting error=', stats%rms_rel
      write(*,'(A,1X,ES12.5)') '         L_inf=', stats%linf_rel
      write(*,'(A,1X,ES12.5)') 'weight at tail=', stats%coeff_tail_l2_ratio
    end if
    ! With r = R0 * (s / (1-s))^s_pwr, the exterior tail obeys
    ! D2(s) = a_n * R0^{-n} * ((1-s)/s)^{s_pwr*n} + higher orders.
    ! Recover a_n from the matching endpoint derivative of the fitted polynomial.
    coeff = real((-1)**deriv_order, wp) * R0**n_pow * &
            cheb_get_deriv_point(n_deg, coeffs, s_e, SMAX, 1.0_wp, deriv_order) / &
            real(factorial_int(deriv_order), wp)
    deallocate(coeffs)
  end function cheb_r_coeff

  pure integer function factorial_int(n) result(val)
    integer, intent(in) :: n
    integer :: k
    val = 1
    do k = 2, n
      val = val * k
    end do
  end function factorial_int

  subroutine write_moment_tail(D2_rho, D2_omega, D2_gama)
    use gh_moments_mod, only: extract_gh_moments
    real(wp), intent(in) :: D2_rho(SDIV,LMAX+1), D2_omega(SDIV,LMAX+1), D2_gama(SDIV,LMAX+1)
    character(64) :: tail_fmt
    integer :: s, unit, ios, sig_digits, field_width
    call extract_gh_moments(s_gp, D2_rho, D2_omega, D2_gama)

    open(newunit=unit, file="Cont/moment_tail.dat", status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      write(*,*) "write_eq_profile: failed to open file ", trim("Cont/moment_tail.dat")
      return
    end if
    sig_digits = precision(1.0_wp) - 1
    field_width = sig_digits + 10
    write(tail_fmt,'("(30es",i0,".",i0,"e3)")') field_width, sig_digits
    do s = 1, SDIV-1
      write(unit,tail_fmt) s_gp(s), D2_rho(s,:), D2_omega(s,:)
    end do
    close(unit)
  end subroutine write_moment_tail

  subroutine output_helper(D2_rho, D2_omega, D2_gama)
    use para_mod, only: run_task, MRbuild, donut, sacra_export
    use donu_mod, only: donutization_number
    real(wp), intent(in) :: D2_rho(SDIV,LMAX+1), D2_omega(SDIV,LMAX+1), D2_gama(SDIV,LMAX+1)
    real(wp) :: radial_geom(SDIV), volume_density(SDIV,MDIV), baryon_dens(SDIV,MDIV)
    real(wp) :: rho_0, t0, t1
    character(512) :: fname
    character(len=*), parameter :: restart_binary_path = "./Res/res.rst"

    call write_moment_tail(D2_rho, D2_omega, D2_gama)

    radial_geom = radial_quad_weights * real(s_pwr, wp) * (s_gp / (1.0_wp - s_gp))**(3*s_pwr - 1) / (1.0_wp - s_gp)**2
    volume_density = exp(2.0_wp * alpha + 0.5_wp * (gama - rho))
    block
      integer :: s_, m_
      real(wp) :: n0_val, vel_safe
      do s_ = 1, SDIV
        do m_ = 1, MDIV
          n0_val = n0_at_e(energy(s_, m_))
          vel_safe = min(max(velocity_sq(s_, m_), 0.0_wp), 1.0_wp - 1.0e-12_wp)
          if (n0_val > 0.0_wp) then
            baryon_dens(s_, m_) = n0_val * MB * KSCALE * C**2 &
                                * exp(-0.75_wp * sphi(s_, m_)**2 * B_coup) &
                                / sqrt(1.0_wp - vel_safe)
          else
            baryon_dens(s_, m_) = 0.0_wp
          end if
        end do
      end do
    end block
    donut = donutization_number(sphi * sqrt(B_coup), volume_density, baryon_dens, &
                                radial_geom, angular_quad_weights)

    if (.not. output .or. run_task == MRbuild) return

    call cpu_time(t0); write(*,*) " "
    write(*,"(A)",advance='no') " Off-loading data ..."

    if (sacra_export) then
      rho_0 = n0_at_e(energy(1,1)) * MB
      write(fname,"(A, A, A, f0.2, A, f0.3, A, es0.2e2, A,es0.2e2, A, es0.3e2, A, f0.3)") &
        SACRA_EXPORT_DIR, trim(eos_file), &
        "_J",    ang_mom, &
        "_Mb",   mass_0/MSUN, &
        "_B",    B_coup, &
        "_mphi", sqrt(mphi_r*1.e10_wp/KAPPA)*l_uni, &
        "_rhoc", rho_0, &
        "_sphim",sphi_m
      fname = adjustl(fname)
      select case(trim(solver_type))
      case("uniform")
      case("const_j");  write(fname,"(A,A,f5.2)") trim(fname), "_A",  A_diff
      case("uryu");     write(fname,"(A,A,f5.2,A,f5.2)") trim(fname), "_L1", lambda1, "_L2", lambda2
      case default;     stop "Unknown solver type"
      end select
      fname = trim(fname)//".dat"
      call initial_data_for_sacra_aei(trim(fname))
    end if
    call write_restart_file(restart_binary_path)

    call cpu_time(t1); write(*,"(A, f12.6, A)") "   took ", t1-t0, " [s]"
  end subroutine output_helper

  subroutine write_restart_file(filename)
    use restart_format_mod, only: restart_meta_t, RESTART_MAGIC, RESTART_NFIELDS, &
        F_ALPHA, F_GAMA, F_RHO, F_WW, F_PRESSURE, F_ENERGY, F_ENTHALPY, F_VELOCITY_SQ, &
        F_OMG, F_SPHI, pack_header_ints, pack_header_meta
    character(len=*), intent(in) :: filename
    integer :: unit, ios
    integer(int32) :: header_ints(6)
    real(wp) :: header_meta(5)
    real(wp), allocatable :: restart_data(:,:,:)
    type(restart_meta_t) :: meta


    meta%sdiv     = SDIV
    meta%mdiv     = MDIV
    meta%spwr     = s_pwr
    meta%r_e      = r_e
    meta%e_center = energy(1,1)
    meta%r_ratio  = r_ratio
    meta%omega_e  = Omega_e
    meta%omega_c  = Omega_c

    header_ints = pack_header_ints(meta)
    header_meta = pack_header_meta(meta)

    allocate(restart_data(RESTART_NFIELDS, SDIV, MDIV), source=0.0_wp)
    restart_data(F_ALPHA,:,:)       = alpha
    restart_data(F_GAMA,:,:)        = gama
    restart_data(F_RHO,:,:)         = rho
    restart_data(F_WW,:,:)          = ww
    restart_data(F_PRESSURE,:,:)    = pressure
    restart_data(F_ENERGY,:,:)      = energy
    restart_data(F_ENTHALPY,:,:)    = enthalpy
    restart_data(F_VELOCITY_SQ,:,:) = velocity_sq
    restart_data(F_OMG,:,:)         = omg
    restart_data(F_SPHI,:,:)        = sphi

    open(newunit=unit, file=filename, status='replace', action='write', &
         access='stream', form='unformatted', iostat=ios)
    if (ios /= 0) then
      write(*,*) "write_restart_file: failed to open file ", trim(filename)
      deallocate(restart_data)
      return
    end if

    write(unit, iostat=ios) RESTART_MAGIC
    if (ios == 0) write(unit, iostat=ios) header_ints
    if (ios == 0) write(unit, iostat=ios) header_meta
    if (ios == 0) write(unit, iostat=ios) s_gp
    if (ios == 0) write(unit, iostat=ios) mu
    if (ios == 0) write(unit, iostat=ios) restart_data
    if (ios /= 0) write(*,*) "write_restart_file: failed while writing ", trim(filename)

    close(unit)
    deallocate(restart_data)
  end subroutine write_restart_file

end module spin_integration_mod
