program bench_alpha
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: initialize_theory, active_theory, THEORY_GR, THEORY_ST, &
                      solver_type, SDIV, MDIV, LMAX, s_gp, mu, sin_theta, s_pwr, s_e, &
                      angular_collocation, COLLOCATION_UNI, COLLOCATION_LEG, COLLOCATION_CHEB, &
                      eos_file, e_center, p_center, h_center, r_ratio, r_e, r_circ, &
                      B_coup, B_goal, mphi_r, mphi_goal, l_uni, KAPPA, C, G, MSUN, KSCALE, pi, &
                      lambda1, lambda2, uryu_p, uryu_q, A_diff, output, timing, &
                      rho, gama, alpha, ww, omg, sphi, energy, pressure, velocity_sq, enthalpy, &
                      mass, mass_0, mass_p, ang_mom, T_kin, Omega_e, Omega_c, w_mu
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver, bench_tol, bench_field_tol, &
                                 last_n_it, last_wall_s, last_final_dif
  use bench_shim_mod
  use spin_workspace_mod, only: radial_quad_weights
  use spin_derivatives_mod, only: deriv_s_sub, deriv_m_sub
  use constrain_mod, only: hamiltonian
  use spectral_hub_mod, only: barycentric_weights
  implicit none

  character(len=64) :: case_name, colloc_str, arg_buf, ref_action, ref_path
  integer :: nargs, in_sdiv, in_mdiv, in_mode, in_lzeta, n_reps, rep
  real(wp) :: in_tol, hamL2, tw_ratio, grv2_err, sph_defect
  real(wp) :: best_wall, sum_wall, wall_run, cold_wall, cold_alloc, warm_alloc
  real(wp) :: best_pre, best_src, best_proj, best_rec, best_alp
  real(wp) :: M_sol, Mb_sol, Re_km, Om_rad, J_dim
  real(wp), allocatable :: rho0(:,:), gama0(:,:), alpha0(:,:), ww0(:,:), omg0(:,:), sphi0(:,:)
  real(wp), allocatable :: en0(:,:), pr0(:,:), ent0(:,:), vsq0(:,:)
  real(wp) :: re0
  logical :: do_dump, do_cmp, do_frozen

  nargs = command_argument_count()
  if (nargs < 8) then
    write(*,'(A)') 'Usage: bench_alpha <case> <sdiv> <mdiv> <colloc:LEG|CHEB|UNI> <mode:0..6> <l_zeta> <tol> <n_reps> [dump|cmp <path>]'
    write(*,'(A)') 'Cases: n1_080 n1_065 n1_099 n1_0995 n1_100 n1_100_noshort mpa1_070 mpa1_080 mpa1_099'
    write(*,'(A)') '       sly_080 constj_070 uryu_070 st_mass_070 st_zero_070 selftest'
    error stop 1
  end if

  call get_command_argument(1, case_name)
  call get_command_argument(2, arg_buf); read(arg_buf, *) in_sdiv
  call get_command_argument(3, arg_buf); read(arg_buf, *) in_mdiv
  call get_command_argument(4, colloc_str)
  call get_command_argument(5, arg_buf); read(arg_buf, *) in_mode
  call get_command_argument(6, arg_buf); read(arg_buf, *) in_lzeta
  call get_command_argument(7, arg_buf); read(arg_buf, *) in_tol
  call get_command_argument(8, arg_buf); read(arg_buf, *) n_reps

  do_dump = .false.; do_cmp = .false.; do_frozen = .false.; ref_path = ''
  if (nargs >= 10) then
    call get_command_argument(9, ref_action)
    call get_command_argument(10, ref_path)
    if (trim(ref_action) == 'dump')   do_dump   = .true.
    if (trim(ref_action) == 'cmp')    do_cmp    = .true.
    if (trim(ref_action) == 'frozen') do_frozen = .true.
  end if

  ! Configure grid & collocation
  SDIV = in_sdiv
  MDIV = in_mdiv
  select case (trim(colloc_str))
  case ('LEG');  angular_collocation = COLLOCATION_LEG
  case ('CHEB'); angular_collocation = COLLOCATION_CHEB
  case ('UNI');  angular_collocation = COLLOCATION_UNI
  case default;  error stop 'Unknown colloc'
  end select

  alpha_mode = in_mode
  L_zeta = in_lzeta
  bench_tol = in_tol
  if (in_tol < 1.e-8_wp) then
    bench_field_tol = in_tol * 10.0_wp
  else
    bench_field_tol = -1.0_wp
  end if
  bench_no_sphere_shortcut = .false.
  output = .false.
  timing = .false.


  call configure_case(trim(case_name))

  call initialize_theory()
  if (active_theory == THEORY_ST) then
    B_coup = B_goal
    mphi_r = (mphi_goal / l_uni)**2 * KAPPA / 1.e10_wp
  end if
  call loadEos()
  call make_grid()
  call GridTrig()

  call set_case_central_density(trim(case_name))
  p_center = p_at_e(e_center)
  h_center = h_at_p(p_center)


  ! Compute spherical seed ONCE, save it so repeated timing reps start from identical seed
  call sphere()
  allocate(rho0(SDIV,MDIV), gama0(SDIV,MDIV), alpha0(SDIV,MDIV), ww0(SDIV,MDIV), omg0(SDIV,MDIV), sphi0(SDIV,MDIV))
  allocate(en0(SDIV,MDIV), pr0(SDIV,MDIV), ent0(SDIV,MDIV), vsq0(SDIV,MDIV))
  rho0 = rho; gama0 = gama; alpha0 = alpha; ww0 = ww; omg0 = omg; sphi0 = sphi
  en0 = energy; pr0 = pressure; ent0 = enthalpy; vsq0 = velocity_sq; re0 = r_e

  best_wall = huge(1.0_wp)
  sum_wall = 0.0_wp
  cold_wall = 0.0_wp; cold_alloc = 0.0_wp; warm_alloc = 0.0_wp
  best_pre = 0.0_wp; best_src = 0.0_wp; best_proj = 0.0_wp; best_rec = 0.0_wp; best_alp = 0.0_wp

  do rep = 1, max(1, n_reps)
    rho = rho0; gama = gama0; alpha = alpha0; ww = ww0; omg = omg0; sphi = sphi0
    energy = en0; pressure = pr0; enthalpy = ent0; velocity_sq = vsq0; r_e = re0
    call reset_prof_timers()
    call rotation_solver()
    wall_run = last_wall_s
    if (rep == 1) then
      cold_wall = wall_run
      cold_alloc = prof_t_alloc
    else
      warm_alloc = warm_alloc + prof_t_alloc
    end if
    sum_wall = sum_wall + wall_run
    if (wall_run < best_wall) then
      best_wall = wall_run
      best_pre  = prof_t_precompute
      best_src  = prof_t_source
      best_proj = prof_t_proj_int
      best_rec  = prof_t_recon
      best_alp  = prof_t_alpha
    end if
  end do
  if (n_reps > 1) warm_alloc = warm_alloc / real(n_reps - 1, wp)

  ! Diagnostics on converged model
  call hamiltonian(hamL2)
  M_sol  = mass / MSUN
  Mb_sol = mass_0 / MSUN
  Re_km  = r_circ / 1.e5_wp
  Om_rad = Omega_e * C / sqrt(KAPPA)
  J_dim  = ang_mom
  if (abs(mass_p + T_kin - mass) > 0.0_wp) then
    tw_ratio = T_kin / (mass_p + T_kin - mass)
  else
    tw_ratio = 0.0_wp
  end if
  sph_defect = maxval(abs(alpha - 0.5_wp * (gama - rho)))
  grv2_err = compute_grv2()

  write(*,'(A,A,A,I0,A,I0,A,A,A,I0,A,I0,A,I0)') &
    'RESULT case=', trim(case_name), ' sdiv=', SDIV, ' mdiv=', MDIV, ' colloc=', trim(colloc_str), &
    ' mode=', alpha_mode, ' lzeta=', L_zeta, ' nit=', last_n_it
  write(*,'(A,7ES22.14)') '  GLOBALS M Mb Re_km r_e Omega J T/W: ', &
    M_sol, Mb_sol, Re_km, r_e, Om_rad, J_dim, tw_ratio
  write(*,'(A,4ES15.6)') '  DIAG hamL2 grv2 sph_def final_dif:  ', &
    hamL2, grv2_err, sph_defect, last_final_dif
  write(*,'(A,8F10.4)') '  TIME_MS wall_min wall_avg cold_wall cold_alloc pre/it src/it proj+rec/it alpha/it: ', &
    best_wall*1.e3_wp, (sum_wall/real(max(1,n_reps),wp))*1.e3_wp, cold_wall*1.e3_wp, cold_alloc*1.e3_wp, &
    best_pre*1.e3_wp/max(1,last_n_it), best_src*1.e3_wp/max(1,last_n_it), &
    (best_proj+best_rec)*1.e3_wp/max(1,last_n_it), best_alp*1.e3_wp/max(1,last_n_it)

  if (do_dump) call dump_reference(trim(ref_path), M_sol, Mb_sol, Re_km, Om_rad, J_dim, tw_ratio)
  if (do_cmp)  call compare_reference(trim(ref_path), M_sol, Mb_sol, Re_km, Om_rad, J_dim, tw_ratio)

contains

  subroutine configure_case(cname)
    character(len=*), intent(in) :: cname
    active_theory = THEORY_GR
    solver_type = 'uniform'
    B_goal = 0.0_wp; mphi_goal = 0.0_wp
    select case (cname)
    case ('n1_080')
      eos_file = 'neutral_N1_K100'; r_ratio = 0.80_wp
    case ('n1_065')
      eos_file = 'neutral_N1_K100'; r_ratio = 0.65_wp
    case ('n1_099')
      eos_file = 'neutral_N1_K100'; r_ratio = 0.99_wp
    case ('n1_0995')
      eos_file = 'neutral_N1_K100'; r_ratio = 0.995_wp
    case ('n1_100')
      eos_file = 'neutral_N1_K100'; r_ratio = 1.0_wp
    case ('n1_100_noshort')
      eos_file = 'neutral_N1_K100'; r_ratio = 1.0_wp
      bench_no_sphere_shortcut = .true.
    case ('mpa1_070')
      eos_file = 'MPA1'; r_ratio = 0.70_wp
    case ('mpa1_080')
      eos_file = 'MPA1'; r_ratio = 0.80_wp
    case ('mpa1_099')
      eos_file = 'MPA1'; r_ratio = 0.99_wp
    case ('sly_080')
      eos_file = 'SLy_SRq'; r_ratio = 0.80_wp
    case ('constj_070')
      eos_file = 'MPA1'; solver_type = 'const_j'; A_diff = 1.0_wp; r_ratio = 0.70_wp
    case ('uryu_070')
      eos_file = 'MPA1'; solver_type = 'uryu'
      lambda1 = 1.5_wp; lambda2 = 0.3_wp; uryu_p = 1; uryu_q = 3; r_ratio = 0.70_wp
    case ('st_mass_070')
      active_theory = THEORY_ST; eos_file = 'MPA1'
      B_goal = 30.0_wp; mphi_goal = 0.2_wp; r_ratio = 0.70_wp
    case ('st_zero_070')
      active_theory = THEORY_ST; eos_file = 'MPA1'
      B_goal = 30.0_wp; mphi_goal = 0.0_wp; r_ratio = 0.70_wp
    case default
      write(*,*) 'Unknown case: ', cname
      error stop 2
    end select
  end subroutine configure_case

  subroutine set_case_central_density(cname)
    character(len=*), intent(in) :: cname
    select case (cname)
    case ('n1_080', 'n1_065', 'n1_099', 'n1_0995', 'n1_100', 'n1_100_noshort')
      ! Standard N1_K100 central density ~0.144384 in polytrope units -> ~1.5e15?
      ! Check: in radial_error_audit.md, eps_bar = 0.144384 corresponds to e_c = 1.98e15 or let's use 2.0e15 g/cm^3 (same as sphere_limit.md)!
      e_center = 2.0e15_wp * C * C * KSCALE
    case ('sly_080')
      e_center = 2.0e15_wp * C * C * KSCALE
    case default
      e_center = 0.8e15_wp * C * C * KSCALE
    end select
  end subroutine set_case_central_density

  ! GRV2 2D virial identity: integral_0^inf r dr integral_0^{pi/2} dtheta S_zeta = 0
  ! Split into matter+pot (positive) vs field gradients (negative): GRV2 = |1 + I_field/I_mat|
  real(wp) function compute_grv2() result(err)
    real(wp), allocatable :: gs(:,:), gm(:,:), rs(:,:), rm(:,:), wws(:,:), wwm(:,:), ss(:,:), sm(:,:)
    real(wp), allocatable :: r_mat(:), r_fld(:)
    real(wp) :: theta(MDIV), w_th(MDIV), d_th, m1, s1, s2, e2a, ac4, esm, psm, vsq, vphi, r2
    real(wp) :: term_mat, term_fld, I_mat, I_fld
    integer :: s, m
    allocate(gs(SDIV,MDIV), gm(SDIV,MDIV), rs(SDIV,MDIV), rm(SDIV,MDIV))
    allocate(wws(SDIV,MDIV), wwm(SDIV,MDIV), ss(SDIV,MDIV), sm(SDIV,MDIV))
    allocate(r_mat(SDIV), r_fld(SDIV))
    call deriv_s_sub(gama, gs); call deriv_m_sub(gama, gm)
    call deriv_s_sub(rho,  rs); call deriv_m_sub(rho,  rm)
    call deriv_s_sub(ww * r_e, wws); call deriv_m_sub(ww * r_e, wwm)
    call deriv_s_sub(sphi, ss); call deriv_m_sub(sphi, sm)

    ! Compute angular weights for integral_0^{pi/2} f(cos th) dth using exact constant-mode product weights
    theta = acos(min(1.0_wp, max(0.0_wp, mu)))
    call build_dtheta_weights(mu, angular_collocation == COLLOCATION_UNI, w_th)

    r2 = r_e * r_e
    r_mat = 0.0_wp; r_fld = 0.0_wp
    do s = 2, SDIV - 1
      s1 = s_gp(s) * (1.0_wp - s_gp(s))
      s2 = (s_gp(s) / (1.0_wp - s_gp(s)))**2
      do m = 1, MDIV
        m1 = 1.0_wp - mu(m)**2
        e2a = exp(2.0_wp * alpha(s,m)) * r2 * s2
        ac4 = exp(-sphi(s,m)**2 * B_coup)
        esm = energy(s,m) * ac4
        psm = pressure(s,m) * ac4
        vsq = velocity_sq(s,m)
        vphi = 0.5_wp * mphi_r * sphi(s,m)**2 * e2a
        term_mat = 8.0_wp * pi * e2a * (psm + (esm + psm) * vsq / (1.0_wp - vsq)) - 2.0_wp * vphi
        term_fld = 0.75_wp * s2 * m1 * exp(-2.0_wp * rho(s,m)) * (s1**2 * wws(s,m)**2 + m1 * wwm(s,m)**2) &
                 - 0.25_wp * (s1**2 * (gs(s,m) + rs(s,m))**2 + m1 * (gm(s,m) + rm(s,m))**2) &
                 - (s1**2 * ss(s,m)**2 + m1 * sm(s,m)**2)
        ! Measure: r dr dtheta = r^2 (dr/r) dtheta = (r^2 S_zeta) * (ds / s1) * dtheta
        r_mat(s) = r_mat(s) + w_th(m) * term_mat / s1
        r_fld(s) = r_fld(s) + w_th(m) * term_fld / s1
      end do
    end do
    I_mat = sum(radial_quad_weights(2:SDIV-1) * r_mat(2:SDIV-1))
    I_fld = sum(radial_quad_weights(2:SDIV-1) * r_fld(2:SDIV-1))
    if (abs(I_mat) > 1.e-30_wp) then
      err = abs(1.0_wp + I_fld / I_mat)
    else
      err = 0.0_wp
    end if
    deallocate(gs, gm, rs, rm, wws, wwm, ss, sm, r_mat, r_fld)
  end function compute_grv2

  subroutine build_dtheta_weights(x, is_uni, w_th)
    use spectral_hub_mod, only: gauss_legendre
    real(wp), intent(in) :: x(:)
    logical, intent(in) :: is_uni
    real(wp), intent(out) :: w_th(size(x))
    integer, parameter :: q_ord = 12
    real(wp) :: xq(q_ord), wq(q_ord), theta(size(x)), bw(size(x)), card(size(x))
    real(wp) :: width, ang, cx, den, lj
    integer :: n, p, q, j, m, i0
    n = size(x)
    theta = acos(min(1.0_wp, max(0.0_wp, x)))
    call gauss_legendre(q_ord, xq, wq)
    w_th = 0.0_wp
    if (.not. is_uni) then
      call barycentric_weights(x, bw)
      do p = 1, n - 1
        width = theta(p) - theta(p+1)
        do q = 1, q_ord
          ang = theta(p+1) + width * xq(q)
          cx = cos(ang)
          den = 0.0_wp
          do j = 1, n
            card(j) = bw(j) / (cx - x(j))
            den = den + card(j)
          end do
          w_th = w_th + (width * wq(q) / den) * card
        end do
      end do
    else
      do p = 1, n - 1
        width = theta(p) - theta(p+1)
        i0 = min(max(p - 1, 1), n - 3)
        do q = 1, q_ord
          ang = theta(p+1) + width * xq(q)
          cx = cos(ang)
          do j = 0, 3
            lj = 1.0_wp
            do m = 0, 3
              if (m /= j) lj = lj * (cx - x(i0+m)) / (x(i0+j) - x(i0+m))
            end do
            w_th(i0+j) = w_th(i0+j) + width * wq(q) * lj
          end do
        end do
      end do
    end if
  end subroutine build_dtheta_weights

  subroutine dump_reference(path, M_s, Mb_s, Re_k, Om_r, J_d, tw_r)
    character(len=*), intent(in) :: path
    real(wp), intent(in) :: M_s, Mb_s, Re_k, Om_r, J_d, tw_r
    integer :: u
    open(newunit=u, file=path, status='replace', access='stream', form='unformatted', action='write')
    write(u) SDIV, MDIV, angular_collocation
    write(u) M_s, Mb_s, Re_k, r_e, Om_r, J_d, tw_r
    write(u) s_gp, mu
    write(u) alpha, rho, gama, ww, energy, pressure, velocity_sq, sphi
    close(u)
  end subroutine dump_reference


  subroutine compare_reference(path, M_s, Mb_s, Re_k, Om_r, J_d, tw_r)
    character(len=*), intent(in) :: path
    real(wp), intent(in) :: M_s, Mb_s, Re_k, Om_r, J_d, tw_r
    integer :: u, r_sdiv, r_mdiv, r_colloc, s, m, sr
    real(wp) :: rM, rMb, rRe_km, r_re_iso, rOm, rJ, rTW
    real(wp), allocatable :: rs(:), rmu(:), ral(:,:), rrho(:,:), rgam(:,:), rww(:,:)
    real(wp), allocatable :: al_ref(:,:), bw_mu(:), diff(:,:), rho_ref(:,:), gam_ref(:,:)
    real(wp) :: err_all, err_rms, err_int, err_surf, err_ext, err_rho, err_gam
    real(wp) :: derr_all, derr_rms, derr_int, derr_surf, derr_ext
    real(wp) :: ppm_M, ppm_Mb, ppm_Re, ppm_Om, ppm_J, ppm_TW, dmu, num_a, num_r, num_g, den
    real(wp), allocatable :: ddiff(:,:)
    integer :: j

    open(newunit=u, file=path, status='old', access='stream', form='unformatted', action='read')
    read(u) r_sdiv, r_mdiv, r_colloc
    read(u) rM, rMb, rRe_km, r_re_iso, rOm, rJ, rTW
    allocate(rs(r_sdiv), rmu(r_mdiv), ral(r_sdiv,r_mdiv), rrho(r_sdiv,r_mdiv), rgam(r_sdiv,r_mdiv), rww(r_sdiv,r_mdiv))
    read(u) rs, rmu
    read(u) ral, rrho, rgam, rww
    close(u)

    ! Interpolate reference onto current (s_gp, mu) grid
    ! If (r_sdiv-1) is divisible by (SDIV-1), exact node restriction in s; otherwise cubic/barycentric!
    allocate(al_ref(SDIV, MDIV), rho_ref(SDIV, MDIV), gam_ref(SDIV, MDIV), diff(SDIV, MDIV), ddiff(SDIV, MDIV))
    allocate(bw_mu(r_mdiv))
    call barycentric_weights(rmu, bw_mu)

    if (mod(r_sdiv - 1, SDIV - 1) /= 0) then
      error stop 'compare_reference: require nested s grids (r_sdiv-1 divisible by SDIV-1)'
    end if
    sr = (r_sdiv - 1) / (SDIV - 1)

    do s = 1, SDIV
      do m = 1, MDIV
        ! Exact hit check in mu
        j = minloc(abs(rmu - mu(m)), dim=1)
        if (abs(rmu(j) - mu(m)) < 1.e-13_wp) then
          al_ref(s,m)  = ral ((s-1)*sr + 1, j)
          rho_ref(s,m) = rrho((s-1)*sr + 1, j)
          gam_ref(s,m) = rgam((s-1)*sr + 1, j)
        else
          num_a = 0.0_wp; num_r = 0.0_wp; num_g = 0.0_wp; den = 0.0_wp
          do j = 1, r_mdiv
            dmu = bw_mu(j) / (mu(m) - rmu(j))
            den   = den   + dmu
            num_a = num_a + dmu * ral ((s-1)*sr + 1, j)
            num_r = num_r + dmu * rrho((s-1)*sr + 1, j)
            num_g = num_g + dmu * rgam((s-1)*sr + 1, j)
          end do
          al_ref(s,m)  = num_a / den
          rho_ref(s,m) = num_r / den
          gam_ref(s,m) = num_g / den
        end if
      end do
    end do

    diff = abs(alpha - al_ref)
    ddiff = abs((alpha - 0.5_wp*(gama - rho)) - (al_ref - 0.5_wp*(gam_ref - rho_ref)))
    err_all = maxval(diff)
    err_rms = sqrt(sum(diff**2) / real(SDIV * MDIV, wp))
    derr_all = maxval(ddiff)
    derr_rms = sqrt(sum(ddiff**2) / real(SDIV * MDIV, wp))
    err_int = 0.0_wp; err_surf = 0.0_wp; err_ext = 0.0_wp
    derr_int = 0.0_wp; derr_surf = 0.0_wp; derr_ext = 0.0_wp
    do s = 1, SDIV
      if (s_gp(s) < 0.45_wp) then
        err_int = max(err_int, maxval(diff(s,:)))
        derr_int = max(derr_int, maxval(ddiff(s,:)))
      else if (s_gp(s) <= 0.55_wp) then
        err_surf = max(err_surf, maxval(diff(s,:)))
        derr_surf = max(derr_surf, maxval(ddiff(s,:)))
      else
        err_ext = max(err_ext, maxval(diff(s,:)))
        derr_ext = max(derr_ext, maxval(ddiff(s,:)))
      end if
    end do
    err_rho = maxval(abs(rho - rho_ref))
    err_gam = maxval(abs(gama - gam_ref))

    ppm_M  = (M_s  / rM  - 1.0_wp) * 1.e6_wp
    ppm_Mb = (Mb_s / rMb - 1.0_wp) * 1.e6_wp
    ppm_Re = (Re_k / rRe_km - 1.0_wp) * 1.e6_wp
    ppm_Om = merge((Om_r / rOm - 1.0_wp) * 1.e6_wp, 0.0_wp, abs(rOm) > 1.e-12_wp)
    ppm_J  = merge((J_d  / rJ  - 1.0_wp) * 1.e6_wp, 0.0_wp, abs(rJ)  > 1.e-12_wp)
    ppm_TW = merge((tw_r / rTW - 1.0_wp) * 1.e6_wp, 0.0_wp, abs(rTW) > 1.e-12_wp)

    write(*,'(A,7ES13.4)') '  ALPHA_ERR max rms int surf ext | rho_max gam_max: ', &
      err_all, err_rms, err_int, err_surf, err_ext, err_rho, err_gam
    write(*,'(A,5ES13.4)') '  DELTA_ERR max rms int surf ext (al-(g-r)/2):      ', &
      derr_all, derr_rms, derr_int, derr_surf, derr_ext
    write(*,'(A,6F11.3)')  '  GLOB_PPM  M Mb Re Omega J T/W:                    ', &
      ppm_M, ppm_Mb, ppm_Re, ppm_Om, ppm_J, ppm_TW

    deallocate(rs, rmu, ral, rrho, rgam, rww, al_ref, rho_ref, gam_ref, diff, ddiff, bw_mu)
  end subroutine compare_reference


end program bench_alpha
