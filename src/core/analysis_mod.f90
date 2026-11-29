module analysis_mod
contains

subroutine mass_radius()
  use para_mod, only: wp, SDIV, MDIV, s_gp, s_pwr, s_e, mu, &
                      gama, rho, alpha, ww, omg, sphi, energy, pressure, velocity_sq, &
                      r_e, r_ratio, r_circ, &
                      mass, mass_0, mass_s, mass_p, T_kin, ang_mom, chi, Omega_K, &
                      B_coup, mphi_r, pi, KAPPA, C, G, MSUN, &
                      v_plus, v_minus, V_rr_p, V_rr_m, output, green_rule, GREEN_CELL
  use toolkit_mod, only: interp, deriv_s_1d, integrate_profiles
  use spin_derivatives_mod, only: deriv_s_sub, deriv_m_sub
  use cell_green_mod, only: cell_ray_integrals
  implicit none
  integer :: s, j
  integer, dimension(MDIV) :: s_peak_idx
  real(wp) :: s1
  real(wp), dimension(MDIV,9) :: mu_integrand_buffer
  real(wp), dimension(SDIV) :: mass_weight, ang_weight, grad_weight
  real(wp), dimension(SDIV) :: d_mv, d_ev, d_eg
  real(wp), dimension(SDIV,MDIV) :: rho_0, dphi_s, dphi_m
  real(wp), dimension(SDIV,MDIV,6) :: ray_integrand
  real(wp), dimension(MDIV,6) :: ray_integrals
  real(wp), dimension(SDIV,2) :: integrand_buffer
  real(wp), dimension(9) :: mu_results
  real(wp), dimension(2) :: integral_results
  real(wp), dimension(6) :: ray_results
  real(wp), dimension(MDIV) :: sqr1mmu2
  real(wp) :: j_local
  logical :: use_scalar ! local snapshot of the flag
  real(wp), allocatable :: alpha_t(:,:), energy_t(:,:), gama_t(:,:), omg_t(:,:), pressure_t(:,:)
  real(wp), allocatable :: rho_0_t(:,:), rho_t(:,:), sphi_t(:,:), velocity_sq_t(:,:), ww_t(:,:)

  real(wp), dimension(SDIV) :: gama_mu_0, rho_mu_0, ww_mu_0, gama_mu_1, rho_mu_1, sphi_mu_0
  real(wp), dimension(SDIV) :: d_r_e, d_g_e, d_o_e
  real(wp), dimension(SDIV) :: dd_r_e, dd_g_e, dd_o_e
  real(wp) :: l_minus, e_minus
  ! Cell Green rule: prefactors of e+p, p and rest-mass density in matter columns 1-5 (cell_ray_integrals).
  real(wp), allocatable :: cell_prefactor(:,:,:,:)

  call prepare_common_data(rho_0, gama_mu_0, rho_mu_0, ww_mu_0, gama_mu_1, rho_mu_1, sphi_mu_0, use_scalar)
  if (green_rule == GREEN_CELL) allocate(cell_prefactor(SDIV,MDIV,5,3), source=0.0_wp)
  Mass   = 0.0_wp
  mass_0 = 0.0_wp
  mass_s = 0.0_wp
  mass_p = 0.0_wp
  T_kin  = 0.0_wp
  j_local = 0.0_wp
  if (.not. use_scalar) sphi = 0.0_wp
  sqr1mmu2 = sqrt(max(0.0_wp, 1.0_wp - mu**2))

  allocate(alpha_t(MDIV,SDIV), energy_t(MDIV,SDIV), gama_t(MDIV,SDIV), omg_t(MDIV,SDIV), &
           pressure_t(MDIV,SDIV), rho_0_t(MDIV,SDIV), rho_t(MDIV,SDIV), sphi_t(MDIV,SDIV), &
           velocity_sq_t(MDIV,SDIV), ww_t(MDIV,SDIV))
  alpha_t = transpose(alpha)
  energy_t = transpose(energy)
  gama_t = transpose(gama)
  omg_t = transpose(omg)
  pressure_t = transpose(pressure)
  rho_0_t = transpose(rho_0)
  rho_t = transpose(rho)
  sphi_t = transpose(sphi)
  velocity_sq_t = transpose(velocity_sq)
  ww_t = transpose(ww)

  ! Find radial index where sphi peaks for each angular direction
  do j = 1, MDIV
    s_peak_idx(j) = maxloc(sphi(:,j), dim=1)
  enddo
  call deriv_s_sub(sphi, dphi_s)
  call deriv_m_sub(sphi, dphi_m)

  mass_weight = (s_gp(:)/(1.0_wp-s_gp(:)))**(3*s_pwr-1) / (1.0_wp-s_gp(:))**2 * real(s_pwr, wp)
  ang_weight  = (s_gp(:)/(1.0_wp-s_gp(:)))**(4*s_pwr-1) / (1.0_wp-s_gp(:))**2 * real(s_pwr, wp)
  grad_weight = (s_gp(:)/(1.0_wp-s_gp(:)))**(s_pwr-1) / (1.0_wp-s_gp(:))**2 * real(s_pwr, wp) / r_e**2

  do s = 1, SDIV
    block
      real(wp), dimension(MDIV) :: acoup, acoup3, acoup4, vphi, vel_safe, e2ag, e_mr, ehgr, invlf, sqrlf, mask_sphi
      acoup = exp(-sphi_t(:,s)**2 * B_coup / 4.0_wp)
      acoup3 = acoup**3
      acoup4 = acoup**4
      vphi  = mphi_r * sphi_t(:,s)**2 / 2.0_wp
      s1 = (s_gp(s)/(1.0_wp-s_gp(s)))**s_pwr
      vel_safe = min(max(velocity_sq_t(:,s), 0.0_wp), 1.0_wp - 1.e-12_wp)

      e2ag = exp(2.0_wp*alpha_t(:,s)+gama_t(:,s))
      e_mr = exp(-rho_t(:,s))
      ehgr = exp(2.0_wp*alpha_t(:,s) + (gama_t(:,s) - rho_t(:,s))/2.0_wp)
      invlf = 1.0_wp / (1.0_wp - vel_safe)
      sqrlf = sqrt(vel_safe)

      ! Conditional mask: only compute baryon mass where:
      ! 1) sphi < 1e-3 AND
      ! 2) s is inside the radius where sphi peaks (for each mu direction)
      mask_sphi = merge(1.0_wp, 0.0_wp, &
                       (abs(sphi_t(:,s)) < 1.0e-4_wp) .and. (s <= s_peak_idx(:)))

      ! Matter columns 1-6 vanish outside the fluid; the scalar columns 7-9 fill the exterior.
      mu_integrand_buffer(:,1) = e2ag * &
                                ( ( ( energy_t(:,s) + pressure_t(:,s) ) * acoup4 * invlf ) * &
                                  ( 1.0_wp + vel_safe + 2.0_wp * sqrlf * s1 * sqr1mmu2 * r_e * ww_t(:,s) * e_mr ) &
                                  + 2.0_wp*pressure_t(:,s) * acoup4 )
      mu_integrand_buffer(:,2) = ehgr * rho_0_t(:,s) * acoup3 / sqrt(1.0_wp-vel_safe)
      ! Jordan-frame proper energy (A^3); A^4 would count the scalar coupling as matter.
      mu_integrand_buffer(:,3) = ehgr * energy_t(:,s) * acoup3 / sqrt(1.0_wp-vel_safe)
      mu_integrand_buffer(:,4) = sqr1mmu2 * exp(2.0_wp*alpha_t(:,s) + gama_t(:,s) - rho_t(:,s)) * &
                                (energy_t(:,s) + pressure_t(:,s)) * acoup4 * sqrlf * invlf
      mu_integrand_buffer(:,5) = mu_integrand_buffer(:,4) * omg_t(:,s)
      mu_integrand_buffer(:,6) = mu_integrand_buffer(:,2) * mask_sphi
      if (green_rule == GREEN_CELL) then
        cell_prefactor(s,:,1,1) = e2ag*acoup4*invlf*(1.0_wp+vel_safe+2.0_wp*sqrlf*s1*sqr1mmu2*r_e*ww_t(:,s)*e_mr)
        cell_prefactor(s,:,1,2) = 2.0_wp*e2ag*acoup4
        cell_prefactor(s,:,2,3) = ehgr*acoup3/sqrt(1.0_wp-vel_safe)
        cell_prefactor(s,:,3,1) = ehgr*acoup3/sqrt(1.0_wp-vel_safe)
        cell_prefactor(s,:,3,2) = -cell_prefactor(s,:,3,1)
        cell_prefactor(s,:,4,1) = sqr1mmu2*exp(2.0_wp*alpha_t(:,s)+gama_t(:,s)-rho_t(:,s))*acoup4*sqrlf*invlf
        cell_prefactor(s,:,5,1) = cell_prefactor(s,:,4,1)*omg_t(:,s)
      end if
      ! Scalar-field energy rho_phi sqrt(gamma), rho_phi = (|grad phi|^2 + 2 V)/(8 pi)
      ! (wolfram/verify_st_binding_energy.wls): potential part and r^2-free gradient part.
      mu_integrand_buffer(:,7) = ehgr * vphi / (4.0_wp*pi)
      mu_integrand_buffer(:,8) = exp((gama_t(:,s) - rho_t(:,s))/2.0_wp) * &
                                ((s_gp(s)*(1.0_wp-s_gp(s))/real(s_pwr, wp) * dphi_s(s,:))**2 + &
                                 (1.0_wp - mu**2) * dphi_m(s,:)**2) / (8.0_wp*pi)
      ! Scalar potential part of the mass integrand.
      mu_integrand_buffer(:,9) = - e2ag * vphi / (2.0_wp*pi)
      call integrate_profiles(mu, mu_integrand_buffer(:,7:9), mu_results(7:9))
      ray_integrand(s,:,1:3) = mass_weight(s) * mu_integrand_buffer(:,1:3)
      ray_integrand(s,:,4:5) = ang_weight(s) * mu_integrand_buffer(:,4:5)
      ray_integrand(s,:,6) = mass_weight(s) * mu_integrand_buffer(:,6)
      d_ev(s) = mu_results(7)
      d_eg(s) = mu_results(8)
      d_mv(s) = mu_results(9)
    end block
  enddo

  integrand_buffer(:,1) = mass_weight * d_mv(:)
  integrand_buffer(:,2) = mass_weight * d_ev(:) + grad_weight * d_eg(:)

  call integrate_profiles(s_gp, integrand_buffer, integral_results)

  ! Matter integrals: radial quadrature along each ray ends at the stellar surface, then mu.
  call surface_truncated_integrals(ray_integrand, rho_0 > 0.0_wp, ray_integrals)
  if (green_rule == GREEN_CELL) call cell_ray_integrals(cell_prefactor, [2, 2, 2, 3, 3], ray_integrals(:,1:5))
  call integrate_profiles(mu, ray_integrals, ray_results)

  Mass    = (ray_results(1) + integral_results(1)) * 4.0_wp * pi * sqrt(kappa)*C**2 * r_e**3 / G
  mass_0  = ray_results(2) * 4.0_wp * pi * sqrt(kappa)*C**2 * r_e**3 / G
  mass_s  = ray_results(6) * 4.0_wp * pi * sqrt(kappa)*C**2 * r_e**3 / G
  ! Proper (non-gravitational) energy for |W| = M_p + T - M: matter plus scalar field.
  mass_p  = (ray_results(3) + integral_results(2)) * 4.0_wp * pi * sqrt(kappa)*C**2 * r_e**3 / G
  j_local = ray_results(4) * 4.0_wp * pi * kappa * C**3 * r_e**4 / G
  T_kin   = ray_results(5) * 2.0_wp * pi * sqrt(kappa) * C**2 * r_e**4 / G
  Omega_K = Kepler()

  ang_mom = j_local * C / (G*MSUN**2)
  chi     = j_local * C / (G*Mass**2)
contains

  real(wp) function Kepler() result(val)
    integer :: s 
    real(wp) :: doe, dge, dre, vek
    real(wp) :: s_p, gama_pole, rho_pole, gama_equator, rho_equator, sphi_equator, wwe
    s_p = r_ratio**(1.0_wp/real(s_pwr, wp)) / (1.0_wp + r_ratio**(1.0_wp/real(s_pwr, wp)))
    do s = 1, SDIV
      d_r_e(s) = deriv_s_1d(rho(:,1),s)
      d_g_e(s) = deriv_s_1d(gama(:,1),s)
      d_o_e(s) = deriv_s_1d(ww(:,1) ,s)
    end do
    call interp(s_gp, gama_mu_1,  SDIV, s_p, gama_pole)
    call interp(s_gp,  rho_mu_1,  SDIV, s_p, rho_pole)
    call interp(s_gp, gama_mu_0,  SDIV, s_e, gama_equator)
    call interp(s_gp,  rho_mu_0,  SDIV, s_e, rho_equator)
    call interp(s_gp, sphi_mu_0,  SDIV, s_e, sphi_equator)
    if (r_ratio >= 1.0_wp) then
      wwe = 0.0_wp
    else
      call interp(s_gp, ww_mu_0, SDIV, s_e, wwe)
    end if
    call interp(s_gp, d_o_e, SDIV, s_e, doe)
    call interp(s_gp, d_g_e, SDIV, s_e, dge)
    call interp(s_gp, d_r_e, SDIV, s_e, dre)
    vek = ( doe / ( 8.0_wp + dge - dre ) ) * r_e * exp(-rho_equator) + sqrt( ( (dge+dre) / (8.0_wp+dge-dre) ) &
        +(( doe / ( 8.0_wp + dge - dre ) ) * r_e * exp(-rho_equator) )**2 )
    val = (C/sqrt(kappa)) * (wwe + vek*exp(rho_equator)/r_e)
    r_circ  = sqrt(kappa) * r_e * exp((gama_equator-rho_equator)/2.0_wp) * exp(-sphi_equator**2 * B_coup / 4.0_wp)

    if (output) call write_velocity_table
  end function Kepler

  subroutine write_velocity_table
    integer :: s, unit, ios
    real(wp) :: sqrt_term, r_h
    open(newunit=unit,file="./Cont/velocity.dat",status='unknown',action='write',iostat=ios)
    if (ios /= 0) then
      write(*,*) 'Error opening file Cont/velocity.dat, IOSTAT=', ios
      return
    end if
    do s = 1, SDIV
      s1  = s_gp(s) * (1.0_wp - s_gp(s))
      r_h = r_e * s_gp(s) / (1.0_wp - s_gp(s))
      dd_r_e(s) = deriv_s_1d(d_r_e, s)
      dd_g_e(s) = deriv_s_1d(d_g_e, s)
      dd_o_e(s) = deriv_s_1d(d_o_e, s)
      sqrt_term = exp(-2.0_wp*rho(s,1))*r_e**2*s_gp(s)**4*d_o_e(s)**2 + &
                  2.0_wp*s1*(d_g_e(s)+d_r_e(s)) + s1**2*(d_g_e(s)**2 - d_r_e(s)**2)
      sqrt_term = merge(sqrt(sqrt_term), 0.0_wp, sqrt_term > 0.0_wp)
      v_plus(s)  = ( exp(-rho(s,1)) * r_e * s_gp(s)**2 * d_o_e(s) + sqrt_term ) / ( 2.0_wp + s1 * (d_g_e(s) - d_r_e(s)) )
      v_minus(s) = ( exp(-rho(s,1)) * r_e * s_gp(s)**2 * d_o_e(s) - sqrt_term ) / ( 2.0_wp + s1 * (d_g_e(s) - d_r_e(s)) )
      call compute_velocity_curvature(s, r_h)
      write(unit,"(10es18.9)") s_gp(s), v_plus(s), V_rr_p(s), v_minus(s), V_rr_m(s), l_minus*sqrt(KAPPA)/1.e5_wp, e_minus
    end do
    close(unit)
  end subroutine write_velocity_table

  subroutine compute_velocity_curvature(s, r_h)
    integer, intent(in) :: s
    real(wp), intent(in) :: r_h
    real(wp) :: o_r, g_r, r_r, o_rr, g_rr, r_rr, term1, term2, term3
    real(wp) :: r_h_inv, s_gp_s, r_e_inv_rh_cubed, r_e2_s_gp4_rh4

    r_h_inv = 1.0_wp / r_h
    s_gp_s = s_gp(s)
    r_e_inv_rh_cubed = -2.0_wp * r_e / (r_e + r_h)**3
    r_e2_s_gp4_rh4 = (r_e * s_gp_s**2 * r_h_inv**2)**2

    o_r  = r_e * s_gp_s**2 * r_h_inv**2 * d_o_e(s)
    g_r  = r_e * s_gp_s**2 * r_h_inv**2 * d_g_e(s)
    r_r  = r_e * s_gp_s**2 * r_h_inv**2 * d_r_e(s)
    o_rr = r_e_inv_rh_cubed * d_o_e(s) + r_e2_s_gp4_rh4 * dd_o_e(s)
    g_rr = r_e_inv_rh_cubed * d_g_e(s) + r_e2_s_gp4_rh4 * dd_g_e(s)
    r_rr = r_e_inv_rh_cubed * d_r_e(s) + r_e2_s_gp4_rh4 * dd_r_e(s)

    term1 = r_h**2 * (g_rr - r_rr + g_r**2 - r_r**2) + 2.0_wp * ( exp(-rho_mu_0(s)) * r_h**2 * o_r )**2 + 4.0_wp * r_h * r_r - 6.0_wp
    term2 = r_h**3 * exp(-rho_mu_0(s)) * ( 2.0_wp * r_r * o_r - o_rr )
    term3 = r_h**2 * ( g_rr + r_rr + g_r**2 - r_r**2 )

    V_rr_p(s) = (v_plus(s)**2 * term1 + 2.0_wp * v_plus(s) * term2 - term3) * r_h_inv**2 / (1.0_wp - v_plus(s)**2) * exp(gama_mu_0(s))
    V_rr_m(s) = (v_minus(s)**2 * term1 + 2.0_wp * v_minus(s) * term2 - term3) * r_h_inv**2 / (1.0_wp - v_minus(s)**2) * exp(gama_mu_0(s))
    l_minus = v_minus(s) * r_h * exp( (gama_mu_0(s) + rho_mu_0(s))/2.0_wp ) / sqrt(1.0_wp - v_minus(s)**2)
    e_minus = exp( (gama_mu_0(s) + rho_mu_0(s))/2.0_wp ) / sqrt(1.0_wp - v_minus(s)**2) + ww_mu_0(s) * l_minus
  end subroutine compute_velocity_curvature
end subroutine mass_radius

! Radial quadrature, ray by ray, of integrands that vanish outside the fluid: d01gaf over the
! fluid nodes 1..k and the surface s_*, where the enthalpy interpolated through the last
! min(k,9) fluid nodes reaches enthalpy_min, with a zero integrand there. A surface within
! 1e-4 DS of node k or k+1 is taken on that node. results(j,:) are the integrals along mu(j).
subroutine surface_truncated_integrals(values, fluid, results)
  use para_mod, only: wp, s_gp, DS, enthalpy, enthalpy_min
  use toolkit_mod, only: integrate_profiles
  use brent_mod, only: brent_core
  use cheb_mod, only: cheb_std_base, cheb_get_val_point
  implicit none
  real(wp), intent(in) :: values(:,:,:)
  logical, intent(in) :: fluid(:,:)
  real(wp), intent(out) :: results(:,:)
  integer, parameter :: MAX_FIT = 9
  real(wp) :: nodes(size(values,1)+1), ray(size(values,1)+1, size(values,3)), coeffs(0:MAX_FIT-1)
  real(wp) :: s_surface
  integer :: j, k, n_fit, n_nodes

  do j = 1, size(values,2)
    k = count(fluid(:,j))
    if (k < 4) error stop "surface_truncated_integrals: fewer than 4 fluid nodes on a ray"
    if (k == size(s_gp) .or. .not. all(fluid(1:k,j))) &
      error stop "surface_truncated_integrals: fluid on a ray does not run from the centre to a surface"
    n_fit = min(k, MAX_FIT)
    call cheb_std_base(n_fit-1, n_fit, s_gp(k-n_fit+1:k), enthalpy(k-n_fit+1:k,j) - enthalpy_min, &
                       s_gp(k-n_fit+1), s_gp(k), coeffs(0:n_fit-1))
    call brent_core(s_gp(k) + 0.5_wp*DS, 1.01_wp, 1.01_wp, 1.e-12_wp, s_surface, enthalpy_offset)
    n_nodes = k + 1
    nodes(1:k) = s_gp(1:k)
    nodes(n_nodes) = s_surface
    ray(1:k,:) = values(1:k,j,:)
    ray(n_nodes,:) = 0.0_wp
    if (abs(s_surface - s_gp(k)) <= 1.e-4_wp*DS) then
      n_nodes = k
    else if (abs(s_surface - s_gp(k+1)) <= 1.e-4_wp*DS) then
      nodes(n_nodes) = s_gp(k+1)
    end if
    call integrate_profiles(nodes(1:n_nodes), ray(1:n_nodes,:), results(j,:))
  end do
contains
  subroutine enthalpy_offset(x, fx)
    real(wp), intent(in) :: x
    real(wp), intent(out) :: fx
    fx = cheb_get_val_point(n_fit-1, coeffs(0:n_fit-1), s_gp(k-n_fit+1), s_gp(k), x)
  end subroutine enthalpy_offset
end subroutine surface_truncated_integrals

subroutine solution_properties()
  use sphere_mod, only: k2_from_surface_y
  use eos_mod, only: p_at_e_dual, pressure_derivative_n
  use para_mod, only: wp, SDIV, MDIV, s_gp, s_e, &
                      gama, rho, alpha, ww, omg, sphi, enthalpy, &
                      energy, pressure, sound_speed, velocity_sq, &
                      r_e, r_circ, mass, MSUN, G, I_inertia, Love2, &
                      pi, mphi_r, B_goal, mphi_goal, h_center, sphi_m, &
                      B_coup, KAPPA, C, n_sat, KSCALE, output, quasi_radial_modes, Omega_e, qnm_upper_edge_hz, &
                      spec_export
  use cheb_mod, only: cheb_diff_matrix, cheb_std_base, cheb_get_val_point
  use miscellaneous_mod, only: write_eq_profile, quasiradial_omega_per_hz, quasiradial_status, &
    quasiradial_grid, quasiradial_trials, quasiradial_root_counts, quasiradial_unavailable, &
    quasiradial_mode_omega, quasiradial_mode_nodes, quasiradial_mode_tt
  use displacement_qnm_mod, only: survey_displacement_background
  use dirac_qnm_mod, only: dirac_background_modes
  use exporter_mod, only: initial_data_for_spec
  use export_paths_mod, only: SPEC_EXPORT_FILE
  use toolkit_mod, only: interp, interp_dual, deriv_s_1d, integrate_profiles
  use ad_mod, only: dual, dual_var
  implicit none
  integer :: s, ifail, susceptibility_idx_hint
  real(wp), dimension(SDIV) :: d_r_e, d_g_e
  real(wp), dimension(SDIV) :: gama_mu_0, rho_mu_0, ww_mu_0, gama_mu_1, rho_mu_1, sphi_mu_0
  real(wp), dimension(SDIV) :: sound_slope, sphi_deriv, pres_deriv
  real(wp), dimension(SDIV) :: effective_pressure, effective_energy, scal_op
  real(wp), dimension(SDIV) :: pressure_slope, energy_slope, effective_cs, traceT
  real(wp), dimension(SDIV) :: susceptibility, suscep_slope
  real(wp), dimension(SDIV,MDIV) :: rho_0
  character(128) :: profile_file, mphi_str, B_str, M_str, sdiv_str, mdiv_str
  real(wp) :: moi_love(2), cc, yy, mass_km
  logical :: use_scalar ! local snapshot of the flag
  real(wp), dimension(SDIV)  :: gamj, schwarz, gg, BV
  real(wp) :: delt = 0.005
  type(dual) :: energy_dual, pressure_dual, sphi_dual

  call prepare_common_data(rho_0, gama_mu_0, rho_mu_0, ww_mu_0, gama_mu_1, rho_mu_1, sphi_mu_0, use_scalar)

  traceT = - energy(:,1) + 3.0_wp * pressure(:,1)

  if (use_scalar) then
    do s = 1, SDIV
      call interp_dual(s_gp, sphi(:,1), SDIV, dual_var(s_gp(s)), sphi_dual)
      sphi_deriv(s) = sphi_dual%der
    end do
    effective_pressure = sphi_deriv**2 / (8.0_wp * pi) - mphi_r * sphi_mu_0**2 / (4.0_wp * pi)
    effective_energy   = sphi_deriv**2 / (8.0_wp * pi) + mphi_r * sphi_mu_0**2 / (4.0_wp * pi)
    scal_op = ( 2.0_wp * pi * B_goal * traceT * exp( - B_goal * sphi_mu_0**2 / 2.0_wp ) + mphi_r ) &
            * exp( 2.0_wp * alpha(:,1) )
  else
    effective_pressure = 0.0_wp; effective_energy = 0.0_wp; scal_op = 0.0_wp; sphi_deriv = 0.0_wp
  end if

  susceptibility_idx_hint = 1
  do s = 1, SDIV
    if (energy(s,1) > 0.0_wp) then
      energy_dual = dual_var(energy(s,1))
      pressure_dual = p_at_e_dual(energy_dual)
      pres_deriv(s) = pressure_dual%der
      sound_speed(s) = pressure_dual%der
      pressure_slope(s) = deriv_s_1d(effective_pressure, s)
      energy_slope(s)   = deriv_s_1d(energy(:,1),        s)
      effective_cs(s)   = pressure_slope(s) / energy_slope(s)
      call pressure_derivative_n(energy(s,1), 2, susceptibility(s), ifail, susceptibility_idx_hint)
    else
      sound_speed(s) = 0.0_wp
      pressure_slope(s) = 0.0_wp
      energy_slope(s) = 0.0_wp
    end if
  end do
  do s = 1, SDIV
    sound_slope (s) = deriv_s_1d(sound_speed, s)
    suscep_slope(s) = deriv_s_1d(susceptibility, s)
  enddo

  if (output) call radial_configuration()
  !call to_alexis()
  if (output .and. spec_export) call to_sizeng()
  call mass_radius()
  moi_love = moment_inertia()
  mass_km = mass * G / (C*C*1.e5_wp)
  I_inertia = moi_love(1) / mass_km**3

  cc = mass_km / (r_circ/1.e5_wp)
  yy = moi_love(2)
  Love2 = k2_from_surface_y(cc, yy) * 2.0_wp / cc**(2*2+1) / real(2*2-1, wp)
  if (output .and. quasi_radial_modes .and. Omega_e == 0._wp) then
    call dirac_background_modes(qnm_upper_edge_hz*quasiradial_omega_per_hz, quasiradial_grid, &
      quasiradial_status, quasiradial_trials, quasiradial_root_counts, quasiradial_unavailable, &
      quasiradial_mode_omega, quasiradial_mode_nodes)
    ! Radial modes of a sphere radiate nothing: no TT estimate.
    if (allocated(quasiradial_mode_tt)) deallocate(quasiradial_mode_tt)
  else if (output .and. quasi_radial_modes) then
    call survey_displacement_background(qnm_upper_edge_hz*quasiradial_omega_per_hz, quasiradial_grid, &
      quasiradial_status, quasiradial_trials, quasiradial_root_counts, quasiradial_unavailable, &
      quasiradial_mode_omega, quasiradial_mode_nodes, quasiradial_mode_tt)
  else if (output) then
    quasiradial_unavailable = "switched off (quasi_radial_modes)"
  end if
contains
  subroutine radial_configuration()
    use para_mod, only: mass_0, eos_file
    integer :: i = 2
    select case(i)
    case(1)
        write(profile_file, '(A, A, "_", I0, "_B", ES0.2, "_mphi", ES0.2,"_M",F0.2,"_Mb",F0.4,".dat")') &
          "/Users/horay/Data4Projects/crazy/Map/muses/1dprofile_", &
          trim(eos_file), SDIV, B_goal, mphi_goal, mass / MSUN, mass_0 / MSUN
    case(2)
        profile_file = "./Res/1dprofile.dat"
    end select
    call write_eq_profile(profile_file,(SDIV-1)/2, &
          gama(:,1), rho(:,1), alpha(:,1),         &
          ww(:,1), omg(:,1),                       &
          enthalpy(:,1),                           & ! 7
          rho_0(:,1)/(KSCALE*C**2) / n_sat,        &
          energy(:,1)/(C*C*KSCALE),                &
          pressure(:,1)/KSCALE,                    &
          sphi(:,1) * sqrt(B_coup),                & ! 11
          sphi_deriv * sqrt(B_coup),               &
          sound_speed,                             & ! 13
          effective_cs,                            &
          effective_pressure/KSCALE,               & 
          effective_energy/(C*C*KSCALE)  )

    if (.false.) then ! Debug: Chebyshev fit of gama over the stellar interior [s_gp(1), s_gp(res+1)]
      block
        integer, parameter :: n_cheb = 39
        integer :: res, i
        real(wp) :: coeffs(0:n_cheb)
        real(wp), allocatable :: Y_cheb(:), Y(:)
        res = (SDIV-1)/2
        allocate(Y_cheb(res+1), Y(res+1))
        Y = alpha(1:res+1,1)
        call cheb_std_base(n_cheb, res+1, s_gp(1:res+1), Y, s_gp(1), s_gp(res+1), coeffs)
        do i = 1, res+1
          Y_cheb(i) = cheb_get_val_point(n_cheb, coeffs, s_gp(1), s_gp(res+1), s_gp(i))
        end do
        write(*,'(A,2es12.4)') 'cheb err (abs, rel):', &
            maxval(abs(Y_cheb - Y)), &
            maxval(abs(Y_cheb/Y - 1.0_wp))
        block
          integer :: uid
          open(newunit=uid, file='./Cont/cheb_check.dat', status='replace', action='write')
          do i = 1, res+1
            write(uid,'(3es25.16)') s_gp(i), Y_cheb(i), Y(i)
          end do
          close(uid)
        end block
        deallocate(Y_cheb)
      end block
    end if
  end subroutine radial_configuration

  subroutine to_alexis()
    profile_file = "./Cont/alexis.dat"
    gamj  = sound_speed * (energy(:,1)/pressure(:,1) - 1.0_wp) / (1.0_wp+delt)
    schwarz  = pres_deriv / pressure(:,1)/ gamj * delt / (1.0_wp+delt)
    gg    = -exp(2.0_wp*rho(:,1)) * pres_deriv / ( energy(:,1) + pressure(:,1) )
    BV    = sqrt( - gg * schwarz ) / r_e * ( 1.0_wp - s_gp )**2 * sqrt(KAPPA) / C
    call write_eq_profile(profile_file, (SDIV+1)/2, &
        gama(:,1), rho(:,1), alpha(:,1), & ! 1-3
        enthalpy(:,1), rho_0(:,1)/(KSCALE*C**2), pressure(:,1)/KSCALE, & ! 4-6
        sound_speed, BV) ! 7-8
  end subroutine to_alexis  

  subroutine to_sizeng()
    real(wp), parameter :: RHO_TO_KM = 1.e12_wp * 6.67408e-20_wp / (2.99792458e5_wp)**2
    real(wp), parameter :: K_KM = 218.04217865726338_wp
    call initial_data_for_spec( SPEC_EXPORT_FILE, rho_0 / (KSCALE*C**2) * rho_to_km * K_km, &
        alpha, rho, gama, ww * ( sqrt(K_km) / sqrt(KAPPA) ), sqrt(velocity_sq) )
  end subroutine to_sizeng  

end subroutine solution_properties

subroutine prepare_common_data(rho_0, gama_mu_0, rho_mu_0, ww_mu_0, gama_mu_1, rho_mu_1, sphi_mu_0, use_scalar)
  use eos_mod, only: n0_at_e
  use para_mod, only: wp, SDIV, MDIV, has_scalar, &
                      gama, rho, ww, sphi, energy, MB, KSCALE, C
  implicit none
  real(wp), dimension(SDIV,MDIV), intent(out) :: rho_0
  real(wp), dimension(SDIV), intent(out) :: gama_mu_0, rho_mu_0, ww_mu_0, gama_mu_1, rho_mu_1, sphi_mu_0
  logical, intent(out) :: use_scalar

  use_scalar = has_scalar

  ! Vectorized extraction of boundary values
  gama_mu_1(:) = gama(:,MDIV)
  rho_mu_1(:)  = rho (:,MDIV)
  gama_mu_0(:) = gama(:,1)
  rho_mu_0(:)  = rho (:,1)
  ww_mu_0 (:)  = ww  (:,1)
  sphi_mu_0(:) = merge( sphi(:,1), 0.0_wp, use_scalar )

  block
    integer :: s_, m_
    real(wp) :: n0_val
    do m_ = 1, MDIV; do s_ = 1, SDIV
        n0_val = n0_at_e(energy(s_,m_))
        rho_0(s_,m_) = n0_val * MB * KSCALE * C**2
    end do; end do
  end block
end subroutine prepare_common_data
  
function moment_inertia() result(val)
  use iso_fortran_env, only: error_unit
  use para_mod, only: wp, SDIV, s_gp, r_e, KAPPA, energy, pressure, &
                      gama, rho, alpha, sphi, B_coup, has_scalar, &
                      C, KSCALE, rho_uni, pi
  use nag_compat_mod, only: d02pcf
  use toolkit_mod, only: interp
  implicit none
  real(wp) :: r_in, r_surf, r_start, r_out ! in km
  integer :: leg
  integer, parameter :: neqn = 4
  real(wp) :: relerr = 1.e-8_wp, abserr = 1.e-8_wp
  integer, parameter :: exterior_doublings = 10 ! scalar tail followed out to 2**10 r_surf
  real(wp) :: val(2), ec, pc, acoup4, y(neqn), yp(neqn)
  real(wp) :: s_fail, e_fail, p_fail
  integer :: flag, step_count
  logical :: debug = .false.

  r_surf = r_e * sqrt(KAPPA) / 1.e5_wp
  r_in = r_surf * s_gp(2) / ( 1.0_wp - s_gp(2) )
  r_start = r_in
  acoup4 = exp(-sphi(1,1)**2 * B_coup) ! energy and pressure are Jordan frame
  ec = energy(1,1) / (C*C*KSCALE) * rho_uni * acoup4
  pc = pressure(1,1) / (C*C*KSCALE) * rho_uni * acoup4

  y(1) = r_in * exp((4.0_wp * alpha(2,1) + gama(2,1) - rho(2,1)) / 6.0_wp)
  y(2) = 8.0_wp * pi / 15.0_wp * y(1)**5 * (ec+pc)
  y(3) = 4.0_wp * pi / 3.0_wp * ec * y(1)**3
  y(4) = 2.0_wp

  ! y stops at the surface; with a scalar field I is reached only beyond it.
  do leg = 0, merge(exterior_doublings, 0, has_scalar)
    r_out = r_surf * 2.0_wp**leg
    flag = 1
    call d02pcf(deriv, neqn, y, yp, r_in, r_out, relerr, abserr, flag, step_count, debug)
    if (abs(flag) /= 2) exit
    if (leg == 0) val(2) = y(4)
  end do
  if (abs(flag) /= 2) then
    write(error_unit,'(A,I0)') "d02pcf failed with flag = ", flag
    select case (abs(flag))
    case (4)
      write(error_unit,'(A)') "  reason    : maximum step count reached"
    case (6)
      write(error_unit,'(A)') "  reason    : step size fell below HMIN"
    case (8)
      write(error_unit,'(A)') "  reason    : bad input"
    case default
      write(error_unit,'(A)') "  reason    : unknown failure"
    end select
    write(error_unit,'(A,1X,ES22.14)') "  t_start   :", r_start
    write(error_unit,'(A,1X,ES22.14)') "  t_fail    :", r_in
    write(error_unit,'(A,1X,ES22.14)') "  t_out     :", r_out
    write(error_unit,'(A,1X,I0)')      "  steps     :", step_count
    write(error_unit,'(A,1X,ES22.14)') "  ec        :", ec
    write(error_unit,'(A,1X,ES22.14)') "  pc        :", pc
    write(error_unit,'(A,1X,4(ES22.14,1X))') "  y         :", y
    write(error_unit,'(A,1X,4(ES22.14,1X))') "  yp        :", yp
    s_fail = r_in / (r_in + r_surf)
    call interp(s_gp, energy(:,1),   SDIV, s_fail, e_fail)
    call interp(s_gp, pressure(:,1), SDIV, s_fail, p_fail)
    e_fail = e_fail / (C*C*KSCALE) * rho_uni
    p_fail = p_fail / (C*C*KSCALE) * rho_uni
    write(error_unit,'(A,1X,ES22.14)') "  s_fail    :", s_fail
    write(error_unit,'(A,1X,ES22.14)') "  e_local   :", e_fail
    write(error_unit,'(A,1X,ES22.14)') "  p_local   :", p_fail
    error stop "moment_inertia: d02pcf failed"
  end if
  val(1) = y(2)
  !write(*,"('Double check Schwarzschild radius:',es18.9,'  ADM mass:',es18.9, '  RK45 steps :', i5)") &
  !  abs(1.0_wp-r_circ/1.e5_wp/y(1)), abs(1.0_wp-y(3)/l_uni/(mass/MSUN)), step_count

end function moment_inertia

subroutine deriv(t, y, yp)
  use precision_mod, only: wp
  use para_mod, only: SDIV, KAPPA, r_e, s_gp, &
                      gama, rho, alpha, sphi, energy, pressure, B_coup, &
                      C, KSCALE, rho_uni, pi, has_scalar
  use ad_mod, only: dual, dual_var
  use sphere_mod, only: dy_dr_is
  use toolkit_mod, only: interp, interp_dual
  implicit none
  real(wp), intent(in) :: t, y(:)
  real(wp), intent(out) :: yp(:)
  real(wp) :: gama_val, rho_val, s_h, e, p, p_code, elm, acoup4, length
  real(wp) :: dalphads, logP, dsphids, r_surf
  logical :: exterior
  type(dual) :: s_d, alpha_d, sphi_d

  length = sqrt(KAPPA) / 1.e5_wp ! code length in km
  r_surf = r_e * length
  exterior = has_scalar .and. t > r_surf
  s_h = t / ( t + r_surf )
  call interp(s_gp, gama(:,1)     , SDIV, s_h, gama_val)
  call interp(s_gp, rho(:,1)      , SDIV, s_h,  rho_val)
  call interp(s_gp, energy(:,1)   , SDIV, s_h,        e)
  call interp(s_gp, pressure(:,1) , SDIV, s_h,        p)
  s_d = dual_var(s_h)
  call interp_dual(s_gp, alpha(:,1), SDIV, s_d, alpha_d)
  call interp_dual(s_gp, sphi(:,1),  SDIV, s_d,  sphi_d)
  dalphads = alpha_d%der
  dsphids  = sphi_d%der

  logP = ( 4.0_wp * alpha_d%val + gama_val - rho_val ) / 12.0_wp

  acoup4 = merge(0.0_wp, exp(-sphi_d%val**2 * B_coup), exterior)
  e = e * acoup4 / (C*C*KSCALE) * rho_uni
  p_code = p * acoup4
  p = p_code / (C*C*KSCALE) * rho_uni

  elm = 1.0_wp / ( 1.0_wp + s_h * (1.0_wp - s_h) * dalphads )**2

  yp(1) = exp(2.0_wp * logP) * ( 1.0_wp + s_h * (1.0_wp - s_h) * dalphads )
  yp(2) = 8.0_wp / 3.0_wp * pi * y(1)**4 * (e+p) * ( 1.0_wp - 5.0_wp * y(2) / 2.0_wp / y(1)**3 + y(2)**2 / y(1)**6 ) * elm
  yp(3) = 4.0_wp * pi * y(1)**2 * e

  ! The EOS response at the local pressure: an interpolated sound speed rings at the surface.
  yp(4) = 0.0_wp
  if (.not. exterior) yp(4) = dy_dr_is(t/length, y(1)/length, y(3)/length, max(p_code, 0.0_wp), y(4)) / length

  if (has_scalar) then
    yp(2) = yp(2) + y(2) * y(1) * ( 1.0_wp - 2.0_wp * y(2) / y(1)**3 ) / yp(1)**2 &
          * ( (1.0_wp - s_h)**2 / r_surf * dsphids )**2
  endif

  yp(2) = yp(2) * yp(1)
  yp(3) = yp(3) * yp(1)
end subroutine deriv

end module analysis_mod
