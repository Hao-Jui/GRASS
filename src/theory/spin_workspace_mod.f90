module spin_workspace_mod
  use para_mod, only: wp, SDIV, MDIV, LMAX, s_pwr, &
                      s_gp, mu, sin_theta, &
                      P_2n, P1_2n_1, sin_2n_1_theta, &
                      angular_collocation, COLLOCATION_UNI, w_mu, pi
  use nag_compat_mod, only: d01gaf
  use toolkit_mod, only: gama_projection_weights
  implicit none

  real(wp) :: mphi_tran = 1.e-11_wp ! threshold to swift to massless solver
  real(wp) :: dif
  real(wp), allocatable, target :: e_gsm_cache(:,:), e_rsm_cache(:,:), e2alpha_r2_cache(:,:)
  real(wp), allocatable, target :: Acoup4_cache(:,:)
  real(wp), allocatable, target :: dg_s_cache(:,:), dg_m_cache(:,:), d2g_ss_cache(:,:), d2g_mm_cache(:,:)
  real(wp), allocatable, target :: dr_s_cache(:,:), dr_m_cache(:,:), dww_s_cache(:,:), dww_m_cache(:,:)
  real(wp), allocatable, target :: ds_s_cache(:,:), ds_m_cache(:,:)
  real(wp), allocatable, target :: mr_cache(:), besseli_cache(:,:), besselk_cache(:,:), wfac_cache(:)
  real(wp), allocatable :: s1_geom(:), s1_sq_geom(:), s1_one_minus_s_geom(:), s2_geom(:), sgp4_geom(:), m1_geom(:)
  real(wp), allocatable :: rad_inv_s1(:), rad_left_rho(:), rad_right_gama(:), rad_ratio_s(:), rad_ratio_g(:)
  real(wp), allocatable :: sin_theta_inv(:)
  real(wp), allocatable :: sgp_term_2d_cache(:,:), sin_theta_2d_cache(:,:), sgp_2d_cache(:,:)
  real(wp), allocatable :: radial_quad_weights(:)
  real(wp), allocatable :: angular_quad_weights(:)
  real(wp), allocatable, private :: projection_weight_nodes(:), gama_product_weights(:,:), psi_product_weights(:,:)
  integer, private :: projection_weight_collocation
  real(wp), allocatable :: weighted_even_basis(:,:), weighted_gama_basis(:,:), weighted_omega_basis(:,:)
  real(wp), allocatable :: weighted_psi_basis(:,:), weighted_psi_mean(:), recon_psi_basis(:,:)
  real(wp), allocatable :: recon_even_massive_basis(:,:), recon_gama_basis(:,:), recon_omega_basis(:,:)
  real(wp), allocatable :: proj_work(:,:)
  real(wp), allocatable, target :: S_metric_rho(:,:), S_metric_gama(:,:), S_metric_omega(:,:), S_metric_sphi(:,:)
  real(wp), allocatable, target :: S_metric_psi(:,:), D2_metric_psi(:,:)
  real(wp), allocatable, target :: D2_metric_rho(:,:), D2_metric_gama(:,:), D2_metric_omega(:,:), D2_metric_sphi(:,:)
  real(wp), allocatable, target :: target_rho(:,:), target_gama(:,:), target_ww(:,:), target_sphi(:,:)
  character(len=10) :: metric_method = 'Picard'
  character(len=10) :: scalar_method = 'Picard'

contains

  subroutine allocate_workspace
    real(wp), allocatable :: sgp_term_1d(:)
    real(wp) :: even_point(0:LMAX)
    integer :: n, m
    logical :: rebuild_projection_weights
    allocate(e_gsm_cache(SDIV,MDIV), e_rsm_cache(SDIV,MDIV), e2alpha_r2_cache(SDIV,MDIV))
    allocate(Acoup4_cache(SDIV,MDIV))
    allocate(dg_s_cache(SDIV,MDIV), dg_m_cache(SDIV,MDIV), d2g_ss_cache(SDIV,MDIV), d2g_mm_cache(SDIV,MDIV))
    allocate(dr_s_cache(SDIV,MDIV), dr_m_cache(SDIV,MDIV), dww_s_cache(SDIV,MDIV), dww_m_cache(SDIV,MDIV))
    allocate(ds_s_cache(SDIV,MDIV), ds_m_cache(SDIV,MDIV))
    allocate(mr_cache(SDIV), besseli_cache(LMAX+1,SDIV), besselk_cache(LMAX+1,SDIV), wfac_cache(SDIV))
    allocate(s1_geom(SDIV), s1_sq_geom(SDIV), s1_one_minus_s_geom(SDIV), s2_geom(SDIV), sgp4_geom(SDIV), m1_geom(MDIV))
    allocate(rad_inv_s1(SDIV), rad_left_rho(SDIV), rad_right_gama(SDIV), rad_ratio_s(SDIV), rad_ratio_g(SDIV))
    allocate(sin_theta_inv(MDIV))
    allocate(sgp_term_2d_cache(SDIV,MDIV), sin_theta_2d_cache(SDIV,MDIV), sgp_2d_cache(SDIV,MDIV))
    if (.not. allocated(radial_quad_weights)) allocate(radial_quad_weights(SDIV))
    if (.not. allocated(angular_quad_weights)) allocate(angular_quad_weights(MDIV))
    allocate(weighted_even_basis(MDIV,LMAX+1))
    allocate(weighted_gama_basis(MDIV,LMAX))
    allocate(weighted_omega_basis(MDIV,LMAX))
    allocate(recon_even_massive_basis(MDIV,LMAX+1))
    allocate(recon_gama_basis(MDIV,LMAX))
    allocate(recon_omega_basis(MDIV,LMAX))
    allocate(weighted_psi_basis(MDIV,LMAX), weighted_psi_mean(MDIV), recon_psi_basis(MDIV,LMAX))
    allocate(S_metric_psi(SDIV,MDIV), D2_metric_psi(SDIV,LMAX))
    allocate(proj_work(SDIV, max(1, LMAX+1)))
    allocate(target_rho(SDIV,MDIV), target_gama(SDIV,MDIV), target_ww(SDIV,MDIV), target_sphi(SDIV,MDIV))
    allocate(S_metric_rho(SDIV,MDIV), S_metric_gama(SDIV,MDIV), S_metric_omega(SDIV,MDIV), S_metric_sphi(SDIV,MDIV))
    allocate(D2_metric_rho(SDIV,LMAX+1), D2_metric_gama(SDIV,LMAX+1), D2_metric_omega(SDIV,LMAX+1), D2_metric_sphi(SDIV,LMAX+1))

    call compute_effective_d01gaf_weights(s_gp, radial_quad_weights)
    if (angular_collocation /= COLLOCATION_UNI) then
      angular_quad_weights = w_mu
    else
      call compute_effective_d01gaf_weights(mu, angular_quad_weights)
    end if
    wfac_cache = 1._wp / (1._wp - s_gp)**2
    s1_geom = s_gp * (1._wp - s_gp)
    s1_sq_geom = s1_geom**2
    s1_one_minus_s_geom = s1_geom * (1._wp - s_gp)
    s2_geom = (s_gp / (1._wp - s_gp))**2
    sgp4_geom = s_gp**4
    m1_geom = 1._wp - mu**2
    rad_inv_s1(2:) = real(s_pwr, wp) / (s_gp(2:) * (1._wp - s_gp(2:)))
    rad_left_rho(2:) = real(s_pwr, wp) * s_gp(2:)**(s_pwr - 1) / (1._wp - s_gp(2:))**(s_pwr + 1)
    rad_right_gama(2:) = real(s_pwr, wp) * s_gp(2:)**(2 * s_pwr - 1) / (1._wp - s_gp(2:))**(2 * s_pwr + 1)
    rad_ratio_s(2:) = ((1._wp - s_gp(2:)) / s_gp(2:))**s_pwr
    rad_ratio_g(2:) = ((1._wp - s_gp(2:)) / s_gp(2:))**(2 * s_pwr)
    sin_theta_inv = 0._wp
    where (sin_theta > 1.e-12_wp) sin_theta_inv = 1._wp / sin_theta
    allocate(sgp_term_1d(SDIV))
    sgp_term_1d = s_gp / (1._wp - s_gp)
    sgp_term_2d_cache = spread(sgp_term_1d, 2, MDIV)
    sin_theta_2d_cache = spread(sin_theta, 1, SDIV)
    sgp_2d_cache = spread(s_gp, 2, MDIV)
    deallocate(sgp_term_1d)
    weighted_even_basis = spread(angular_quad_weights, 2, LMAX+1) * P_2n
    do n = 0, LMAX
      recon_even_massive_basis(:,n+1) = real(4*n+1, wp) * P_2n(:,n+1)
    end do
    if (LMAX > 0) then
      rebuild_projection_weights = .true.
      if (allocated(projection_weight_nodes)) then
        if (size(projection_weight_nodes) == MDIV .and. projection_weight_collocation == angular_collocation) &
          rebuild_projection_weights = any(projection_weight_nodes /= mu)
      end if
      if (rebuild_projection_weights) then
        if (allocated(gama_product_weights)) deallocate(gama_product_weights, psi_product_weights)
        allocate(gama_product_weights(MDIV,LMAX), psi_product_weights(MDIV,LMAX+1))
        if (angular_collocation == COLLOCATION_UNI) then
          gama_product_weights = spread(angular_quad_weights, 2, LMAX) * sin_2n_1_theta
          ! dtheta is singular in mu at the pole, and the global interpolant is unstable on uniform nodes.
          call gama_projection_weights(mu, LMAX+1, psi_product_weights, cosine=.true., stencil=4)
        else
          call gama_projection_weights(mu, LMAX, gama_product_weights)
          call gama_projection_weights(mu, LMAX+1, psi_product_weights, cosine=.true.)
        end if
        projection_weight_nodes = mu
        projection_weight_collocation = angular_collocation
      end if
      weighted_gama_basis = gama_product_weights
      weighted_psi_mean = psi_product_weights(:,1)
      weighted_psi_basis = psi_product_weights(:,2:)
      weighted_omega_basis = spread(angular_quad_weights * sin_theta, 2, LMAX) * P1_2n_1(:,2:LMAX+1)
      do m = 1, MDIV
        call reconstruction_basis_at(mu(m), even_point, recon_gama_basis(m,:), recon_omega_basis(m,:), &
          recon_psi_basis(m,:))
      end do
    end if
  end subroutine allocate_workspace

  subroutine deallocate_workspace
    deallocate(e_gsm_cache, e_rsm_cache, e2alpha_r2_cache)
    deallocate(Acoup4_cache)
    deallocate(dg_s_cache, dg_m_cache, d2g_ss_cache, d2g_mm_cache)
    deallocate(dr_s_cache, dr_m_cache, dww_s_cache, dww_m_cache)
    deallocate(ds_s_cache, ds_m_cache)
    deallocate(mr_cache, besseli_cache, besselk_cache, wfac_cache)
    deallocate(s1_geom, s1_sq_geom, s1_one_minus_s_geom, s2_geom, sgp4_geom, m1_geom)
    deallocate(rad_inv_s1, rad_left_rho, rad_right_gama, rad_ratio_s, rad_ratio_g)
    deallocate(sin_theta_inv)
    deallocate(sgp_term_2d_cache, sin_theta_2d_cache, sgp_2d_cache)
    deallocate(weighted_even_basis, weighted_gama_basis, weighted_omega_basis)
    deallocate(recon_even_massive_basis, recon_gama_basis, recon_omega_basis)
    deallocate(weighted_psi_basis, weighted_psi_mean, recon_psi_basis, S_metric_psi, D2_metric_psi)
    deallocate(proj_work)
    deallocate(target_rho, target_gama, target_ww, target_sphi)
    deallocate(S_metric_rho, S_metric_gama, S_metric_omega, S_metric_sphi)
    deallocate(D2_metric_rho, D2_metric_gama, D2_metric_omega, D2_metric_sphi)
  end subroutine deallocate_workspace

  ! The reconstruction functions of the multipoles at mu: P_2n (n = 0..LMAX), and for n = 1..LMAX the gama basis
  ! sin((2n-1) theta)/((2n-1) sin theta), the omega basis -P^1_{2n-1}/(2n (2n-1) sin theta) (1 and 1/2 on the axis)
  ! and the psi basis, (4/pi) of the cosine projection times -1/(4n) of the Green kernel with the axis value removed.
  ! Optional even_d, gama_d, omega_d, psi_d(:,k): the k-th mu-derivative (k = 1, 2) of each basis, from the
  ! polynomial forms P_2n, U_(2n-2)/(2n-1), P'_(2n-1)/(2n(2n-1)), -(T_2n-1)/(pi n) and their three-term
  ! recurrences (wolfram/green_jets/angular_basis_jets.wls); regular on the axis.
  subroutine reconstruction_basis_at(mu_point, even, gama_basis, omega_basis, psi_basis, even_d, gama_d, omega_d, psi_d)
    use toolkit_mod, only: legendre, plgndr
    real(wp), intent(in) :: mu_point
    real(wp), intent(out) :: even(0:LMAX), gama_basis(:), omega_basis(:), psi_basis(:)
    real(wp), intent(out), optional :: even_d(0:,:), gama_d(:,:), omega_d(:,:), psi_d(:,:)
    real(wp) :: sin_point, theta, sin_inv
    real(wp) :: leg(0:3,0:2*LMAX), cheb(0:2,0:2*LMAX)
    integer :: n, l

    if (present(even_d)) then
      ! leg(k,l): k-th derivative of P_l; cheb(k,l): k-th derivative of U_l.
      leg = 0._wp; cheb = 0._wp
      leg(0,0) = 1._wp; leg(0,1) = mu_point; leg(1,1) = 1._wp
      cheb(0,0) = 1._wp; cheb(0,1) = 2._wp*mu_point; cheb(1,1) = 2._wp
      do l = 1, 2*LMAX-1
        leg(0,l+1) = (real(2*l+1,wp)*mu_point*leg(0,l)-real(l,wp)*leg(0,l-1))/real(l+1,wp)
        leg(1:3,l+1) = leg(1:3,l-1)+real(2*l+1,wp)*leg(0:2,l)
        cheb(0,l+1) = 2._wp*mu_point*cheb(0,l)-cheb(0,l-1)
        cheb(1,l+1) = 2._wp*cheb(0,l)+2._wp*mu_point*cheb(1,l)-cheb(1,l-1)
        cheb(2,l+1) = 4._wp*cheb(1,l)+2._wp*mu_point*cheb(2,l)-cheb(2,l-1)
      end do
      do n = 0, LMAX
        even_d(n,:) = leg(1:2,2*n)
      end do
      do n = 1, LMAX
        gama_d(n,:) = cheb(1:2,2*n-2)/real(2*n-1,wp)
        omega_d(n,:) = leg(2:3,2*n-1)/real(2*n*(2*n-1),wp)
        ! T_2n' = 2n U_(2n-1), T_2n'' = 2n U_(2n-1)'.
        psi_d(n,:) = -real(2*n,wp)*cheb(0:1,2*n-1)/(pi*real(n,wp))
      end do
    end if

    sin_point = sqrt(1.0_wp - mu_point**2)
    theta = asin(sin_point)
    sin_inv = 0._wp
    if (sin_point > 1.e-12_wp) sin_inv = 1._wp / sin_point
    do n = 0, LMAX
      even(n) = legendre(2*n, mu_point)
    end do
    do n = 1, LMAX
      psi_basis(n) = -(cos(real(2*n, wp) * acos(mu_point)) - 1._wp) / (pi * real(n, wp))
      if (sin_inv == 0._wp) then
        gama_basis(n) = 1._wp
        omega_basis(n) = 0.5_wp
      else
        gama_basis(n) = 1._wp
        if (n > 1) gama_basis(n) = sin(real(2*n - 1, wp) * theta) * sin_inv / real(2*n-1, wp)
        omega_basis(n) = -plgndr(2*n - 1, 1, mu_point) * sin_inv / real(2*n*(2*n-1), wp)
      end if
    end do
  end subroutine reconstruction_basis_at

  subroutine compute_effective_d01gaf_weights(x, w)
    real(wp), intent(in) :: x(:)
    real(wp), intent(out) :: w(:)
    real(wp), allocatable :: basis(:)
    real(wp) :: ans, er
    integer :: i, ifail, n

    n = size(x)
    if (size(w) /= n) stop "compute_effective_d01gaf_weights: size mismatch"

    allocate(basis(n))
    basis = 0._wp

    do i = 1, n
      basis(i) = 1._wp
      call d01gaf(x, basis, n, ans, er, ifail)
      if (ifail /= 0) stop "compute_effective_d01gaf_weights: d01gaf failed"
      w(i) = ans
      basis(i) = 0._wp
    end do

    deallocate(basis)
  end subroutine compute_effective_d01gaf_weights

end module spin_workspace_mod
