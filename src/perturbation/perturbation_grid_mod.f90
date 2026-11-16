module perturbation_grid_mod
  ! Grid, derivative matrices, field jets, band solve and surface-fitted quadrature shared by the neutral and QNM solvers.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_LINEAR_FAILURE
  use spectral_hub_mod, only: gauss_legendre, barycentric_diff_matrices
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use regrid_mod, only: regrid_fields
  use toolkit_mod, only: integrate_profiles
  use lapack_interfaces_mod, only: dgbtrf, dgbtrs, dgbmv, dgbcon
  implicit none
  private
  public :: stationary_grid, prepare_stationary_grid, angular_derivative_matrices, field_jets, &
    solve_band_system, surface_fitted_quadrature, uniform_background_enthalpy

  type stationary_grid
    real(wp), allocatable :: r(:), mu(:)
  end type stationary_grid

contains

  ! Surface-fitted quadrature of the uniformly rotating fluid: on each ray mu(j) the surface s_*
  ! where the first integral reaches enthalpy_min, Gauss-Legendre nodes x(i,j) = s_* gx(i) for
  ! i <= size(s) and the surface node x(size(s)+1,j) = s_*; interpolated background jets q, EOS state
  ! at the first-integral enthalpy (log_enthalpy, bounded below by the surface) and volume weights
  ! (northern half, azimuth included).
  subroutine surface_fitted_quadrature(s, mu, wm, potentials, x, q, e, p, cs2, volume, log_enthalpy, density_response)
    use para_mod, only: r_e, Omega_e, enthalpy_min
    use toolkit_mod, only: interp
    use brent_mod, only: brent_core
    use eos_mod, only: pe_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    real(wp), intent(in) :: s(:), mu(:), wm(:), potentials(:,:,:,:)
    real(wp), allocatable, intent(out) :: x(:,:), q(:,:,:,:), e(:,:), p(:,:), cs2(:,:), volume(:,:)
    real(wp), allocatable, intent(out), optional :: log_enthalpy(:,:)
    real(wp), allocatable, intent(out), optional :: density_response(:,:)
    type(dual) :: p_dual
    real(wp), allocatable :: gx(:), gw(:)
    real(wp) :: s_surface, rr, log_h, guess
    integer :: ns, nm, i, j, a, b, last_fluid

    ns = size(s)
    nm = size(mu)
    allocate(gx(ns), gw(ns), x(ns+1,nm), q(4,6,ns+1,nm), e(ns+1,nm), p(ns+1,nm), cs2(ns+1,nm), volume(ns,nm))
    if (present(log_enthalpy)) allocate(log_enthalpy(ns+1,nm))
    if (present(density_response)) allocate(density_response(ns+1,nm))
    call gauss_legendre(ns, gx, gw)
    do j = 1, nm
      last_fluid = 1
      do i = 2, ns
        call surface_enthalpy(s(i), log_h)
        if (log_h <= 0._wp) exit
        last_fluid = i
      end do
      guess = 0.5_wp*(s(last_fluid)+s(min(last_fluid+1, ns)))
      call brent_core(guess, 1.01_wp, 1.01_wp, 1.e-12_wp, s_surface, surface_enthalpy)
      do i = 1, ns+1
        x(i,j) = s_surface
        if (i <= ns) x(i,j) = s_surface*gx(i)
        rr = r_e*x(i,j)/(1._wp-x(i,j))
        do a = 1, 4
          do b = 1, 6
            call interp(s, potentials(a,b,:,j), ns, x(i,j), q(a,b,i,j))
          end do
        end do
        log_h = max(enthalpy_min, uniform_background_enthalpy(rr, mu(j), q(:,1,i,j)))
        if (i == ns+1) log_h = enthalpy_min
        if (present(log_enthalpy)) log_enthalpy(i,j) = log_h
        if (present(density_response)) then
          call pe_at_h(log_h, p(i,j), e(i,j), density_response=density_response(i,j))
        else
          call pe_at_h(log_h, p(i,j), e(i,j))
        end if
        p_dual = p_at_e_dual(dual_var(e(i,j)))
        cs2(i,j) = p_dual%der
        if (i <= ns) volume(i,j) = 2._wp*acos(-1._wp)*exp(q(1,1,i,j)+2._wp*q(3,1,i,j))*rr**2* &
          r_e/(1._wp-x(i,j))**2*s_surface*gw(i)*wm(j)
      end do
    end do
  contains
    subroutine surface_enthalpy(x, fx)
      real(wp), intent(in) :: x
      real(wp), intent(out) :: fx
      real(wp) :: v(4), rr, norm_u
      integer :: a

      do a = 1, 4
        call interp(s, potentials(a,1,:,j), ns, x, v(a))
      end do
      rr = r_e*x/(1._wp-x)
      norm_u = exp(v(1)+v(2))-rr**2*(1._wp-mu(j)**2)*exp(v(1)-v(2))*(Omega_e-v(4))**2
      fx = -1._wp
      if (norm_u > 0._wp) fx = uniform_background_enthalpy(rr, mu(j), v)-enthalpy_min
    end subroutine surface_enthalpy
  end subroutine surface_fitted_quadrature

  real(wp) function uniform_background_enthalpy(r, mu, potential) result(h)
    use para_mod, only: h_center, gama, rho, Omega_e
    use spin_updates_mod, only: barotropic_enthalpy
    real(wp), intent(in) :: r, mu, potential(4)
    real(wp) :: velocity_sq

    velocity_sq = (Omega_e-potential(4))**2*r*r*(1._wp-mu*mu)*exp(-2._wp*potential(2))
    h = barotropic_enthalpy(h_center, gama(1,1)+rho(1,1)-potential(1)-potential(2), velocity_sq)
  end function uniform_background_enthalpy

  subroutine prepare_stationary_grid(m_mode, n_s, n_mu, s, result, wm, ws, identity, &
      Dr, Drr, Dt, Dtt, Dt0, Dtt0, radial_scale, potentials, radial_reach, band, static_boundary)
    use para_mod, only: SDIV, MDIV, s_gp, background_mu => mu, r_e, gama, rho, alpha, ww
    integer, intent(in) :: m_mode, n_s, n_mu
    ! Keep the base fused 1-mu**2 evaluation; reusing its rounded square changes mode bytes.
    class(stationary_grid), volatile, intent(inout) :: result
    real(wp), allocatable, intent(out) :: s(:), wm(:), ws(:), identity(:,:)
    real(wp), allocatable, intent(out) :: Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:)
    real(wp), allocatable, intent(out) :: radial_scale(:), potentials(:,:,:,:)
    integer, intent(out) :: radial_reach, band
    real(wp), allocatable :: gx(:), gw(:), old_fields(:,:,:), background(:,:,:), jets(:,:,:)
    logical, intent(in), optional :: static_boundary
    integer :: i, ii, field, last_i

    allocate(s(n_s), gx(2*n_mu), gw(2*n_mu), wm(n_mu), ws(n_s), identity(n_s,n_s), &
      Dr(n_s,n_s), Drr(n_s,n_s), Dt(n_mu,n_mu), Dtt(n_mu,n_mu), &
      Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu), radial_scale(n_s))
    s = s_gp(:n_s)
    allocate(result%r(n_s), result%mu(n_mu))
    result%r = r_e*s/(1._wp-s)
    call gauss_legendre(2*n_mu, gx, gw)
    result%mu = 2._wp*gx(n_mu+1:)-1._wp
    wm = 2._wp*gw(n_mu+1:)
    call angular_derivative_matrices(result, m_mode, 0, Dt0, Dtt0, Dt, Dtt)
    identity = 0._wp
    do i = 1, n_s
      identity(i,i) = 1._wp
    end do
    call integrate_profiles(s, identity, ws)
    do i = 1, n_s
      call deriv_s_and_ss_1d(identity(:,i), Dr(:,i), Drr(:,i))
    end do
    do i = 1, n_s
      radial_scale(i) = (1._wp-s(i))**2/r_e
      Drr(i,:) = radial_scale(i)**2*Drr(i,:)-2._wp*(1._wp-s(i))**3/r_e**2*Dr(i,:)
      Dr(i,:) = radial_scale(i)*Dr(i,:)
    end do
    radial_reach = 0
    last_i = n_s-1
    if (present(static_boundary)) then
      if (static_boundary) last_i = n_s
    end if
    do ii = 2, last_i
      do i = 2, last_i
        if (Dr(i,ii) /= 0._wp .or. Drr(i,ii) /= 0._wp) radial_reach = max(radial_reach, abs(i-ii))
      end do
    end do
    band = 2*((radial_reach+1)*n_mu-1)+1
    allocate(old_fields(4,SDIV,MDIV))
    old_fields(1,:,:) = gama
    old_fields(2,:,:) = rho
    old_fields(3,:,:) = alpha
    old_fields(4,:,:) = ww
    call regrid_fields(old_fields, s_gp, background_mu, s, result%mu, 2, background)
    deallocate(old_fields)
    allocate(potentials(4,6,n_s,n_mu))
    do field = 1, 4
      call field_jets(background(field,:,:), Dr, Drr, Dt0, Dtt0, jets)
      potentials(field,:,:,:) = jets
    end do
  end subroutine prepare_stationary_grid

  ! theta-derivative matrices on the grid's mu nodes for sin^exponent(theta) mu^parity G(mu^2) (Dt, Dtt)
  ! and for G(mu^2) (Dt0, Dtt0).
  subroutine angular_derivative_matrices(grid, exponent, parity, Dt0, Dtt0, Dt, Dtt)
    ! Volatile (which forbids intent(in)) keeps the base fused 1-mu**2 evaluation; reusing its rounded
    ! square changes mode bytes.
    class(stationary_grid), volatile, intent(inout) :: grid
    integer, intent(in) :: exponent, parity
    real(wp), intent(out) :: Dt0(:,:), Dtt0(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable :: Dz(:,:), Dzz(:,:)
    real(wp) :: sn, theta_factor
    integer :: j, k, n_mu

    if (exponent < 0 .or. parity < 0 .or. parity > 1) error stop 'angular_derivative_matrices: invalid power'
    n_mu = size(grid%mu)
    allocate(Dz(n_mu,n_mu), Dzz(n_mu,n_mu))
    call barycentric_diff_matrices(grid%mu**2, Dz, Dzz)
    do j = 1, n_mu
      sn = sqrt(1._wp-grid%mu(j)**2)
      Dt0(j,:) = -2._wp*sn*grid%mu(j)*Dz(j,:)
      Dtt0(j,:) = 4._wp*sn**2*grid%mu(j)**2*Dzz(j,:)+ &
        (2._wp-4._wp*grid%mu(j)**2)*Dz(j,:)
      Dt(j,:) = Dt0(j,:)
      Dtt(j,:) = Dtt0(j,:)
      if (parity == 1) then
        ! (mu G)' = mu G'-sn G and (mu G)'' = mu G''-2 sn G'-mu G on node values mu G.
        Dt(j,:) = grid%mu(j)*Dt0(j,:)/grid%mu
        Dtt(j,:) = (grid%mu(j)*Dtt0(j,:)-2._wp*sn*Dt0(j,:))/grid%mu
        Dt(j,j) = Dt(j,j)-sn/grid%mu(j)
        Dtt(j,j) = Dtt(j,j)-1._wp
      end if
      Dtt(j,:) = Dtt(j,:)+2._wp*exponent*grid%mu(j)/sn*Dt(j,:)
      Dt(j,j) = Dt(j,j)+exponent*grid%mu(j)/sn
      Dtt(j,j) = Dtt(j,j)+exponent*(exponent-1)*grid%mu(j)**2/sn**2-exponent
      do k = 1, n_mu
        theta_factor = (sn/sqrt(1._wp-grid%mu(k)**2))**exponent
        Dt(j,k) = Dt(j,k)*theta_factor
        Dtt(j,k) = Dtt(j,k)*theta_factor
      end do
    end do
  end subroutine angular_derivative_matrices

  subroutine solve_band_system(matrix, row_scale, band, rhs, metric_residual, status, factorizations, rcond, &
      min_rcond)
    real(wp), intent(inout) :: matrix(:,:), rhs(:,:)
    real(wp), intent(in) :: row_scale(:)
    integer, intent(in) :: band
    real(wp), intent(out) :: metric_residual
    integer, intent(out) :: status, factorizations
    real(wp), intent(out), optional :: rcond
    real(wp), intent(in), optional :: min_rcond
    real(wp), allocatable :: factors(:,:), original_rhs(:,:), work(:)
    integer, allocatable :: piv(:), iwork(:)
    real(wp) :: rhs_norm, anorm
    integer :: n, nt, k, row, col, info

    factorizations = 0
    metric_residual = huge(1._wp)
    if (present(rcond)) rcond = 0._wp
    n = size(matrix,2); nt = size(rhs,2)
    allocate(factors(3*band+1,n), piv(n))
    status = NEUTRAL_LINEAR_FAILURE
    if (.not. all(ieee_is_finite(matrix)) .or. .not. all(ieee_is_finite(rhs))) return
    do row = 1, n
      if (row_scale(row) <= tiny(1._wp)) return
      rhs(row,:) = rhs(row,:)/row_scale(row)
    end do
    do col = 1, n
      do row = max(1, col-band), min(n, col+band)
        matrix(band+1+row-col,col) = matrix(band+1+row-col,col)/row_scale(row)
      end do
    end do
    factors = 0._wp
    factors(band+1:,:) = matrix
    call dgbtrf(n, n, band, band, factors, 3*band+1, piv, info)
    factorizations = 1
    if (info /= 0) return
    if (present(rcond)) then
      allocate(work(3*n), iwork(n))
      anorm = maxval(sum(abs(matrix),dim=1))
      call dgbcon('1', n, band, band, factors, 3*band+1, piv, anorm, rcond, work, iwork, info)
      if (info /= 0 .or. .not. ieee_is_finite(rcond)) return
      if (rcond < 64._wp*epsilon(1._wp)) return
      if (present(min_rcond)) then
        if (rcond < min_rcond) return
      end if
    end if
    original_rhs = rhs
    rhs_norm = norm2(original_rhs)
    call dgbtrs('N', n, band, band, nt, factors, 3*band+1, piv, rhs, n, info)
    if (info /= 0 .or. .not. all(ieee_is_finite(rhs))) return
    do k = 1, nt
      call dgbmv('N', n, n, band, band, 1._wp, matrix, 2*band+1, rhs(:,k), 1, -1._wp, original_rhs(:,k), 1)
    end do
    metric_residual = norm2(original_rhs)/max(rhs_norm, tiny(1._wp))
    status = NEUTRAL_OK
  end subroutine solve_band_system

  subroutine field_jets(f, Dr, Drr, Dt, Dtt, jets)
    real(wp), intent(in) :: f(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable, intent(out) :: jets(:,:,:)

    allocate(jets(6,size(f,1),size(f,2)))
    jets(1,:,:) = f
    jets(2,:,:) = matmul(Dr, f)
    jets(3,:,:) = matmul(f, transpose(Dt))
    jets(4,:,:) = matmul(Drr, f)
    jets(5,:,:) = matmul(Dr, jets(3,:,:))
    jets(6,:,:) = matmul(f, transpose(Dtt))
  end subroutine field_jets
end module perturbation_grid_mod
