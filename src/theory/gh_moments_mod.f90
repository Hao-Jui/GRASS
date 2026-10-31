! Binding only: the extraction and moment conversion are implemented in C++.
module gh_moments_mod
  use iso_c_binding, only: c_int, c_double
  use precision_mod, only: wp
  implicit none
  private
  public :: extract_gh_moments
  interface
    integer(c_int) function grass_gh_moments(n, modes, power, re, mass, s, rho, omega, gamma, &
        rmin, rmax, degree, moments, spread, coefficients, nodes) bind(C)
      import c_int, c_double
      integer(c_int), value :: n, modes, power, degree
      real(c_double), value :: re, mass, rmin, rmax
      real(c_double), intent(in) :: s(*), rho(*), omega(*), gamma(*)
      real(c_double), intent(out) :: moments(3), spread(3), coefficients(7)
      integer(c_int), intent(out) :: nodes
    end function
  end interface
contains
  subroutine extract_gh_moments(s, rho, omega, gamma)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use para_mod, only: r_e, mass, G, C, KAPPA, s_pwr, sphi, M2, S3, M4, &
      gh_status, gh_nodes, gh_spread, gh_coefficients, gh_fit_rmin, gh_fit_rmax, gh_fit_degree
    real(wp), intent(in) :: s(:), rho(:,:), omega(:,:), gamma(:,:)
    real(c_double) :: moments(3), spread(3), coefficients(7)
    integer(c_int) :: status, nodes
    gh_status = 6
    gh_nodes = 0
    gh_spread = ieee_value(0._wp, ieee_quiet_nan)
    gh_coefficients = ieee_value(0._wp, ieee_quiet_nan)
    M2 = ieee_value(0._wp, ieee_quiet_nan)
    S3 = M2
    M4 = M2
    ! The conversion assumes a vacuum GR exterior; nonzero scalar fields need
    ! the corresponding scalar-tensor multipole identities.
    if (any(sphi /= 0._wp)) return
    status = grass_gh_moments(int(size(s),c_int), int(size(rho,2),c_int), int(s_pwr,c_int), &
      real(r_e,c_double), real(G*mass/(C*C*sqrt(KAPPA)),c_double), &
      real(s,c_double), real(rho,c_double), real(omega,c_double), real(gamma,c_double), &
      real(gh_fit_rmin,c_double), real(gh_fit_rmax,c_double), int(gh_fit_degree,c_int), &
      moments, spread, coefficients, nodes)
    gh_status = status
    gh_nodes = nodes
    if (status /= 0) return
    M2 = real(moments(1),wp)
    S3 = real(moments(2),wp)
    M4 = real(moments(3),wp)
    gh_spread = real(spread,wp)
    gh_coefficients = real(coefficients,wp)
  end subroutine
end module
