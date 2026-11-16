! DISPOSABLE evidence tool (stage 3a reference): TOV + Chandrasekhar (1964) radial pulsation by
! two-sided RK4 shooting, analytic N=1 polytrope p = K rho^2, e = rho + p in GRASS code units
! (G = c = 1, length sqrt(1e-15 c^2/G) cm), K = GRASS tail K of neutral_N1_K100.
! Equation (records/qnm/m0_general_omega_limits.md:34-37): (P z')' + (Q + s2 W) z = 0.
! Outward branch in u = sqrt(eta_c - eta), inward branch in t = ln(eta), eta = ln h; match at eta_c/2.
! Usage: chandrasekhar modes <e_c> <nsteps> | chandrasekhar maxcheck <nsteps>
program chandrasekhar
  use, intrinsic :: iso_c_binding, only: c_double
  implicit none
  interface
    real(c_double) function expm1(x) bind(C, name="expm1")
      import :: c_double
      real(c_double), value :: x
    end function expm1
    real(c_double) function log1p(x) bind(C, name="log1p")
      import :: c_double
      real(c_double), value :: x
    end function log1p
  end interface
  integer, parameter :: dp = kind(1.d0)
  real(dp), parameter :: K = 1.61930346700113859e-1_dp, PI = acos(-1._dp)
  real(dp), parameter :: C_CGS = 2.99792458e10_dp, G_CGS = 6.67408e-8_dp
  real(dp), parameter :: ETA0 = 1.e-10_dp
  real(dp) :: ec, eta_c, eta_m, mass, radius, nu_s, s2_now
  logical :: tov_now
  integer :: nsteps
  character(len=32) :: mode, arg

  call get_command_argument(1, mode)
  if (trim(mode) == 'modes') then
    call get_command_argument(2, arg); read(arg,*) ec
    call get_command_argument(3, arg); read(arg,*) nsteps
    call report_modes(ec)
  else
    call get_command_argument(2, arg); read(arg,*) nsteps
    call max_check()
  end if

contains

  subroutine eos(eta, rho, p, e)
    real(dp), intent(in) :: eta
    real(dp), intent(out) :: rho, p, e
    rho = expm1(eta)/(2._dp*K)
    p = K*rho*rho
    e = rho+p
  end subroutine eos

  ! TOV derivatives with respect to eta of (R, m).
  subroutine tov(eta, y, dy)
    real(dp), intent(in) :: eta, y(2)
    real(dp), intent(out) :: dy(2)
    real(dp) :: rho, p, e
    call eos(eta, rho, p, e)
    dy(1) = -y(1)*(y(1)-2._dp*y(2))/(y(2)+4._dp*PI*y(1)**3*p)
    dy(2) = 4._dp*PI*y(1)**2*e*dy(1)
  end subroutine tov

  ! Pulsation coefficients P, Q, W at (eta, R, m); needs nu_s.
  subroutine coefficients(eta, r, m, cp, cq, cw)
    real(dp), intent(in) :: eta, r, m
    real(dp), intent(out) :: cp, cq, cw
    real(dp) :: rho, p, e, f, el, nu, dnu, dpr
    call eos(eta, rho, p, e)
    f = 1._dp-2._dp*m/r
    el = 1._dp/sqrt(f)
    nu = nu_s-eta
    dnu = (m+4._dp*PI*r**3*p)/(r*r*f)
    dpr = -(e+p)*dnu
    cp = 2._dp*p*el*exp(3._dp*nu)/r**2
    cq = el*exp(3._dp*nu)/r**2*(dpr**2/(e+p)-4._dp*dpr/r-8._dp*PI*p*(e+p)/f)
    cw = (e+p)*el**3*exp(nu)/r**2
  end subroutine coefficients

  ! d/deta of (R, m, z, Y = P z').
  subroutine full(eta, y, s2, dy)
    real(dp), intent(in) :: eta, y(4), s2
    real(dp), intent(out) :: dy(4)
    real(dp) :: cp, cq, cw
    call tov(eta, y(1:2), dy(1:2))
    call coefficients(eta, y(1), y(2), cp, cq, cw)
    dy(3) = dy(1)*y(4)/cp
    dy(4) = -dy(1)*(cq+s2*cw)*y(3)
  end subroutine full

  ! Centre start at eta = eta_c - u0^2 (series), then RK4 in u to eta_m. Returns (R, m, z, Y); counts z nodes.
  subroutine outward(s2, y, nodes, tov_only)
    real(dp), intent(in) :: s2
    real(dp), intent(out) :: y(4)
    integer, intent(out) :: nodes
    logical, intent(in) :: tov_only
    real(dp) :: u, du, u0, um, k1(4), k2(4), k3(4), k4(4), rho, p, e, cp, cq, cw, z_old
    integer :: i
    call eos(eta_c, rho, p, e)
    u0 = 1.e-4_dp*sqrt(eta_c)
    y(1) = u0*sqrt(3._dp/(2._dp*PI*(e+3._dp*p)))
    y(2) = 4._dp*PI/3._dp*e*y(1)**3
    y(3) = y(1)**3
    y(4) = 0._dp
    if (.not. tov_only) then
      call coefficients(eta_c-u0**2, y(1), y(2), cp, cq, cw)
      y(4) = cp*3._dp*y(1)**2
    end if
    s2_now = s2; tov_now = tov_only
    um = sqrt(eta_c-eta_m)
    du = (um-u0)/nsteps
    u = u0; nodes = 0
    do i = 1, nsteps
      z_old = y(3)
      call rhs_u(u, y, k1)
      call rhs_u(u+0.5_dp*du, y+0.5_dp*du*k1, k2)
      call rhs_u(u+0.5_dp*du, y+0.5_dp*du*k2, k3)
      call rhs_u(u+du, y+du*k3, k4)
      y = y+du*(k1+2._dp*k2+2._dp*k3+k4)/6._dp
      u = u+du
      if (z_old*y(3) < 0._dp) nodes = nodes+1
    end do
  end subroutine outward

  subroutine rhs_u(uu, yy, dy)
    real(dp), intent(in) :: uu, yy(4)
    real(dp), intent(out) :: dy(4)
    if (tov_now) then
      call tov(eta_c-uu*uu, yy(1:2), dy(1:2)); dy(3:4) = 0._dp
    else
      call full(eta_c-uu*uu, yy, s2_now, dy)
    end if
    dy = -2._dp*uu*dy
  end subroutine rhs_u

  ! RK4 in t = ln(eta) from t_a to t_b with (R, m[, z, Y]).
  subroutine log_branch(ta, tb, s2, y, nodes, tov_only)
    real(dp), intent(in) :: ta, tb, s2
    real(dp), intent(inout) :: y(4)
    integer, intent(out) :: nodes
    logical, intent(in) :: tov_only
    real(dp) :: t, dt, k1(4), k2(4), k3(4), k4(4), z_old
    integer :: i
    s2_now = s2; tov_now = tov_only
    dt = (tb-ta)/nsteps
    t = ta; nodes = 0
    do i = 1, nsteps
      z_old = y(3)
      call rhs_t(t, y, k1)
      call rhs_t(t+0.5_dp*dt, y+0.5_dp*dt*k1, k2)
      call rhs_t(t+0.5_dp*dt, y+0.5_dp*dt*k2, k3)
      call rhs_t(t+dt, y+dt*k3, k4)
      y = y+dt*(k1+2._dp*k2+2._dp*k3+k4)/6._dp
      t = t+dt
      if (z_old*y(3) < 0._dp) nodes = nodes+1
    end do
  end subroutine log_branch

  subroutine rhs_t(tt, yy, dy)
    real(dp), intent(in) :: tt, yy(4)
    real(dp), intent(out) :: dy(4)
    if (tov_now) then
      call tov(exp(tt), yy(1:2), dy(1:2)); dy(3:4) = 0._dp
    else
      call full(exp(tt), yy, s2_now, dy)
    end if
    dy = exp(tt)*dy
  end subroutine rhs_t

  ! Equilibrium for ec: mass, radius, nu_s, and the TOV state at eta0 (surface start).
  subroutine equilibrium(e_c, surface_state)
    real(dp), intent(in) :: e_c
    real(dp), intent(out) :: surface_state(2)
    real(dp) :: y(4), rho_c
    integer :: nodes
    ec = e_c
    rho_c = (-1._dp+sqrt(1._dp+4._dp*K*ec))/(2._dp*K)
    eta_c = log1p(2._dp*K*rho_c)
    eta_m = 0.5_dp*eta_c
    call outward(0._dp, y, nodes, .true.)
    call log_branch(log(eta_m), log(ETA0), 0._dp, y, nodes, .true.)
    surface_state = y(1:2)
    ! Remaining eta0 to 0: linear in eta (finite TOV derivatives at the surface).
    radius = y(1); mass = y(2)
    block
      real(dp) :: dy(2)
      call tov(ETA0, y(1:2), dy)
      radius = y(1)-ETA0*dy(1); mass = y(2)-ETA0*dy(2)
    end block
    nu_s = 0.5_dp*log(1._dp-2._dp*mass/radius)
  end subroutine equilibrium

  ! Wronskian mismatch at eta_m; returns node counts of both branches.
  real(dp) function mismatch(s2, surface_state, nodes)
    real(dp), intent(in) :: s2, surface_state(2)
    integer, intent(out) :: nodes
    real(dp) :: yo(4), yi(4), cp, cq, cw, dy(2), d1
    integer :: no, ni
    call outward(s2, yo, no, .false.)
    yi(1:2) = surface_state
    call coefficients(ETA0, yi(1), yi(2), cp, cq, cw)
    call tov(ETA0, yi(1:2), dy)
    d1 = -(cq+s2*cw)*ETA0*dy(1)**2/(2._dp*cp)
    yi(3) = 1._dp+d1*ETA0
    yi(4) = cp*d1/dy(1)
    call log_branch(log(ETA0), log(eta_m), s2, yi, ni, .false.)
    mismatch = (yo(3)*yi(4)-yi(3)*yo(4))/(abs(yo(3)*yi(4))+abs(yi(3)*yo(4)))
    nodes = no+ni
  end function mismatch

  ! Roots of the mismatch on [lo, hi] by scan + bisection; returns up to nmax eigenvalues and nodes.
  subroutine roots(lo, hi, nscan, surface_state, values, node_count, found)
    real(dp), intent(in) :: lo, hi, surface_state(2)
    integer, intent(in) :: nscan
    real(dp), intent(out) :: values(:)
    integer, intent(out) :: node_count(:), found
    real(dp) :: a, b, fa, fb, c, fc
    integer :: i, j, nodes
    found = 0
    a = lo; fa = mismatch(a, surface_state, nodes)
    do i = 1, nscan
      b = lo+(hi-lo)*i/real(nscan,dp); fb = mismatch(b, surface_state, nodes)
      if (fa*fb < 0._dp .and. found < size(values)) then
        block
          real(dp) :: x0, x1, f0, f1
          x0 = a; x1 = b; f0 = fa; f1 = fb
          do j = 1, 200
            c = 0.5_dp*(x0+x1); fc = mismatch(c, surface_state, nodes)
            if (f0*fc <= 0._dp) then
              x1 = c; f1 = fc
            else
              x0 = c; f0 = fc
            end if
            if (x1-x0 <= 4._dp*epsilon(1._dp)*max(1._dp, abs(c))) exit
          end do
          found = found+1
          values(found) = 0.5_dp*(x0+x1)
          fc = mismatch(values(found), surface_state, node_count(found))
        end block
      end if
      a = b; fa = fb
    end do
  end subroutine roots

  subroutine report_modes(e_c)
    real(dp), intent(in) :: e_c
    real(dp) :: surface_state(2), values(3), t_unit
    integer :: node_count(3), found, i
    call equilibrium(e_c, surface_state)
    call roots(-2._dp, 40._dp, 840, surface_state, values, node_count, found)
    t_unit = sqrt(1.e-15_dp*C_CGS**2/G_CGS)/C_CGS
    write(*,'(A,ES14.6,A,I7,A,2ES24.16)') 'REF e_c ', e_c, ' nsteps ', nsteps, ' M, R_areal ', mass, radius
    do i = 1, found
      write(*,'(A,I2,A,ES24.16,A,I3,A,F12.4)') 'REF mode ', i, ' sigma2 ', values(i), ' nodes ', node_count(i), &
        ' f[Hz] ', sqrt(max(values(i),0._dp))/(2._dp*PI*t_unit)
    end do
  end subroutine report_modes

  ! Maximum of M(e_c) (root of a centred dM/de_c) versus the root of sigma_F^2(e_c).
  subroutine max_check()
    real(dp) :: a, b, c, fa, fb, fc
    integer :: j
    ! sigma_F^2 root by bisection on e_c.
    a = 2.4_dp; b = 2.8_dp
    fa = lowest(a); fb = lowest(b)
    do j = 1, 100
      c = 0.5_dp*(a+b); fc = lowest(c)
      if (fa*fc <= 0._dp) then
        b = c; fb = fc
      else
        a = c; fa = fc
      end if
      if (b-a <= 1.e-13_dp*c) exit
    end do
    write(*,'(A,I7,A,ES24.16)') 'REF nsteps ', nsteps, ' e_c root of sigma_F^2 [1e15 g/cm^3]: ', 0.5_dp*(a+b)
    ! dM/de_c root by bisection, centred difference with step h.
    a = 2.4_dp; b = 2.8_dp
    fa = slope(a); fb = slope(b)
    do j = 1, 100
      c = 0.5_dp*(a+b); fc = slope(c)
      if (fa*fc <= 0._dp) then
        b = c; fb = fc
      else
        a = c; fa = fc
      end if
      if (b-a <= 1.e-13_dp*c) exit
    end do
    write(*,'(A,I7,A,ES24.16)') 'REF nsteps ', nsteps, ' e_c of maximum M (dM/de_c = 0): ', 0.5_dp*(a+b)
  end subroutine max_check

    real(dp) function lowest(e)
      real(dp), intent(in) :: e
      real(dp) :: ss(2), values(1)
      integer :: nc(1), found
      call equilibrium(e, ss)
      call roots(-0.5_dp, 0.5_dp, 20, ss, values, nc, found)
      if (found == 0) error stop 'no F root in [-0.5, 0.5]'
      lowest = values(1)
    end function lowest
    real(dp) function slope(e)
      real(dp), intent(in) :: e
      real(dp) :: mp, ss(2)
      real(dp), parameter :: h = 1.e-4_dp
      call equilibrium(e*(1._dp+h), ss); mp = mass
      call equilibrium(e*(1._dp-h), ss)
      slope = mp-mass
    end function slope
end program chandrasekhar
