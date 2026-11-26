! The Green representation of the last cell-rule targets (green_rule = GREEN_CELL) and its evaluation at any (s, mu).
! On the cell [s_c, s_c+1] holding s every route (1 rho, 2 gama, 3 omega, 4 psi) and multipole n has
!   D(r) = I(r) + O(r),  I(r) = (r_c/r)**p P_c + int_{s_c}^{s} (r'/r)**p S r' dr',
!                        O(r) = (r/r_c+1)**q Q_c+1 + int_{s}^{s_c+1} (r/r')**q S r' dr',
! with P and Q the prefix and suffix sums of the targets at the nodes and S the rule's own source: per ray the cell
! cubic of the non-matter source and the EOS at the cubic of the first integral, projected with the solver's angular
! weights. dD/dr = (-p I + q O)/r needs no source. The fields follow from the relations the solver iterates to its
! fixed point; matter at a point (not evaluated here) would be a consistent evaluation of the EOS at the first
! integral of these fields, not the matter the rule integrated.
module green_evaluation_mod
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, LMAX, s_gp, pi
  use toolkit_mod, only: EOS_PRODUCT_NODES
  use cell_green_mod, only: ray_roots, cell_route_powers, cell_kernel_moments, ray_interval_pieces, &
    matter_piece_moments, cell_first, cell_cardinal, cell_nodes, cell_matter_rule, moment_gx, moment_gw
  use spin_workspace_mod, only: reconstruction_basis_at
  implicit none
  private
  public :: green_state_save, green_state_reset, green_state_ready, green_radial_modes, green_evaluate

  integer, parameter :: ROUTES = 4
  ! The state of the last cell_green_targets: its r_e, sphere flag and multipoles n_lo..n_hi per route, the grid,
  ! the reduced and bounded non-matter sources and the matter prefactors per ray (cell_sources), the last fluid node
  ! and the pieces and roots of the first integral per ray, the node prefix and suffix sums (SDIV, 0:LMAX, route)
  ! and the angular projection weights (MDIV, 0:LMAX, route).
  logical, save :: ready = .false.
  logical, save :: state_spherical = .true.
  real(wp), save :: state_r_e = 0._wp
  integer, save :: state_n_lo(ROUTES) = 0, state_n_hi(ROUTES) = -1
  real(wp), allocatable, save :: state_grid(:), state_reduced(:,:,:), state_bounded(:,:,:), state_prefactor(:,:,:)
  real(wp), allocatable, save :: state_prefix(:,:,:), state_suffix(:,:,:)
  real(wp), allocatable, save :: state_weight(:,:,:)
  integer, allocatable, save :: state_last(:)
  type(ray_roots), allocatable, save :: state_roots(:)

contains

  ! Keeps the representation of a cell_green_targets call; the allocatable arguments are moved, not copied.
  subroutine green_state_save(r_e_value, spherical, n_lo, n_hi, reduced, bounded, prefactor, last_ray, roots, &
      prefix, suffix, weight)
    real(wp), intent(in) :: r_e_value
    logical, intent(in) :: spherical
    integer, intent(in) :: n_lo(ROUTES), n_hi(ROUTES), last_ray(:)
    real(wp), allocatable, intent(inout) :: reduced(:,:,:), bounded(:,:,:), prefactor(:,:,:)
    real(wp), allocatable, intent(inout) :: prefix(:,:,:), suffix(:,:,:), weight(:,:,:)
    type(ray_roots), allocatable, intent(inout) :: roots(:)

    state_r_e = r_e_value
    state_spherical = spherical
    state_n_lo = n_lo
    state_n_hi = n_hi
    state_grid = s_gp
    state_last = last_ray
    call move_alloc(reduced, state_reduced)
    call move_alloc(bounded, state_bounded)
    call move_alloc(prefactor, state_prefactor)
    call move_alloc(prefix, state_prefix)
    call move_alloc(suffix, state_suffix)
    call move_alloc(weight, state_weight)
    call move_alloc(roots, state_roots)
    ready = .true.
  end subroutine green_state_save

  subroutine green_state_reset()
    ready = .false.
  end subroutine green_state_reset

  ! A representation of the current grid, with the cell tables it was made on.
  logical function green_state_ready() result(usable)
    usable = ready
    if (.not. usable) return
    usable = size(state_grid) == SDIV .and. size(state_last) == MDIV
    if (.not. usable) return
    usable = all(state_grid == s_gp)
    if (.not. usable .or. .not. allocated(cell_nodes)) return
    usable = size(cell_nodes) == SDIV
    if (usable) usable = all(cell_nodes == s_gp)
  end function green_state_ready

  ! D(n,route) and dD/ds at s, 0 <= s <= s_gp(SDIV), for the multipoles of the state (zero elsewhere).
  subroutine green_radial_modes(s, modes, slopes)
    real(wp), intent(in) :: s
    real(wp), intent(out) :: modes(0:LMAX,ROUTES), slopes(0:LMAX,ROUTES)
    integer, parameter :: np = EOS_PRODUCT_NODES
    real(wp) :: inner(4,0:2*LMAX+1,2), outer(4,0:2*LMAX,2), unused_in(4,0:2*LMAX+1), unused_out(4,0:2*LMAX)
    real(wp) :: source(4,0:LMAX,ROUTES,2), m_in(0:LMAX,ROUTES), m_out(0:LMAX,ROUTES)
    real(wp) :: ray_in(0:LMAX,ROUTES), ray_out(0:LMAX,ROUTES), unused(0:LMAX,ROUTES), smooth(4,2*ROUTES)
    real(wp) :: out_width(3), out_x(np,2,3), out_w(np,2,2,3)
    real(wp) :: r, r_left, r_right, part_in, part_out, inner_sum, outer_sum
    integer :: out_cell(3), n_out, c, lo, hi, mid, i, ray, route, n, p, q, form, k
    logical :: has_form(2)

    modes = 0._wp
    slopes = 0._wp
    if (s == 0._wp) then
      do route = 1, ROUTES
        modes(state_n_lo(route):state_n_hi(route),route) = state_suffix(1,state_n_lo(route):state_n_hi(route),route)
      end do
      return
    end if
    lo = 1; hi = SDIV-1
    do while (lo < hi)
      mid = (lo+hi+1)/2
      if (s_gp(mid) <= s) then
        lo = mid
      else
        hi = mid-1
      end if
    end do
    c = lo
    r = s/(1._wp-s)
    ! On a node the cell parts vanish: D = P + Q, the targets' own column.
    if (s == s_gp(c) .or. s == s_gp(c+1)) then
      if (s == s_gp(c+1)) c = c+1
      do route = 1, ROUTES
        do n = state_n_lo(route), state_n_hi(route)
          call cell_route_powers(route, n, p, q)
          modes(n,route) = state_prefix(c,n,route)+state_suffix(c,n,route)
          slopes(n,route) = (-real(p,wp)*state_prefix(c,n,route)+real(q,wp)*state_suffix(c,n,route))/(r*(1._wp-s)**2)
        end do
      end do
      return
    end if
    i = cell_first(c)
    r_left = s_gp(c)/(1._wp-s_gp(c))
    r_right = s_gp(c+1)/(1._wp-s_gp(c+1))

    ! Non-matter: the cell's sources on the rays of each form (1 inside the fluid run, 2 outside it), projected.
    has_form(1) = any(c <= state_last)
    has_form(2) = any(c > state_last)
    source = 0._wp
    do ray = 1, MDIV
      form = merge(1, 2, c <= state_last(ray))
      do route = 1, ROUTES
        do n = state_n_lo(route), state_n_hi(route)
          if (form == 1) then
            source(:,n,route,1) = source(:,n,route,1)+state_weight(ray,n,route)*state_reduced(i:i+3,ray,route)
          else
            source(:,n,route,2) = source(:,n,route,2)+state_weight(ray,n,route)*state_bounded(i:i+3,ray,route)
          end if
        end do
      end do
    end do
    do form = 1, 2
      if (.not. has_form(form)) cycle
      call cell_kernel_moments(c, form == 2, moment_gx, moment_gw, inner(:,:,form), unused_out, s_b=s)
      call cell_kernel_moments(c, form == 2, moment_gx, moment_gw, unused_in, outer(:,:,form), s_a=s)
    end do

    ! Matter: the wet pieces of [s_c, s] and [s, s_c+1] on every ray whose fluid run holds the cell.
    m_in = 0._wp
    m_out = 0._wp
    do ray = 1, MDIV
      if (c > state_last(ray)) cycle
      smooth = matmul(cell_cardinal(:,:,c), state_prefactor(i:i+3,ray,:))
      ray_in = 0._wp
      ray_out = 0._wp
      n_out = 0
      call ray_interval_pieces(state_roots(ray), cell_matter_rule, ray, c, c, s_gp(c), s, n_out, out_cell, out_width, &
        out_x, out_w)
      do k = 1, n_out
        call matter_piece_moments(c, out_width(k), out_x(:,:,k), out_w(:,:,:,k), smooth, state_n_lo, state_n_hi, &
          ray_in, unused, radius_in=r, radius_out=r)
      end do
      n_out = 0
      call ray_interval_pieces(state_roots(ray), cell_matter_rule, ray, c, c, s, s_gp(c+1), n_out, out_cell, out_width, &
        out_x, out_w)
      do k = 1, n_out
        call matter_piece_moments(c, out_width(k), out_x(:,:,k), out_w(:,:,:,k), smooth, state_n_lo, state_n_hi, &
          unused, ray_out, radius_in=r, radius_out=r)
      end do
      do route = 1, ROUTES
        do n = state_n_lo(route), state_n_hi(route)
          m_in(n,route) = m_in(n,route)+state_weight(ray,n,route)*ray_in(n,route)
          m_out(n,route) = m_out(n,route)+state_weight(ray,n,route)*ray_out(n,route)
        end do
      end do
    end do

    do route = 1, ROUTES
      do n = state_n_lo(route), state_n_hi(route)
        call cell_route_powers(route, n, p, q)
        part_in = m_in(n,route)
        part_out = m_out(n,route)
        do form = 1, 2
          if (.not. has_form(form)) cycle
          part_in = part_in+dot_product(inner(:,p,form), source(:,n,route,form))
          part_out = part_out+dot_product(outer(:,q,form), source(:,n,route,form))
        end do
        inner_sum = (r_left/r)**p*state_prefix(c,n,route)+part_in
        outer_sum = (r/r_right)**q*state_suffix(c+1,n,route)+part_out
        modes(n,route) = inner_sum+outer_sum
        slopes(n,route) = (-real(p,wp)*inner_sum+real(q,wp)*outer_sum)/(r*(1._wp-s)**2)
      end do
    end do
  end subroutine green_radial_modes

  ! The fields rho, gama, alpha, omega (columns 1..4, as rotation_solver returns them: omega over r_e) of the kept
  ! representation at (s(k), mu(k)), 0 <= s <= s_gp(SDIV), |mu| <= 1, and optionally their s-derivatives.
  ! Consecutive points of equal s share the radial modes. status: 0; 1 without a representation of the current grid
  ! (outputs unset); 2 with a point outside the domain (outputs unset); 3 where gama e**(gama/2) = G has no root
  ! (gama < -2; that point NaN).
  subroutine green_evaluate(s, mu, fields, status, d_ds)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    real(wp), intent(in) :: s(:), mu(:)
    real(wp), intent(out) :: fields(:,:)
    integer, intent(out) :: status
    real(wp), intent(out), optional :: d_ds(:,:)
    real(wp) :: modes(0:LMAX,ROUTES), slopes(0:LMAX,ROUTES), axis(2), point(4), point_ds(4), s_last
    real(wp) :: bases(0:LMAX,4,2), basis_mu
    integer :: k
    logical :: solved

    status = 1
    if (.not. green_state_ready()) return
    if (size(mu) /= size(s) .or. size(fields,1) /= size(s) .or. size(fields,2) /= 4) &
      error stop 'green_evaluate: shape mismatch'
    if (present(d_ds)) then
      if (any(shape(d_ds) /= shape(fields))) error stop 'green_evaluate: shape mismatch'
    end if
    status = 2
    if (.not. all(s >= 0._wp .and. s <= s_gp(SDIV) .and. abs(mu) <= 1._wp)) return
    status = 0
    ! The bases on the axis (set 2) and at the last |mu| (set 1).
    bases = 0._wp
    call reconstruction_basis_at(1._wp, bases(:,1,2), bases(1:,2,2), bases(1:,3,2), bases(1:,4,2))
    basis_mu = 2._wp
    s_last = -1._wp
    do k = 1, size(s)
      if (s(k) /= s_last) then
        call green_radial_modes(s(k), modes, slopes)
        s_last = s(k)
        ! gama on the axis at this s, for alpha.
        call point_fields(2, [0._wp, 0._wp], point, point_ds, solved)
        axis = [point(2), point_ds(2)]
      end if
      if (abs(mu(k)) /= basis_mu) then
        basis_mu = abs(mu(k))
        call reconstruction_basis_at(basis_mu, bases(:,1,1), bases(1:,2,1), bases(1:,3,1), bases(1:,4,1))
      end if
      call point_fields(1, axis, point, point_ds, solved)
      if (.not. solved) then
        status = 3
        point = ieee_value(1._wp, ieee_quiet_nan)
        point_ds = point
      end if
      fields(k,:) = point
      if (present(d_ds)) d_ds(k,:) = point_ds
    end do

  contains

    ! The solver's relations at |mu| from the radial modes: gama e**(gama/2) = G_gama (Newton), rho = -G_rho
    ! e**(-gama/2), omega = G_omega e**(-gama/2) e**rho / r_e and alpha = gama(axis) - (gama + rho)/2 + Psi
    ! ((gama - rho)/2 on a sphere), with their s-derivatives, on the basis set (1 the point, 2 the axis).
    subroutine point_fields(set, gama_axis, values, values_ds, found)
      integer, intent(in) :: set
      real(wp), intent(in) :: gama_axis(2)
      real(wp), intent(out) :: values(4), values_ds(4)
      logical, intent(out) :: found
      real(wp) :: g_rho, g_gama, g_omega, psi, dg_rho, dg_gama, dg_omega, dpsi, gama, step, half_exp
      integer :: n, iteration

      associate(gama_basis => bases(1:,2,set), omega_basis => bases(1:,3,set), psi_basis => bases(1:,4,set))
      g_rho = sum(modes(state_n_lo(1):state_n_hi(1),1)*bases(state_n_lo(1):state_n_hi(1),1,set))
      dg_rho = sum(slopes(state_n_lo(1):state_n_hi(1),1)*bases(state_n_lo(1):state_n_hi(1),1,set))
      if (state_spherical) then
        g_gama = -(2._wp/pi)*modes(1,2)*gama_basis(1)
        dg_gama = -(2._wp/pi)*slopes(1,2)*gama_basis(1)
      else
        g_gama = -(2._wp/pi)*sum(modes(1:state_n_hi(2),2)*gama_basis(1:state_n_hi(2)))
        dg_gama = -(2._wp/pi)*sum(slopes(1:state_n_hi(2),2)*gama_basis(1:state_n_hi(2)))
      end if
      g_omega = 0._wp; dg_omega = 0._wp; psi = 0._wp; dpsi = 0._wp
      do n = 1, state_n_hi(3)
        g_omega = g_omega+modes(n,3)*omega_basis(n)
        dg_omega = dg_omega+slopes(n,3)*omega_basis(n)
      end do
      do n = 1, state_n_hi(4)
        psi = psi+modes(n,4)*psi_basis(n)
        dpsi = dpsi+slopes(n,4)*psi_basis(n)
      end do

      ! gama e**(gama/2) increases and is convex for gama > -2; from gama = G (right of the root) Newton descends.
      found = g_gama > -2._wp*exp(-1._wp)
      values = 0._wp; values_ds = 0._wp
      if (.not. found) return
      gama = g_gama
      do iteration = 1, 100
        half_exp = exp(0.5_wp*gama)
        step = (gama*half_exp-g_gama)/(half_exp*(1._wp+0.5_wp*gama))
        gama = gama-step
        if (abs(step) <= 2._wp*epsilon(1._wp)*abs(gama)) exit
      end do
      half_exp = exp(0.5_wp*gama)
      values(2) = gama
      values_ds(2) = dg_gama/(half_exp*(1._wp+0.5_wp*gama))
      values(1) = -g_rho/half_exp
      values_ds(1) = -(dg_rho-0.5_wp*g_rho*values_ds(2))/half_exp
      if (state_spherical) then
        values(3) = 0.5_wp*(values(2)-values(1))
        values_ds(3) = 0.5_wp*(values_ds(2)-values_ds(1))
      else
        values(4) = g_omega*exp(values(1))/(half_exp*state_r_e)
        values_ds(4) = (dg_omega+g_omega*(values_ds(1)-0.5_wp*values_ds(2)))*exp(values(1))/(half_exp*state_r_e)
        values(3) = gama_axis(1)-0.5_wp*(values(2)+values(1))+psi
        values_ds(3) = gama_axis(2)-0.5_wp*(values_ds(2)+values_ds(1))+dpsi
      end if
      end associate
    end subroutine point_fields
  end subroutine green_evaluate
end module green_evaluation_mod
