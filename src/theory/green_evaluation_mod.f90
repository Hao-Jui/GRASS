! The Green representation of the last cell-rule targets and its evaluation at any (s, mu).
! On the cell [s_c, s_c+1] holding s every route (1 rho, 2 gama, 3 omega, 4 psi) and multipole n has
!   D(r) = I(r) + O(r),  I(r) = (r_c/r)**p P_c + int_{s_c}^{s} (r'/r)**p S r' dr',
!                        O(r) = (r/r_c+1)**q Q_c+1 + int_{s}^{s_c+1} (r/r')**q S r' dr',
! with P and Q the prefix and suffix sums of the targets at the nodes and S the rule's own source: per ray the cell
! cubic of the non-matter source and the EOS at the cubic of the first integral, projected with the solver's angular
! weights. dD/dr = (-p I + q O)/r needs no source. The fields follow from the relations the solver iterates to its
! fixed point; matter at a point (not evaluated here) would be a consistent evaluation of the EOS at the first
! integral of these fields, not the matter the rule integrated. The scalar (route 5) has the Yukawa transfers K, J in
! place of the powers and dD/dr = (-nu_- I + nu_+ O)/r (cell_kernel_moments, records/core/scalar_kernel_moments.md).
module green_evaluation_mod
  use, intrinsic :: iso_fortran_env, only: int64
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, LMAX, s_gp, pi, enthalpy_min
  use eos_mod, only: pe_at_h
  use eos_product_quadrature_mod, only: EOS_PRODUCT_NODES
  use cell_green_mod, only: ray_roots, cell_route_powers, cell_kernel_moments, ray_interval_pieces, &
    matter_piece_moments, cell_first, cell_cardinal, cell_nodes, cell_matter_rule, moment_gx, moment_gw, CELL_ROUTES
  use toolkit_mod, only: spherical_k_transfer, spherical_i_transfer
  use spin_workspace_mod, only: reconstruction_basis_at
  implicit none
  private
  public :: green_state_save, green_state_reset, green_state_ready, green_radial_modes, green_evaluate

  ! The routes of the rule; the first four are the metric's, route 5 the scalar's.
  integer, parameter :: ROUTES = CELL_ROUTES, METRIC_ROUTES = 4, SCALAR_ROUTE = 5
  ! The state of the last cell_green_targets: its r_e, sphere flag and multipoles n_lo..n_hi per route, the grid,
  ! the reduced and bounded non-matter sources and the matter prefactors per ray (cell_sources), the last fluid node
  ! and the pieces and roots of the first integral per ray, the node prefix and suffix sums (SDIV, 0:LMAX, route)
  ! and the angular projection weights (MDIV, 0:LMAX, route); the scalar's lambda = m r_e.
  logical, save :: ready = .false.
  logical, save :: state_spherical = .true.
  real(wp), save :: state_r_e = 0._wp, state_lambda = 0._wp
  integer, save :: state_n_lo(ROUTES) = 0, state_n_hi(ROUTES) = -1
  real(wp), allocatable, save :: state_grid(:), state_reduced(:,:,:), state_bounded(:,:,:), state_prefactor(:,:,:)
  real(wp), allocatable, save :: state_prefix(:,:,:), state_suffix(:,:,:)
  real(wp), allocatable, save :: state_weight(:,:,:)
  integer, allocatable, save :: state_last(:), state_donor(:)
  type(ray_roots), allocatable, save :: state_roots(:)
  ! Keep the direct slots for point queries. The product constructor retains every exact radius in a separate
  ! store until the constructor returns. Both stores are invalidated with the saved Green state.
  integer, parameter :: MODE_SLOTS = 8192
  real(wp), allocatable, target, save :: slot_s(:), slot_modes(:,:,:,:)
  logical, allocatable, target, save :: slot_curved(:)
  type radial_mode_entry
    real(wp) :: s = -1._wp
    logical :: curved = .false.
    real(wp) :: modes(0:LMAX,ROUTES,3) = 0._wp
  end type radial_mode_entry
  type product_mode_store
    type(radial_mode_entry), allocatable :: entries(:)
    integer, allocatable :: index(:)
    integer :: used = 0
  end type product_mode_store
  type(product_mode_store), allocatable, target, save :: product_modes

  interface green_evaluate
    module procedure evaluate_points, evaluate_product_rays
  end interface green_evaluate

contains

  ! Keeps the representation of a cell_green_targets call; the allocatable arguments are moved, not copied.
  subroutine green_state_save(r_e_value, spherical, n_lo, n_hi, reduced, bounded, prefactor, last_ray, roots, &
      prefix, suffix, weight, scalar_mass)
    real(wp), intent(in) :: r_e_value, scalar_mass
    logical, intent(in) :: spherical
    integer, intent(in) :: n_lo(ROUTES), n_hi(ROUTES), last_ray(:)
    real(wp), allocatable, intent(inout) :: reduced(:,:,:), bounded(:,:,:), prefactor(:,:,:)
    real(wp), allocatable, intent(inout) :: prefix(:,:,:), suffix(:,:,:), weight(:,:,:)
    type(ray_roots), allocatable, intent(inout) :: roots(:)
    integer :: ray, donor, cell, pieces, count_roots, route
    logical :: same

    call green_state_reset()
    state_r_e = r_e_value
    state_lambda = scalar_mass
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
    state_donor = [(ray, ray = 1, size(last_ray))]
    if (spherical .and. n_hi(SCALAR_ROUTE) < n_lo(SCALAR_ROUTE)) then
      ! Equal native donors share the split contractions. Compare only the live root and piece entries.
      do ray = 2, size(last_ray)
        if (last_ray(ray) < 1) cycle
        do donor = 1, ray-1
          if (state_donor(donor) /= donor .or. last_ray(ray) /= last_ray(donor)) cycle
          associate(a => state_roots(ray), b => state_roots(donor))
            if (a%last /= b%last .or. a%n_roots /= b%n_roots) cycle
            count_roots = a%n_roots
            if (count_roots < 1) cycle
            if (any(transfer(a%root_s(:count_roots), [0_int64]) /= &
                transfer(b%root_s(:count_roots), [0_int64]))) cycle
            if (any(transfer(a%root_slope(:count_roots), [0_int64]) /= &
                transfer(b%root_slope(:count_roots), [0_int64]))) cycle
            same = .true.
            do cell = 1, a%last
              pieces = a%n_pieces(cell)
              same = pieces == b%n_pieces(cell)
              if (.not. same) exit
              same = all(transfer(a%cell_coeff(:,cell), [0_int64], 4) == &
                         transfer(b%cell_coeff(:,cell), [0_int64], 4)) .and. &
                     all(transfer(a%piece_z(:pieces,cell), [0_int64]) == &
                         transfer(b%piece_z(:pieces,cell), [0_int64])) .and. &
                     all(transfer(a%piece_h(:pieces,cell), [0_int64]) == &
                         transfer(b%piece_h(:pieces,cell), [0_int64])) .and. &
                     all(a%piece_root(:pieces,cell) == b%piece_root(:pieces,cell))
              if (.not. same) exit
            end do
            if (.not. same) cycle
          end associate
          do route = 1, ROUTES
            if (n_lo(route) > n_hi(route)) cycle
            same = all(transfer(state_prefactor(:,ray,2*route-1:2*route), [0_int64]) == &
                       transfer(state_prefactor(:,donor,2*route-1:2*route), [0_int64]))
            if (.not. same) exit
          end do
          if (.not. same) cycle
          state_donor(ray) = donor
          exit
        end do
      end do
    end if
    ready = .true.
  end subroutine green_state_save

  subroutine green_state_reset()
    ready = .false.
    if (allocated(slot_s)) slot_s = -1._wp
    if (allocated(product_modes)) then
      if (allocated(product_modes%entries)) deallocate(product_modes%entries, product_modes%index)
      product_modes%used = 0
    end if
  end subroutine green_state_reset

  ! A representation of the current grid, with the cell tables it was made on and its optional first roots.
  logical function green_state_ready(first_roots) result(usable)
    real(wp), intent(out), optional :: first_roots(:)
    integer :: ray

    usable = ready
    if (.not. usable) return
    usable = size(state_grid) == SDIV .and. size(state_last) == MDIV
    if (.not. usable) return
    usable = all(state_grid == s_gp)
    if (.not. usable .or. .not. allocated(cell_nodes)) return
    usable = size(cell_nodes) == SDIV
    if (usable) usable = all(cell_nodes == s_gp)
    if (.not. usable .or. .not. present(first_roots)) return
    if (size(first_roots) /= MDIV) error stop 'green_state_ready: first-root shape mismatch'
    do ray = 1, MDIV
      first_roots(ray) = state_roots(ray)%root_s(1)
    end do
  end function green_state_ready

  ! D(n,route) and dD/ds at s, 0 <= s <= s_gp(SDIV), for the multipoles of the state (zero elsewhere).
  ! curvatures: d2D/ds2, the derivative of slopes: with r = s/(1-s), D_rr = (p(p+1) I + q(q-1) O)/r**2 - (p+q) S(r),
  ! S the rule's own reduced source at the point (wolfram/green_jets/green_second_derivative.wls); NaN at s = 0. They
  ! are formed for the metric routes only: the jets feed the perturbation solvers, which refuse a scalar field.
  subroutine green_radial_modes(s, modes, slopes, curvatures)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    real(wp), intent(in) :: s
    real(wp), intent(out) :: modes(0:LMAX,ROUTES), slopes(0:LMAX,ROUTES)
    real(wp), intent(out), optional :: curvatures(0:LMAX,ROUTES)
    real(wp) :: point_source(0:LMAX,ROUTES), inner_parts(0:LMAX,ROUTES), outer_parts(0:LMAX,ROUTES)
    integer, parameter :: np = EOS_PRODUCT_NODES
    real(wp) :: inner(4,0:2*LMAX+1,2), outer(4,0:2*LMAX,2), unused_in(4,0:2*LMAX+1), unused_out(4,0:2*LMAX)
    real(wp) :: source(4,0:LMAX,ROUTES,2), m_in(0:LMAX,ROUTES), m_out(0:LMAX,ROUTES)
    real(wp) :: donor_in(0:LMAX,ROUTES,MDIV), donor_out(0:LMAX,ROUTES,MDIV)
    real(wp) :: unused(0:LMAX,ROUTES), smooth(4,2*ROUTES)
    real(wp) :: out_width(3), out_x(np,2,3), out_w(np,2,2,3)
    real(wp) :: r, r_left, r_right, part_in, part_out, inner_sum, outer_sum
    real(wp) :: scalar_in(4,0:LMAX,2), scalar_out(4,0:LMAX,2), scalar_unused(4,0:LMAX)
    real(wp) :: transfer_in(0:LMAX), transfer_out(0:LMAX), nu_minus(0:LMAX), nu_plus(0:LMAX)
    integer :: out_cell(3), n_out, c, lo, hi, mid, i, ray, donor, route, n, p, q, form, k
    logical :: has_form(2), has_scalar_route

    modes = 0._wp
    slopes = 0._wp
    if (present(curvatures)) curvatures = 0._wp
    if (s == 0._wp) then
      do route = 1, ROUTES
        modes(state_n_lo(route):state_n_hi(route),route) = state_suffix(1,state_n_lo(route):state_n_hi(route),route)
      end do
      if (present(curvatures)) curvatures = ieee_value(1._wp, ieee_quiet_nan)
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
    has_scalar_route = state_n_hi(SCALAR_ROUTE) >= state_n_lo(SCALAR_ROUTE)
    if (has_scalar_route) then
      call spherical_k_transfer(LMAX, state_lambda*r, 1._wp, 0._wp, slope=nu_minus)
      call spherical_i_transfer(LMAX, state_lambda*r, state_lambda*r, 1._wp, 0._wp, slope=nu_plus)
    end if
    ! On a node the cell parts vanish: D = P + Q, the targets' own column.
    if (s == s_gp(c) .or. s == s_gp(c+1)) then
      if (s == s_gp(c+1)) c = c+1
      do route = 1, ROUTES
        do n = state_n_lo(route), state_n_hi(route)
          call cell_route_powers(route, n, p, q)
          modes(n,route) = state_prefix(c,n,route)+state_suffix(c,n,route)
          if (route == SCALAR_ROUTE) then
            slopes(n,route) = (-nu_minus(n)*state_prefix(c,n,route)+nu_plus(n)*state_suffix(c,n,route))/(r*(1._wp-s)**2)
          else
            slopes(n,route) = (-real(p,wp)*state_prefix(c,n,route)+real(q,wp)*state_suffix(c,n,route))/(r*(1._wp-s)**2)
          end if
          inner_parts(n,route) = state_prefix(c,n,route)
          outer_parts(n,route) = state_suffix(c,n,route)
        end do
      end do
      if (present(curvatures)) then
        if (c < SDIV) then
          call rule_source_at(c, 0._wp)
        else
          call rule_source_at(SDIV-1, 1._wp)
        end if
        call radial_curvatures()
      end if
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
      if (.not. has_scalar_route) cycle
      call cell_kernel_moments(c, form == 2, moment_gx, moment_gw, scalar_in(:,:,form), scalar_unused, s_b=s, &
        scalar_mass=state_lambda)
      call cell_kernel_moments(c, form == 2, moment_gx, moment_gw, scalar_unused, scalar_out(:,:,form), s_a=s, &
        scalar_mass=state_lambda)
    end do
    ! The scalar's transfers from the cell's ends to r; optical depths from s offsets.
    if (has_scalar_route) then
      call spherical_k_transfer(LMAX, state_lambda*r_left, r_left/r, &
        state_lambda*(s-s_gp(c))/((1._wp-s_gp(c))*(1._wp-s)), transfer=transfer_in)
      call spherical_i_transfer(LMAX, state_lambda*r, state_lambda*r_right, r/r_right, &
        state_lambda*(s_gp(c+1)-s)/((1._wp-s)*(1._wp-s_gp(c+1))), transfer=transfer_out)
    end if

    ! Matter: the wet pieces of [s_c, s] and [s, s_c+1] on every ray whose fluid run holds the cell.
    m_in = 0._wp
    m_out = 0._wp
    do ray = 1, MDIV
      if (c > state_last(ray)) cycle
      donor = state_donor(ray)
      associate(ray_in => donor_in(:,:,donor), ray_out => donor_out(:,:,donor))
        if (donor == ray) then
          smooth = matmul(cell_cardinal(:,:,c), state_prefactor(i:i+3,ray,:))
          ray_in = 0._wp
          ray_out = 0._wp
          n_out = 0
          call ray_interval_pieces(state_roots(ray), cell_matter_rule, ray, c, c, s_gp(c), s, n_out, out_cell, out_width, &
            out_x, out_w)
          do k = 1, n_out
            call matter_piece_moments(c, out_width(k), out_x(:,:,k), out_w(:,:,:,k), smooth, state_n_lo, state_n_hi, &
              ray_in, unused, radius_in=r, radius_out=r, scalar_mass=state_lambda)
          end do
          n_out = 0
          call ray_interval_pieces(state_roots(ray), cell_matter_rule, ray, c, c, s, s_gp(c+1), n_out, out_cell, out_width, &
            out_x, out_w)
          do k = 1, n_out
            call matter_piece_moments(c, out_width(k), out_x(:,:,k), out_w(:,:,:,k), smooth, state_n_lo, state_n_hi, &
              unused, ray_out, radius_in=r, radius_out=r, scalar_mass=state_lambda)
          end do
        end if
        ! The associated sections start at 1; index the original arrays by the multipole.
        do route = 1, ROUTES
          do n = state_n_lo(route), state_n_hi(route)
            m_in(n,route) = m_in(n,route)+state_weight(ray,n,route)*donor_in(n,route,donor)
            m_out(n,route) = m_out(n,route)+state_weight(ray,n,route)*donor_out(n,route,donor)
          end do
        end do
      end associate
    end do

    do route = 1, METRIC_ROUTES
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
        inner_parts(n,route) = inner_sum
        outer_parts(n,route) = outer_sum
      end do
    end do
    do n = state_n_lo(SCALAR_ROUTE), state_n_hi(SCALAR_ROUTE)
      part_in = m_in(n,SCALAR_ROUTE)
      part_out = m_out(n,SCALAR_ROUTE)
      do form = 1, 2
        if (.not. has_form(form)) cycle
        part_in = part_in+dot_product(scalar_in(:,n,form), source(:,n,SCALAR_ROUTE,form))
        part_out = part_out+dot_product(scalar_out(:,n,form), source(:,n,SCALAR_ROUTE,form))
      end do
      inner_sum = transfer_in(n)*state_prefix(c,n,SCALAR_ROUTE)+part_in
      outer_sum = transfer_out(n)*state_suffix(c+1,n,SCALAR_ROUTE)+part_out
      modes(n,SCALAR_ROUTE) = inner_sum+outer_sum
      slopes(n,SCALAR_ROUTE) = (-nu_minus(n)*inner_sum+nu_plus(n)*outer_sum)/(r*(1._wp-s)**2)
    end do
    if (present(curvatures)) then
      call rule_source_at(c, (s-s_gp(c))/(s_gp(c+1)-s_gp(c)))
      call radial_curvatures()
    end if

  contains

    ! point_source(n,route): the reduced source S of the rule on cell, coordinate t, at radius r: the projected
    ! non-matter cubics (T/r**2 on rays whose fluid run holds the cell, T/r**2 from the cubic of T beyond it) and
    ! the matter A (e+p) + B p with the EOS at H_min + the cell cubic of the first integral before the first root.
    subroutine rule_source_at(cell, t)
      integer, intent(in) :: cell
      real(wp), intent(in) :: t
      real(wp) :: monomials(4), cardinals(4), pref(2*ROUTES), value, h_raw, p_point, e_point
      integer :: first

      first = cell_first(cell)
      monomials = [1._wp, t, t*t, t*t*t]
      cardinals = matmul(monomials, cell_cardinal(:,:,cell))
      point_source = 0._wp
      do ray = 1, MDIV
        do route = 1, METRIC_ROUTES
          if (cell <= state_last(ray)) then
            value = dot_product(cardinals, state_reduced(first:first+3,ray,route))
          else
            value = dot_product(cardinals, state_bounded(first:first+3,ray,route))/r**2
          end if
          do n = state_n_lo(route), state_n_hi(route)
            point_source(n,route) = point_source(n,route)+state_weight(ray,n,route)*value
          end do
        end do
        if (cell > state_last(ray)) cycle
        if (s >= state_roots(ray)%root_s(1)) cycle
        h_raw = dot_product(monomials, state_roots(ray)%cell_coeff(:,cell))
        if (.not. (h_raw > 0._wp)) cycle
        call pe_at_h(enthalpy_min+h_raw, p_point, e_point)
        pref = matmul(monomials, matmul(cell_cardinal(:,:,cell), state_prefactor(first:first+3,ray,:)))
        do route = 1, METRIC_ROUTES
          value = pref(2*route-1)*(e_point+p_point)+pref(2*route)*p_point
          do n = state_n_lo(route), state_n_hi(route)
            point_source(n,route) = point_source(n,route)+state_weight(ray,n,route)*value
          end do
        end do
      end do
    end subroutine rule_source_at

    ! d2D/ds2 = D_rr/(1-s)**4 + 2 D_r/(1-s)**3 from the inner and outer parts at r.
    subroutine radial_curvatures()
      real(wp) :: d_r, d_rr

      do route = 1, METRIC_ROUTES
        do n = state_n_lo(route), state_n_hi(route)
          call cell_route_powers(route, n, p, q)
          d_r = (-real(p,wp)*inner_parts(n,route)+real(q,wp)*outer_parts(n,route))/r
          d_rr = (real(p*(p+1),wp)*inner_parts(n,route)+real(q*(q-1),wp)*outer_parts(n,route))/r**2 &
            -real(p+q,wp)*point_source(n,route)
          curvatures(n,route) = d_rr/(1._wp-s)**4+2._wp*d_r/(1._wp-s)**3
        end do
      end do
    end subroutine radial_curvatures
  end subroutine green_radial_modes

  subroutine evaluate_product_rays(construct_rays)
    interface
      subroutine construct_rays()
      end subroutine construct_rays
    end interface

    allocate(product_modes)
    call construct_rays()
    deallocate(product_modes)
  end subroutine evaluate_product_rays

  integer function product_bucket(s, entries, index) result(bucket)
    real(wp), intent(in) :: s
    type(radial_mode_entry), intent(in) :: entries(:)
    integer, intent(in) :: index(:)
    integer(int64) :: key, hash
    integer :: slot

    key = transfer(s, 0_int64)
    hash = ieor(key, ishft(key, -32))
    hash = ieor(hash, ishft(hash, -16))
    bucket = 1+int(modulo(hash, int(size(index), int64)))
    do
      slot = index(bucket)
      if (slot == 0) return
      if (transfer(entries(slot)%s, 0_int64) == key) return
      bucket = 1+modulo(bucket, size(index))
    end do
  end function product_bucket

  subroutine grow_product_modes()
    type(radial_mode_entry), allocatable :: entries(:)
    integer :: capacity, slot, bucket

    capacity = MODE_SLOTS
    if (allocated(product_modes%entries)) then
      capacity = 2*size(product_modes%entries)
      deallocate(product_modes%index)
    end if
    allocate(entries(capacity), product_modes%index(2*capacity))
    product_modes%index = 0
    do slot = 1, product_modes%used
      entries(slot) = product_modes%entries(slot)
      bucket = product_bucket(entries(slot)%s, entries, product_modes%index)
      product_modes%index(bucket) = slot
    end do
    call move_alloc(entries, product_modes%entries)
  end subroutine grow_product_modes

  ! The fields rho, gama, alpha, omega (columns 1..4, as rotation_solver returns them: omega over r_e) of the kept
  ! representation at (s(k), mu(k)), 0 <= s <= s_gp(SDIV), |mu| <= 1, and optionally their s-derivatives.
  ! Points of equal s share the radial modes, also across calls on one state. status: 0; 1 without a representation
  ! of the current grid (outputs unset); 2 with a point outside the domain (outputs unset); 3 where gama e**(gama/2) =
  ! G has no root (gama < -2; that point NaN).
  ! jets(k,field,1:6): value, d/ds, d/dtheta, d2/ds2, d2/ds dtheta, d2/dtheta2 of the same functions (theta = acos mu;
  ! wolfram/green_jets/field_map_jets.wls, angular_basis_jets.wls); the s-derivatives are NaN at s = 0.
  ! scalar(k,1:2): sphi = -e**(-gama/2) sum_n (4n+1) D(n,5) P_2n(mu) and its s-derivative (0 without a scalar route).
  subroutine evaluate_points(s, mu, fields, status, d_ds, jets, scalar)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    real(wp), intent(in) :: s(:), mu(:)
    real(wp), intent(out) :: fields(:,:)
    integer, intent(out) :: status
    real(wp), intent(out), optional :: d_ds(:,:), jets(:,:,:), scalar(:,:)
    real(wp) :: modes(0:LMAX,ROUTES), slopes(0:LMAX,ROUTES), axis(2), point(4), point_ds(4), s_last
    real(wp) :: bases(0:LMAX,4,2), basis_mu, curvatures(0:LMAX,ROUTES), bases_d(0:LMAX,4,2)
    real(wp) :: g_scalar, dg_scalar, half_exp
    real(wp), pointer :: cached_s, cached_modes(:,:,:)
    logical, pointer :: cached_curved
    integer :: k, n, slot, bucket, direct_slot
    logical :: solved, product_scope

    status = 1
    if (.not. green_state_ready()) return
    if (size(mu) /= size(s) .or. size(fields,1) /= size(s) .or. size(fields,2) /= 4) &
      error stop 'green_evaluate: shape mismatch'
    if (present(d_ds)) then
      if (any(shape(d_ds) /= shape(fields))) error stop 'green_evaluate: shape mismatch'
    end if
    if (present(scalar)) then
      if (any(shape(scalar) /= [size(s), 2])) error stop 'green_evaluate: shape mismatch'
    end if
    if (present(jets)) then
      if (any(shape(jets) /= [size(s), 4, 6])) error stop 'green_evaluate: shape mismatch'
    end if
    status = 2
    if (.not. all(s >= 0._wp .and. s <= s_gp(SDIV) .and. abs(mu) <= 1._wp)) return
    status = 0
    ! The bases on the axis (set 2) and at the last |mu| (set 1).
    bases = 0._wp
    call reconstruction_basis_at(1._wp, bases(:,1,2), bases(1:,2,2), bases(1:,3,2), bases(1:,4,2))
    basis_mu = 2._wp
    s_last = -1._wp
    product_scope = allocated(product_modes)
    if (.not. product_scope .and. .not. allocated(slot_s)) then
      allocate(slot_s(MODE_SLOTS), slot_curved(MODE_SLOTS), slot_modes(0:LMAX,ROUTES,3,MODE_SLOTS))
      slot_s = -1._wp
      slot_curved = .false.
    end if
    do k = 1, size(s)
      if (s(k) /= s_last .or. (product_scope .and. transfer(s(k), 0_int64) /= transfer(s_last, 0_int64))) then
        direct_slot = 1+int(modulo(transfer(s(k), 0_int64), int(MODE_SLOTS, int64)))
        if (product_scope) then
          if (.not. allocated(product_modes%entries)) call grow_product_modes()
          bucket = product_bucket(s(k), product_modes%entries, product_modes%index)
          slot = product_modes%index(bucket)
          if (slot == 0) then
            if (product_modes%used == size(product_modes%entries)) then
              call grow_product_modes()
              bucket = product_bucket(s(k), product_modes%entries, product_modes%index)
            end if
            slot = product_modes%used+1
            product_modes%used = slot
            product_modes%index(bucket) = slot
            ! Keep an exact warm entry from the same saved state, including a fitted surface jet if present.
            if (allocated(slot_s)) then
              if (transfer(slot_s(direct_slot), 0_int64) == transfer(s(k), 0_int64)) then
                associate(entry => product_modes%entries(slot))
                  entry%s = s(k)
                  entry%curved = slot_curved(direct_slot)
                  entry%modes(:,:,1:2) = slot_modes(:,:,1:2,direct_slot)
                  if (entry%curved) entry%modes(:,:,3) = slot_modes(:,:,3,direct_slot)
                end associate
              end if
            end if
          end if
          cached_s => product_modes%entries(slot)%s
          cached_curved => product_modes%entries(slot)%curved
          cached_modes => product_modes%entries(slot)%modes
        else
          cached_s => slot_s(direct_slot)
          cached_curved => slot_curved(direct_slot)
          cached_modes => slot_modes(:,:,:,direct_slot)
        end if
        if (cached_s /= s(k) .or. (present(jets) .and. .not. cached_curved)) then
          if (present(jets)) then
            call green_radial_modes(s(k), cached_modes(:,:,1), cached_modes(:,:,2), cached_modes(:,:,3))
          else
            call green_radial_modes(s(k), cached_modes(:,:,1), cached_modes(:,:,2))
          end if
          cached_s = s(k)
          cached_curved = present(jets)
        end if
        modes = cached_modes(:,:,1)
        slopes = cached_modes(:,:,2)
        if (present(jets)) curvatures = cached_modes(:,:,3)
        s_last = s(k)
        ! gama on the axis at this s, for alpha.
        call point_fields(2, [0._wp, 0._wp], point, point_ds, solved)
        axis = [point(2), point_ds(2)]
      end if
      if (abs(mu(k)) /= basis_mu) then
        basis_mu = abs(mu(k))
        if (present(jets)) then
          call reconstruction_basis_at(basis_mu, bases(:,1,1), bases(1:,2,1), bases(1:,3,1), bases(1:,4,1), &
            bases_d(:,1,:), bases_d(1:,2,:), bases_d(1:,3,:), bases_d(1:,4,:))
        else
          call reconstruction_basis_at(basis_mu, bases(:,1,1), bases(1:,2,1), bases(1:,3,1), bases(1:,4,1))
        end if
      end if
      call point_fields(1, axis, point, point_ds, solved)
      if (.not. solved) then
        status = 3
        point = ieee_value(1._wp, ieee_quiet_nan)
        point_ds = point
      end if
      fields(k,:) = point
      if (present(d_ds)) d_ds(k,:) = point_ds
      if (present(scalar)) then
        scalar(k,:) = 0._wp
        if (state_n_hi(SCALAR_ROUTE) >= state_n_lo(SCALAR_ROUTE)) then
          g_scalar = 0._wp; dg_scalar = 0._wp
          do n = state_n_lo(SCALAR_ROUTE), state_n_hi(SCALAR_ROUTE)
            g_scalar = g_scalar+real(4*n+1,wp)*modes(n,SCALAR_ROUTE)*bases(n,1,1)
            dg_scalar = dg_scalar+real(4*n+1,wp)*slopes(n,SCALAR_ROUTE)*bases(n,1,1)
          end do
          half_exp = exp(0.5_wp*point(2))
          scalar(k,:) = [-g_scalar/half_exp, -(dg_scalar-0.5_wp*g_scalar*point_ds(2))/half_exp]
        end if
      end if
      if (present(jets)) then
        if (solved) then
          call point_jets(point, point_ds, mu(k) < 0._wp, jets(k,:,:))
        else
          jets(k,:,:) = ieee_value(1._wp, ieee_quiet_nan)
        end if
      end if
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

    ! Second-order (s, theta) jets of the four fields at the current point from the radial modes, slopes and
    ! curvatures and the bases of set 1 (the point) and set 2 (the axis, for alpha's trace); channels 1 and 2 are
    ! point_fields' own values and s-derivatives. flip: mu < 0 (theta -> pi - theta negates the odd channels).
    subroutine point_jets(values, values_ds, flip, jet)
      real(wp), intent(in) :: values(4), values_ds(4)
      logical, intent(in) :: flip
      real(wp), intent(out) :: jet(4,6)
      real(wp) :: g(6,ROUTES), gj(6), ej(6), rj(6), fj(6), oj(6), aj(6), axis_g(3), phi1, phi2, sn, cs, scale
      real(wp) :: b_theta(0:LMAX), b_theta2(0:LMAX)
      integer :: route, lo, hi

      cs = basis_mu
      sn = sqrt(max(0._wp, 1._wp-cs*cs))
      g = 0._wp
      do route = 1, METRIC_ROUTES
        lo = 1; hi = state_n_hi(route); scale = 1._wp
        if (route == 1) lo = state_n_lo(1)
        if (route == 2) then
          scale = -2._wp/pi
          if (state_spherical) hi = 1
        end if
        if (hi < lo) cycle
        b_theta(lo:hi) = -sn*bases_d(lo:hi,route,1)
        b_theta2(lo:hi) = sn*sn*bases_d(lo:hi,route,2)-cs*bases_d(lo:hi,route,1)
        g(1,route) = scale*sum(modes(lo:hi,route)*bases(lo:hi,route,1))
        g(2,route) = scale*sum(slopes(lo:hi,route)*bases(lo:hi,route,1))
        g(3,route) = scale*sum(modes(lo:hi,route)*b_theta(lo:hi))
        g(4,route) = scale*sum(curvatures(lo:hi,route)*bases(lo:hi,route,1))
        g(5,route) = scale*sum(slopes(lo:hi,route)*b_theta(lo:hi))
        g(6,route) = scale*sum(modes(lo:hi,route)*b_theta2(lo:hi))
        if (route == 2) axis_g = scale*[sum(modes(lo:hi,2)*bases(lo:hi,2,2)), sum(slopes(lo:hi,2)*bases(lo:hi,2,2)), &
          sum(curvatures(lo:hi,2)*bases(lo:hi,2,2))]
      end do
      ! gama: G = gama e**(gama/2); gama_a = G_a/phi1, gama_ab = (G_ab - phi2 gama_a gama_b)/phi1.
      phi1 = exp(0.5_wp*values(2))*(1._wp+0.5_wp*values(2))
      phi2 = exp(0.5_wp*values(2))*(1._wp+0.25_wp*values(2))
      gj(1) = values(2)
      gj(2:3) = g(2:3,2)/phi1
      gj(4) = (g(4,2)-phi2*gj(2)*gj(2))/phi1
      gj(5) = (g(5,2)-phi2*gj(2)*gj(3))/phi1
      gj(6) = (g(6,2)-phi2*gj(3)*gj(3))/phi1
      ej = jet_exp(-0.5_wp*gj)
      rj = -jet_product(g(:,1), ej)
      jet = 0._wp
      if (state_spherical) then
        aj = 0.5_wp*(gj-rj)
        oj = 0._wp
      else
        fj = jet_exp(rj-0.5_wp*gj)
        oj = jet_product(g(:,3), fj)/state_r_e
        ! The axis trace of gama depends on s only.
        phi1 = exp(0.5_wp*axis(1))*(1._wp+0.5_wp*axis(1))
        phi2 = exp(0.5_wp*axis(1))*(1._wp+0.25_wp*axis(1))
        aj = -0.5_wp*(gj+rj)+g(:,4)
        aj(1) = aj(1)+axis(1)
        aj(2) = aj(2)+axis(2)
        aj(4) = aj(4)+(axis_g(3)-phi2*axis(2)**2)/phi1
      end if
      jet(1,:) = rj; jet(2,:) = gj; jet(3,:) = aj; jet(4,:) = oj
      jet(:,1) = values
      jet(:,2) = values_ds
      if (flip) jet(:,[3,5]) = -jet(:,[3,5])
      if (s(k) == 0._wp) jet(:,[2,4,5]) = ieee_value(1._wp, ieee_quiet_nan)
    end subroutine point_jets

    pure function jet_product(u, v) result(w)
      real(wp), intent(in) :: u(6), v(6)
      real(wp) :: w(6)
      w(1) = u(1)*v(1)
      w(2) = u(2)*v(1)+u(1)*v(2)
      w(3) = u(3)*v(1)+u(1)*v(3)
      w(4) = u(4)*v(1)+2._wp*u(2)*v(2)+u(1)*v(4)
      w(5) = u(5)*v(1)+u(2)*v(3)+u(3)*v(2)+u(1)*v(5)
      w(6) = u(6)*v(1)+2._wp*u(3)*v(3)+u(1)*v(6)
    end function jet_product

    pure function jet_exp(u) result(w)
      real(wp), intent(in) :: u(6)
      real(wp) :: w(6)
      w(1) = exp(u(1))
      w(2:3) = w(1)*u(2:3)
      w(4) = w(1)*(u(2)*u(2)+u(4))
      w(5) = w(1)*(u(2)*u(3)+u(5))
      w(6) = w(1)*(u(3)*u(3)+u(6))
    end function jet_exp
  end subroutine evaluate_points
end module green_evaluation_mod
