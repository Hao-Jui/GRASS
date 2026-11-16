module radial_qnm_mod
  ! Role: dynamical modes and verification only; the zero-frequency stability boundary is located by the neutral solver (neutral_constraint_mod).
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, s_gp, PI
  use neutral_result_mod, only: projected_mode, NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use toolkit_mod, only: integrate_profiles
  use stationary_metric_mod, only: stationary_point, linearized_ricci, trace_reversed_stress
  use axisymmetric_fluid_rows_mod, only: evaluate_axisymmetric_fluid_rows, potential_variation_metric
  use radial_neutral_mod, only: radial_background, prepare_radial_node
  use f_mode_continuation_mod, only: real_generalized_eigenpairs, select_physical_overlap
  implicit none
  private
  public :: assemble_radial_qnm_pencil, solve_radial_qnm, sign_changes

  ! Local jets at a node: delta nu, delta alpha (value, d_r, d_rr each), xi^r, d_r xi^r, delta h,
  ! d_r delta h, delta n. Local rows: Q^t_t, Q^r_r, fluid rows 3, 5, 7 (the pencil rows), then the
  ! implied Q^t_r and Q^theta_theta (diagnostics only).
  integer, parameter :: LOCAL_JETS = 11, PENCIL_ROWS = 5, LOCAL_ROWS = 7

contains

  ! Radial (l = 0) pencil a0 v = sigma^2 a2 v of the nonrotating GR background x (the packed frozen
  ! state of solve_radial_neutral), time dependence exp(s t), sigma^2 = -s^2. Unknowns v = [delta nu,
  ! delta alpha on all SDIV nodes; xi^r, delta h, delta n on the n_fluid fluid nodes]. Circular
  ! four-potential perturbation with delta gamma = delta nu + delta alpha, delta rho = delta nu -
  ! delta alpha (isotropic, h_tr = 0); delta h is the specific-enthalpy perturbation. Rows: Q^r_r
  ! (delta nu block) and Q^t_t (delta alpha block) on nodes 2..SDIV-1, Q = E - g tr(E)/2 with
  ! E = linearized Ricci - 8 pi trace-reversed stress; with v^r = s xi^r, fluid rows 5 (nodes
  ! 2..surface-1) and 7 (centre..surface-1), the baryon row 3 locally at nodes 2, 3 and integrated from
  ! the centre at nodes 4..surface, beta xi^r(r_j) + int_0^{r_j} delta beta dr = 0 (shared radial
  ! quadrature): on the surface node beta = 0 leaves int delta beta = 0, the regularity the local rows
  ! cannot impose where n = 0 (they admit the equilibrium-family tangent at every density). Surface
  ! node closure: Delta h = delta h + xi^r d_r h = 0 and the regular limit delta n = (dn/dH) delta h/h of
  ! row 7; its density source has the aligned-surface half weight. Centre d_s delta nu = d_s delta alpha
  ! = xi^r = d_s delta h = 0; delta nu = delta alpha = 0 on the outer node.
  ! The rows are polynomial in s and are sampled at s = 0, +-1; odd_part returns the largest odd
  ! coefficient over its row's size (zero up to rounding). adiabatic_index replaces dp/de in row 7
  ! by Gamma1 p/(e+p) without an entropy force (a wrong-variant discriminator only). weights
  ! returns (e+p) sqrt(-g) dr/ds on the fluid nodes (zero at the centre). implied(i,:,1:3) returns, on
  ! nodes 2..SDIV-1, the s coefficient of Q^t_r and the s^0, s^2 coefficients of Q^theta_theta: rows
  ! implied by the radial Bianchi identities, not imposed.
  subroutine assemble_radial_qnm_pencil(x, a0, a2, status, odd_part, adiabatic_index, weights, implied)
    real(wp), intent(in) :: x(:)
    real(wp), allocatable, intent(out) :: a0(:,:), a2(:,:)
    integer, intent(out) :: status
    real(wp), intent(out), optional :: odd_part
    real(wp), intent(in), optional :: adiabatic_index
    real(wp), allocatable, intent(out), optional :: weights(:)
    real(wp), allocatable, intent(out), optional :: implied(:,:,:)
    type(stationary_point) :: point, inner_point
    real(wp), allocatable :: slope(:,:), curvature(:,:), ds_mat(:,:), dss_mat(:,:), fs_mat(:,:), fss_mat(:,:)
    real(wp), allocatable :: cumulative(:,:), unit_profiles(:,:), baryon_density(:,:), beta(:)
    real(wp) :: surface_dn_dH, background(3,3), surface_background(3,3), cs2, row_cs2, dn_dH, dH_dr, ds_dr, d2s_dr2, ut, root_g
    real(wp) :: energy, pressure, local(LOCAL_ROWS,LOCAL_JETS,3), c0(LOCAL_ROWS,LOCAL_JETS), c2(LOCAL_ROWS,LOCAL_JETS)
    real(wp) :: c1(LOCAL_ROWS,LOCAL_JETS), odd, row_size, stencil(SDIV)
    complex(wp) :: hm(4,4), dhm(4,4,4), fluid(7,3), rows(7)
    real(wp), parameter :: S_VALUES(3) = [0._wp, 1._wp, -1._wp]
    integer :: nb, nf, n, i, k, b, q, node_status, row(PENCIL_ROWS), n_rows, n_jets, offset, m

    status = NEUTRAL_BAD_INPUT
    if (present(odd_part)) odd_part = ieee_value(1._wp, ieee_quiet_nan)
    if (.not. radial_background(x, nf)) return
    if (present(adiabatic_index)) then
      if (.not. ieee_is_finite(adiabatic_index) .or. adiabatic_index <= 1._wp) return
    end if
    nb = SDIV*MDIV
    n = 2*SDIV+3*nf
    allocate(a0(n,n), a2(n,n), slope(SDIV,3), curvature(SDIV,3))
    a0 = 0._wp; a2 = 0._wp
    if (present(weights)) then
      allocate(weights(nf))
      weights = 0._wp
    end if
    if (present(implied)) then
      allocate(implied(SDIV,n,3))
      implied = 0._wp
    end if
    do b = 1, 3
      call deriv_s_and_ss_1d(x((b-1)*nb+1:(b-1)*nb+SDIV), slope(:,b), curvature(:,b))
    end do
    call stencil_matrices(SDIV, ds_mat, dss_mat)
    call stencil_matrices(nf, fs_mat, fss_mat)
    ! Weights of the shared radial quadrature from the centre to each fluid node j >= 4 (four points at
    ! least); row j of cumulative integrates over s_gp(1:j), the last one ending on the surface node.
    allocate(cumulative(nf,nf), unit_profiles(nf,nf), baryon_density(nf,n), beta(nf))
    cumulative = 0._wp; unit_profiles = 0._wp; baryon_density = 0._wp; beta = 0._wp
    do k = 1, nf
      unit_profiles(k,k) = 1._wp
    end do
    do k = 4, nf
      call integrate_profiles(s_gp(1:k), unit_profiles(1:k,1:k), cumulative(k,1:k))
    end do

    odd = 0._wp
    do i = 2, SDIV-1
      call prepare_radial_node(x, i, slope, curvature, point, background, cs2, dn_dH, dH_dr, ds_dr, d2s_dr2, &
        ut, root_g, node_status, energy, pressure)
      if (node_status /= NEUTRAL_OK) return
      if (i == 2) inner_point = point
      if (i == nf) then
        surface_background = background; surface_dn_dH = dn_dH
      end if
      if (present(weights) .and. i <= nf) weights(i) = (energy+pressure)*root_g/ds_dr
      point%u = [ut, 0._wp, 0._wp, 0._wp]
      point%uc = matmul(point%g, point%u)
      point%e = energy; point%p = pressure
      ! A node-aligned surface carries half of the density jump of the source (static-tide convention).
      point%density_response_weight = 1._wp
      if (i == nf) point%density_response_weight = 0.5_wp
      row_cs2 = cs2
      if (present(adiabatic_index) .and. energy+pressure > 0._wp) row_cs2 = adiabatic_index*pressure/(energy+pressure)
      n_rows = 2; n_jets = 6
      if (i <= nf) then
        n_rows = PENCIL_ROWS; n_jets = LOCAL_JETS
      end if
      do q = 1, 3
        call node_rows(point, background, row_cs2, S_VALUES(q), i <= nf, local(:,:,q), node_status)
        if (node_status /= NEUTRAL_OK) return
      end do
      c0 = local(:,:,1)
      c1 = 0.5_wp*(local(:,:,2)-local(:,:,3))
      c2 = 0.5_wp*(local(:,:,2)+local(:,:,3))-c0
      do k = 1, n_rows
        row_size = max(maxval(abs(c0(k,1:n_jets))), maxval(abs(c2(k,1:n_jets))))
        if (row_size > 0._wp) odd = max(odd, maxval(abs(c1(k,1:n_jets)))/row_size)
      end do
      ! Baryon rows: local at nodes 2, 3, integrated from the centre at nodes 4..surface (below); the
      ! surface node (n = c_s^2 = 0) takes its closure rows below instead of rows 3, 5, 7.
      row = [SDIV+i, i, 0, 2*SDIV+nf+i, 2*SDIV+2*nf+i]
      if (i <= 3) row(3) = 2*SDIV+i
      if (i == nf) row(3:5) = 0
      if (i <= nf) beta(i) = background(1,1)*ut*root_g
      do q = 1, n_jets
        call jet_stencil(q)
        do k = 1, n_rows
          if (row(k) == 0) cycle
          a0(row(k),offset+1:offset+m) = a0(row(k),offset+1:offset+m)+c0(k,q)*stencil(1:m)
          a2(row(k),offset+1:offset+m) = a2(row(k),offset+1:offset+m)+c2(k,q)*stencil(1:m)
        end do
        ! delta beta of row 3 at zero displacement (the d(beta xi^r)/dr part is integrated exactly).
        if (i <= nf .and. q /= 7 .and. q /= 8) baryon_density(i,offset+1:offset+m) = &
          baryon_density(i,offset+1:offset+m)+ut*root_g/ds_dr*c0(3,q)*stencil(1:m)
        if (present(implied)) then
          implied(i,offset+1:offset+m,1) = implied(i,offset+1:offset+m,1)+c1(6,q)*stencil(1:m)
          implied(i,offset+1:offset+m,2) = implied(i,offset+1:offset+m,2)+c0(7,q)*stencil(1:m)
          implied(i,offset+1:offset+m,3) = implied(i,offset+1:offset+m,3)+c2(7,q)*stencil(1:m)
        end if
      end do
    end do

    ! Centre: regularity rows, and row 7 from the centre EOS (row 7 is algebraic; the node-2 point only
    ! satisfies the geometry checks of the shared body, the centre being singular in these coordinates).
    a0(1,1:SDIV) = ds_mat(1,:)
    a0(SDIV+1,SDIV+1:2*SDIV) = ds_mat(1,:)
    a0(2*SDIV+1,2*SDIV+1) = 1._wp
    a0(2*SDIV+nf+1,2*SDIV+nf+1:2*SDIV+2*nf) = fs_mat(1,:)
    call prepare_radial_node(x, 1, slope, curvature, point, background, cs2, dn_dH, dH_dr, ds_dr, d2s_dr2, &
      ut, root_g, node_status, energy, pressure)
    if (node_status /= NEUTRAL_OK) return
    if (present(adiabatic_index)) cs2 = adiabatic_index*pressure/(energy+pressure)
    do k = 1, 2
      fluid = 0._wp
      if (k == 1) fluid(7,1) = 1._wp
      if (k == 2) fluid(6,1) = 1._wp
      hm = 0._wp; dhm = 0._wp
      call evaluate_axisymmetric_fluid_rows(inner_point, background, cs2, (0._wp, 0._wp), hm, dhm, fluid, rows, &
        node_status)
      if (node_status /= NEUTRAL_OK) return
      a0(2*SDIV+2*nf+1,2*SDIV+(k-1)*nf+nf+1) = real(rows(7), wp)
    end do
    ! Outer node and the material surface.
    a0(SDIV,SDIV) = 1._wp
    a0(2*SDIV,2*SDIV) = 1._wp
    ! Integrated baryon rows beta xi^r(r_j) + int_0^{r_j} delta beta dr = 0, j = 4..surface; on the surface
    ! node beta = 0 leaves the global baryon number of the perturbation (zero for s /= 0, the step-2b
    ! R_d = 0 at s = 0). Local rows with beta = 0 on the surface node cannot select the regular branch.
    do k = 4, nf
      a0(2*SDIV+k,:) = matmul(cumulative(k,1:k), baryon_density(1:k,:))
      a0(2*SDIV+k,2*SDIV+k) = a0(2*SDIV+k,2*SDIV+k)+beta(k)
    end do
    ! Surface closure: Delta h = delta h + xi^r d_r h = 0 (material surface) and the EOS row in its
    ! regular limit delta n = (dn/dH) delta h/h; with them the local baryon row there holds.
    a0(2*SDIV+2*nf,2*SDIV+2*nf) = 1._wp
    a0(2*SDIV+2*nf,2*SDIV+nf) = surface_background(2,2)
    a0(2*SDIV+3*nf,2*SDIV+3*nf) = 1._wp
    a0(2*SDIV+3*nf,2*SDIV+2*nf) = -surface_dn_dH/surface_background(2,1)
    if (.not. all(ieee_is_finite(a0)) .or. .not. all(ieee_is_finite(a2))) return
    if (present(odd_part)) odd_part = odd
    status = NEUTRAL_OK

  contains

    ! Global row (offset, m, stencil) of local jet q at node i.
    subroutine jet_stencil(q)
      integer, intent(in) :: q

      select case (q)
      case (1:6)
        offset = 0
        if (q > 3) offset = SDIV
        m = SDIV
        select case (mod(q-1,3))
        case (0)
          stencil = 0._wp; stencil(i) = 1._wp
        case (1)
          stencil = ds_mat(i,:)*ds_dr
        case default
          stencil = dss_mat(i,:)*ds_dr**2+ds_mat(i,:)*d2s_dr2
        end select
      case default
        offset = 2*SDIV+nf*((q-7)/2)
        m = nf
        if (q == 7 .or. q == 9 .or. q == 11) then
          stencil(1:nf) = 0._wp; stencil(i) = 1._wp
        else
          stencil(1:nf) = fs_mat(i,:)*ds_dr
        end if
      end select
    end subroutine jet_stencil
  end subroutine assemble_radial_qnm_pencil

  ! Local rows (Q^t_t, Q^r_r, fluid rows 3, 5, 7, Q^t_r, Q^theta_theta) of each unit jet at one node
  ! and one real s; exterior nodes (fluid false) have only the metric jets and Einstein rows.
  subroutine node_rows(point, background, cs2, s, fluid_node, local, status)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: background(3,3), cs2, s
    logical, intent(in) :: fluid_node
    real(wp), intent(out) :: local(LOCAL_ROWS,LOCAL_JETS)
    integer, intent(out) :: status
    complex(wp) :: hm(4,4), dhm(4,4,4), ddhm(4,4,4,4), fluid(7,3), rows(7), velocity(4)
    complex(wp) :: ricci(4,4), stress(4,4), einstein(4,4), trace
    real(wp) :: delta_potentials(4,3), second(4,3), weight(4), de, dp
    integer :: k, n_jets

    status = NEUTRAL_OK
    local = 0._wp
    n_jets = 6
    if (fluid_node) n_jets = LOCAL_JETS
    do k = 1, n_jets
      delta_potentials = 0._wp; second = 0._wp; fluid = 0._wp
      if (k <= 6) then
        ! (gamma, rho, tau, omega) variations of delta nu and delta alpha.
        weight = [1._wp, 1._wp, 0._wp, 0._wp]
        if (k > 3) weight = [1._wp, -1._wp, 1._wp, 0._wp]
        select case (mod(k-1,3))
        case (0); delta_potentials(:,1) = weight
        case (1); delta_potentials(:,2) = weight
        case default; second(:,1) = weight
        end select
      else
        select case (k)
        case (7); fluid(1,1) = 1._wp; fluid(3,1) = s
        case (8); fluid(1,2) = 1._wp
        case (9); fluid(7,1) = 1._wp
        case (10); fluid(7,2) = 1._wp
        case default; fluid(6,1) = 1._wp
        end select
      end if
      call potential_variation_metric(point, delta_potentials, hm, dhm, second, ddhm)
      dhm(:,:,1) = s*hm
      ddhm(:,:,1,2:3) = s*dhm(:,:,2:3)
      ddhm(:,:,2:3,1) = s*dhm(:,:,2:3)
      ddhm(:,:,1,1) = s*s*hm
      stress = 0._wp
      if (fluid_node) then
        call evaluate_axisymmetric_fluid_rows(point, background, cs2, cmplx(s, 0._wp, wp), hm, dhm, fluid, rows, &
          status, delta_velocity=velocity)
        if (status /= NEUTRAL_OK) return
        ! Cold matter: delta e = h delta n, delta p = n delta h.
        de = background(2,1)*real(fluid(6,1), wp)*point%density_response_weight
        dp = background(1,1)*real(fluid(7,1), wp)
        call trace_reversed_stress(point, de, dp, velocity, hm, stress)
        local(3:5,k) = real(rows([3,5,7]), wp)
      end if
      call linearized_ricci(point, hm, dhm, ddhm, ricci)
      einstein = ricci-8._wp*PI*stress
      trace = sum(point%gi*einstein)
      einstein = einstein-0.5_wp*point%g*trace
      local(1,k) = real(point%gi(1,1)*einstein(1,1), wp)
      local(2,k) = real(point%gi(2,2)*einstein(2,2), wp)
      local(6,k) = real(point%gi(1,1)*einstein(1,2), wp)
      local(7,k) = real(point%gi(3,3)*einstein(3,3), wp)
    end do
    if (.not. all(ieee_is_finite(local))) status = NEUTRAL_BAD_INPUT
  end subroutine node_rows

  ! d/ds and d2/ds2 matrices of the shared seven-point stencils on m nodes.
  subroutine stencil_matrices(m, first, second)
    integer, intent(in) :: m
    real(wp), allocatable, intent(out) :: first(:,:), second(:,:)
    real(wp), allocatable :: unit(:)
    integer :: j

    allocate(first(m,m), second(m,m), unit(m))
    do j = 1, m
      unit = 0._wp; unit(j) = 1._wp
      call deriv_s_and_ss_1d(unit, first(:,j), second(:,j))
    end do
  end subroutine stencil_matrices

  ! Real eigenpairs of the radial pencil of x, ascending sigma^2: values, vectors (unknowns of
  ! assemble_radial_qnm_pencil), the displacement xi^r on the fluid nodes (unit maximum, positive on
  ! the surface node) and its sign changes on nodes 2..surface. Rows and columns are equilibrated
  ! before dggev. With reference (xi^r on the fluid nodes), mode is the eigenpair of largest
  ! (e+p) sqrt(-g) dr/ds weighted overlap (select_physical_overlap, min_overlap). roughness returns, per
  ! eigenpair, max |second difference of xi| / max |xi| over the fluid nodes: small for a displacement
  ! resolved by the grid, O(1) for the surface-node spikes of the discretization.
  subroutine solve_radial_qnm(x, values, vectors, xi, nodes, status, odd_part, adiabatic_index, reference, &
      min_overlap, mode, weights, roughness)
    real(wp), intent(in) :: x(:)
    real(wp), allocatable, intent(out) :: values(:), vectors(:,:), xi(:,:)
    integer, allocatable, intent(out) :: nodes(:)
    integer, intent(out) :: status
    real(wp), intent(out), optional :: odd_part
    real(wp), intent(in), optional :: adiabatic_index, reference(:), min_overlap
    type(projected_mode), intent(out), optional :: mode
    real(wp), allocatable, intent(out), optional :: weights(:), roughness(:)
    real(wp), allocatable :: a0(:,:), a2(:,:), vr(:,:), all_values(:), column_scale(:), w(:), selection(:,:), ref(:)
    integer, allocatable :: order(:)
    real(wp) :: row_scale, peak
    integer :: n, nf, m, i, j, k, info

    allocate(values(0), vectors(0,0), xi(0,0), nodes(0))
    if (present(roughness)) allocate(roughness(0))
    call assemble_radial_qnm_pencil(x, a0, a2, status, odd_part, adiabatic_index, w)
    if (status /= NEUTRAL_OK) return
    if (present(weights)) weights = w
    status = NEUTRAL_BAD_INPUT
    n = size(a0,1)
    nf = (n-2*SDIV)/3
    if (present(reference)) then
      if (size(reference) /= nf .or. .not. present(mode) .or. .not. present(min_overlap)) return
      if (.not. all(ieee_is_finite(reference))) return
    end if
    allocate(vr(n,n), all_values(n), column_scale(n))
    do i = 1, n
      row_scale = max(maxval(abs(a0(i,:))), maxval(abs(a2(i,:))))
      a0(i,:) = a0(i,:)/row_scale
      a2(i,:) = a2(i,:)/row_scale
    end do
    do j = 1, n
      column_scale(j) = max(maxval(abs(a0(:,j))), maxval(abs(a2(:,j))))
      if (column_scale(j) <= 0._wp) return
      a0(:,j) = a0(:,j)/column_scale(j)
      a2(:,j) = a2(:,j)/column_scale(j)
    end do
    status = NEUTRAL_LINEAR_FAILURE
    call real_generalized_eigenpairs(a0, a2, all_values, vr, info)
    if (info /= 0) return
    m = count(all_values /= huge(1._wp))
    deallocate(values, vectors, xi, nodes)
    allocate(values(m), vectors(n,m), xi(nf,m), nodes(m), order(m))
    order = pack([(i, i = 1, n)], all_values /= huge(1._wp))
    ! Insertion sort by sigma^2.
    do i = 2, m
      k = order(i); j = i-1
      do while (j >= 1)
        if (all_values(order(j)) <= all_values(k)) exit
        order(j+1) = order(j); j = j-1
      end do
      order(j+1) = k
    end do
    do k = 1, m
      values(k) = all_values(order(k))
      vectors(:,k) = vr(:,order(k))/column_scale
      xi(:,k) = vectors(2*SDIV+1:2*SDIV+nf,k)
      peak = maxval(abs(xi(:,k)))
      if (peak > 0._wp) xi(:,k) = xi(:,k)/peak
      if (xi(nf,k) < 0._wp) xi(:,k) = -xi(:,k)
      nodes(k) = sign_changes(xi(2:nf,k))
    end do
    if (.not. all(ieee_is_finite(vectors))) return
    if (present(roughness)) roughness = [(maxval(abs(xi(3:nf,k)-2._wp*xi(2:nf-1,k)+xi(1:nf-2,k))), k = 1, m)]
    status = NEUTRAL_OK
    if (.not. present(reference)) return
    allocate(selection(nf,m), ref(nf))
    selection = xi
    ref = sqrt(w)*reference
    if (norm2(ref) <= tiny(1._wp)) then
      status = NEUTRAL_BAD_INPUT
      return
    end if
    ref = ref/norm2(ref)
    ! The candidate coefficients are the eigenvectors themselves; the field map is the identity on xi.
    call identity_selection()
    call select_physical_overlap(selection, vr(1:m,1:m), values, w, ref, min_overlap, mode)
    status = mode%status

  contains

    subroutine identity_selection()
      vr(1:m,1:m) = 0._wp
      do i = 1, m
        vr(i,i) = 1._wp
      end do
    end subroutine identity_selection
  end subroutine solve_radial_qnm

  ! Sign changes along a displacement profile scaled to unit maximum; values at or below 1e-12 are skipped.
  pure integer function sign_changes(values) result(changes)
    real(wp), intent(in) :: values(:)
    real(wp) :: last
    integer :: i

    changes = 0; last = 0._wp
    do i = 1, size(values)
      if (abs(values(i)) <= 1.e-12_wp) cycle
      if (last*values(i) < 0._wp) changes = changes+1
      last = values(i)
    end do
  end function sign_changes
end module radial_qnm_mod
