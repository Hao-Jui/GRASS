! DISPOSABLE evidence driver (stage 3a checks 5, 6 and the check-4 Einstein-row resolution criterion).
! Usage: resolution <SDIV> <slope 0|1>. Root of sigma_F^2 by a 5-point quadratic fit around 2.590575e15;
! Einstein rows (s = 0) on the step-2b solution at 2.590575e15; with slope = 1, dR_d/de_c from step 2b.
program resolution
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, MSUN, s_gp, S_E, &
    rho, gama, alpha, ww, enthalpy, omg, initialize_theory, neutral_equilibrium_tol
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use JFNK_mod, only: pack_relaxation_fields, relaxation_vector_size
  use lapack_interfaces_mod, only: dgesv
  use cheb_mod, only: cheb_std_base
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use stationary_metric_mod, only: stationary_point
  use radial_neutral_mod, only: solve_radial_neutral, prepare_radial_node
  use radial_qnm_mod, only: assemble_radial_qnm_pencil, solve_radial_qnm
  implicit none
  real(wp), parameter :: E_ROOT = 2.590575e15_wp, STEP = 1.e-3_wp
  real(wp), allocatable :: x(:), xc(:), values(:), vectors(:,:), xi(:,:), rough(:), a0(:,:), a2(:,:), eul(:,:), psi(:), v(:)
  integer, allocatable :: nodes(:)
  real(wp) :: fe(5), fs(5), co(0:2), t, eroot, slope, rd(5), t0, t1
  integer :: status, n_state, nf, nb, j, k, do_slope
  character(len=32) :: arg
  call get_command_argument(1, arg); read(arg,*) SDIV
  call get_command_argument(2, arg); read(arg,*) do_slope
  MDIV = 41; neutral_equilibrium_tol = 1.e-12_wp
  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = 'neutral_N1_K100'
  call initialize_theory(); timing = .false.; shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  call set_energy(E_ROOT)
  call make_grid; call GridTrig
  n_state = relaxation_vector_size(6)+1; nb = SDIV*MDIV; nf = count(s_gp <= S_E)
  allocate(x(n_state), xc(n_state)); r_ratio = 1._wp
  call sphere
  rd = 0._wp
  do j = 1, 5
    fe(j) = E_ROOT*(1._wp+STEP*real(j-3, wp))
    call set_energy(fe(j)); call rotation_solver; call pack_state(x)
    if (j == 3) xc = x
    call cpu_time(t0)
    call solve_radial_qnm(x, values, vectors, xi, nodes, status, roughness=rough)
    call cpu_time(t1)
    fs(j) = huge(1._wp)
    do k = 1, size(values)
      if (rough(k) <= 0.1_wp .and. nodes(k) == 0) then
        fs(j) = values(k); exit
      end if
    end do
    if (do_slope == 1 .and. j /= 3) then
      call solve_radial_neutral(x, 1.e-6_wp, rd(j), psi, status)
    end if
    write(*,'(A,I5,ES20.12,A,ES22.13,A,F8.2,A,ES15.7)') 'RES SDIV ', SDIV, fe(j), ' sigma_F^2 ', fs(j), ' cpu s ', t1-t0, &
      ' R_d [Msun] ', rd(j)/MSUN
  end do
  call cheb_std_base(2, 5, fe, fs, fe(1), fe(5), co)
  t = 2._wp*(co(0)-co(2))/(-co(1)-sign(1._wp, co(1))*sqrt(co(1)**2-8._wp*co(2)*(co(0)-co(2))))
  eroot = 0.5_wp*(fe(1)+fe(5))+0.5_wp*(fe(5)-fe(1))*t
  slope = (co(1)+4._wp*co(2)*t)/(0.5_wp*(fe(5)-fe(1)))
  write(*,'(A,I5,A,ES20.12,A,ES12.4,A,ES14.6)') 'RES SDIV ', SDIV, ' root of sigma_F^2 ', eroot, ' relative to 2b 401 root ', &
    (eroot-E_ROOT)/E_ROOT, ' d sigma_F^2/d e_c [per 1e15 g/cm^3] ', slope*1.e15_wp
  if (do_slope == 1) write(*,'(A,ES14.6,A,ES14.6)') 'RES dR_d/de_c [Msun per 1e15 g/cm^3] ', &
    (rd(4)-rd(2))/(fe(4)-fe(2))/MSUN*1.e15_wp, '  factor (d sigma^2/de)/(dR_d/de) [code per Msun] ', slope/((rd(4)-rd(2))/(fe(4)-fe(2))/MSUN)
  ! Einstein rows (s = 0) on the step-2b solution at E_ROOT.
  x = xc
  call load_state(x)
  call solve_radial_neutral(x, 1.e-6_wp, rd(3), psi, status, eulerian=eul)
  call assemble_radial_qnm_pencil(x, a0, a2, status)
  call two_b(v)
  write(*,'(A,I5,A,3ES11.3,A,3ES11.3)') 'RES SDIV ', SDIV, ' Einstein Q^r_r int/surf+-3/ext ', tr(2,nf-4), tr(nf-3,nf+3), &
    tr(nf+4,SDIV-1), '  Q^t_t ', tr(SDIV+2,SDIV+nf-4), tr(SDIV+nf-3,SDIV+nf+3), tr(SDIV+nf+4,2*SDIV-1)
  write(*,'(A,I5,A,2ES11.3,A,ES14.6)') 'RES SDIV ', SDIV, ' fluid Euler/EOS 2..nf-4 ', tr(2*SDIV+nf+2,2*SDIV+2*nf-4), &
    tr(2*SDIV+2*nf+2,2*SDIV+3*nf-4), ' R_d(E_ROOT) [Msun] ', rd(3)/MSUN
contains
  subroutine set_energy(energy_cgs)
    real(wp), intent(in) :: energy_cgs
    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  end subroutine set_energy
  subroutine pack_state(y)
    real(wp), intent(out) :: y(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    fields(:,:,1) = rho; fields(:,:,2) = gama; fields(:,:,3) = alpha
    fields(:,:,4) = ww; fields(:,:,5) = enthalpy; fields(:,:,6) = omg
    call pack_relaxation_fields(fields, y(1:n_state-1))
    y(n_state) = r_e
  end subroutine pack_state
  subroutine load_state(y)
    use JFNK_mod, only: unpack_relaxation_fields
    real(wp), intent(in) :: y(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    call unpack_relaxation_fields(y(1:n_state-1), fields)
    rho = fields(:,:,1); gama = fields(:,:,2); alpha = fields(:,:,3)
    ww = fields(:,:,4); enthalpy = fields(:,:,5); omg = fields(:,:,6)
    r_e = y(n_state); h_center = y(4*nb+1)
  end subroutine load_state
  subroutine two_b(vec)
    real(wp), allocatable, intent(out) :: vec(:)
    type(stationary_point) :: point
    real(wp), allocatable :: sl(:,:), cu(:,:), blk(:,:), rhs(:,:)
    real(wp) :: bg(3,3), cs2, dn, dhr, dsr, d2, ut, rg
    integer, allocatable :: piv(:), rows(:)
    integer :: i, st, info
    allocate(vec(size(a0,1)), sl(SDIV,3), cu(SDIV,3), blk(nf,nf), rhs(nf,1), piv(nf), rows(nf))
    do i = 1, 3
      call deriv_s_and_ss_1d(x((i-1)*nb+1:(i-1)*nb+SDIV), sl(:,i), cu(:,i))
    end do
    vec = 0._wp
    vec(1:SDIV) = 0.5_wp*(eul(:,1)+eul(:,2)); vec(SDIV+1:2*SDIV) = eul(:,3)
    do i = 1, nf
      call prepare_radial_node(x, i, sl, cu, point, bg, cs2, dn, dhr, dsr, d2, ut, rg, st)
      vec(2*SDIV+nf+i) = bg(2,1)*eul(i,4); vec(2*SDIV+2*nf+i) = dn*eul(i,4)
    end do
    rows = [(2*SDIV+i, i = 1, nf-1), 2*SDIV+2*nf]
    blk = a0(rows,2*SDIV+1:2*SDIV+nf)
    rhs(:,1) = -matmul(a0(rows,:), vec)
    call dgesv(nf, 1, blk, nf, piv, rhs, nf, info)
    vec(2*SDIV+1:2*SDIV+nf) = rhs(:,1)
  end subroutine two_b
  real(wp) function tr(i0, i1)
    integer, intent(in) :: i0, i1
    integer :: i
    real(wp) :: tt
    tr = 0._wp
    do i = i0, i1
      tt = maxval(abs(a0(i,:)*v)); if (tt <= tiny(1._wp)) cycle
      tr = max(tr, abs(dot_product(a0(i,:), v))/tt)
    end do
  end function tr
end program resolution
