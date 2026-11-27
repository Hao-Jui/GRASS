! Cell Green rule (green_rule = GREEN_CELL) on MPA1 at e_c = 0.8e15 g/cm^3, MDIV 41: self-convergence of a sphere, an
! axis-0.80 star and axis-0.70 const_j and uryu stars between SDIV 101 and 201, the Green evaluator at the nodes and
! between them and its jets, and the SACRA table on an export grid other than the solver's. Argument export-refused:
! the native selector refuses such a grid.
program test_green_rule
  use precision_mod, only: wp
  use para_mod, only: initialize_theory, active_theory, THEORY_GR, solver_type, eos_file, SDIV, MDIV, &
    A_diff, lambda1, lambda2, angular_collocation, COLLOCATION_LEG, green_rule, GREEN_CELL, GREEN_NODAL, e_center, p_center, h_center, C, &
    KSCALE, r_ratio, Omega_e, Omega_c, shooting, SHOOT_2D, FIX2, neutral_equilibrium_tol, mass, ang_mom, r_e, MSUN, &
    s_gp, mu, rho, gama, alpha, ww, sacra_sdiv, sacra_mdiv
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig, grid_nodes
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use green_evaluation_mod, only: green_evaluate
  use spectral_hub_mod, only: gauss_legendre
  use exporter_mod, only: initial_data_for_sacra_aei
  use spin_workspace_mod, only: radial_quad_weights
  use test_utils
  implicit none
  character(len=32) :: mode
  real(wp) :: m_fine, re_fine, j_fine, m_native, re_native, j_native, native_gap(3), rule_gap(3)
  real(wp), allocatable :: s_fine(:), fine(:,:,:), native_fine(:,:,:)

  call get_command_argument(1, mode)
  if (mode == 'export-refused') then
    call setup(101, GREEN_NODAL)
    sacra_sdiv = 201
    call initial_data_for_sacra_aei('Res/test_green_rule_refused.dat')
    error stop 'test_green_rule: the native export grid was not refused'
  end if

  ! Sphere: the 101 globals against the 201 ones, closer under the rule than under the native rule.
  call setup(201, GREEN_NODAL); call solve(1._wp)
  m_native = mass; re_native = r_e
  call setup(101, GREEN_NODAL); call solve(1._wp)
  native_gap(1:2) = [abs(mass/m_native-1._wp), abs(r_e/re_native-1._wp)]
  call setup(201, GREEN_CELL); call solve(1._wp)
  m_fine = mass; re_fine = r_e
  call setup(101, GREEN_CELL); call solve(1._wp)
  rule_gap(1:2) = [abs(mass/m_fine-1._wp), abs(r_e/re_fine-1._wp)]
  write(*,'(a,4es10.2)') '  sphere |101/201-1| M R_e: rule, native', rule_gap(1:2), native_gap(1:2)
  call assert_true('sphere M and R_e 101 vs 201, rule below native', all(rule_gap(1:2) < native_gap(1:2)))

  ! Axis 0.80: the same, keeping the 201 fields of both rules for the evaluator; the rule 101 solve comes last.
  call setup(201, GREEN_NODAL); call solve(0.8_wp)
  m_native = mass; re_native = r_e; j_native = ang_mom
  native_fine = fields()
  call setup(101, GREEN_NODAL); call solve(0.8_wp)
  native_gap = [abs(mass/m_native-1._wp), abs(r_e/re_native-1._wp), abs(ang_mom/j_native-1._wp)]
  native_fine = native_fine(1::2,:,:)-fields()
  call setup(201, GREEN_CELL); call solve(0.8_wp)
  m_fine = mass; re_fine = r_e; j_fine = ang_mom
  s_fine = s_gp
  fine = fields()
  call setup(101, GREEN_CELL); call solve(0.8_wp)
  rule_gap = [abs(mass/m_fine-1._wp), abs(r_e/re_fine-1._wp), abs(ang_mom/j_fine-1._wp)]
  write(*,'(a,6es10.2)') '  0.80 |101/201-1| M R_e J: rule, native', rule_gap, native_gap
  call assert_true('0.80 M, R_e and J 101 vs 201, rule below native', all(rule_gap < native_gap))

  call evaluator_checks()
  call export_check()
  call law_rows('const_j')
  call law_rows('uryu')
  call test_summary('green_rule')

contains

  function fields() result(state)
    real(wp), allocatable :: state(:,:,:)
    allocate(state(SDIV,MDIV,4))
    state(:,:,1) = rho; state(:,:,2) = gama; state(:,:,3) = alpha; state(:,:,4) = ww
  end function fields

  subroutine setup(n_s, rule, law)
    integer, intent(in) :: n_s, rule
    character(*), intent(in), optional :: law
    active_theory = THEORY_GR
    solver_type = 'uniform'
    if (present(law)) solver_type = law
    A_diff = 0.5_wp; lambda1 = 1.5_wp; lambda2 = 0.3_wp
    eos_file = 'MPA1'
    SDIV = n_s
    MDIV = 41
    angular_collocation = COLLOCATION_LEG
    ! The workspace keeps its radial quadrature weights between solves, at the size of the first grid.
    if (allocated(radial_quad_weights)) then
      if (size(radial_quad_weights) /= n_s) deallocate(radial_quad_weights)
    end if
    call initialize_theory()
    call loadEos
    call make_grid
    call GridTrig
    green_rule = rule
    sacra_sdiv = 0; sacra_mdiv = 0
  end subroutine setup

  ! A differential law at axis 0.70 (test_gr_constj and test_gr_uryu parameters): the 101 globals against the 201 ones,
  ! closer under the rule than under the native rule or within the 1e-5 root tolerance of the nodal law solves
  ! (update_angular_velocity), which bounds both.
  subroutine law_rows(law)
    character(*), intent(in) :: law
    real(wp) :: fine_globals(3), gap(3,2)
    integer :: rule, k
    integer, parameter :: rules(2) = [GREEN_NODAL, GREEN_CELL]

    do k = 1, 2
      rule = rules(k)
      call setup(201, rule, law); call solve(0.7_wp)
      fine_globals = [mass, r_e, ang_mom]
      call setup(101, rule, law); call solve(0.7_wp)
      gap(:,k) = abs([mass, r_e, ang_mom]/fine_globals-1._wp)
    end do
    write(*,'(a,a,6es10.2)') '  ', law//' |101/201-1| M R_e J: rule, native', gap(:,2), gap(:,1)
    call assert_true(law//' M, R_e and J 101 vs 201, rule below native or the root tolerance', &
      all(gap(:,2) < max(gap(:,1), 1.e-5_wp)))
  end subroutine law_rows

  ! From the spherical guess to axis ratio, iterated to 1e-12.
  subroutine solve(ratio)
    real(wp), intent(in) :: ratio
    e_center = 0.8e15_wp*C*C*KSCALE
    p_center = p_at_e(e_center)
    h_center = h_at_p(p_center)
    r_ratio = 1._wp; Omega_e = 0._wp; Omega_c = 0._wp
    call sphere
    r_ratio = ratio
    shooting = SHOOT_2D
    FIX2 = 'neutral'
    neutral_equilibrium_tol = 1.e-12_wp
    call rotation_solver()
  end subroutine solve

  ! At the nodes the evaluator returns the solved fields; at the 201 nodes it is as close to the 201 solution between
  ! the 101 nodes as on them.
  subroutine evaluator_checks()
    real(wp), allocatable :: sp(:), mp(:), f(:,:), solved(:,:,:)
    real(wp) :: node_gap, on_gap(4), off_gap(4), scale
    integer :: i, m, k, field, status

    allocate(solved(SDIV,MDIV,4))
    solved(:,:,1) = rho; solved(:,:,2) = gama; solved(:,:,3) = alpha; solved(:,:,4) = ww
    allocate(sp(SDIV*MDIV), mp(SDIV*MDIV), f(SDIV*MDIV,4))
    k = 0
    do i = 1, SDIV
      do m = 1, MDIV
        k = k+1; sp(k) = s_gp(i); mp(k) = mu(m)
      end do
    end do
    call green_evaluate(sp, mp, f, status)
    call assert_true('evaluator status at the nodes', status == 0)
    node_gap = 0._wp
    do field = 1, 4
      k = 0
      do i = 1, SDIV
        do m = 1, MDIV
          k = k+1
          node_gap = max(node_gap, abs(f(k,field)-solved(i,m,field))/maxval(abs(solved(:,:,field))))
        end do
      end do
    end do
    call assert_true('evaluator at the nodes to 1e-10', node_gap <= 1.e-10_wp)

    deallocate(sp, mp, f)
    allocate(sp(size(s_fine)*MDIV), mp(size(s_fine)*MDIV), f(size(s_fine)*MDIV,4))
    k = 0
    do i = 1, size(s_fine)
      do m = 1, MDIV
        k = k+1; sp(k) = s_fine(i); mp(k) = mu(m)
      end do
    end do
    call green_evaluate(sp, mp, f, status)
    call assert_true('evaluator status at the 201 nodes', status == 0)
    on_gap = 0._wp; off_gap = 0._wp
    do field = 1, 4
      scale = maxval(abs(fine(:,:,field)))
      k = 0
      do i = 1, size(s_fine)
        do m = 1, MDIV
          k = k+1
          if (mod(i-1, 2) == 0) then
            on_gap(field) = max(on_gap(field), abs(f(k,field)-fine(i,m,field))/scale)
          else
            off_gap(field) = max(off_gap(field), abs(f(k,field)-fine(i,m,field))/scale)
          end if
        end do
      end do
      call assert_true('evaluator between the nodes as on them', off_gap(field) <= 2._wp*on_gap(field)+1.e-12_wp)
    end do
    write(*,'(a,es10.2,8es10.2)') '  evaluator: nodes, 201 on, 201 off', node_gap, on_gap, off_gap
    do field = 1, 4
      call assert_true('101 fields closer to 201 under the rule', &
        on_gap(field) < maxval(abs(native_fine(:,:,field)))/maxval(abs(fine(:,:,field))))
    end do
    call jet_identities()
  end subroutine evaluator_checks

  ! The evaluator's jets on one interior cell at fixed mu and one angular interval at fixed s: the 8-point Gauss
  ! integral of each derivative channel equals the change of the channel it differentiates (d_s of value, d_ss of
  ! d_s, d_s of d_theta; d_theta of value, d_thetatheta of d_theta), over the integrand's size times the interval.
  subroutine jet_identities()
    integer, parameter :: n = 8, pairs(2,5) = reshape([2,1, 4,2, 5,3, 3,1, 6,3], [2,5])
    real(wp) :: gx(n), gw(n), sp(n+2), mp(n+2), f(n+2,4), jets(n+2,4,6), a, b, gap(5), length, scale
    integer :: status, field, k

    call gauss_legendre(n, gx, gw)
    gap = 0._wp
    do k = 1, 5
      if (k == 1) then
        a = s_gp(SDIV/4); b = s_gp(SDIV/4+1)
        sp = [a+(b-a)*gx, a, b]; mp = 0.5_wp
      else if (k == 4) then
        a = acos(0.8_wp); b = acos(0.6_wp)
        sp = 0.5_wp*(s_gp(SDIV/4)+s_gp(SDIV/4+1)); mp = cos([a+(b-a)*gx, a, b])
      end if
      if (k == 1 .or. k == 4) then
        call green_evaluate(sp, mp, f, status, jets=jets)
        call assert_true('evaluator jets status', status == 0)
        length = b-a
      end if
      do field = 1, 4
        scale = length*maxval(abs(jets(:n,field,pairs(1,k))))
        if (scale == 0._wp) cycle
        gap(k) = max(gap(k), abs(length*sum(gw*jets(:n,field,pairs(1,k)))- &
          (jets(n+2,field,pairs(2,k))-jets(n+1,field,pairs(2,k))))/scale)
      end do
    end do
    write(*,'(a,5es10.2)') '  evaluator jets, panel identities s, ss, s theta, theta, theta theta', gap
    ! d_ss carries the rule's source, whose EOS-knot kinks inside the cell bound the Gauss rule near 1e-9.
    call assert_true('evaluator jets integrate to their channels', &
      all(gap <= [1.e-9_wp, 1.e-8_wp, 1.e-9_wp, 1.e-12_wp, 1.e-12_wp]))
  end subroutine jet_identities

  ! The SACRA table at 201 x 21 from the 101 x 41 solve: header, rows, the grid laws in the s and mu columns, rest
  ! mass inside and not outside, omg the solver's value.
  subroutine export_check()
    integer, parameter :: n_s = 201, n_mu = 21
    character(len=*), parameter :: path = 'Res/test_green_rule_sacra.dat'
    real(wp) :: s_law(n_s), mu_law(n_mu), w_law(n_mu), header(5), row(13), s_gap, mu_gap, omega_gap
    real(wp) :: rho0_centre, rho0_last
    integer :: unit, header_ints(3), i, m, rows, ios

    sacra_sdiv = n_s; sacra_mdiv = n_mu
    call initial_data_for_sacra_aei(path)
    call grid_nodes(n_s, n_mu, s_law, mu_law, w_law)
    open(newunit=unit, file=path, status='old', action='read')
    read(unit,*) header_ints, header
    call assert_true('export header SDIV MDIV s_pwr', all(header_ints == [n_s, n_mu, 1]))
    s_gap = 0._wp; mu_gap = 0._wp; omega_gap = 0._wp; rows = 0
    rho0_centre = 0._wp; rho0_last = 1._wp
    do i = 1, n_s
      do m = 1, n_mu
        read(unit, *, iostat=ios) row
        if (ios /= 0) exit
        rows = rows+1
        s_gap = max(s_gap, abs(row(1)-s_law(i)))
        mu_gap = max(mu_gap, abs(row(2)-mu_law(m)))
        omega_gap = max(omega_gap, abs(row(12)-header(4)))
        if (i == 1) rho0_centre = row(10)
        if (i == n_s) rho0_last = row(10)
      end do
    end do
    close(unit, status='delete')
    call assert_true('export rows', rows == n_s*n_mu)
    call assert_true('export s and mu on the grid laws', s_gap <= 1.e-15_wp .and. mu_gap <= 1.e-15_wp)
    call assert_true('export omg is the header Omega_e', omega_gap == 0._wp)
    call assert_true('export rest mass at the centre, none at SMAX', rho0_centre > 0._wp .and. rho0_last == 0._wp)
  end subroutine export_check
end program test_green_rule
