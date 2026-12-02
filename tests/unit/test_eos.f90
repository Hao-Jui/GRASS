program test_eos
  use precision_mod, only: wp
  use test_utils
  use para_mod, only: num_tab, n_PT, eos_file, log_e, log_h, log_p, log_n0, enthalpy_min, &
    MB, C, G, KSCALE
  use eos_mod, only: loadEos, p_at_e, e_at_p, p_at_e_dual, trace_at_e, &
                     n0_at_e, n0_at_h, e_at_h, p_at_h, h_at_p, &
                     pe_at_h, pressure_derivative_n, eos_pressure_surface, tail_gamma, write_eos_table
  use eos_product_quadrature_mod, only: eos_product_rule, prepare_eos_product_rule, eos_cell_products, &
    EOS_PRODUCT_NODES, EOS_PRODUCT_PRESSURE
  use ad_mod, only: dual
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
  implicit none

  real(wp) :: e_mid, p_mid, h_mid, e_off, e_cgs, p_cgs, trace_ref
  real(wp) :: e_rt, p_rt, h_rt
  real(wp) :: e_from_h, p_from_h
  real(wp) :: pe_p, pe_e
  real(wp) :: n0_e, n0_h
  real(wp) :: dp_fd, dp_pdn, delta
  type(dual) :: e_dual, p_dual
  integer :: mid_idx
  character(len=32) :: test_case

  call get_command_argument(1,test_case)
  if (test_case == 'old-table') then
    eos_file = 'old_table_probe'
    call loadEos
    stop
  end if

  ! Setup: load EOS table
  eos_file = "MPA1"
  call loadEos

  ! Pick mid-table test points
  mid_idx = num_tab / 2
  e_mid = exp(log_e(mid_idx))
  p_mid = p_at_e(e_mid)
  h_mid = exp(log_h(mid_idx))

  ! --- Original tests (3 assertions) ---

  ! 1. Table loaded with positive entries
  call assert_true("num_tab > 0", num_tab > 0)

  ! 2. p_at_e at midpoint is finite
  call assert_true("p_at_e midpoint is finite", ieee_is_finite(p_mid))

  ! 3. p_at_e at midpoint is positive
  call assert_true("p_at_e midpoint is positive", p_mid > 0.0_wp)

  ! 3p - e in km^-2 from cgs values; at 1e15 g/cm^3 the sign is negative, and positive if p is taken in Msun^-2.
  e_cgs = 1.e15_wp
  p_cgs = p_at_e(e_cgs*C*C*KSCALE)/KSCALE
  trace_ref = (3.0_wp*p_cgs*G/C**4 - e_cgs*G/C**2)*1.e10_wp
  call assert_true("trace reference is negative at 1e15", trace_ref < 0.0_wp)
  call assert_true("trace_at_e uses one unit system", &
    abs(trace_at_e(e_cgs*C*C*KSCALE) - trace_ref) < 1.e-12_wp*abs(trace_ref))

  ! --- Round-trip consistency tests (5 assertions) ---

  ! 4. p -> e -> p round-trip
  e_rt = e_at_p(p_mid)
  p_rt = p_at_e(e_rt)
  call assert_rel_near("p->e->p round-trip", p_mid, p_rt, 1e-10_wp)

  ! 5. e -> p -> e round-trip
  p_rt = p_at_e(e_mid)
  e_rt = e_at_p(p_rt)
  call assert_rel_near("e->p->e round-trip", e_mid, e_rt, 1e-10_wp)

  ! 6. e_at_h is finite and positive
  e_from_h = e_at_h(h_mid)
  call assert_true("e_at_h finite+positive", &
    ieee_is_finite(e_from_h) .and. e_from_h > 0.0_wp)

  ! 7. p_at_h matches p_at_e(e_at_h(h))
  p_from_h = p_at_h(h_mid)
  call assert_rel_near("p_at_h consistency", p_at_e(e_at_h(h_mid)), p_from_h, 1e-10_wp)

  ! 8. h -> p -> h round-trip
  h_rt = h_at_p(p_at_h(h_mid))
  call assert_rel_near("h->p->h round-trip", h_mid, h_rt, 1e-10_wp)

  ! --- Bundle function test (2 assertions) ---

  ! 9-10. pe_at_h matches individual lookups
  call pe_at_h(h_mid, pe_p, pe_e)
  call assert_rel_near("pe_at_h pressure", p_at_h(h_mid), pe_p, 1e-12_wp)
  call assert_rel_near("pe_at_h energy", e_at_h(h_mid), pe_e, 1e-12_wp)

  ! --- Dual-number tests (2 assertions) ---
  ! Check the PCHIP derivative between table nodes.
  e_off = exp(0.5_wp * (log_e(mid_idx) + log_e(mid_idx + 1)))

  ! 11. Dual real part matches scalar (off-grid point)
  e_dual = dual(e_off, 0.0_wp)
  p_dual = p_at_e_dual(e_dual)
  call assert_rel_near("dual real part", p_at_e(e_off), p_dual%val, 1e-14_wp)

  ! 12. Dual derivative matches finite difference (off-grid point)
  delta = e_off * 1.0e-6_wp
  dp_fd = (p_at_e(e_off + delta) - p_at_e(e_off - delta)) / (2.0_wp * delta)
  e_dual = dual(e_off, 1.0_wp)
  p_dual = p_at_e_dual(e_dual)
  call assert_rel_near("dual derivative vs FD", dp_fd, p_dual%der, 1.0e-4_wp)

  ! --- Number density tests (2 assertions) ---

  ! 13. n0_at_e positive
  n0_e = n0_at_e(e_mid)
  call assert_true("n0_at_e positive", n0_e > 0.0_wp)

  ! 14. n0_at_h positive
  n0_h = n0_at_h(h_mid)
  call assert_true("n0_at_h positive", n0_h > 0.0_wp)

  ! --- Derivative test (1 assertion) ---

  ! 15. pressure_derivative_n order 1 vs finite difference
  delta = e_mid * 1.0e-6_wp
  dp_fd = (p_at_e(e_mid + delta) - p_at_e(e_mid - delta)) / (2.0_wp * delta)
  call pressure_derivative_n(e_mid, 1, dp_pdn)
  call assert_rel_near("dP/de order 1 vs FD", dp_fd, dp_pdn, 1.0e-4_wp)

  ! --- Table edge tests (3 assertions) ---

  ! 16. Low-energy edge
  call assert_true("p_at_e low-e finite", &
    ieee_is_finite(p_at_e(exp(log_e(2)))))

  ! 17. High-energy edge
  call assert_true("p_at_e high-e finite", &
    ieee_is_finite(p_at_e(exp(log_e(num_tab - 1)))))

  ! 18. Low-enthalpy edge
  call assert_true("e_at_h low-h finite", &
    ieee_is_finite(e_at_h(exp(log_h(2)))))

  block
    type(eos_product_rule) :: rule
    real(wp), parameter :: left = 0.4375_wp, right = nearest(left,1._wp)
    real(wp) :: x(EOS_PRODUCT_NODES,2), w(EOS_PRODUCT_NODES,2,2,2), log_h_nodes(EOS_PRODUCT_NODES,2)
    integer :: status
    logical :: found

    call prepare_eos_product_rule(EOS_PRODUCT_PRESSURE, rule, status)
    call assert_true('structural EOS product rule prepared', status == 0)
    if (status == 0) then
      call eos_cell_products(rule, left, right, right, left+panel_enthalpy(left), 1._wp, &
        panel_enthalpy(left), panel_enthalpy(right), panel_enthalpy, panel_local_enthalpy, x, w, log_h_nodes, found, &
        profile=[panel_enthalpy(left),left-right,0._wp,0._wp])
      call assert_true('one-ULP EOS piece accepts rounded empty panels', found)
      call assert_rel_near('one-ULP EOS piece retains its pressure', p_at_h(enthalpy_min+panel_enthalpy(left)), &
        sum(w(:,:,2,:)), 1.e-12_wp)
      ! The same piece with an enthalpy flat to rounding (a point one ULP from a node in the cell Green rule).
      call eos_cell_products(rule, left, right, right, left+0.05_wp, 1._wp, 0.05_wp, 0.05_wp, flat_enthalpy, &
        flat_local_enthalpy, x, w, log_h_nodes, found, profile=[0.05_wp,left-right,0._wp,0._wp])
      call assert_true('one-ULP EOS piece with a flat enthalpy keeps its pressure', found .and. &
        abs(sum(w(:,:,2,:))/p_at_h(enthalpy_min+0.05_wp)-1._wp) <= 1.e-12_wp)
      ! Its right end rounded a few ULPs above the left (the near-centre cell Green piece) is flat; a rise beyond
      ! the rounding bound (8 eps of the value) is still refused.
      call eos_cell_products(rule, left, right, right, left+0.05_wp, 1._wp, 0.05_wp, 0.05_wp+5*spacing(0.05_wp), &
        flat_enthalpy, flat_local_enthalpy, x, w, log_h_nodes, found, profile=[0.05_wp,left-right,0._wp,0._wp])
      call assert_true('one-ULP EOS piece rising by rounding keeps its pressure', found .and. &
        abs(sum(w(:,:,2,:))/p_at_h(enthalpy_min+0.05_wp)-1._wp) <= 1.e-12_wp)
      call eos_cell_products(rule, left, right, right, left+0.05_wp, 1._wp, 0.05_wp, 0.05_wp*(1._wp+32*epsilon(1._wp)), &
        flat_enthalpy, flat_local_enthalpy, x, w, log_h_nodes, found, profile=[0.05_wp,left-right,0._wp,0._wp])
      call assert_true('one-ULP EOS piece rising beyond rounding is refused', .not. found)
    end if
  end block

  call surface_checks('MPA1')
  call surface_checks('neutral_N1_K100')
  call constructor_checks
  call test_summary("eos_mod")
contains
  real(wp) function panel_enthalpy(x)
    real(wp), intent(in) :: x

    panel_enthalpy = 0.05_wp+(0.4375_wp-x)
  end function panel_enthalpy

  real(wp) function panel_local_enthalpy(t)
    real(wp), intent(in) :: t

    panel_local_enthalpy = panel_enthalpy(0.4375_wp)-(t-1._wp)*spacing(0.4375_wp)
  end function panel_local_enthalpy

  real(wp) function flat_enthalpy(x)
    real(wp), intent(in) :: x

    flat_enthalpy = 0.05_wp+0._wp*x
  end function flat_enthalpy

  real(wp) function flat_local_enthalpy(t)
    real(wp), intent(in) :: t

    flat_local_enthalpy = 0.05_wp+0._wp*t
  end function flat_local_enthalpy

  subroutine surface_checks(table)
    character(*), intent(in) :: table
    real(wp) :: e1, p1, h1, e, p, h, energy(4), pressure(4), enthalpy(4)
    real(wp) :: dp, dn, response, number_response, qnan, inf
    integer :: i, order, hint, status
    type(dual) :: pd

    eos_file = table
    call loadEos
    e1 = exp(log_e(1)); p1 = exp(log_p(1)); h1 = exp(log_h(1))
    ! The cutoffs and p1, h1 come from separate exp calls: equal to rounding, not bitwise on every libm.
    call assert_true('first row defines the EOS cutoffs', abs(eos_pressure_surface-p1) <= 4._wp*spacing(p1) .and. &
      abs(enthalpy_min-h1) <= 4._wp*spacing(h1))

    energy = [e1,nearest(e1,-1._wp),0._wp,-e1]
    pressure = [p1,nearest(p1,-1._wp),0._wp,-p1]
    enthalpy = [h1,nearest(h1,-1._wp),0._wp,-h1]
    do i = 1, size(energy)
      e = energy(i); p = pressure(i); h = enthalpy(i)
      call assert_true('vacuum energy at given pressure', e_at_p(p,response) == 0._wp)
      call assert_true('vacuum response at given pressure', response == 0._wp)
      call assert_true('vacuum pressure and enthalpy', p_at_e(e) == 0._wp .and. h_at_p(p) == enthalpy_min)
      pd = p_at_e_dual(dual(e,2._wp))
      call assert_true('vacuum dual pressure', pd%val == 0._wp .and. pd%der == 0._wp)
      call assert_true('vacuum number density at given energy', n0_at_e(e,dn) == 0._wp)
      call assert_true('vacuum number derivative', dn == 0._wp)
      call assert_true('vacuum number density at given enthalpy', n0_at_h(h) == 0._wp)
      call assert_true('vacuum trace', trace_at_e(e) == 0._wp)
      call assert_true('enthalpy scalar lookups in vacuum', e_at_h(h) == 0._wp .and. p_at_h(h) == 0._wp)
      do order = 0, 2
        call pressure_derivative_n(e,order,dp,status)
        call assert_true('vacuum pressure derivative', dp == 0._wp .and. status == 0)
      end do
      hint = num_tab-1
      call pe_at_h(h,p,e,hint,response,number_response)
      call assert_true('vacuum enthalpy state and responses', &
        all([p,e,response,number_response] == 0._wp) .and. hint == 1)
    end do

    call pe_at_h(nearest(h1,1._wp),p,e,density_response=response,number_response=number_response)
    call assert_true('first wet enthalpy has finite positive fields and responses', &
      all(ieee_is_finite([p,e,response,number_response])) .and. min(p,e,response,number_response) > 0._wp)
    e = e_at_p(nearest(eos_pressure_surface,1._wp),response)
    call assert_true('first wet pressure has finite positive energy and response', &
      all(ieee_is_finite([e,response])) .and. min(e,response) > 0._wp)

    qnan = ieee_value(1._wp,ieee_quiet_nan); inf = ieee_value(1._wp,ieee_positive_inf)
    call assert_true('NaN energy', .not. ieee_is_finite(p_at_e(qnan)))
    call assert_true('NaN pressure', .not. ieee_is_finite(e_at_p(qnan)))
    call assert_true('NaN enthalpy', .not. ieee_is_finite(e_at_h(qnan)))
    call assert_true('infinite energy', .not. ieee_is_finite(p_at_e(inf)))
    call pressure_derivative_n(qnan,1,dp,status)
    call assert_true('NaN derivative refused', status == 3)
    call pressure_derivative_n(e1,-1,dp,status)
    call assert_true('negative derivative order refused', status == 1)
  end subroutine surface_checks

  ! The constructor extends a Gamma = 2 table and round-trips the builder's rows.
  subroutine constructor_checks
    real(wp) :: rows(6,4), bad(6,4), density(6)
    real(wp) :: h(3), p(3), e(3), n(3), exact_n(3), exponent(3)
    integer :: status, i, case_index, refusals, added, unit, launch_status, exit_status
    logical :: written, refused
    character(len=1024) :: executable, line

    density = [(1.e-6_wp*2._wp**(i-1), i = 1, 6)]
    rows(:,1) = (density+100._wp*density**2)/(C*C*KSCALE)
    rows(:,2) = 100._wp*density**2/KSCALE
    rows(:,3) = 1._wp+200._wp*density
    rows(:,4) = density/(MB*C*C*KSCALE)
    call write_eos_table(rows, 'eos/constructor_probe.dat', status, 2._wp)
    call assert_true('constructor writes a Gamma = 2 table', status == 0)
    eos_file = 'constructor_probe'
    call loadEos
    added = num_tab-size(rows,1)
    call assert_true('constructor header read back', added >= 6 .and. n_PT == 0 .and. tail_gamma == 2._wp)
    call assert_true('constructor preserves builder rows to rounding', &
      all(abs(log_e(added+1:)-log(rows(:,1)*C*C*KSCALE)) <= 4._wp*spacing(log_e(added+1:))) .and. &
      all(abs(log_p(added+1:)-log(rows(:,2)*KSCALE)) <= 4._wp*spacing(log_p(added+1:))) .and. &
      all(abs(log_h(added+1:)-log(log(rows(:,3)))) <= 4._wp*spacing(log_h(added+1:))) .and. &
      all(abs(log_n0(added+1:)-log(rows(:,4))) <= 4._wp*spacing(log_n0(added+1:))))
    if (added >= 6) then
      ! Sample interior intervals, away from the rounded cutoff and the coarse join to the builder rows.
      h = exp(0.5_wp*(log_h(added-4:added-2)+log_h(added-3:added-1)))
      do i = 1, size(h)
        call pe_at_h(h(i),p(i),e(i))
        n(i) = n0_at_h(h(i))*MB*C*C*KSCALE
      end do
      exact_n = exp(h/2._wp)*sinh(h/2._wp)/100._wp
      exponent = log([p(3)/p(1),e(3)/e(1),n(3)/n(1)])/log(h(3)/h(1))
      call assert_true('PCHIP surface polytrope exponents', maxval(abs(exponent-[2._wp,1._wp,1._wp])) <= 2.e-6_wp)
      call assert_true('PCHIP surface polytrope states', maxval(abs(n/exact_n-1._wp)) <= 2.e-6_wp .and. &
        maxval(abs(p/(100._wp*exact_n**2)-1._wp)) <= 2.e-6_wp .and. &
        maxval(abs(e/(exact_n+100._wp*exact_n**2)-1._wp)) <= 2.e-6_wp)
    end if

    refusals = 0
    do case_index = 1, 7
      bad = rows
      select case (case_index)
      case (1); call write_eos_table(bad, 'eos/refused_probe.dat', status, 0.5_wp)
      case (2); call write_eos_table(bad, 'eos/refused_probe.dat', status, 3._wp)
      case (3)
        bad(3,2) = ieee_value(1._wp, ieee_quiet_nan)
        call write_eos_table(bad, 'eos/refused_probe.dat', status, 2._wp)
      case (4)
        bad(4,3) = bad(3,3)
        call write_eos_table(bad, 'eos/refused_probe.dat', status, 2._wp)
      case (5)
        ! A sizable energy step at nearly constant pressure in row 3 is a phase transition.
        bad(3,2) = bad(2,2)*(1._wp+1.e-5_wp)
        call write_eos_table(bad, 'eos/refused_probe.dat', status)
      case (6)
        ! Pressure too large for the enthalpy: the surface polytrope has a < 0.
        bad(:,2) = 1.e5_wp*bad(:,2)
        call write_eos_table(bad, 'eos/refused_probe.dat', status, 2._wp)
      case (7)
        ! Doubled pressure: a = 1-2e-4, so ln h_s lies below the surface enthalpy floor.
        bad(:,2) = 2._wp*bad(:,2)
        call write_eos_table(bad, 'eos/refused_probe.dat', status, 2._wp)
      end select
      if (status == 1) refusals = refusals+1
    end do
    call write_eos_table(rows(:2,:), 'eos/refused_probe.dat', status)
    if (status == 1) refusals = refusals+1
    ! A 0.1 % energy step is no transition, so a 1e-10 pressure drop on it is not flat within rounding.
    bad = rows
    bad(4,1) = bad(3,1)*(1._wp+1.e-3_wp)
    bad(4,2) = bad(3,2)*(1._wp-1.e-10_wp)
    call write_eos_table(bad, 'eos/refused_probe.dat', status, 2._wp)
    call assert_true('constructor refuses a pressure drop off a transition row', status == 1)
    inquire(file='eos/refused_probe.dat', exist=written)
    write(*,'(A,I0,A)') 'CONSTRUCTOR_REFUSALS ', refusals, ' of 8'
    call assert_true('constructor refuses Gamma, NaN, order, transition, a, h_s and short tables', &
      refusals == 8 .and. .not. written)

    ! Use the same builder rows with the old analytic-tail header and no surface extension.
    open(newunit=unit,file='eos/old_table_probe.dat',status='replace')
    write(unit,'(I0,1X,F3.1,1X,I0)') size(rows,1), 2._wp, 0
    do i = 1, size(rows,1)
      write(unit,'(4ES25.17)') rows(i,:)
    end do
    close(unit)
    call get_command_argument(0,executable)
    exit_status = 0
    call execute_command_line('"'//trim(executable)//'" old-table > eos/old_table_probe.log 2>&1', &
      cmdstat=launch_status,exitstat=exit_status)
    refused = .false.
    open(newunit=unit,file='eos/old_table_probe.log',status='old',iostat=status)
    if (status == 0) then
      do
        read(unit,'(A)',iostat=status) line
        if (status /= 0) exit
        if (index(line,"loadEos: expected 'num_tab gamma_surface n_transitions surface_rows'") > 0 .and. &
            index(line,'rebuild the EOS with its builder') > 0) refused = .true.
      end do
      close(unit,status='delete')
    end if
    open(newunit=unit,file='eos/old_table_probe.dat',status='old')
    close(unit,status='delete')
    call assert_true('loader refuses an old analytic-tail table and explains how to rebuild', &
      launch_status == 0 .and. exit_status /= 0 .and. refused)
  end subroutine constructor_checks
end program test_eos
