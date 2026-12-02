program test_eos
  use precision_mod, only: wp
  use test_utils
  use para_mod, only: num_tab, n_PT, eos_file, log_e, log_h, log_p, log_n0, enthalpy_min, &
    MB, C, G, KSCALE
  use eos_mod, only: loadEos, p_at_e, e_at_p, p_at_e_dual, trace_at_e, &
                     n0_at_e, n0_at_h, e_at_h, p_at_h, h_at_p, &
                     pe_at_h, pressure_derivative_n, eos_tail_state, tail_gamma, tail_a, tail_k, write_eos_table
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

  call tail_checks('MPA1')
  call analytic_checks
  call tail_checks('neutral_N1_K100')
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

  subroutine tail_checks(table)
    character(*), intent(in) :: table
    real(wp) :: h1, p1, e1, n1, et, pt, nt, ht, cs, scale, left, right, dl, dr, ng
    real(wp) :: join_error(5), inverse_error(3), derivative_error(2), firstlaw_error(3), exponent(2)
    real(wp) :: factors(7), h, p, e, n, h_back, dn, dp, step, hm, hp, nm, np, em, ep
    real(wp) :: qnan, inf, h_small(3), powers(2,3), wrong_gamma, wrong_error, known_p, known_e, unit_factor
    real(wp) :: join_inverse_error, join_inverse_bar, round_trip_error
    type(dual) :: pd
    integer :: i, status

    eos_file = table
    call loadEos
    scale = MB*C*C*KSCALE
    h1 = exp(log_h(1)); p1 = exp(log_p(1)); e1 = exp(log_e(1)); n1 = exp(log_n0(1))
    et = n1*scale*exp(h1)-p1
    left = nearest(h1,-1._wp); right = nearest(h1,1._wp)
    join_error(1) = abs(p_at_h(left)-p_at_h(right))/p1
    join_error(2) = abs(n0_at_h(left)-n0_at_h(right))/n1
    write(*,'(A,A,3ES26.17)') 'JOIN_INVERSE_INPUT log(p_left),log(p_right),log(p1) ',trim(table), &
      log(nearest(p1,-1._wp)),log(nearest(p1,1._wp)),log_p(1)
    join_error(3) = abs(h_at_p(nearest(p1,-1._wp))-h_at_p(nearest(p1,1._wp)))/abs(h1)
    join_error(4) = abs(e_at_h(h1)-et)/et
    pd = p_at_e_dual(dual(nearest(et,-1._wp),1._wp))
    ng = n0_at_e(nearest(et,-1._wp),dl)
    dl = pd%der*ng/(pd%val*dl)
    pd = p_at_e_dual(dual(nearest(max(e1,et),1._wp),1._wp))
    ng = n0_at_e(nearest(max(e1,et),1._wp),dr)
    dr = pd%der*ng/(pd%val*dr)
    join_error(5) = abs(dl-dr)/abs(dr)
    write(*,'(A,A,5ES24.15)') 'TAIL_JOIN p,n,H,e_identity,Gamma ', trim(table), join_error
    call assert_true('tail join finite', all(ieee_is_finite(join_error)))
    call assert_true('tail join relative jumps', maxval(join_error) <= 1.e-12_wp)
    write(*,'(A,A,ES24.15)') 'TABLE_ENERGY_INCONSISTENCY ',trim(table),(et-e1)/e1
    call assert_rel_near('printed-energy join interval pressure',p1,p_at_e(0.5_wp*(et+e1)),1.e-12_wp)
    call assert_rel_near('printed-energy join interval density',n1,n0_at_e(0.5_wp*(et+e1)),1.e-12_wp)

    factors = [0.01_wp,0.1_wp,0.5_wp,0.999_wp,1._wp,1.001_wp,1.01_wp]
    inverse_error = 0._wp; derivative_error = 0._wp; firstlaw_error = 0._wp
    join_inverse_error = 0._wp
    join_inverse_bar = max(1.e-12_wp,2._wp*abs((et-e1)/e1))
    do i = 1, size(factors)
      h = enthalpy_min+factors(i)*(h1-enthalpy_min)
      call pe_at_h(h,p,e)
      n = n0_at_h(h)
      round_trip_error = abs(p_at_e(e_at_p(p))/p-1._wp)
      if (h >= h1 .and. h <= exp(log_h(2))) then
        join_inverse_error = max_or_nan([join_inverse_error,round_trip_error])
      else
        inverse_error(1) = max_or_nan([inverse_error(1),round_trip_error])
      end if
      inverse_error(2) = max_or_nan([inverse_error(2),abs(p_at_h(h_at_p(p))/p-1._wp)])
      call eos_tail_state(n,'n',pt,em,nt,h_back,cs)
      inverse_error(3) = max_or_nan([inverse_error(3),abs(h_back-h)/abs(h)])
      step = e*1.e-5_wp
      dp = (p_at_e(e+step)-p_at_e(e-step))/(2._wp*step)
      ! Printed table energy has its reported jump; differentiate each side, not across that jump.
      if (factors(i) == 1._wp) dp = (3._wp*p_at_e(e)-4._wp*p_at_e(e-step)+p_at_e(e-2._wp*step))/(2._wp*step)
      pd = p_at_e_dual(dual(e,1._wp))
      derivative_error(1) = max_or_nan([derivative_error(1),abs(pd%der/dp-1._wp)])
      call pressure_derivative_n(e,1,cs,status)
      call assert_true('tail derivative status', status == 0)
      derivative_error(2) = max_or_nan([derivative_error(2),abs(cs/dp-1._wp)])
      if (h < h1) then
        nt = n0_at_e(e,dn)
        firstlaw_error(1) = max_or_nan([firstlaw_error(1),abs(exp(h)*scale*dn-1._wp)])
        firstlaw_error(2) = max_or_nan([firstlaw_error(2),abs(pd%der*exp(h)/(tail_gamma*p/(n*scale))-1._wp)])
        firstlaw_error(3) = max_or_nan([firstlaw_error(3),abs((e+p)/(n*scale*exp(h))-1._wp)])
      end if
    end do
    write(*,'(A,A,3ES24.15)') 'TAIL_INVERSES pep,php,hnh ',trim(table),inverse_error
    write(*,'(A,A,2ES24.15)') 'TAIL_JOIN_INVERSE error,bar ',trim(table),join_inverse_error,join_inverse_bar
    write(*,'(A,A,2ES24.15)') 'TAIL_DERIVATIVES dual,operator ',trim(table),derivative_error
    write(*,'(A,A,3ES24.15)') 'TAIL_FIRST_LAW de,dp,nh ',trim(table),firstlaw_error
    call assert_true('tail inverses', all(ieee_is_finite(inverse_error)) .and. maxval(inverse_error) <= 1.e-12_wp)
    call assert_true('tail join-cell inverse', ieee_is_finite(join_inverse_error) .and. &
      join_inverse_error <= join_inverse_bar)
    call assert_true('tail derivative comparisons', max_or_nan(derivative_error) <= 1.e-8_wp)
    call assert_true('tail first law', max_or_nan(firstlaw_error) <= 1.e-10_wp)

    h_small = enthalpy_min+(h1-enthalpy_min)*[1.e-3_wp,1.e-4_wp,1.e-5_wp]
    do i = 1, 3
      call pe_at_h(h_small(i),pt,em)
      powers(:,i) = [pt,em]
    end do
    exponent = log(powers(:,3)/powers(:,1))/log((h_small(3)-enthalpy_min)/(h_small(1)-enthalpy_min))
    write(*,'(A,A,3ES24.15)') 'TAIL_EXPONENTS p,e,N ',trim(table),exponent,1._wp/(tail_gamma-1._wp)
    call assert_true('tail pressure exponent', abs(exponent(1)-tail_gamma/(tail_gamma-1._wp)) <= 1.e-6_wp)
    call assert_true('tail energy exponent', abs(exponent(2)-1._wp/(tail_gamma-1._wp)) <= 1.e-6_wp)
    call pe_at_h(enthalpy_min,pt,em)
    call assert_true('at surface', pt == 0._wp .and. em == 0._wp .and. n0_at_h(enthalpy_min) == 0._wp)
    call pe_at_h(nearest(enthalpy_min,-1._wp),pt,em)
    call assert_true('below surface', pt == 0._wp .and. em == 0._wp)
    call assert_true('negative energy and pressure', p_at_e(-1._wp) == 0._wp .and. e_at_p(-1._wp) == 0._wp)
    call assert_true('negative enthalpy below surface', e_at_h(enthalpy_min-1._wp) == 0._wp)
    pd = p_at_e_dual(dual(0._wp,1._wp))
    call assert_true('surface sound speed limit', pd%val == 0._wp .and. pd%der == 0._wp)
    qnan = ieee_value(1._wp,ieee_quiet_nan); inf = ieee_value(1._wp,ieee_positive_inf)
    call assert_true('NaN energy', .not. ieee_is_finite(p_at_e(qnan)))
    call assert_true('NaN pressure', .not. ieee_is_finite(e_at_p(qnan)))
    call assert_true('NaN enthalpy', .not. ieee_is_finite(e_at_h(qnan)))
    call assert_true('infinite energy', .not. ieee_is_finite(p_at_e(inf)))
    call pressure_derivative_n(qnan,1,dp,status)
    call assert_true('NaN derivative refused', status == 3)
    call pressure_derivative_n(et,-1,dp,status)
    call assert_true('negative derivative order refused', status == 1)

    ! A consistent tail with the wrong Gamma still satisfies its first law.
    ! The measured endpoint Gamma discriminates it instead.
    pd = p_at_e_dual(dual(nearest(max(e1,et),1._wp),1._wp))
    wrong_gamma = e1*pd%der/pd%val
    call eos_tail_state(n1,'n',pt,em,nt,ht,cs,[wrong_gamma, &
      p1/(n1*scale)**wrong_gamma,exp(h1)-wrong_gamma/(wrong_gamma-1._wp)*p1/(n1*scale)])
    wrong_error = abs(cs*(em+pt)/pt-tail_gamma)/tail_gamma
    write(*,'(A,A,2ES24.15)') 'WRONG_GAMMA continuity_error,bar ',trim(table),wrong_error,1.e-12_wp
    if (table == 'MPA1') call assert_true('wrong Gamma rejected by continuity', wrong_error > 1.e-12_wp)

    if (table == 'neutral_N1_K100') then
      h = enthalpy_min+0.5_wp*(h1-enthalpy_min)
      call pe_at_h(h,p,e)
      nt = (2._wp*exp(h/2._wp)*sinh(h/2._wp))/(2._wp*100._wp/(C*C*KSCALE/1.61930347e-18_wp))
      known_p = 100._wp/(C*C*KSCALE/1.61930347e-18_wp)*nt**2
      known_e = nt+known_p
      unit_factor = 1.61930347e-18_wp/(1.80171810e-39_wp*C*C)
      write(*,'(A,6ES24.15)') 'N1_PRINTED Gamma-2,a-1,halfH,p_rel,e_rel,unit_factor ', &
        tail_gamma-2._wp,tail_a-1._wp,h,p/known_p-1._wp,e/known_e-1._wp,unit_factor
    end if
  end subroutine tail_checks

  subroutine analytic_checks
    real(wp) :: density, p, e, n, h, cs, pt, et, nt, ht, ct, errors(5), response, number_response, gamma
    integer :: i
    errors = 0._wp
    do i = 1, 5
      density = 10._wp**(-12-i)
      call eos_tail_state(density/(MB*C*C*KSCALE),'n',p,e,n,h,cs,[2._wp,100._wp,1._wp])
      errors(1) = max_or_nan([errors(1),abs(p/(100._wp*density**2)-1._wp)])
      errors(2) = max_or_nan([errors(2),abs(e/(density+100._wp*density**2)-1._wp)])
      call eos_tail_state(h,'h',pt,et,nt,ht,ct,[2._wp,100._wp,1._wp])
      errors(3) = max_or_nan([errors(3),abs(pt/p-1._wp)])
      call eos_tail_state(p,'p',pt,et,nt,ht,ct,[2._wp,100._wp,1._wp])
      errors(4) = max_or_nan([errors(4),abs(et/e-1._wp)])
      call eos_tail_state(e,'e',pt,et,nt,ht,ct,[2._wp,100._wp,1._wp])
      errors(5) = max_or_nan([errors(5),abs(pt/p-1._wp)])
    end do
    write(*,'(A,5ES24.15)') 'N1_EXACT p,e,h_state,p_state,e_state ',errors
    call assert_true('exact N1 known answer', all(ieee_is_finite(errors)) .and. maxval(errors) <= 1.e-12_wp)
    do i = 1, 2
      gamma = 1._wp+0.5_wp*i
      call eos_tail_state(0._wp,'h',p,e,n,h,cs,[gamma,100._wp,1._wp],response,number_response)
      call assert_true('surface state is vacuum', p == 0._wp .and. e == 0._wp .and. n == 0._wp .and. cs == 0._wp)
      if (gamma < 2._wp) then
        call assert_true('Gamma below two surface responses', response == 0._wp .and. number_response == 0._wp)
      else
        call assert_rel_near('Gamma two energy response',0.005_wp,response,1.e-12_wp)
        call assert_rel_near('Gamma two number response',0.005_wp/(MB*C*C*KSCALE),number_response,1.e-12_wp)
      end if
      call eos_tail_state(-1._wp,'h',p,e,n,h,cs,[gamma,100._wp,1._wp],response,number_response)
      call assert_true('exterior responses vanish', response == 0._wp .and. number_response == 0._wp)
      call eos_tail_state(1.e-4_wp,'h',p,e,n,h,cs,[gamma,100._wp,1._wp],response,number_response)
      call assert_rel_near('interior energy response',(e+p)/cs,response,1.e-12_wp)
      call assert_rel_near('interior number response',n/cs,number_response,1.e-12_wp)
    end do
  end subroutine analytic_checks

  ! write_eos_table: a Gamma = 2 table reaches the loader bit for bit; each refused table writes nothing.
  subroutine constructor_checks
    real(wp) :: rows(6,4), bad(6,4), density(6)
    integer :: status, i, case_index, refusals
    logical :: written

    density = [(1.e-6_wp*2._wp**(i-1), i = 1, 6)]
    rows(:,1) = (density+100._wp*density**2)/(C*C*KSCALE)
    rows(:,2) = 100._wp*density**2/KSCALE
    rows(:,3) = 1._wp+200._wp*density
    rows(:,4) = density/(MB*C*C*KSCALE)
    call write_eos_table(rows, 'eos/constructor_probe.dat', status, 2._wp)
    call assert_true('constructor writes a Gamma = 2 table', status == 0)
    eos_file = 'constructor_probe'
    call loadEos
    call assert_true('constructor header read back', num_tab == 6 .and. n_PT == 0 .and. tail_gamma == 2._wp)
    call assert_true('constructor rows read back bit for bit', all(log_e == log(rows(:,1)*C*C*KSCALE)) .and. &
      all(log_p == log(rows(:,2)*KSCALE)) .and. all(log_h == log(log(rows(:,3)))) .and. all(log_n0 == log(rows(:,4))))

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
  end subroutine constructor_checks
end program test_eos
