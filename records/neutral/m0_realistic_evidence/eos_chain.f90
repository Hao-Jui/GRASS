! DISPOSABLE: consistency of the EOS evaluation chain used by the m=0 neutral rows.
program eos_chain
  use precision_mod, only: wp
  use para_mod, only: eos_file, initialize_theory, active_theory, THEORY_GR
  use eos_mod, only: loadEos, pe_at_h, n0_at_e, p_at_e_dual
  use ad_mod, only: dual, dual_var
  implicit none
  integer :: i, n = 400
  real(wp) :: h, dh, p, e, pp, ep, pm, em, cs2, d1, d2, d3, worst(3), hw(3)
  type(dual) :: pd
  call get_command_argument(1, eos_file)
  active_theory = THEORY_GR; call initialize_theory(); call loadEos
  worst = 0._wp
  do i = 1, n
    h = 1.e-3_wp*(0.9_wp/1.e-3_wp)**(real(i-1,wp)/(n-1))
    dh = 1.e-4_wp*h
    call pe_at_h(h, p, e); call pe_at_h(h+dh, pp, ep); call pe_at_h(h-dh, pm, em)
    pd = p_at_e_dual(dual_var(e)); cs2 = pd%der
    d1 = (n0_at_e(ep)-n0_at_e(em))/(2*dh)/(n0_at_e(e)/cs2)-1._wp      ! dn/dH = n/cs2
    d2 = (ep-em)/(2*dh)/((e+p)/cs2)-1._wp                              ! de/dH = (e+p)/cs2
    d3 = (pp-pm)/(2*dh)/(e+p)-1._wp                                    ! dp/dH = e+p
    if (abs(d1) > worst(1)) then; worst(1) = abs(d1); hw(1) = h; end if
    if (abs(d2) > worst(2)) then; worst(2) = abs(d2); hw(2) = h; end if
    if (abs(d3) > worst(3)) then; worst(3) = abs(d3); hw(3) = h; end if
    if (mod(i,50) == 1) write(*,'(A,ES10.3,4ES12.3)') 'H, e, d(n), d(e), d(p): ', h, e, d1, d2, d3
  end do
  write(*,'(2A,3ES11.3,A,3ES10.3)') trim(eos_file), ' worst |dn/dH|,|de/dH|,|dp/dH| defect: ', worst, ' at H ', hw
end program eos_chain
