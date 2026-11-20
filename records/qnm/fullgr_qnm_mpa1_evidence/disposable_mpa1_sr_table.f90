! DISPOSABLE evidence tooling: MPA1_SR as GRASS evaluates it (table + run-time polytropic tail, eos_mod),
! written in the OscillationTub read_eos format: e [km^-2], p [km^-2], shear 0, Gamma, Gamma; no header.
! Gamma = (e+p)/p dp/de from eos_tail_state (tail) and p_at_e_dual (table). Arguments: e_min, e_max [g/cm^3].
program disposable_mpa1_sr_table
  use precision_mod, only: wp
  use para_mod, only: eos_file, C, KSCALE, KAPPA, active_theory, THEORY_GR, initialize_theory
  use eos_mod, only: loadEos, p_at_e_dual
  use ad_mod, only: dual
  implicit none
  integer, parameter :: n = 8000
  type(dual) :: p
  real(wp) :: e_min, e_max, e, gam, to_km
  character(len=64) :: arg
  integer :: i
  call get_command_argument(1, arg); read(arg,*) e_min
  call get_command_argument(2, arg); read(arg,*) e_max
  active_theory = THEORY_GR
  eos_file = 'MPA1_SR'
  call initialize_theory()
  call loadEos
  to_km = 1.e10_wp/KAPPA
  open(10, file='MPA1_SR', status='replace')
  do i = 1, n
    e = e_min*(e_max/e_min)**(real(i-1, wp)/real(n-1, wp))*C*C*KSCALE
    p = p_at_e_dual(dual(e, 1._wp))
    gam = (e+p%val)/p%val*p%der
    write(10,'(2ES26.17,A,2ES26.17)') e*to_km, p%val*to_km, ' 0.0', gam, gam
  end do
  close(10)
end program disposable_mpa1_sr_table
