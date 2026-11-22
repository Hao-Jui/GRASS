! Scratch reference (IL surface package revision): l = 4 f and p1 of N1_K100 at e_c 2e15, same TOV as the l = 2 run.
program reference_n1_l4
  use mod_const, only: wp, eos_name, Free_wr, Free_wi, clite, pi2, i_tov
  use mod_tov_tab, only: read_eos, tov_tab, binsiz, pressure_fraction, surface_pressure
  use perturbation_dispatch_mod, only: import_NS, count_radial_nodes, func
  use mod_qnm, only: fmode, unit_f, muller_root
  implicit none
  real(wp) :: e_c, m, r
  real(wp), parameter :: ci_t0 = sqrt(1.e-15_wp/6.67408e-8_wp)
  complex(wp) :: omega, residual, seeds(3), root
  logical :: converged
  integer :: unit
  character(len=512) :: parameters
  namelist /fixed_energy/ e_c, binsiz, pressure_fraction, surface_pressure
  call get_command_argument(1, parameters)
  open(newunit=unit, file=trim(parameters), status='old', action='read')
  read(unit, nml=fixed_energy)
  close(unit)
  call read_eos
  call tov_tab(e_c, m, r, .true.)
  write(*,'(A,2ES25.16,1X,I8)') 'OT_M_R_KM_N ', m, r, i_tov
  call import_NS
  open(newunit=unit_f, file='Dat/'//trim(eos_name)//'_f_l4.dat', status='replace', action='write')
  call fmode
  close(unit_f)
  omega = cmplx(Free_wr(1), Free_wi(1), wp)
  call func(omega, residual)
  write(*,'(A,2ES26.17,A,I4,2ES12.3)') 'OT_L4_F_CI ', omega*clite*ci_t0, ' nodes', count_radial_nodes(), residual
  seeds = [cmplx(0.1320_wp, 1.e-8_wp, wp), cmplx(0.1324_wp, 1.e-8_wp, wp), cmplx(0.1327_wp, 1.2e-8_wp, wp)]
  call muller_root(seeds, 1.e-10_wp, root, converged)
  call func(root, residual)
  write(*,'(A,2ES26.17,A,L2,2ES12.3)') 'OT_L4_P1_CI ', root*clite*ci_t0, ' converged', converged, residual
end program reference_n1_l4
