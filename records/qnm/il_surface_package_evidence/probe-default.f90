! Disposable probe: default-path outputs of surface_density_moments and interp_stencil, written raw for cmp.
program probe_default
  use precision_mod, only: wp
  use para_mod, only: eos_file, r_e, Omega_e, h_center, gama, rho, enthalpy_min, SMAX
  use eos_mod, only: loadEos
  use perturbation_grid_mod, only: surface_density_moments
  use toolkit_mod, only: interp_stencil
  implicit none
  integer, parameter :: ns = 41
  real(wp) :: nodes(ns), potential(4,ns,1), nodal(ns,1), h, cut, weights(11)
  real(wp), allocatable :: moment(:,:), number_moment(:,:)
  integer :: i, status, first, unit
  eos_file = 'neutral_N1_K100'
  allocate(gama(1,1), rho(1,1)); gama = 0._wp; rho = 0._wp; r_e = 1._wp; Omega_e = 0._wp
  call loadEos
  h = SMAX/real(ns-1,wp)
  nodes = [(real(i-1,wp)*h, i = 1, ns)]
  h_center = enthalpy_min+0.3_wp*nodes(21)
  potential = 0._wp; potential(1,:,1) = 0.3_wp*nodes+0.2_wp*nodes**2
  nodal(:,1) = 1._wp+nodes**2
  cut = 0.5_wp*(nodes(17)+nodes(18))
  call surface_density_moments(nodes, [0.5_wp], potential, [cut], nodal, moment, status)
  if (status /= 0) error stop 'moment status'
  call surface_density_moments(nodes, [0.5_wp], potential, [cut], nodal, number_moment, status, number_form=.true.)
  open(newunit=unit, file=trim('probe.bin'), status='replace', form='unformatted', access='stream')
  write(unit) moment, number_moment
  do i = 1, 7
    call interp_stencil(nodes, 0.1_wp*real(i,wp)+0.013_wp, first, weights)
    write(unit) first, weights
  end do
  close(unit)
  print '(A,3ES24.16)', 'PROBE', sum(moment), sum(number_moment), maxval(moment)
end program probe_default
