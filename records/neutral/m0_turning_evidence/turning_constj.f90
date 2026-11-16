! DISPOSABLE evidence driver (not a repo deliverable): constant-J turning point around a
! given central energy density at fixed starting axis ratio, N=1 K=100 polytrope.
program turning_constj
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX1, FIX2, run_task, shoot, output, &
    timing, disk_present, eos_file, r_ratio, h_center, e_center, p_center, C, KSCALE, &
    neutral_equilibrium_tol, initialize_theory, MSUN, mass, mass_0, ang_mom
  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use analysis_mod, only: mass_radius
  use brent_mod, only: brent_core
  implicit none
  real(wp) :: e_root, axis, h0, J0, rr, rr_new, steps(3) = [1.e-3_wp, 2.e-3_wp, 4.e-3_wp], p, e, rr0
  integer :: unit, i, k
  namelist /turning/ SDIV, MDIV, e_root, axis, neutral_equilibrium_tol
  open(newunit=unit, file='turning.nml', status='old', action='read'); read(unit, nml=turning); close(unit)
  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = 'neutral_N1_K100'
  call initialize_theory()
  timing = .false.
  shooting = SHOOT_2D; FIX1 = 'Mb_goal'; FIX2 = 'neutral'
  call loadEos; call make_grid; call GridTrig
  e_center = e_root*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  r_ratio = 1._wp; call sphere; call rotation_solver
  do i = 1, 4
    r_ratio = 1._wp - i*(1._wp-axis)/4._wp; call rotation_solver
  end do
  call mass_radius
  h0 = h_center; J0 = ang_mom; rr0 = r_ratio
  write(*,'(A,2I5,6ES22.14)') 'CENTRE ', SDIV, MDIV, e_root, r_ratio, mass/MSUN, mass_0/MSUN, J0, h0
  do i = 1, 3
    rr = rr0
    do k = -3, 3
      h_center = h0*(1._wp + k*steps(i))
      call brent_core(rr, 1.0005_wp, 1.0005_wp, 1.e-11_wp, rr_new, j_residual); rr = rr_new
      call j_residual(rr, p)
      call pe_at_h(h_center, p, e)
      write(*,'(A,ES9.1,I3,5ES24.16)') 'POINT ', steps(i), k, e/(C*C*KSCALE), r_ratio, mass/MSUN, mass_0/MSUN, &
        ang_mom/J0 - 1._wp
    end do
  end do
contains
  subroutine j_residual(x, fx)
    real(wp), intent(in) :: x
    real(wp), intent(out) :: fx
    r_ratio = x; call rotation_solver; call mass_radius
    fx = ang_mom/J0 - 1._wp
  end subroutine j_residual
end program turning_constj
