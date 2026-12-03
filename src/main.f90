program grass
  use iso_fortran_env, only: error_unit
  use eos_mod, only: loadEos, eos_energy_surface
  use grid_mod, only: make_grid, GridTrig
  use neutral_constraint_mod, only: require_neutral_solver
  use perturbation_grid_mod, only: perturbation_radial_nodes
  use shoot_mod, only: shoot_v2
  use toolkit_mod, only: debug_mod_bessel
  use para_mod, only: wp, initialize_theory, angular_collocation, run_task, &
                      has_scalar, mphi_goal, scalarton, B_goal, &
                      solver_type, A_diff, lambda1, lambda2, &
                      s_gp, SDIV, MDIV, s_pwr, C, KSCALE, &
                      surrogate, SURROGATE_RATIONAL, SURROGATE_LOEWNER, background_refinement, &
                      qnm_lower_edge_hz, qnm_upper_edge_hz, sacra_export, &
                      spec_export, FIX1
  use constrain_mod, only: hamiltonian
  use spin_integration_mod, only: virial_grv2
  use starting_model_mod, only: initialize_starting_model
  use MRcurve_mod, only: MRcurve
  use constantJ_mod, only: constantJ
  use constantMb_mod, only: constantMb
  use qnm_survey_route_mod, only: potential_rotating_trials, displacement_rotating_trials
  implicit none
  real(wp) :: hamL2
  character(len=10) :: mu_grid_name

  if (background_refinement < 1) error stop "background_refinement must be at least 1"
  SDIV = background_refinement*(SDIV-1)+1
  if (FIX1 == 'neutral') call require_neutral_solver()
  call initialize_theory()
  
  print *, " "
  print *, " "
  if (has_scalar) then
    write(*,"(A32,es12.6,A11,es12.6,A2)") &
    "Theory: Scalar-Tensor  ( mphi = ", mphi_goal*scalarton, "eV,  B = ", B_goal, " )"
  else
    write(*,*) "Theory: General Relativity"
  end if
  write(*,*) "Relaxation scheme: Anderson"
  block
    character(len=8) :: surrogate_name
    character(len=24) :: lower, upper
    surrogate_name = 'invalid'
    if (surrogate == SURROGATE_RATIONAL) surrogate_name = 'rational'
    if (surrogate == SURROGATE_LOEWNER) surrogate_name = 'Loewner'
    write(lower,'(F0.3)') qnm_lower_edge_hz
    write(upper,'(F0.3)') qnm_upper_edge_hz
    lower = lower(:verify(lower, '0 ', back=.true.)); if (lower(len_trim(lower):) == '.') lower(len_trim(lower):) = ' '
    upper = upper(:verify(upper, '0 ', back=.true.)); if (upper(len_trim(upper):) == '.') upper(len_trim(upper):) = ' '
    ! First trial set of each rotating ladder; spherical m = 0 goes to the Dirac solver.
    write(*,'(1X,3A,I0,A,I0,A,I0,A,I0,6A)') 'QNM: surrogate=', trim(surrogate_name), ' | trials=(', &
      potential_rotating_trials(1,1), ',', potential_rotating_trials(2,1), ') for non-radial (', &
      displacement_rotating_trials(1,1), ',', displacement_rotating_trials(2,1), ') for m=0', &
      ' | survey (Hz)=[', trim(lower), ', ', trim(upper), ']'
  end block
  if (sacra_export) write(*,*) "SACRA initial-data export"
  if (spec_export)  write(*,*) "SpEC initial-data export"
  block
    character(len=10), parameter :: mu_names(3) = ["Uniform   ", "Legendre  ", "Chebyshev "]
  write(*,*) "mu-grid: ", trim(mu_names(angular_collocation))
  end block

  call loadEos

  write(*,'(1X,A)') repeat('-', 36)
  select case (trim(adjustl(solver_type)))
  case ("const_j")
    write(*,'(1X,A,F5.3,A)') "Rotation Law: Constant-J   (A^-1 = ", 1._wp / A_diff, ")"
  case ("uryu")
    write(*,'(1X,A,F5.3,A,F5.3,A)') "Rotation Law: Uryu   (lambda1 = ", lambda1, "  lambda2 = ", lambda2, ")"
  case default
    write(*,'(1X,A)') "Rotation Law: Uniform"
  end select
  write(*,'(1X,A)') repeat('-', 36)

  call make_grid
  call GridTrig

  write(*,fmt="(A18,es18.9)",Advance='NO') " Outer boundary:", (s_gp(SDIV-1) / ( 1._wp - s_gp(SDIV-1) ))**s_pwr
  write(*,"(A18,i0,A,i0)") "Resolution: ", SDIV, " x ", MDIV
  write(*,"(A18,i0,A,i0,A)") "Refinement: ", background_refinement, " (perturbation radial nodes ", &
    perturbation_radial_nodes(), ")"
  write(*,"(A18,es18.9)") "Surface eps:", eos_energy_surface / (C*C*KSCALE)
  
  !call debug_mod_bessel; stop "debug_mod_bessel output written"
  
  select case (run_task)
  case(1)
    call shoot_v2
  case(2)
    call MRcurve
  case(3)
    call initialize_starting_model()
  case(4)
    call constantJ
  case(5)
    call constantMb
  case default
    write(error_unit,*) "Unknown task."; stop 3221
  end select

  call hamiltonian(hamL2)
  write(*,"(A18,es27.16)") "Ham L2:", hamL2
  write(*,"(A18,es27.16)") "GRV2:", virial_grv2()
  write(*,*) " "
  write(*,*) "Completed!"

end program grass
