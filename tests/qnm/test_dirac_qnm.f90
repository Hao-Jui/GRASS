program test_dirac_qnm
  ! Nonrotating m = 0 modes in maximal slicing and Dirac gauge (dirac_qnm_mod, records/qnm/qnm_dirac_monopole.md).
  ! One background per run, selected by the second argument: strict (default) pins F and H1, the exact real or
  ! imaginary roots, the wrong lapse sign, the solution_properties entry and the refusals; loose checks the F
  ! drift of an equilibrium at loose_tolerance against reference_f; unstable pins the growth of the nodeless root.
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, THEORY_ST, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, h_center, e_center, p_center, C, KSCALE, neutral_equilibrium_tol, &
    initialize_theory
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use displacement_qnm_mod, only: displacement_qnm_setup, prepare_displacement_qnm
  use dirac_qnm_mod, only: solve_dirac_qnm, dirac_background_modes
  use test_utils, only: assert_true, test_summary
  implicit none
  integer :: n_mu = 8, j_max = 8
  real(wp) :: background_energy = 2.0e15_wp, unstable_energy = 0._wp
  real(wp) :: strict_tolerance = 1.e-12_wp, loose_tolerance = 1.e-7_wp
  real(wp) :: reference_f = 0._wp, reference_h1 = 0._wp, reference_h2 = 0._wp, reference_h3 = 0._wp
  real(wp) :: reference_growth = 0._wp, pin_bar = 1.e-10_wp, drift_bar = 1.e-6_wp, lapse_bar = 1.e-3_wp
  real(wp) :: growth_bar = 1.e-10_wp, empty_band(2) = 0._wp
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  character(len=16) :: case_name
  type(displacement_qnm_setup) :: setup, refused
  complex(wp), allocatable :: omega(:), wrong(:), mode_omega(:)
  integer, allocatable :: nodes(:,:), wrong_nodes(:,:), mode_nodes(:,:)
  real(wp) :: frequency, references(4)
  integer :: unit, ios, status, mode, root, grid(2), trials(2), root_counts(2)
  character(len=80) :: unavailable
  namelist /dirac_qnm/ SDIV, MDIV, equation_of_state, n_mu, j_max, background_energy, unstable_energy, &
    strict_tolerance, loose_tolerance, reference_f, reference_h1, reference_h2, reference_h3, reference_growth, &
    pin_bar, drift_bar, lapse_bar, growth_bar, empty_band

  call get_command_argument(1, parameter_file)
  case_name = 'strict'
  if (command_argument_count() > 1) call get_command_argument(2, case_name)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_dirac_qnm: missing parameter file'
  read(unit, nml=dirac_qnm, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_dirac_qnm: invalid parameters'

  select case (trim(case_name))
  case ('strict')
    call make_background(background_energy, strict_tolerance)
  case ('loose')
    call make_background(background_energy, loose_tolerance)
  case ('unstable')
    if (.not. (unstable_energy > 0._wp)) error stop 'test_dirac_qnm: unstable_energy required'
    call make_background(unstable_energy, strict_tolerance)
  case default
    error stop 'test_dirac_qnm: case is strict, loose or unstable'
  end select
  call prepare_displacement_qnm(SDIV, n_mu, j_max, 0, setup)
  call assert_true('setup prepared', setup%status == NEUTRAL_OK)
  call solve_dirac_qnm(setup, omega, nodes, status)
  call assert_true('spectrum solved', status == NEUTRAL_OK)
  if (status /= NEUTRAL_OK) call test_summary('dirac_qnm')
  do root = 1, size(omega)
    write(*,'(A,3I5,2ES25.16)') 'DIRAC_ROOT ', root, nodes(:,root), omega(root)
  end do
  call assert_true('stable roots real, unstable roots imaginary', &
    all((real(omega,wp) == 0._wp .and. aimag(omega) < 0._wp) .or. aimag(omega) == 0._wp))
  call assert_true('pole and equator node counts agree', all(nodes(1,:) == nodes(2,:)))

  select case (trim(case_name))
  case ('strict')
    references = [reference_f, reference_h1, reference_h2, reference_h3]
    do mode = 0, 3
      root = stable_root(omega, nodes, mode)
      if (references(mode+1) <= 0._wp) cycle
      call assert_true('mode with the expected node count found', root > 0)
      if (root == 0) cycle
      frequency = real(omega(root),wp)
      write(*,'(A,I2,2ES25.16)') 'DIRAC_MODE nodes, frequency, relative error: ', mode, frequency, &
        frequency/references(mode+1)-1._wp
      if (mode <= 1) call assert_true('pinned F and H1', abs(frequency/references(mode+1)-1._wp) <= pin_bar)
    end do
    if (empty_band(2) > empty_band(1)) then
      call assert_true('no root in the empty band', &
        .not. any(real(omega,wp) >= empty_band(1) .and. real(omega,wp) <= empty_band(2)))
    end if

    call solve_dirac_qnm(setup, wrong, wrong_nodes, status, reversed_lapse=.true.)
    root = stable_root(wrong, wrong_nodes, 0)
    call assert_true('wrong lapse sign solved', status == NEUTRAL_OK .and. root > 0)
    if (root > 0) then
      write(*,'(A,ES25.16)') 'DIRAC_WRONG_LAPSE relative F move: ', abs(real(wrong(root),wp)/reference_f-1._wp)
      call assert_true('wrong lapse sign moves F', abs(real(wrong(root),wp)/reference_f-1._wp) > lapse_bar)
    end if

    if (n_mu == 8 .and. j_max == 8) then
      call dirac_background_modes(huge(1._wp), grid, status, trials, root_counts, unavailable, mode_omega, mode_nodes)
      call assert_true('solution_properties entry', status == NEUTRAL_OK .and. len_trim(unavailable) == 0 .and. &
        all(trials == [8, 0]) .and. all(grid == [SDIV, 8]) .and. root_counts(1) == size(omega) .and. &
        root_counts(2) == 0)
      if (status == NEUTRAL_OK) call assert_true('entry roots equal the direct solve', &
        all(mode_omega == omega) .and. all(mode_nodes == nodes))
    end if

    refused = setup
    refused%Omega = 1.e-3_wp
    call solve_dirac_qnm(refused, wrong, wrong_nodes, status)
    call assert_true('rotation refused', status == NEUTRAL_BAD_INPUT)
    call prepare_displacement_qnm(SDIV, n_mu, j_max, 1, refused)
    call solve_dirac_qnm(refused, wrong, wrong_nodes, status)
    call assert_true('non-monopole trials refused', refused%status == NEUTRAL_OK .and. status == NEUTRAL_BAD_INPUT)
    call prepare_displacement_qnm(SDIV+1, n_mu, j_max, 0, refused)
    call solve_dirac_qnm(refused, wrong, wrong_nodes, status)
    call assert_true('refused setup refused', refused%status /= NEUTRAL_OK .and. status == NEUTRAL_BAD_INPUT)
    active_theory = THEORY_ST
    call dirac_background_modes(huge(1._wp), grid, status, trials, root_counts, unavailable, mode_omega, mode_nodes)
    call assert_true('scalar-tensor background refused', status == NEUTRAL_BAD_INPUT .and. len_trim(unavailable) > 0)
    active_theory = THEORY_GR
  case ('loose')
    root = stable_root(omega, nodes, 0)
    call assert_true('loose F found', root > 0)
    if (root > 0) then
      write(*,'(A,ES25.16)') 'DIRAC_DRIFT relative F drift: ', abs(real(omega(root),wp)/reference_f-1._wp)
      call assert_true('donor tolerance drift', abs(real(omega(root),wp)/reference_f-1._wp) <= drift_bar)
    end if
  case ('unstable')
    call assert_true('nodeless growing root first', aimag(omega(1)) < 0._wp .and. nodes(1,1) == 0)
    write(*,'(A,2ES25.16)') 'DIRAC_GROWTH growth, relative error: ', -aimag(omega(1)), &
      -aimag(omega(1))/reference_growth-1._wp
    call assert_true('pinned growth', abs(-aimag(omega(1))/reference_growth-1._wp) <= growth_bar)
  end select
  call test_summary('dirac_qnm')

contains

  subroutine make_background(energy, tolerance)
    real(wp), intent(in) :: energy, tolerance

    active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
    angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
    eos_file = equation_of_state; neutral_equilibrium_tol = tolerance
    call initialize_theory()
    timing = .false.
    shooting = SHOOT_2D; FIX2 = 'neutral'
    call loadEos
    call make_grid
    call GridTrig
    e_center = energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
    r_ratio = 1._wp
    call sphere
    call rotation_solver
    write(*,'(A,A,1X,A,2I5,2ES14.6)') 'DIRAC_BACKGROUND case eos SDIV MDIV e_c tolerance: ', trim(case_name), &
      trim(equation_of_state), SDIV, MDIV, energy, tolerance
  end subroutine make_background

  ! Lowest stable root with this node count on both rays, 0 if none.
  integer function stable_root(values, counts, mode) result(found)
    complex(wp), intent(in) :: values(:)
    integer, intent(in) :: counts(:,:), mode
    integer :: k

    found = 0
    do k = 1, size(values)
      if (aimag(values(k)) /= 0._wp .or. any(counts(:,k) /= mode)) cycle
      found = k
      return
    end do
  end function stable_root
end program test_dirac_qnm
