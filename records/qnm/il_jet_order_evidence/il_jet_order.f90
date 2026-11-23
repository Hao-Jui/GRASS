! Scratch IL jet study. Background setup follows il_math_study_evidence/il_study.f90:37-54,76-104.
program il_jet_order
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, &
    neutral_equilibrium_tol, mass_0, initialize_theory, Omega_e, MSUN, FIX1, Mb_goal, SHOOT_FIX1_HC, ACCURACY, sacra_export
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use shoot_mod, only: shoot_single
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE
  use potential_qnm_mod, only: potential_qnm_setup, prepare_potential_qnm, evaluate_potential_qnm
  use qnm_mode_mod, only: smallest_qnm_eigenvalue, newton_qnm_root, muller_qnm_root, polynomial_matrix_value
  use il_jet_mod, only: evaluate_il_jet, nearest_il_pole
  implicit none

  complex(wp), parameter :: ii = (0._wp, 1._wp)
  real(wp), parameter :: predictor_offset = 1.e-3_wp, f4_bar = 1.e-10_wp, parity_bar = 5.e-13_wp
  integer :: m_mode = 2, n_mu = 8, j_max = 8, k_max = 1
  real(wp) :: background_energy = 2.e15_wp, baryon_mass_goal = 0._wp, axis = 1._wp, band(2) = [0.3_wp, 11.5_wp]
  complex(wp) :: seed, anchor
  complex(wp), allocatable :: model_jet(:,:,:)
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  character(len=12) :: mode
  type(potential_qnm_setup) :: setup
  integer :: unit, ios
  namelist /il_jet_input/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, n_mu, &
    j_max, k_max, m_mode, baryon_mass_goal, axis, band, seed

  call get_command_argument(1, parameter_file)
  call get_command_argument(2, mode)
  if (mode /= 'parity' .and. mode /= 'f4' .and. mode /= 'map') error stop 'Use parity, f4 or map'
  open(newunit=unit, file=trim(parameter_file), status='old', action='read')
  read(unit, nml=il_jet_input, iostat=ios)
  close(unit)
  if (ios /= 0) error stop 'Invalid IL jet input'
  if (sacra_export) error stop 'SACRA export must be disabled in the staged panel'
  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.
  shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  e_center = background_energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  call make_grid
  call GridTrig
  r_ratio = 1._wp
  call sphere
  call rotation_solver
  if (baryon_mass_goal > 0._wp) call fix_baryon_mass()
  if (axis < 1._wp) call equilibrium(axis)
  write(*,'(A,1X,A,1X,A,6I5,F8.4,3ES24.15)') 'INPUT', trim(mode), trim(equation_of_state), &
    SDIV, MDIV, n_mu, j_max, k_max, m_mode, axis, Omega_e, r_e, mass_0/MSUN
  call prepare_potential_qnm(m_mode, SDIV, n_mu, j_max, k_max, setup)
  if (setup%status /= NEUTRAL_OK .or. .not. setup%coefficient_form) error stop 'IL coefficient setup refused'
  write(*,'(A,2I8,4ES24.15)') 'SETUP trials, pole count, hull, clearance', &
    setup%nt, setup%poles, setup%pole_hull, setup%clearance_edges
  select case (mode)
  case ('parity')
    call check_production_jet()
  case ('f4')
    call falsifier()
  case ('map')
    call accuracy_map()
  end select

contains

  include 'il_study_equilibrium.inc'

  real(wp) function max_gap(a, b)
    complex(wp), intent(in) :: a(:,:), b(:,:)

    max_gap = maxval(abs(a-b))/max(maxval(abs(b)),tiny(1._wp))
  end function max_gap

  subroutine check_production_jet()
    complex(wp), allocatable :: s(:,:), ds(:,:), d2s(:,:), jet(:,:,:)
    complex(wp) :: omega, unused, singular
    real(wp) :: gap(0:2), nan, inf
    integer :: status, reference_status, n_lu, reference_lu

    omega = seed+predictor_offset
    call evaluate_potential_qnm(setup, omega, unused, reference_status, pencil=s, pencil_dlambda=ds, &
      pencil_dlambda2=d2s, pencil_only=.true., factorizations=reference_lu)
    call evaluate_il_jet(setup, omega, 2, jet, status, n_lu)
    if (status /= NEUTRAL_OK .or. reference_status /= NEUTRAL_OK .or. n_lu /= 1 .or. reference_lu /= 1) &
      error stop 'Order 0-2 evaluation refused or unexpected factorization count'
    gap = [max_gap(jet(:,:,0),s), max_gap(jet(:,:,1),ds), max_gap(jet(:,:,2),0.5_wp*d2s)]
    write(*,'(A,6ES24.15,2I6)') 'PARITY omega, relative orders 0 1 2, bar, scratch/reference LU', &
      omega, gap, parity_bar, n_lu, reference_lu
    if (.not. all(gap <= parity_bar)) error stop 'Order 0-2 parity failed'
    call evaluate_il_jet(setup, omega, 0, jet, status, n_lu)
    if (status /= NEUTRAL_OK .or. n_lu /= 1 .or. size(jet,3) /= 1) error stop 'Order-zero evaluation failed'
    write(*,'(A,ES24.15)') 'PARITY order zero by itself ', max_gap(jet(:,:,0),s)
    if (.not. (max_gap(jet(:,:,0),s) <= parity_bar)) error stop 'Standalone order-zero parity failed'

    nan = ieee_value(0._wp, ieee_quiet_nan)
    inf = ieee_value(0._wp, ieee_positive_inf)
    call reject_before_lu(omega, -1, NEUTRAL_BAD_INPUT)
    call reject_before_lu(omega, 7, NEUTRAL_BAD_INPUT)
    call reject_before_lu(cmplx(nan,0._wp,wp), 2, NEUTRAL_BAD_INPUT)
    call reject_before_lu(cmplx(0._wp,inf,wp), 2, NEUTRAL_BAD_INPUT)
    call reject_before_lu((0._wp,0._wp), 2, NEUTRAL_DEGENERATE)
    singular = cmplx(-real(m_mode,wp)*Omega_e,0._wp,wp)
    if (Omega_e /= 0._wp) call reject_before_lu(singular, 2, NEUTRAL_DEGENERATE)
  end subroutine check_production_jet

  subroutine reject_before_lu(omega, order, expected)
    complex(wp), intent(in) :: omega
    integer, intent(in) :: order, expected
    complex(wp), allocatable :: jet(:,:,:)
    integer :: status, n_lu

    call evaluate_il_jet(setup, omega, order, jet, status, n_lu)
    write(*,'(A,2ES24.15,4I6)') 'REFUSAL omega, order, expected, status, LU', omega, order, expected, status, n_lu
    if (status /= expected .or. n_lu /= 0 .or. allocated(jet)) error stop 'Scratch refusal check failed'
  end subroutine reject_before_lu

  subroutine falsifier()
    complex(wp), allocatable :: fresh(:,:)
    complex(wp) :: reference_root, model_root, value, model_value, delta, vector(setup%nt)
    real(wp) :: pencil_gap, root_gap, order_two_gap, isolation, last_step, reduced
    integer :: status, n_lu, iterations

    call newton_qnm_root(production_mu, seed, 2.e-13_wp, 8, reference_root, iterations, status, last_step=last_step)
    write(*,'(A,5ES24.15,2I6)') 'F4_REFERENCE seed, root, relative last step, status, iterations', &
      seed, reference_root, last_step, status, iterations
    if (status /= NEUTRAL_OK) error stop 'Fresh small pencil root failed'
    call evaluate_potential_qnm(setup, reference_root, value, status, pencil=fresh, pencil_only=.true., factorizations=n_lu)
    if (status /= NEUTRAL_OK .or. n_lu /= 1) error stop 'Fresh evaluation at root failed'
    call smallest_qnm_eigenvalue(fresh, setup%gram, value, vector, isolation, status)
    if (status /= NEUTRAL_OK) error stop 'Fresh root QZ failed'
    reduced = maxval(abs(matmul(fresh,vector)))/(maxval(abs(fresh))*sum(abs(vector)))
    write(*,'(A,4ES24.15)') 'F4_FRESH small eigenvalue, isolation, normwise null residual', value, isolation, reduced
    if (.not. (reduced <= f4_bar)) error stop 'Fresh evaluation did not certify the null vector'
    call report_poles('ROOT', reference_root)

    anchor = reference_root+predictor_offset
    call report_poles('PREDICTOR', anchor)
    call evaluate_il_jet(setup, anchor, 4, model_jet, status, n_lu)
    if (status /= NEUTRAL_OK .or. n_lu /= 1) error stop 'Order-four evaluation refused or extra LU'
    delta = ii*(reference_root-anchor)
    order_two_gap = max_gap(polynomial_matrix_value(model_jet(:,:,0:2), delta, .false.), fresh)
    pencil_gap = max_gap(polynomial_matrix_value(model_jet, delta, .false.), fresh)
    call muller_qnm_root(model_mu, anchor-[0._wp,0.5_wp,0.9_wp]*predictor_offset, 2.e-13_wp, 12, &
      model_root, model_value, iterations, status, last_step=last_step)
    root_gap = abs(model_root-reference_root)/abs(reference_root)
    write(*,'(A,5ES24.15,2I6)') 'F4_MODEL root, small eigenvalue, relative last step, status, iterations', &
      model_root, model_value, last_step, status, iterations
    write(*,'(A,5ES24.15,I6)') 'F4_ERRORS offset, order-2 pencil, order-4 pencil, root, bar, scratch LU', &
      abs(delta), order_two_gap, pencil_gap, root_gap, f4_bar, n_lu
    if (status /= NEUTRAL_OK .or. .not. (max(pencil_gap,root_gap) <= f4_bar) .or. .not. ieee_is_finite(root_gap)) &
      error stop 'F4 failed'
    write(*,'(A)') 'F4 PASS'
  end subroutine falsifier

  subroutine production_mu(omega, value, slope, status)
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value, slope
    integer, intent(out) :: status

    call evaluate_potential_qnm(setup, omega, value, status, value_domega=slope)
  end subroutine production_mu

  subroutine model_mu(omega, value, status)
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    integer, intent(out) :: status
    complex(wp) :: vector(setup%nt)
    real(wp) :: isolation

    call smallest_qnm_eigenvalue(polynomial_matrix_value(model_jet, ii*(omega-anchor), .false.), &
      setup%gram, value, vector, isolation, status)
  end subroutine model_mu

  subroutine accuracy_map()
    real(wp), parameter :: distances(5) = [1.e-3_wp, 1.e-2_wp, 0.1_wp, 0.3_wp, 1._wp]
    real(wp) :: centres(3), gap(2:6), offset, nan
    complex(wp), allocatable :: jet(:,:,:), fresh(:,:)
    complex(wp) :: omega, unused
    integer :: centre, direction, d, order, status, n_lu

    centres = [band(1), sum(band)/2._wp, band(2)]
    nan = ieee_value(0._wp, ieee_quiet_nan)
    do centre = 1, size(centres)
      omega = cmplx(centres(centre),0._wp,wp)
      call report_poles('MAP', omega)
      call evaluate_il_jet(setup, omega, 6, jet, status, n_lu)
      if (status /= NEUTRAL_OK .or. n_lu /= 1) error stop 'Map anchor refused or extra LU'
      do direction = -1, 1, 2
        if (centre == 1 .and. direction < 0) cycle
        if (centre == size(centres) .and. direction > 0) cycle
        do d = 1, size(distances)
          offset = direction*distances(d)
          call evaluate_potential_qnm(setup, omega+offset, unused, status, pencil=fresh, pencil_only=.true., factorizations=n_lu)
          gap = nan
          if (status == NEUTRAL_OK) then
            if (n_lu /= 1) error stop 'Unexpected fresh factorization count'
            do order = 2, 6
              gap(order) = max_gap(polynomial_matrix_value(jet(:,:,0:order), ii*offset, .false.), fresh)
            end do
          end if
          write(*,'(A,7ES24.15,2I6)') 'MAP', centres(centre), offset, gap, status, n_lu
        end do
      end do
    end do
  end subroutine accuracy_map

  subroutine report_poles(label, omega)
    character(len=*), intent(in) :: label
    complex(wp), intent(in) :: omega
    character(len=12), parameter :: kinds(4) = [character(len=12) :: 'grid', 'quadrature', 'surface', 'guard']
    real(wp) :: poles(4), distances(4)
    integer :: k

    call nearest_il_pole(setup, omega, poles, distances)
    do k = 1, size(kinds)
      write(*,'(A,1X,A,1X,A,4ES24.15)') 'POLE', label, trim(kinds(k)), omega, poles(k), distances(k)
    end do
  end subroutine report_poles
end program il_jet_order
