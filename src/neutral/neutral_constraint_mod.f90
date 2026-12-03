module neutral_constraint_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, smooth_eos_table
  use trial_functions_mod, only: M0_TRIAL_BASIS, NONAXISYMMETRIC_TRIAL_BASIS
  use perturbation_grid_mod, only: perturbation_radial_nodes
  use stationary_f_mode_mod, only: physical_mode, solve_stationary_f_mode, write_stationary_f_mode
  use axisymmetric_neutral_mod, only: axisymmetric_mode, solve_axisymmetric_neutral, displacement_trial_count, &
    embed_displacement_coefficients, write_axisymmetric_mode, M0_FD_EPS, M0_TRUE_RESIDUAL_TOL
  implicit none
  private
  public :: neutral_request_status, require_neutral_solver, evaluate_neutral_constraint
  public :: reset_neutral_reference, accept_neutral_reference, finish_neutral_constraint, last_neutral_mode
  public :: last_axisymmetric_mode, accept_stationary_candidate
  public :: coarse_neutral, promote_neutral_reference
  public :: shoot_target_residual
  type(physical_mode), save :: last_neutral_mode
  type(axisymmetric_mode), save :: last_axisymmetric_mode
  real(wp), allocatable, save :: reference_coefficients(:)
  real(wp), save :: minimum_overlap = 1._wp
  logical, protected :: coarse_neutral = .false.
  integer, parameter :: coarse_orders(2) = [3, 1], primary_orders(2) = [5, 2]

contains

  integer function neutral_request_status() result(status)
    use para_mod, only: neutral_m, active_theory, THEORY_GR, model_family, MODEL_NS, &
      solver_type, shooting, SHOOT_2D, MDIV, neutral_j_max, neutral_k_max, s_pwr, &
      neutral_min_overlap, neutral_linear_tol, neutral_conservation_tol, neutral_surface_density_tol, &
      neutral_equilibrium_tol, neutral_point_tol, FIX1, FIX2, angular_collocation, COLLOCATION_UNI, background_refinement

    status = NEUTRAL_BAD_INPUT
    if (neutral_m == 0) then
      if (angular_collocation == COLLOCATION_UNI .or. MDIV < 5 .or. background_refinement /= 1) return
    else if (neutral_m < 2 .or. neutral_m > 5) then
      return
    end if
    if (active_theory /= THEORY_GR .or. model_family /= MODEL_NS) return
    if (trim(solver_type) /= 'uniform') return
    if (shooting /= SHOOT_2D) return
    if (FIX1 == 'neutral') then
      if (FIX2 /= 'J_goal') return
    else if (FIX1 /= 'M_goal' .and. FIX1 /= 'Mb_goal') then
      return
    end if
    if (s_pwr /= 1 .or. perturbation_radial_nodes() < 9 .or. MDIV < 3) return
    if (.not. trial_sizes_admitted()) return
    if (.not. all(ieee_is_finite([neutral_min_overlap, neutral_linear_tol, neutral_conservation_tol, &
      neutral_point_tol]))) return
    if (neutral_min_overlap <= 0._wp .or. neutral_min_overlap > 1._wp) return
    if (min(neutral_linear_tol, neutral_conservation_tol, neutral_point_tol) <= 0._wp) return
    if (.not. ieee_is_finite(neutral_surface_density_tol)) return
    if (neutral_surface_density_tol <= 0._wp .or. neutral_surface_density_tol > 1.e-3_wp) return
    if (.not. ieee_is_finite(neutral_equilibrium_tol) .or. neutral_equilibrium_tol <= 0._wp) return
    status = NEUTRAL_OK
  end function neutral_request_status

  subroutine require_neutral_solver()
    use, intrinsic :: iso_fortran_env, only: error_unit
    use para_mod, only: neutral_m, background_refinement, FIX1, FIX2, shooting, SHOOT_2D
    integer :: status

    if (FIX1 == 'neutral') then
      if (FIX2 /= 'J_goal') error stop 'neutral: FIX1 = "neutral" requires FIX2 = "J_goal"'
      if (shooting /= SHOOT_2D) error stop 'neutral: FIX1 = "neutral" requires SHOOT_2D'
    end if
    status = neutral_request_status()
    select case (status)
    case (NEUTRAL_OK)
      return
    case default
      write(error_unit,'(A)') 'neutral: requires GR, uniform NS, m=0 or 2..5 and SHOOT_2D'
      if (.not. trial_sizes_admitted()) write(error_unit,'(A)') &
        'neutral: trial sizes need 0 <= j_max, k_max <= 15'
      if (neutral_m == 0 .and. background_refinement /= 1) write(error_unit,'(A)') &
        'neutral: m=0 differentiates the equilibrium on its own grid and requires background_refinement = 1'
    end select
    error stop 'Neutral constraint unavailable'
  end subroutine require_neutral_solver

  real(wp) function shoot_target_residual(target) result(residual)
    use para_mod, only: FIX1, FIX2, mass, mass_0, MSUN, M_goal, Mb_goal, J_goal, ang_mom, chi, chi_goal
    use shoot_solver_1d_r_ratio_mod, only: fix2_residual
    character(len=*), intent(in), optional :: target
    character(len=len(FIX1)) :: selected_target

    if (present(target)) then
      selected_target = target
    else
      selected_target = merge(FIX2, FIX1, FIX1 == 'neutral')
    end if
    select case (selected_target)
    case ('M_goal')
      residual = mass/MSUN/M_goal - 1._wp
    case ('Mb_goal')
      residual = mass_0/MSUN/Mb_goal - 1._wp
    case ('J_goal')
      residual = fix2_residual(selected_target, ang_mom, chi, J_goal, chi_goal)
    case default
      error stop 'neutral: unknown companion target'
    end select
  end function shoot_target_residual

  subroutine evaluate_neutral_constraint(residual, enriched, enriched_residual)
    use para_mod, only: neutral_m, neutral_j_max, neutral_k_max, neutral_min_overlap, h_center
    use eos_mod, only: e_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    real(wp), intent(out) :: residual
    type(physical_mode), intent(out), optional :: enriched
    real(wp), intent(out), optional :: enriched_residual
    type(dual) :: central_pressure
    real(wp), allocatable :: embedded(:)
    integer :: k, orders(2)

    residual = ieee_value(0._wp, ieee_quiet_nan)
    if (present(enriched_residual)) enriched_residual = residual
    call require_neutral_solver()
    if (neutral_m == 0) then
      call evaluate_axisymmetric_constraint(residual, present(enriched))
      return
    end if
    central_pressure = p_at_e_dual(dual_var(e_at_h(h_center)))
    if (.not. ieee_is_finite(central_pressure%der) .or. central_pressure%der <= 0._wp) &
      error stop 'neutral: central adiabatic scale must be finite and positive'
    if (present(enriched) .and. .not. present(enriched_residual)) then
      ! Accepted coefficients in the (j_max+1, k_max+1) layout select the same physical branch.
      allocate(embedded((neutral_j_max+2)*(neutral_k_max+2)), source=0._wp)
      do k = 0, neutral_k_max
        embedded(k*(neutral_j_max+2)+1:k*(neutral_j_max+2)+neutral_j_max+1) = &
          last_neutral_mode%mode%coefficients(k*(neutral_j_max+1)+1:(k+1)*(neutral_j_max+1))
      end do
      call solve_stationary_f_mode(neutral_m, neutral_j_max+1, neutral_k_max+1, embedded, &
        neutral_min_overlap, enriched)
      if (enriched%status /= NEUTRAL_OK) then
        write(*,'(A,I0,2A)') 'neutral: enriched status ', enriched%status, '; ', trim(enriched%message)
        error stop 'neutral: enriched trial-space solve failed'
      end if
      residual = central_pressure%der*enriched%mode%residual
      return
    end if
    if (.not. allocated(reference_coefficients)) allocate(reference_coefficients(0))
    orders = [neutral_j_max, neutral_k_max]
    if (coarse_neutral) orders = coarse_orders
    call solve_stationary_f_mode(neutral_m, orders(1), orders(2), reference_coefficients, &
      neutral_min_overlap, last_neutral_mode, enriched)
    if (last_neutral_mode%status /= NEUTRAL_OK) then
      if (coarse_neutral) return
      write(*,'(A,I0,2A)') 'neutral: status ', last_neutral_mode%status, '; ', trim(last_neutral_mode%message)
      error stop 'neutral: stationary Einstein-fluid solve failed'
    end if
    ! Dimensionless signed eigenvalue; zero itself is independent of this scale.
    residual = central_pressure%der*last_neutral_mode%mode%residual
    if (present(enriched_residual) .and. present(enriched)) then
      if (enriched%status == NEUTRAL_OK) enriched_residual = central_pressure%der*enriched%mode%residual
    end if
  end subroutine evaluate_neutral_constraint

  subroutine reset_neutral_reference()
    use para_mod, only: neutral_reference_file, neutral_m, MDIV, neutral_j_max, &
      neutral_k_max, neutral_min_overlap, neutral_linear_tol, neutral_conservation_tol, &
      neutral_surface_density_tol, neutral_equilibrium_tol, neutral_point_tol, eos_file
    character(len=8192) :: line
    integer :: unit, ios, metadata(5), nt
    logical :: have_metadata, have_coefficients, have_eos, have_basis

    if (allocated(reference_coefficients)) deallocate(reference_coefficients)
    allocate(reference_coefficients(0))
    minimum_overlap = 1._wp
    coarse_neutral = neutral_m >= 2 .and. all([neutral_j_max, neutral_k_max] == primary_orders) .and. &
      len_trim(neutral_reference_file) == 0
    write(*,'(A,5I6)') 'neutral: m, radial, angular, j_max, k_max: ', &
      neutral_m, perturbation_radial_nodes(), MDIV-1, neutral_j_max, neutral_k_max
    write(*,'(A,3ES14.5)') 'neutral: overlap, linear tolerance, conservation tolerance: ', &
      neutral_min_overlap, neutral_linear_tol, neutral_conservation_tol
    write(*,'(2A)') 'neutral: continuation reference: ', trim(neutral_reference_file)
    write(*,'(A,ES14.5)') 'neutral: maximum EOS floor / central density: ', neutral_surface_density_tol
    write(*,'(A,ES14.5)') 'neutral: equilibrium relative tolerance (radius and fields): ', &
      neutral_equilibrium_tol
    write(*,'(A,ES14.5)') 'neutral: enrichment tolerance (relative neutral axis-ratio shift): ', &
      neutral_point_tol
    if (neutral_m == 0) write(*,'(A,2ES14.5)') 'neutral: m=0 central tangent step, true metric residual tolerance: ', &
      M0_FD_EPS, M0_TRUE_RESIDUAL_TOL
    if (neutral_m == 0 .and. .not. smooth_eos_table()) write(*,'(A)') &
      'neutral: WARNING: EOS table has stiffness jumps (adjacent change of ln dp/de > 0.1); ' // &
      'the m=0 residual loses accuracy on such tables'
    if (len_trim(neutral_reference_file) == 0) return
    open(newunit=unit, file=trim(neutral_reference_file), status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'neutral: cannot open continuation reference'
    have_metadata = .false.
    have_coefficients = .false.
    have_eos = .false.
    have_basis = .false.
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '# EOS: ') == 1) have_eos = trim(line(8:)) == trim(eos_file)
      if (index(line, '# trial basis: ') == 1) have_basis = (neutral_m == 0 .and. line == M0_TRIAL_BASIS) .or. &
        (neutral_m /= 0 .and. line == NONAXISYMMETRIC_TRIAL_BASIS)
      if (index(line, '# m, n_s, n_mu, j_max, k_max: ') == 1) then
        read(line(index(line, ':')+1:), *, iostat=ios) metadata
        if (ios /= 0) exit
        have_metadata = metadata(1) == neutral_m .and. metadata(4) == neutral_j_max .and. &
          metadata(5) == neutral_k_max
      end if
      if (index(line, '# trial coefficients: ') == 1) then
        nt = (neutral_j_max+1)*(neutral_k_max+1)
        if (neutral_m == 0) nt = displacement_trial_count(neutral_j_max, neutral_k_max)
        deallocate(reference_coefficients)
        allocate(reference_coefficients(nt))
        read(line(index(line, ':')+1:), *, iostat=ios) reference_coefficients
        if (ios /= 0) exit
        have_coefficients = all(ieee_is_finite(reference_coefficients)) .and. &
          any(reference_coefficients /= 0._wp)
      end if
      if (index(line, '# r mu ') == 1) exit
    end do
    close(unit)
    if (.not. (have_eos .and. have_metadata .and. have_coefficients)) &
      error stop 'neutral: incompatible or malformed continuation reference'
    if (neutral_m == 0 .and. .not. have_basis) &
      error stop 'neutral: m=0 continuation now requires shifted Jacobi coefficients; regenerate the reference'
    if (.not. have_basis) &
      error stop 'neutral: m>=2 continuation now requires shifted Jacobi coefficients; regenerate the reference'
  end subroutine reset_neutral_reference

  subroutine promote_neutral_reference(use_coarse_reference)
    logical, intent(in) :: use_coarse_reference
    real(wp) :: embedded(primary_orders(1)+1,primary_orders(2)+1)

    coarse_neutral = .false.
    minimum_overlap = 1._wp
    if (use_coarse_reference) then
      embedded = 0._wp
      embedded(:coarse_orders(1)+1,:coarse_orders(2)+1) = reshape(reference_coefficients, coarse_orders+1)
      reference_coefficients = reshape(embedded, [size(embedded)])
    else
      deallocate(reference_coefficients)
      allocate(reference_coefficients(0))
    end if
  end subroutine promote_neutral_reference

  subroutine accept_neutral_reference()
    use para_mod, only: neutral_m
    if (neutral_m == 0) then
      if (last_axisymmetric_mode%status /= NEUTRAL_OK) error stop 'neutral: invalid continuation reference'
      reference_coefficients = last_axisymmetric_mode%mode%coefficients
      minimum_overlap = min(minimum_overlap, last_axisymmetric_mode%mode%overlap)
      return
    end if
    if (last_neutral_mode%status /= NEUTRAL_OK) error stop 'neutral: invalid continuation reference'
    reference_coefficients = last_neutral_mode%mode%coefficients
    minimum_overlap = min(minimum_overlap, last_neutral_mode%mode%overlap)
  end subroutine accept_neutral_reference

  subroutine finish_neutral_constraint(accepted, axis_sensitivity)
    use para_mod, only: accuracy, FIX1, neutral_point_tol, neutral_j_max, &
      neutral_k_max, r_ratio
    logical, intent(out) :: accepted
    ! d r_ratio / d(neutral residual) at fixed companion target, from the shooting Jacobian (NaN if absent).
    real(wp), intent(in) :: axis_sensitivity
    type(physical_mode) :: enriched
    real(wp) :: residual, companion_residual, enriched_residual
    logical :: shared_enrichment

    accepted = .false.
    if (neutral_m_request() == 0) then
      call finish_axisymmetric_constraint(accepted, axis_sensitivity)
      return
    end if
    shared_enrichment = all([neutral_j_max, neutral_k_max] == primary_orders)
    if (shared_enrichment) then
      call evaluate_neutral_constraint(residual, enriched, enriched_residual)
    else
      call evaluate_neutral_constraint(residual)
    end if
    companion_residual = shoot_target_residual()
    if (.not. all(ieee_is_finite([residual, companion_residual]))) error stop 'neutral: nonfinite refreshed targets'
    write(*,'(3A,2ES24.15)') 'neutral: refreshed neutral and ', trim(merge('J   ', 'mass', FIX1 == 'neutral')), &
      ' targets: ', residual, companion_residual
    if (abs(residual)+abs(companion_residual) > accuracy) return
    ! One-step trial enrichment estimates the truncation shift of the neutral axis ratio.
    if (shared_enrichment) then
      if (enriched%status /= NEUTRAL_OK) then
        write(*,'(A,I0,2A)') 'neutral: enriched status ', enriched%status, '; ', trim(enriched%message)
        error stop 'neutral: enriched trial-space solve failed'
      end if
    else
      call evaluate_neutral_constraint(enriched_residual, enriched)
    end if
    last_neutral_mode%point_trials = [neutral_j_max+1, neutral_k_max+1]
    last_neutral_mode%point_residuals = [residual, enriched_residual]
    last_neutral_mode%point_shift = abs(axis_sensitivity*(enriched_residual-residual))/r_ratio
    write(*,'(A,6ES15.6)') 'neutral: lambda, null, metric, normalization, continuity, surface: ', &
      residual, last_neutral_mode%mode%null_residual, last_neutral_mode%metric_residual, &
      last_neutral_mode%normalization_residual, last_neutral_mode%continuity_residual, &
      last_neutral_mode%surface_residual
    write(*,'(A,2ES15.6)') 'neutral: local Euler residual, minimum accepted overlap: ', &
      last_neutral_mode%euler_residual, minimum_overlap
    write(*,'(A,2I3,ES15.6,5ES15.6)') 'neutral: enrichment j_max, k_max, overlap, R, R_enriched, ' // &
      'd r_ratio/dR, axis shift, tolerance: ', last_neutral_mode%point_trials, enriched%mode%overlap, &
      residual, enriched_residual, axis_sensitivity, last_neutral_mode%point_shift, neutral_point_tol
    call accept_stationary_candidate(last_neutral_mode)
    accepted = .true.
  end subroutine finish_neutral_constraint

  subroutine accept_stationary_candidate(candidate)
    use para_mod, only: neutral_mode_file, neutral_linear_tol, neutral_conservation_tol, neutral_point_tol, accuracy
    type(physical_mode), intent(in) :: candidate

    if (.not. ieee_is_finite(candidate%mode%null_residual) .or. &
        candidate%mode%null_residual > accuracy) &
      error stop 'neutral: candidate is not a projected null at the shooting tolerance'
    if (candidate%metric_residual > neutral_linear_tol .or. &
        max(candidate%normalization_residual, candidate%euler_residual) > neutral_linear_tol) &
      error stop 'neutral: physical linear equations fail'
    if (candidate%continuity_residual > neutral_conservation_tol) &
      error stop 'neutral: null candidate fails physical conservation; increase trial space or resolution'
    if (.not. ieee_is_finite(candidate%point_shift)) &
      error stop 'neutral: shooting Jacobian singular or absent; neutral-point shift undefined'
    if (candidate%point_shift > neutral_point_tol) &
      error stop 'neutral: trial enrichment shifts the neutral axis ratio beyond neutral_point_tol'
    call write_stationary_f_mode(candidate, trim(neutral_mode_file))
  end subroutine accept_stationary_candidate

  ! The acceptance estimate also solves (j_max+1, k_max+1), which must stay within the solver's
  ! own limit of 16 (stationary_f_mode_mod, axisymmetric_neutral_mod); memory is refused separately.
  logical function trial_sizes_admitted()
    use para_mod, only: neutral_j_max, neutral_k_max
    trial_sizes_admitted = min(neutral_j_max, neutral_k_max) >= 0 .and. max(neutral_j_max, neutral_k_max) <= 15
  end function trial_sizes_admitted

  integer function neutral_m_request()
    use para_mod, only: neutral_m
    neutral_m_request = neutral_m
  end function neutral_m_request

  ! m=0: lambda of the displacement energy-form projection (dimensionless; zero is the neutral point).
  subroutine evaluate_axisymmetric_constraint(residual, enrich)
    use para_mod, only: neutral_j_max, neutral_k_max, neutral_min_overlap, neutral_linear_tol
    real(wp), intent(out) :: residual
    logical, intent(in) :: enrich
    type(axisymmetric_mode) :: enriched

    if (enrich) then
      call solve_axisymmetric_neutral(neutral_j_max+1, neutral_k_max+1, M0_FD_EPS, neutral_linear_tol, &
        embed_displacement_coefficients(last_axisymmetric_mode%mode%coefficients, neutral_j_max, neutral_k_max, &
        neutral_j_max+1, neutral_k_max+1), neutral_min_overlap, enriched)
      if (enriched%status /= NEUTRAL_OK) then
        write(*,'(A,I0,2A)') 'neutral: enriched status ', enriched%status, '; ', trim(enriched%message)
        error stop 'neutral: enriched trial-space solve failed'
      end if
      residual = enriched%mode%residual
      return
    end if
    if (.not. allocated(reference_coefficients)) allocate(reference_coefficients(0))
    call solve_axisymmetric_neutral(neutral_j_max, neutral_k_max, M0_FD_EPS, neutral_linear_tol, &
      reference_coefficients, neutral_min_overlap, last_axisymmetric_mode)
    if (last_axisymmetric_mode%status /= NEUTRAL_OK) then
      write(*,'(A,I0,2A)') 'neutral: status ', last_axisymmetric_mode%status, '; ', &
        trim(last_axisymmetric_mode%message)
      error stop 'neutral: rotating m=0 solve failed'
    end if
    residual = last_axisymmetric_mode%mode%residual
  end subroutine evaluate_axisymmetric_constraint

  subroutine finish_axisymmetric_constraint(accepted, axis_sensitivity)
    use para_mod, only: neutral_mode_file, neutral_linear_tol, neutral_conservation_tol, accuracy, FIX1, &
      neutral_point_tol, r_ratio
    logical, intent(out) :: accepted
    real(wp), intent(in) :: axis_sensitivity
    real(wp) :: residual, companion_residual, enriched_residual, shift

    accepted = .false.
    call evaluate_axisymmetric_constraint(residual, .false.)
    companion_residual = shoot_target_residual()
    if (.not. all(ieee_is_finite([residual, companion_residual]))) error stop 'neutral: nonfinite refreshed targets'
    write(*,'(3A,2ES24.15)') 'neutral: refreshed neutral and ', trim(merge('J   ', 'mass', FIX1 == 'neutral')), &
      ' targets: ', residual, companion_residual
    if (abs(residual)+abs(companion_residual) > accuracy) return
    call evaluate_axisymmetric_constraint(enriched_residual, .true.)
    shift = abs(axis_sensitivity*(enriched_residual-residual))/r_ratio
    associate(m0 => last_axisymmetric_mode)
      write(*,'(A,7ES15.6)') 'neutral: m=0 lambda, null, metric true, implicit, baryon, Delta j, Euler: ', residual, &
        m0%mode%null_residual, m0%metric_residual, m0%implicit_residual, m0%baryon_residual, &
        m0%angular_momentum_residual, m0%continuity_residual
      write(*,'(A,4ES15.6)') 'neutral: m=0 surface, scaled |grad j| min, enriched lambda, axis shift: ', &
        m0%surface_residual, m0%gradient_minimum, enriched_residual, shift
      if (.not. ieee_is_finite(m0%mode%null_residual) .or. m0%mode%null_residual > accuracy) &
        error stop 'neutral: candidate is not a projected null at the shooting tolerance'
      if (m0%metric_residual > M0_TRUE_RESIDUAL_TOL .or. m0%implicit_residual > neutral_linear_tol .or. &
          max(m0%baryon_residual, m0%angular_momentum_residual) > neutral_linear_tol) &
        error stop 'neutral: physical linear equations fail'
      if (m0%continuity_residual > neutral_conservation_tol) &
        error stop 'neutral: m=0 candidate fails the projected Euler rows; increase trial space or resolution'
      if (.not. ieee_is_finite(shift)) error stop 'neutral: shooting Jacobian singular or absent; neutral-point shift undefined'
      if (shift > neutral_point_tol) error stop 'neutral: trial enrichment shifts the neutral axis ratio beyond neutral_point_tol'
      call write_axisymmetric_mode(m0, trim(neutral_mode_file))
    end associate
    accepted = .true.
  end subroutine finish_axisymmetric_constraint
end module neutral_constraint_mod
