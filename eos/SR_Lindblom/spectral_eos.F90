! ============================================================================
! Spectral Equation of State Generator (Lindblom 2010, arXiv:1009.0738)
! usage: ./spectral_eos [name=SLy] [gamma3=<v>] [gamma_start=<v>] [x_end=<v>] [out=<file>]
!                       [low_density=quadratic_gamma_v1] [gamma_surface=4/3 (decimal)]
! MPA1 causal fit: ./spectral_eos name=MPA1 low_density=sly_causal [terms=3] [crust=../SLy.dat]
! ============================================================================

program spectral_eos
  use physical_constants
  use spectral_parameters
  use spectral_table
  use causal_spectral_table, only: read_sly_crust, read_causal_fit_data, fit_causal, build_causal_table
  use quadratic_surface_mod, only: quadratic_surface, quadratic_gamma
  implicit none

  real(8), allocatable :: table(:, :), table_half(:, :)
  real(8) :: x_start, t, override_gamma3, gamma_surface, first_gamma, first_h, first_rate
  character(len=256) :: filename, crust_path
  character(len=32) :: low_density
  logical :: success, named_output, has_gamma3, has_gamma_surface, use_quadratic, use_causal, has_causal_args
  integer :: i, rows, terms
  type(quadratic_surface) :: surface

  has_gamma3 = .false.
  has_gamma_surface = .false.
  override_gamma3 = 0.d0
  gamma_surface = 4.d0 / 3.d0
  low_density = 'legacy'
  crust_path = '../SLy.dat'
  terms = 3
  has_causal_args = .false.

  named_output = .false.
  call read_arguments(filename, named_output)
  use_quadratic = low_density == 'quadratic_gamma_v1'
  use_causal = low_density == 'sly_causal'
  if (.not. use_quadratic .and. .not. use_causal .and. low_density /= 'legacy') &
    error stop 'spectral_eos: unknown low_density model'
  if (.not. use_quadratic .and. has_gamma_surface) error stop 'spectral_eos: gamma_surface requires quadratic_gamma_v1'
  if (.not. use_causal .and. has_causal_args) error stop 'spectral_eos: terms and crust require sly_causal'
  if (use_causal .and. (eos_name /= 'MPA1' .or. has_gamma3)) error stop 'spectral_eos: sly_causal requires MPA1 without gamma3'

  call setup_spectral_eos(eos_name, success)
  if (.not. success) then
    write(*,'(A,A)') 'ERROR: Unknown EOS name: ', trim(eos_name)
    error stop 'spectral_eos: unknown EOS name'
  end if
  call apply_overrides()
  x_start = solve_start(use_quadratic)
  if (use_causal) then
    if (.not. named_output) filename = '../MPA1_SR22.dat'
    call generate_causal()
  else
    if (use_quadratic) then
      if (.not. named_output) filename = '../' // trim(adjustl(eos_name)) // '_SRq.dat'
      call setup_surface(gamma_surface, surface)
      call build_quadratic_table(1, x_start, surface, table)
      first_h = log(table(1, 3))
      call quadratic_gamma(surface, first_h, first_gamma, first_rate)
    else
      if (.not. named_output) filename = '../' // trim(adjustl(eos_name)) // '_SR.dat'
      allocate(table(num_points, 5), table_half(num_points, 5))
      call build_table(1, x_start, table)
      first_gamma = adiabatic_index(x_start)
    end if
    call validate_table(table, first_gamma)
    rows = size(table, 1)

    write(*,'(A)') '========================================'
    write(*,'(A,A)') 'EOS: ', trim(eos_name)
    write(*,'(A,4ES14.6)') 'gamma_k:       ', gamma_coeff
    write(*,'(A,3ES14.6)') 'p0, e0/c^2, h0:', p0, e0, h0
    write(*,'(A,2ES14.6)') 'gamma_start, x_start: ', gamma_start, x_start
    if (use_quadratic) then
      write(*,'(A,A,3(A,ES24.16))') 'low_density: ', trim(low_density), ', gamma_surface: ', gamma_surface, &
        ', join H: ', surface%join_h, ', first-row H: ', first_h
    end if
    write(*,'(A,I0,A,I0)') 'rows: ', rows, ', Gauss points per interval: ', n_gauss
    write(*,'(A,ES24.16)') 'first-row Gamma:  ', first_gamma
    write(*,'(A,5ES24.16)') 'first row e,p,h,n,cs2: ', table(1, :)
    write(*,'(A,5ES24.16)') 'last  row e,p,h,n,cs2: ', table(rows, :)
    do i = 1, rows
      if (table(i, 5) >= 1.d0) exit
    end do
    if (i > rows) then
      write(*,'(A)') 'c_s^2 stays below 1 on the whole table'
    else if (i == 1) then
      write(*,'(A)') 'c_s^2 >= 1 on the first row'
    else
      t = (1.d0 - table(i-1, 5)) / (table(i, 5) - table(i-1, 5))
      write(*,'(A,ES16.8,A,ES16.8)') 'c_s^2 = 1 at e = ', table(i-1, 1) + t * (table(i, 1) - table(i-1, 1)), &
        ' g/cm^3, p = ', table(i-1, 2) + t * (table(i, 2) - table(i-1, 2))
    end if

    if (use_quadratic) then
      call build_quadratic_table(2, x_start, surface, table_half)
    else
      call build_table(2, x_start, table_half)
    end if
    write(*,'(A,2ES12.3)') 'step halving: max |ln e1/e2|, max |ln n1/n2| = ', &
      maxval(abs(log(table(:, 1) / table_half(:, 1)))), maxval(abs(log(table(:, 4) / table_half(:, 4))))

    call write_table(table, trim(filename))
    write(*,'(A)') 'Program completed successfully!'

  end if

contains

  subroutine read_arguments(out_name, named)
    character(len=*), intent(out) :: out_name
    logical, intent(inout) :: named
    character(len=256) :: arg, key, val
    integer :: k, eq, ios

    out_name = ''
    do k = 1, command_argument_count()
      ios = 0
      call get_command_argument(k, arg)
      eq = index(arg, '=')
      if (eq < 2) error stop 'spectral_eos: arguments are key=value'
      key = arg(1:eq-1)
      val = arg(eq+1:)
      select case (trim(key))
        case ('name');        eos_name = trim(val)
        case ('out');         out_name = trim(val); named = .true.
        case ('gamma3');      read(val, *, iostat=ios) override_gamma3; has_gamma3 = .true.
        case ('gamma_start'); read(val, *, iostat=ios) gamma_start
        case ('x_end');       read(val, *, iostat=ios) x_end
        case ('low_density'); low_density = trim(val)
        case ('gamma_surface'); read(val, *, iostat=ios) gamma_surface; has_gamma_surface = .true.
        case ('crust'); crust_path = trim(val); has_causal_args = .true.
        case ('terms')
          if (len_trim(val) == 0 .or. verify(trim(val), '0123456789') /= 0) &
            error stop 'spectral_eos: terms must be a positive integer'
          read(val, *, iostat=ios) terms
          has_causal_args = .true.
        case default
          error stop 'spectral_eos: unknown argument key'
      end select
      if (ios /= 0) error stop 'spectral_eos: cannot read argument value'
    end do
  end subroutine read_arguments

  subroutine apply_overrides()
    if (has_gamma3) gamma_coeff(3) = override_gamma3
  end subroutine apply_overrides

  subroutine generate_causal()
    real(8), parameter :: e_limit = 2.2d15
    real(8), allocatable :: crust(:, :), pressure(:), energy(:), residual(:), lambda(:)
    character(len=256), allocatable :: prefix(:)
    real(8) :: join_row(5), p_max, e_mpa1
    integer :: m, worst

    call read_causal_fit_data('../MPA1.dat', e_limit, pressure, energy, p_max, e_mpa1)
    m = size(pressure)
    if (terms < 1 .or. terms >= m) error stop 'spectral_eos: terms must be positive and fewer than the fit rows'
    call read_sly_crust(trim(crust_path), crust, join_row, prefix)
    allocate(residual(m), lambda(0:terms))
    call fit_causal(pressure, energy, join_row(1), join_row(5), lambda, residual)
    call build_causal_table(crust, join_row, x_start, lambda, table)
    call validate_table(table, table(1, 5) * (table(1, 1)*c2/table(1, 2) + 1.d0))
    if (any(table(:, 5) >= 1.d0)) error stop 'sly_causal: a table sound speed is at or above c'

    worst = maxloc(abs(residual), dim=1)
    write(*,'(A,I0,A,I0)') 'terms: ', terms, ', fit rows: ', m
    write(*,'(A,*(ES25.17))') 'lambda: ', lambda
    write(*,'(A,3ES16.8)') 'p0, p_max, x_end: ', p0, p_max, x_end
    write(*,'(A,3ES16.8)') 'join energy MPA1, SLy, relative gap: ', e_mpa1, join_row(1), e_mpa1/join_row(1)-1.d0
    write(*,'(A,2ES16.8)') 'fit RMS, max |delta ln e|: ', sqrt(sum(residual**2)/m), abs(residual(worst))
    write(*,'(A,3ES16.8)') 'max at p, e, signed delta ln e: ', pressure(worst), energy(worst), residual(worst)
    call write_table(table, trim(filename), prefix)
  end subroutine generate_causal

end program spectral_eos
