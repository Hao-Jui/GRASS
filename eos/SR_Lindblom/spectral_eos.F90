! ============================================================================
! Spectral Equation of State Generator (Lindblom 2010, arXiv:1009.0738)
! usage: ./spectral_eos [name=SLy] [gamma3=<v>] [gamma_start=<v>] [x_end=<v>] [out=<file>]
! ============================================================================

program spectral_eos
  use physical_constants
  use spectral_parameters
  use spectral_table
  implicit none

  real(8), allocatable :: table(:, :), table_half(:, :)
  real(8) :: x_start, t, override_gamma3
  character(len=256) :: filename
  logical :: success, named_output, has_gamma3
  integer :: i

  has_gamma3 = .false.
  override_gamma3 = 0.d0

  allocate(table(num_points, 5), table_half(num_points, 5))
  named_output = .false.
  call read_arguments(filename, named_output)

  call setup_spectral_eos(eos_name, success)
  if (.not. success) then
    write(*,'(A,A)') 'ERROR: Unknown EOS name: ', trim(eos_name)
    error stop 'spectral_eos: unknown EOS name'
  end if
  call apply_overrides()
  if (.not. named_output) filename = '../' // trim(adjustl(eos_name)) // '_SR.dat'

  x_start = solve_start()
  call build_table(1, x_start, table)
  call validate_table(table, x_start)

  write(*,'(A)') '========================================'
  write(*,'(A,A)') 'EOS: ', trim(eos_name)
  write(*,'(A,4ES14.6)') 'gamma_k:       ', gamma_coeff
  write(*,'(A,3ES14.6)') 'p0, e0/c^2, h0:', p0, e0, h0
  write(*,'(A,2ES14.6)') 'gamma_start, x_start: ', gamma_start, x_start
  write(*,'(A,I0,A,I0)') 'rows: ', num_points, ', Gauss points per interval: ', n_gauss
  write(*,'(A,ES24.16)') 'first-row Gamma:  ', adiabatic_index(x_start)
  write(*,'(A,5ES24.16)') 'first row e,p,h,n,cs2: ', table(1, :)
  write(*,'(A,5ES24.16)') 'last  row e,p,h,n,cs2: ', table(num_points, :)
  do i = 1, num_points
    if (table(i, 5) >= 1.d0) exit
  end do
  if (i > num_points) then
    write(*,'(A)') 'c_s^2 stays below 1 on the whole table'
  else if (i == 1) then
    write(*,'(A)') 'c_s^2 >= 1 on the first row'
  else
    t = (1.d0 - table(i-1, 5)) / (table(i, 5) - table(i-1, 5))
    write(*,'(A,ES16.8,A,ES16.8)') 'c_s^2 = 1 at e = ', table(i-1, 1) + t * (table(i, 1) - table(i-1, 1)), &
      ' g/cm^3, p = ', table(i-1, 2) + t * (table(i, 2) - table(i-1, 2))
  end if

  call build_table(2, x_start, table_half)
  write(*,'(A,2ES12.3)') 'step halving: max |ln e1/e2|, max |ln n1/n2| = ', &
    maxval(abs(log(table(:, 1) / table_half(:, 1)))), maxval(abs(log(table(:, 4) / table_half(:, 4))))

  call write_table(table, trim(filename))
  write(*,'(A)') 'Program completed successfully!'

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
        case default
          error stop 'spectral_eos: unknown argument key'
      end select
      if (ios /= 0) error stop 'spectral_eos: cannot read argument value'
    end do
  end subroutine read_arguments

  subroutine apply_overrides()
    if (has_gamma3) gamma_coeff(3) = override_gamma3
  end subroutine apply_overrides

end program spectral_eos
