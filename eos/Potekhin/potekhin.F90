! ============================================================================
! Builder of <name>_HP.dat from the Haensel & Potekhin 2004 fit (potekhin_fit.F90): rows uniform in
! xi = log10 rho from 1e5 to 1e16 g/cm^3, the Gamma_s = 1.58425 surface polytrope below row 1.
! ============================================================================

program potekhin
  use precision_mod, only: wp
  use eos_mod, only: write_eos_table
  use potekhin_fit
  implicit none

  integer, parameter :: num_points = nint((xi_max - xi_min)*rows_per_decade) + 1
  real(wp) :: rows(num_points, 5)
  character(len=256) :: arg
  integer :: k, eq, status
  logical :: success

  ! Command line: name=<EOS>
  do k = 1, command_argument_count()
    call get_command_argument(k, arg)
    eq = index(arg, '=')
    if (eq < 2) error stop 'potekhin: arguments are key=value'
    select case (arg(1:eq-1))
      case ('name'); eos_name = arg(eq+1:)
      case default; error stop 'potekhin: unknown argument key'
    end select
  end do
  call setup_fit(eos_name, success)
  if (.not. success) then
    write(*,'(A,A)') 'ERROR: Unknown EOS name: ', trim(eos_name)
    error stop
  end if

  call fit_rows(rows)
  call write_eos_table(rows, '../' // trim(adjustl(eos_name)) // '_HP.dat', status, gamma_surface)
  if (status /= 0) error stop 'potekhin: table refused by write_eos_table'
end program potekhin
