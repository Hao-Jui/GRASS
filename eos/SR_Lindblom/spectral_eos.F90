! ============================================================================
! Spectral Equation of State Generator (Lindblom 2010, arXiv:1009.0738) with the HP04 SLy crust
! usage: ./spectral_eos [name=SLy] [x_end=7.4] [out=../<name>_SR.dat]
! Rows: the HP04 SLy crust (eos/Potekhin/potekhin_fit.F90) from 1e5 g/cm^3, then the spectral core on a grid in
! x = ln(p/p0) graded from the crust step to uniform; ln Gamma blends from the crust's into the core's over
! p0 e^-0.5 < p < p0. The core keeps the published (p0, e0); the first law carried down from it gives the crust
! rows at the HP04 pressures, so they carry a density rescale, with n set so the Gamma_s = 1.58425 surface ends at
! h_s = 1. Written through write_eos_table.
! ============================================================================

program spectral_eos
  use physical_constants
  use spectral_parameters
  use spectral_table
  use potekhin_fit, only: fit_density, gamma_surface
  use eos_mod, only: write_eos_table
  implicit none

  real(8), parameter :: rho_crust_core = 1.285d14  ! SLy crust-core edge [g/cm^3] (Douchin & Haensel 2001)
  real(8), allocatable :: crust(:, :), table(:, :), table_half(:, :), full(:, :), window(:)
  real(8) :: x_start
  character(len=256) :: filename
  logical :: success
  integer :: k, status

  call read_arguments(filename)
  call setup_spectral_eos(eos_name, success)
  if (.not. success) then
    write(*,'(A,A)') 'ERROR: Unknown EOS name: ', trim(eos_name)
    error stop 'spectral_eos: unknown EOS name'
  end if
  if (len_trim(filename) == 0) filename = '../' // trim(adjustl(eos_name)) // '_SR.dat'

  call attach_crust(crust, x_start)
  k = size(crust, 1)
  allocate(table(num_points, 5), table_half(num_points, 5), full(k + num_points - 1, 5))
  call build_table(1, x_start, table)
  call build_table(2, x_start, table_half)
  write(*,'(A,2ES12.3)') 'step halving: max |ln e1/e2|, max |ln n1/n2| = ', &
    maxval(abs(log(table(:, 1) / table_half(:, 1)))), maxval(abs(log(table(:, 4) / table_half(:, 4))))
  if (10.d0**fit_density(log10(p0) - crust_window / log(10.d0)) < rho_crust_core) &
    write(*,'(A)') 'WARNING: the crust window reaches below the HP04 crust-core edge, 1.285e14 g/cm^3'
  window = pack(table(:, 5), abs(log(table(:, 2) / p0) + 0.5d0 * crust_window) <= 0.5d0 * crust_window)
  if (any(window(2:) > window(:size(window)-1)) .and. any(window(2:) < window(:size(window)-1))) &
    write(*,'(A)') 'WARNING: c_s^2 is not monotone inside the crust window'
  full(:k, :) = crust
  full(k:, :) = table
  call carry_crust_down(full, k, x_start)
  write(*,'(A,I0,A,2ES12.4)') 'crust rows: ', k, ', against SLy_HP at equal p: e at the junction, n (rescale) - 1: ', &
    table(1, 1) / crust(k, 1) - 1.d0, full(1, 4) / crust(1, 4) - 1.d0
  call write_eos_table(full, trim(filename), status, gamma_surface)
  if (status /= 0) error stop 'spectral_eos: table refused by write_eos_table'

contains

  subroutine read_arguments(out_name)
    character(len=*), intent(out) :: out_name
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
        case ('name');  eos_name = trim(val)
        case ('out');   out_name = trim(val)
        case ('x_end'); read(val, *, iostat=ios) x_end
        case default
          error stop 'spectral_eos: unknown argument key'
      end select
      if (ios /= 0) error stop 'spectral_eos: cannot read argument value'
    end do
  end subroutine read_arguments

end program spectral_eos
