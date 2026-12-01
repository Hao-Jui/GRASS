! Writes a GRASS EOS table through the table constructor (write_eos_table) from a table that has no builder: imported
! tables, the qtail awk output and the crust splice. Tables with a builder come from it (eos/PWP_Read, eos/PWP_Boyle,
! eos/Polytrope, eos/SR_Lindblom). Command line: source=<table> target=<new table> [gamma_surface=<Gamma>].
program convert_eos_table
  use precision_mod, only: wp
  use eos_mod, only: read_eos_rows, write_eos_table
  implicit none
  character(len=1024) :: arg, source = '', target = ''
  real(wp), allocatable :: rows(:,:)
  real(wp) :: gamma_surface
  logical :: given = .false.
  integer :: k, eq, unit, ios, n, status

  do k = 1, command_argument_count()
    call get_command_argument(k, arg)
    eq = index(arg, '=')
    if (eq < 2) error stop 'convert_eos_table: arguments are key=value'
    select case (arg(1:eq-1))
      case ('source'); source = arg(eq+1:)
      case ('target'); target = arg(eq+1:)
      case ('gamma_surface')
        read(arg(eq+1:), *, iostat=ios) gamma_surface
        if (ios /= 0) error stop 'convert_eos_table: gamma_surface is not a number'
        given = .true.
      case default; error stop 'convert_eos_table: unknown argument key'
    end select
  end do
  if (len_trim(source) == 0 .or. len_trim(target) == 0) error stop 'convert_eos_table: source= and target= required'

  open(newunit=unit, file=trim(source), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'convert_eos_table: cannot open source'
  read(unit, *, iostat=ios) n
  if (ios /= 0) error stop 'convert_eos_table: cannot read the row count'
  call read_eos_rows(unit, n, rows, ios)
  close(unit)
  if (ios /= 0) error stop 'convert_eos_table: malformed source row'
  if (given) then
    call write_eos_table(rows, trim(target), status, gamma_surface)
  else
    call write_eos_table(rows, trim(target), status)
  end if
  if (status /= 0) error stop 'convert_eos_table: table refused, nothing written'
end program convert_eos_table
