program sound_speed_repro
  use para_mod, only: SDIV, MDIV, sound_speed, initialize_theory, deallocate_fields
  implicit none

  SDIV = 5
  MDIV = 3
  call initialize_theory()
  call deallocate_fields()
  call deallocate_fields()
  if (allocated(sound_speed)) then
    print *, 'SOUND_SPEED_CLEANUP=FAIL: array remains allocated after cleanup'
    stop 1
  end if
  print *, 'SOUND_SPEED_CLEANUP=PASS'
end program sound_speed_repro
