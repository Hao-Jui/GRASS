# Writes a test-only copy of axisymmetric_neutral_mod that plants a non-finite value where no input of the public
# solve reaches, chosen by the test's last argument: baryon or delta_j (that row NaN at one node), refused (a NaN
# jet, so the fluid rows refuse the node), tangent (what a refused final tangent returns). The solve must refuse
# each. An anchor must occur once, so an edit of those lines fails here and not silently.
file(READ "${SOURCE}" text)
function(after anchor addition)
  string(FIND "${text}" "${anchor}" first)
  string(FIND "${text}" "${anchor}" last REVERSE)
  if(first EQUAL -1 OR NOT first EQUAL last)
    message(FATAL_ERROR "plant_neutral_nan: anchor not found once: ${anchor}")
  endif()
  string(REPLACE "${anchor}" "${anchor}\n${addition}" text "${text}")
  set(text "${text}" PARENT_SCOPE)
endfunction()

set(nan "ieee_value(1._wp, ieee_quiet_nan)")
after("              fluid, rows, row_status)"
  "            if (ii == 20 .and. jj == 1 .and. planted('baryon')) rows(3) = ${nan}
            if (ii == 20 .and. jj == 1 .and. planted('delta_j')) rows(4) = ${nan}")
after("            fluid(7,2:3) = maps%h*(fj(1,2:3,ii,jj)+fq*maps%ell)"
  "            if (ii == 20 .and. jj == 1 .and. planted('refused')) fluid(7,2) = ${nan}")
after("        call metric_operator(response(:,k), jv)"
  "        if (k == 1 .and. planted('tangent')) jv = ${nan}")
after("  end subroutine write_axisymmetric_mode"
  "
  logical function planted(site)
    character(len=*), intent(in) :: site
    character(len=16) :: requested
    call get_command_argument(command_argument_count(), requested)
    planted = requested == site
  end function planted")
file(WRITE "${OUTPUT}" "${text}")
