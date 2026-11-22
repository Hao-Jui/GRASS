! disposable: stands in for the prototype-only symbols of the benchmark driver
module bench_shim_mod
  use precision_mod, only: wp
  implicit none
  integer :: alpha_mode = 0, L_zeta = 10
  logical :: bench_no_sphere_shortcut = .false.
  real(wp) :: prof_t_precompute = 0, prof_t_source = 0, prof_t_proj_int = 0, prof_t_recon = 0, prof_t_alpha = 0, prof_t_alloc = 0
contains
  subroutine reset_prof_timers()
  end subroutine
  real(wp) function wall_now() result(t)
    integer(8) :: c, r
    call system_clock(c, r)
    t = real(c, wp)/real(r, wp)
  end function
end module
