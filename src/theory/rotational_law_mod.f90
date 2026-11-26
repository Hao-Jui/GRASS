module rotation_law_mod
  use precision_mod, only: wp
  implicit none
  public
  real(wp), save :: ctx_rho_equator_h, ctx_gama_equator_h, ctx_ww_equator_h
  real(wp), save :: ctx_rho_pole_h, ctx_gama_pole_h
  real(wp), save :: cached_aa = 0._wp, cached_bb = 0._wp
  real(wp), save :: ctx_exp2re2rho = 1._wp
  ! Omega_c in the units of the law (times r_e during the iteration), set by the caller like ctx_exp2re2rho.
  real(wp), save :: law_omega_c = 0._wp
  private :: AA_h, BB_h
contains

  subroutine cache_uryu_ab()
    use para_mod, only: wp, F_equator_h, Fmax_h
    cached_aa = AA_h(F_equator_h, Fmax_h)
    cached_bb = BB_h(F_equator_h, Fmax_h)
  end subroutine cache_uryu_ab

  subroutine diff_rotation_const_j(x, fx, re, rho_h, g_h, w_h, rho_p, g_p)
    use para_mod, only: wp, A_diff
    real(wp), intent(in) :: x, re, rho_h, g_h, w_h, rho_p, g_p
    real(wp), intent(out):: fx
    real(wp) :: LHS
    LHS =  re**2 * (g_h + rho_h - g_p - rho_p) + log(1._wp - ((x-w_h)*exp(-re**2*rho_h))**2 )
    fx = LHS * (1._wp - ((x-w_h)*exp(-re**2*rho_h))**2 )**2 &
        - ( (x-w_h) * exp(-2._wp*re**2*rho_h) / A_diff )**2
  end subroutine diff_rotation_const_j

  subroutine rotation_law_const_j(x, fx, re, rho_p, ww_p, sgp, mugp)
    use para_mod, only: wp, A_diff
    real(wp), intent(in) :: x, re, rho_p, ww_p, sgp, mugp
    real(wp), intent(out):: fx
    real(wp) :: sin2m, inv_e2
    sin2m = 1._wp - mugp * mugp
    inv_e2 = 1._wp / ctx_exp2re2rho
    fx = (law_omega_c - x) * ( (1._wp-sgp)**2 - ( sgp*(x-ww_p) )**2 * inv_e2 * sin2m ) &
        - ( (x-ww_p) * sgp * sgp * sin2m * inv_e2 ) / A_diff**2
  end subroutine rotation_law_const_j

  subroutine diff_rotation_uryu(x, fx, re, rho_h, g_h, w_h, rho_p, g_p)
    use para_mod, only: wp, lambda2, Fmax_h
    implicit none
    real(wp), intent(in) :: x, re, rho_h, g_h, w_h, rho_p, g_p
    real(wp), intent(out):: fx
    real(wp) :: F_e, ocre, RHS, aa, bb

    ocre = x / lambda2
    F_e  = (x - w_h) / ( exp(2._wp*re**2*rho_h) - (x-w_h)**2 )

    aa = AA_h(F_e, Fmax_h)
    bb = BB_h(F_e, Fmax_h)

    RHS = F_e * x - aa * ocre / 4._wp * &
          (2._wp * aa / bb * atan(F_e**2/aa**2) &
          - sqrt(2._wp) * ( atan(1._wp - F_e*sqrt(2._wp)/aa) - atan(1._wp + F_e*sqrt(2._wp)/aa) ) &
          + sqrt(2._wp) * ATANH( aa * F_e * sqrt(2._wp) / (F_e**2 + aa**2) ) )

    fx = re**2 * (g_h + rho_h - g_p - rho_p) + log( 1._wp - ((x-w_h)*exp(-re**2*rho_h))**2 ) &
        + 2._wp * RHS
  end subroutine diff_rotation_uryu

  subroutine rotation_law_uryu(x, fx, re, rho_p, ww_p, sgp, mugp)
    use para_mod, only: wp, uryu_p, uryu_q
    implicit none
    real(wp), intent(in) :: x, re, rho_p, ww_p, sgp, mugp
    real(wp), intent(out):: fx
    real(wp) :: Fj

    Fj = law_specific_momentum(x, ww_p, ctx_exp2re2rho, sgp, mugp)
    fx = x / law_omega_c * ( 1._wp + (Fj / cached_aa)**(uryu_p+uryu_q) ) - ( 1._wp + (Fj / cached_bb)**uryu_p )
  end subroutine rotation_law_uryu

  elemental real(wp) function intF(x, F_at_x)
    use para_mod, only: wp
    implicit none
    real(wp), intent(in) :: x, F_at_x

    if ( abs(x) < epsilon(x) .and. abs(F_at_x) < epsilon(F_at_x) ) then
      intF = 0._wp
    else
      intF = F_at_x * x - cached_aa * law_omega_c / 4._wp * &
          (2._wp * cached_aa / cached_bb * atan(F_at_x**2/cached_aa**2) &
          - sqrt(2._wp) * ( atan(1._wp-F_at_x*sqrt(2._wp)/cached_aa) - atan(1._wp+F_at_x*sqrt(2._wp)/cached_aa) ) &
          + sqrt(2._wp) * ATANH(cached_aa*F_at_x*sqrt(2._wp)/(F_at_x**2 + cached_aa**2)) )
    endif
  end function intF

  ! The law's F = u^t u_phi of angular velocity omega at (s, mu), with e2rho = exp(2 rho) and the frame drag ww (law
  ! units).
  elemental real(wp) function law_specific_momentum(omega, ww, e2rho, s, mu) result(F)
    real(wp), intent(in) :: omega, ww, e2rho, s, mu
    F = (omega - ww) * s**2 * (1.0_wp - mu**2) / (e2rho * (1.0_wp - s)**2 - (omega - ww)**2 * s**2 * (1.0_wp - mu**2))
  end function law_specific_momentum

  ! h plus the first-integral term of the rotation law at angular velocity omega and F: -intF for uryu, A_diff**2
  ! (omega - Omega_c)**2 / 2 otherwise (zero under uniform rotation, where omega = Omega_c).
  elemental real(wp) function rotation_law_enthalpy(h, omega, F) result(h_law)
    use para_mod, only: A_diff, solver_type
    real(wp), intent(in) :: h, omega, F
    if (trim(solver_type) == "uryu") then
      h_law = h - intF(omega, F)
    else
      h_law = h + 0.5_wp * A_diff**2 * (omega - law_omega_c)**2
    end if
  end function rotation_law_enthalpy

  pure elemental real(wp) function AA_h(F_e, F_m)
    use para_mod, only: wp, lambda1, lambda2, uryu_p, uryu_q
    implicit none
    real(wp), intent(in) :: F_e, F_m
    real(wp) :: tmp1, tmp2

    tmp1 = lambda2 * F_e**uryu_q &
        - lambda1 * F_m**uryu_q
    tmp2 = (lambda1-1._wp) * F_e**uryu_p &
        - (lambda2-1._wp) * F_m**uryu_p
    AA_h = ( (F_e*F_m)**uryu_p * tmp1 / tmp2 )**(1._wp/real(uryu_p+uryu_q, wp))
  end function

  pure elemental real(wp) function BB_h(F_e, F_m)
    use para_mod, only: wp, lambda1, lambda2, uryu_p, uryu_q
    implicit none
    real(wp), intent(in) :: F_e, F_m
    real(wp) :: tmp1, tmp2

    tmp1 = lambda2 * F_e**uryu_q &
        - lambda1 * F_m**uryu_q
    tmp2 = lambda2 * (lambda1-1._wp) * F_e**(uryu_p+uryu_q) &
        - lambda1 * (lambda2-1._wp) * F_m**(uryu_p+uryu_q)
    BB_h = F_e * F_m * ( tmp1 / tmp2 )**(1._wp/real(uryu_p, wp))
  end function

  subroutine set_shoot_context(rho_equator_h, gama_equator_h, ww_equator_h, rho_pole_h, gama_pole_h)
    real(wp), intent(in) :: rho_equator_h, gama_equator_h, ww_equator_h, rho_pole_h, gama_pole_h
    ctx_rho_equator_h  = rho_equator_h
    ctx_gama_equator_h = gama_equator_h
    ctx_ww_equator_h   = ww_equator_h
    ctx_rho_pole_h     = rho_pole_h
    ctx_gama_pole_h    = gama_pole_h
  end subroutine set_shoot_context

  subroutine shoot_Fmax(current_Fmax_h, diff_sq)
    use para_mod, only: wp, Fmax_h, Omega_e, Omega_c, r_e, rho, ww, F_equator_h, &
                        SDIV, s_gp, lambda1, lambda2
    use brent_mod, only: find_omega_e, zbrent_rot
    use toolkit_mod, only: cell_cubic_maximum
    real(wp), intent(in)  :: current_Fmax_h
    real(wp), intent(out) :: diff_sq
    real(wp) :: guess, Fa, rsm, wwsm, sgp, mum, omg_max_h, diff_Fmax
    real(wp), dimension(SDIV) :: omg_mu_0
    integer :: imax, s
    real(wp), parameter :: TOLERANCE = 1.e-5

    Fmax_h = current_Fmax_h

    guess = Omega_e
    call find_omega_e(guess, r_e, ctx_rho_equator_h, ctx_gama_equator_h, ctx_ww_equator_h, &
                    ctx_rho_pole_h, ctx_gama_pole_h, tolerance, Fa, diff_rotation_uryu)
    Omega_e = Fa
    F_equator_h = (Omega_e - ww(1,1)) / (exp(2._wp*r_e**2*rho(1,1)) - (Omega_e-ww(1,1))**2)
    if (F_equator_h < 0._wp) then
      diff_sq = 1.e3_wp
      return
    endif

    Omega_c = Omega_e / lambda2
    law_omega_c = Omega_c
    call cache_uryu_ab()
    omg_mu_0(1) = Omega_c
    mum = 0._wp
    do s = 2, SDIV*2/3
      rsm = rho(s,1)
      wwsm= ww (s,1)
      sgp = s_gp(s)
      guess  = omg_mu_0(s-1)
      ctx_exp2re2rho = exp(2._wp * r_e**2 * rsm)
      call zbrent_rot( guess, r_e, rsm, wwsm, sgp, mum, 1.e-5_wp, omg_mu_0(s), rotation_law_uryu)
    enddo
    imax = maxloc(omg_mu_0(1:SDIV*2/3), 1)
    omg_max_h = cell_cubic_maximum(s_gp(1:SDIV*2/3), omg_mu_0(1:SDIV*2/3), imax)
    diff_Fmax = (lambda1 - omg_max_h / Omega_c)
    diff_sq = diff_Fmax**2
  end subroutine shoot_Fmax
end module rotation_law_mod
