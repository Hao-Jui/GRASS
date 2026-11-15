module sphere_mod
  use precision_mod, only: wp
contains

real(wp) function k2_from_surface_y(cc, yy)
  real(wp), intent(in) :: cc, yy
  real(wp) :: dom
  ! Closed form loses digits as eps/cc**4 below cc ~ 1e-3.
  dom = 2.0_wp * cc * (6.0_wp - 3.0_wp * yy + 3.0_wp * cc * (5.0_wp * yy - 8.0_wp)) &
      + 4.0_wp * cc**3 * (13.0_wp - 11.0_wp * yy + cc * (3.0_wp * yy - 2.0_wp) + 2.0_wp * cc**2 * (1.0_wp + yy)) &
      + 3.0_wp * (1.0_wp - 2.0_wp * cc)**2 * (2.0_wp * cc * (yy - 1.0_wp) - yy + 2.0_wp) * log(1.0_wp - 2.0_wp * cc)
  k2_from_surface_y = 8.0_wp / 5.0_wp * cc**5 * (1.0_wp - 2.0_wp * cc)**2 * (2.0_wp * cc * (yy - 1.0_wp) - yy + 2.0_wp) &
        / dom
end function k2_from_surface_y

! ********************************************* !
!
!         solving the stellar structure         !
!
! ********************************************* !
subroutine sphere(k2_surface, y_surface)
  use eos_mod, only: p_at_h, e_at_h
  use toolkit_mod, only: interp
  use para_mod, only: wp, SDIV, RDIV, MDIV, KAPPA, C, G, MSUN, KSCALE, &
                      s_gp, s_pwr, s_e, r_e, mphi_r, &
                      sphi, rho, gama, alpha, energy, pressure, ww, omg, &
                      enthalpy, enthalpy_min, mu, velocity_sq, disk_present
    implicit none
    interface
      subroutine set_disk(r_eq)
        import :: wp
        implicit none
        real(wp), intent(in) :: r_eq
      end subroutine set_disk
    end interface
    integer :: s, m, unit
    real(wp), intent(out), optional :: k2_surface, y_surface
    real(wp) r_is_s, r_is_final, r_final, m_final, &
          lambda_s, nu_s, e_s, gama_eq, rho_eq, k2, y_tov
    real(wp), dimension(SDIV) :: gama_mu_0, rho_mu_0
    real(wp), dimension(RDIV) :: r_is_gp, lambda_gp, nu_gp, e_d_gp

    write(*,*) " "
    write(*,*) "Configurating spherical guess ..."
    write(*,"(5A15)") "|      runs","r_is (km)","r (km)","m (M_o)","k2"

    do s = 1, 3
      call TOV(s, r_is_gp, lambda_gp, nu_gp, e_d_gp, r_is_final, r_final, m_final, k2, y_tov)
      write(*,"(A5,i10,4f15.5)") "|", &
          s, r_is_final*sqrt(KAPPA)/1.e5_wp, r_final*sqrt(KAPPA)/1.e5_wp, &
          m_final*sqrt(KAPPA)*C*C/G/MSUN, k2
    enddo
    if (present(k2_surface)) k2_surface = k2
    if (present(y_surface)) y_surface = y_tov

  ! map the static NS to 2D data
  do s = 1, SDIV
      r_is_s = r_is_final * ( s_gp(s) / (1._wp-s_gp(s)) )**s_pwr
      if (r_is_s <= r_is_final) then
          call interp(r_is_gp, lambda_gp, RDIV, r_is_s, lambda_s)
          call interp(r_is_gp,     nu_gp, RDIV, r_is_s,     nu_s)
          call interp(r_is_gp,    e_d_gp, RDIV, r_is_s,      e_s)
      else
          e_s      = 1.e-3_wp*(C*C*KSCALE)
          lambda_s = 2._wp * log( 1._wp + m_final / (2._wp*r_is_s) )
          nu_s     = log( (1._wp - m_final / (2._wp*r_is_s)) / (1._wp + m_final / (2._wp * r_is_s) ) )
      endif
      sphi (s,:) = ( 1._wp - exp(nu_s) ) /1.e2_wp * exp(-sqrt(mphi_r)*r_is_s)
      rho  (s,:) = nu_s-lambda_s
      gama (s,:) = lambda_s+nu_s
      alpha(s,:) = (lambda_s-nu_s) / 2._wp
      energy(s,:)= e_s
      rho_mu_0 (s) = nu_s-lambda_s
      gama_mu_0(s) = lambda_s+nu_s
  enddo

  ww(:,:) = 0._wp
  omg(:,:)= 0._wp

  call interp(s_gp, gama_mu_0, SDIV, s_e, gama_eq)
  call interp(s_gp,  rho_mu_0, SDIV, s_e,  rho_eq)

  ! r_e is roughly r_is_final
  r_e = r_final * exp( (rho_eq-gama_eq) / 2._wp )

    if ( disk_present ) then
    call set_disk(r_e)

    open(newunit=unit,file="./Res/disk.dat")
    write(unit,*) "test"
    do s = 1, SDIV
        do m = 1, MDIV
          if ( enthalpy(s,m) <= enthalpy_min ) then
            pressure(s,m) = 0._wp
            energy(s,m) = 0._wp
          else
            pressure(s,m) = p_at_h(enthalpy(s,m))
            energy  (s,m) = e_at_h(enthalpy(s,m))
          endif
          ! no info on pressure, enthalpy, and rho_0 yet; only to check energy
          write(unit,"(99es27.17)") s_gp(s), mu(m), alpha(s,m), gama(s,m), rho(s,m), ww(s,m) * (C/sqrt(kappa)), & ! 1-6
            pressure(s,m)/KSCALE, energy(s,m)/(C*C*KSCALE), enthalpy(s,m), 0._wp, & ! 7-10
            velocity_sq(s,m), omg(s,m) * (C/sqrt(kappa)) ! 11-12
        enddo
      enddo
    close(unit)
    write(*,*) "Disk bestowed!"
  endif

end subroutine sphere

! *****************************
!              TOV
! *****************************
subroutine TOV(i_check, r_is_gp, lambda_gp, nu_gp, e_d_gp, &
    r_is_final, r_final, m_final, k2, y_surface)

    use eos_mod, only: h_at_p, p_at_e, e_at_p, n0_at_e
    use para_mod, only: wp, RDIV, KAPPA, C, KSCALE, MB, &
                        e_surface, p_surface, p_center, e_center, pi
    integer, intent(in) :: i_check
    integer :: i
    real(wp), intent(inout) :: r_is_final
    real(wp), intent(out) :: r_final, m_final, k2
    real(wp), intent(out), optional :: y_surface
    real(wp), intent(out), dimension(RDIV) :: r_is_gp, lambda_gp, e_d_gp
    real(wp), intent(out), dimension(RDIV) :: nu_gp
    real(wp), dimension(RDIV) :: r_gp, m_gp
    real(wp) r, r_is, r_is_est, r_is_check, dr_is_save, &
            e_d, p, h, m, nu_s, hh, rho_0, &
            a1,a2,a3,a4,b1,b2,b3,b4,c1,c2,c3,c4, &
            d1,d2,d3,d4, y, y_final, cc, &
            k_rescale
    ! use estimate of r to set the step size h
    if (i_check == 1) then
      r_is_est = 1.5d6/sqrt(kappa) ! 15 km
      h = r_is_est/100
    else
      r_is_est= r_is_final
      h = r_is_est/10000
      dr_is_save = r_is_final/rdiv
      r_is_check = dr_is_save
    endif

    r_is = 0.0                            ! initial isotropic radius
    r = 0.0                               ! initial radius
    m = 0.0                               ! initial mass
    p = p_center                          ! initial pressure (code unit)
    y = 2._wp                             ! r H'/H of the static l=2 tide (Hinderer 2008)

    r_is_gp(1)   = 0.0
    r_gp(1)      = 0.0
    m_gp(1)      = 0.0
    lambda_gp(1) = 0.0
    e_d_gp(1)    = e_center

    i = 2
    !write(*,"(4es15.6)") r, m, p, h, p_surface; stop
    do while(p >= p_surface)
      e_d = e_at_p(p)

      if (i_check == 3 .and. r_is > r_is_check .and. i < rdiv) then
        r_is_gp(i) = r_is
        r_gp(i) = r
        m_gp(i) = m
        e_d_gp(i) = e_d
        i = i+1
        r_is_check = r_is_check + dr_is_save
      endif
      r_is_final = r_is
      r_final = r
      m_final = m
      ! a finite surface density shifts y by -4 pi R^3 e/M
      y_final = y
      if (m > 0._wp) y_final = y - 4*pi*r**3*e_d/m

      a1 = dr_dr_is(r_is, r, m)
      b1 = dm_dr_is(r_is, r, m, p)
      c1 = dp_dr_is(r_is, r, m, p)
      d1 = dy_dr_is(r_is, r, m, p, y)

      a2 = dr_dr_is(r_is+h/2.0, r+h*a1/2.0, m+h*b1/2.0)
      b2 = dm_dr_is(r_is+h/2.0, r+h*a1/2.0, m+h*b1/2.0, p+h*c1/2.0)
      c2 = dp_dr_is(r_is+h/2.0, r+h*a1/2.0, m+h*b1/2.0, p+h*c1/2.0)
      d2 = dy_dr_is(r_is+h/2.0, r+h*a1/2.0, m+h*b1/2.0, p+h*c1/2.0, y+h*d1/2.0)

      a3 = dr_dr_is(r_is+h/2.0, r+h*a2/2.0, m+h*b2/2.0)
      b3 = dm_dr_is(r_is+h/2.0, r+h*a2/2.0, m+h*b2/2.0, p+h*c2/2.0)
      c3 = dp_dr_is(r_is+h/2.0, r+h*a2/2.0, m+h*b2/2.0, p+h*c2/2.0)
      d3 = dy_dr_is(r_is+h/2.0, r+h*a2/2.0, m+h*b2/2.0, p+h*c2/2.0, y+h*d2/2.0)

      a4 = dr_dr_is(r_is+h, r+h*a3, m+h*b3)
      b4 = dm_dr_is(r_is+h, r+h*a3, m+h*b3, p+h*c3)
      c4 = dp_dr_is(r_is+h, r+h*a3, m+h*b3, p+h*c3)
      d4 = dy_dr_is(r_is+h, r+h*a3, m+h*b3, p+h*c3, y+h*d3)

      r = r + (h/6.0)*(a1+2*a2+2*a3+a4)
      m = m + (h/6.0)*(b1+2*b2+2*b3+b4)
      p = p + (h/6.0)*(c1+2*c2+2*c3+c4)
      y = y + (h/6.0)*(d1+2*d2+2*d3+d4)

      r_is = r_is+h
      !write(*,"(3es15.6)") r_is, m, p
    enddo
    e_d_gp (rdiv) = 0._wp
    r_is_gp(rdiv) = r_is_final
    r_gp   (rdiv) = r_final
    m_gp   (rdiv) = m_final

    cc = m_final/r_final
    k2 = k2_from_surface_y(cc, y_final)
    if (present(y_surface)) y_surface = y_final


    ! Rescale r_is and compute lambda, nu
    if (i_check == 3) then
      k_rescale = 0.5*(r_final/r_is_final)* &
          (1.0-m_final/r_final + sqrt(1.0-2.0*m_final/r_final) )

      r_is_final = r_is_final * k_rescale
      nu_s = log( (1._wp-m_final/(2._wp*r_is_final))/ &
          (1.0+m_final/(2.0*r_is_final)) )

      open(988,file="./Cont/checkTOV.dat")
      do i = 1, rdiv
        r_is_gp(i) = r_is_gp(i)*k_rescale
        ! psi^4 = e^{2 lambda_gp}
        if (i == 1) then
          lambda_gp(1) = log(1.0/k_rescale)
        else
          lambda_gp(i) = log(r_gp(i)/r_is_gp(i))
        endif

        if(e_d_gp(i) < e_surface) then
          hh = 0._wp
        else
          p = p_at_e(e_d_gp(i))
          hh = h_at_p(p)
          rho_0 = n0_at_e(e_d_gp(i))
        endif
        nu_gp(i) = nu_s - hh
        if ( e_d_gp(i)/(C*C*KSCALE) > 1.e16_wp ) stop " bug, L177 Sphere"
          write(988,"(99es18.9)") r_is_gp(i)*sqrt(KAPPA)/1.e5_wp, &
                      r_gp(i)*sqrt(KAPPA)/1.e5_wp, &
                      m_gp(i)*sqrt(KAPPA)/1.e5_wp, &
                      e_d_gp(i)/(C*C*KSCALE), &
                      p/KSCALE, &
                      rho_0*MB,  &
                      nu_gp(i), &
                      lambda_gp(i)
      enddo
      close(988)
      nu_gp(rdiv)=nu_s
    endif

end subroutine TOV

real(wp) function dm_dr_is(r_is,r,m,p)

  use eos_mod, only: e_at_p
  use para_mod, only : p_surface,tov_rmin,e_center,pi
  implicit none
  real(wp), intent(in) :: r_is, r, m, p
  real(wp) :: e_d

  if(p < p_surface) then
      e_d = 0._wp
  else
      e_d = e_at_p(p)
  endif
  if(r_is < tov_rmin) then
      dm_dr_is=4*pi * e_center * r**2 * (1+4*pi*e_center*r**2/3)
  else
      dm_dr_is=4*pi * e_d * r**3 * sqrt(1-2*m/r) / r_is
  endif

end function dm_dr_is

real(wp) function dp_dr_is(r_is,r,m,p)

  use eos_mod, only: e_at_p
  use para_mod, only : p_surface,tov_rmin,e_center,pi
  implicit none
  real(wp), intent(in) :: r_is, r, m, p
  real(wp) :: e_d

  if(p<p_surface) then
    e_d = 0._wp
  else
    e_d = e_at_p(p)
  endif
  if(r_is < tov_rmin) then
    dp_dr_is=-4*pi*(e_center+p)*(e_center+3*p)*r*(1+4*e_center*r**2/3)/3
  else
    dp_dr_is=-(e_d+p)*(m+4*pi*r**3*p)/(r*r_is*sqrt(1.0-2.0*m/r))
  endif

end function dp_dr_is

real(wp) function dr_dr_is(r_is,r,m)

  use para_mod, only : tov_rmin
  implicit none
  real(wp), intent(in) :: r_is, r, m

  if(r_is < tov_rmin) then
    dr_dr_is = 1._wp
  else
    dr_dr_is=( r / r_is ) * sqrt( 1._wp - 2._wp * m / r )
  endif

end function dr_dr_is

! d(r H'/H)/dr_is of the static l=2 even-parity perturbation (Hinderer 2008)
real(wp) function dy_dr_is(r_is,r,m,p,y)

  use ad_mod, only: dual, dual_var
  use eos_mod, only: e_at_p, p_at_e_dual
  use para_mod, only : p_surface,tov_rmin,pi
  implicit none
  real(wp), intent(in) :: r_is, r, m, p, y
  real(wp) :: e_d, matter, grr
  type(dual) :: p_dual

  if(r_is < tov_rmin) then
    dy_dr_is = 0._wp
    return
  endif
  if(p < p_surface) then
    e_d = 0._wp
    matter = 9*p
  else
    e_d = e_at_p(p)
    p_dual = p_at_e_dual(dual_var(e_d))
    matter = 5*e_d + 9*p + (e_d+p)/p_dual%der
  endif
  grr = 1._wp/(1._wp-2._wp*m/r)
  dy_dr_is = -( y*y + y*grr*(1+4*pi*r*r*(p-e_d)) + grr*(4*pi*r*r*matter-6) &
      - 4*(grr*(m+4*pi*r**3*p)/r)**2 ) / r * dr_dr_is(r_is,r,m)

end function dy_dr_is

end module sphere_mod
