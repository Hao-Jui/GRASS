module exporter_mod
  use precision_mod, only: wp
  implicit none
  private

  public :: initial_data_for_spec, initial_data_for_sacra_aei

contains

  subroutine initial_data_for_spec(file_name, var1, var2, var3, var4, var5, var6)
    use para_mod, only: s_gp, mu, SDIV, MDIV
    use para_mod, only: KAPPA, MSUN, L_UNI
    use para_mod, only: ang_mom, mass_0, mass, r_e, Omega_c
    implicit none
    character(*), intent(in) :: file_name
    real(wp), intent(in) :: var1(:,:), var2(:,:), var3(:,:), var4(:,:), var5(:,:), var6(:,:)
    integer :: s, m, unit, ios
    real(wp), parameter :: K_KM = 218.04217865726338_wp
    real(wp) :: r_s

    open(newunit=unit, file=file_name, status="replace", action="write", iostat=ios)
    if (ios /= 0) then
      write(*,*) "initial_data_for_spec: failed to open file ", trim(file_name)
      return
    end if

    write(unit,"(3(A,e10.4))") "BaryM = ", mass_0 / MSUN * l_uni / sqrt(K_km), &
                            "  AngM = ", ang_mom * l_uni**2 / K_km,         &
                            "   E = ", mass / MSUN * l_uni / sqrt(K_km)
    write(unit,"(2i12)") SDIV, MDIV
    write(unit,"(2es21.12)") r_e * sqrt(KAPPA) / 1.e5_wp / sqrt(K_km), 1.0_wp, &
                            Omega_c * ( sqrt(K_km) / sqrt(KAPPA) ), 0.0_wp
    do s = 1, SDIV
      r_s = r_e * sqrt(KAPPA) / 1.e5_wp / sqrt(K_km) * s_gp(s) / (1._wp - s_gp(s))
      do m = 1, MDIV
        write(unit,"(4es22.12)") r_s, mu(m), var1(s,m), var2(s,m), &
                                var3(s,m), var4(s,m), var5(s,m), var6(s,m)
      end do
    end do
    close(unit)
  end subroutine initial_data_for_spec

  ! The SACRA table: header (SDIV, MDIV, s_pwr of the table, r_e, e_c, r_ratio, Omega_e, Omega_c) and one row per
  ! node, s outer. With green_rule = GREEN_CELL the table lies on the solver grid laws at sacra_sdiv x sacra_mdiv
  ! (0: the solver's) and every column comes from green_evaluate_matter; otherwise the solver nodes are written.
  subroutine initial_data_for_sacra_aei(filename)
    use para_mod, only: SDIV, MDIV, s_pwr, s_gp, mu, green_rule, GREEN_CELL, sacra_sdiv, sacra_mdiv
    use grid_mod, only: grid_nodes
    use green_matter_mod, only: green_evaluate_matter
    use para_mod, only: KAPPA, C, KSCALE, MB
    use para_mod, only: r_e, energy, r_ratio, Omega_e, Omega_c, &
                          alpha, gama, rho, ww, pressure, enthalpy, &
                          enthalpy_min, velocity_sq, omg, sphi, B_coup
    use eos_mod, only: n0_at_e
    implicit none
    character(len=*), intent(in) :: filename
    integer :: unit, ios, s, m, n_s, n_mu, k, status
    integer :: sig_digits, exp_digits, field_width
    real(wp) :: rho_0_val
    real(wp), allocatable :: s_x(:), mu_x(:), w_x(:), s_point(:), mu_point(:), fields(:,:), matter(:,:), scalar(:,:)
    character(len=256) :: header_fmt, data_fmt

    n_s = SDIV; n_mu = MDIV
    if (sacra_sdiv > 0) n_s = sacra_sdiv
    if (sacra_mdiv > 0) n_mu = sacra_mdiv
    if (green_rule /= GREEN_CELL .and. (n_s /= SDIV .or. n_mu /= MDIV)) &
      error stop 'initial_data_for_sacra_aei: an export grid other than the solver grid needs green_rule = GREEN_CELL'
    write(*,'(a,i0,a,i0,a,l1)') ' SACRA export grid ', n_s, ' x ', n_mu, ', Green representation ', &
      green_rule == GREEN_CELL

    sig_digits = precision(1.0_wp) - 1
    exp_digits = 3
    if (range(1.0_wp) > 999) exp_digits = 4
    field_width = sig_digits + exp_digits + 10
    write(header_fmt,'("(3(i0,3x), 5es",i0,".",i0,"e",i0,")")') field_width, sig_digits, exp_digits
    write(data_fmt,  '("(13es",i0,".",i0,"e",i0,")")') field_width, sig_digits, exp_digits

    open(newunit=unit, file=filename, status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      write(*,*) "initial_data_for_sacra_aei: failed to open file ", trim(filename)
      return
    end if

    write(unit, fmt=header_fmt) n_s, n_mu, s_pwr, r_e*sqrt(KAPPA)/1.e5_wp, &
            energy(1,1)/(C*C*KSCALE), r_ratio, Omega_e* (C/sqrt(KAPPA)), Omega_c* (C/sqrt(KAPPA))

    if (green_rule == GREEN_CELL) then
      ! The table's last node is SMAX up to rounding; it is evaluated at the solver's. omg: the law's angular velocity
      ! at the point (Omega_e under uniform rotation, as the nodes hold); sphi: the scalar's Green representation.
      allocate(s_x(n_s), mu_x(n_mu), w_x(n_mu), s_point(n_s*n_mu), mu_point(n_s*n_mu), fields(n_s*n_mu,4), &
        matter(n_s*n_mu,6), scalar(n_s*n_mu,2))
      call grid_nodes(n_s, n_mu, s_x, mu_x, w_x)
      k = 0
      do s = 1, n_s
        do m = 1, n_mu
          k = k+1
          s_point(k) = min(s_x(s), s_gp(SDIV)); mu_point(k) = mu_x(m)
        end do
      end do
      call green_evaluate_matter(s_point, mu_point, fields, matter, status, scalar=scalar)
      if (status /= 0) error stop 'initial_data_for_sacra_aei: Green evaluation refused'
      k = 0
      do s = 1, n_s
        do m = 1, n_mu
          k = k+1
          write(unit, fmt=data_fmt) s_x(s), mu_x(m), fields(k,3), fields(k,2), fields(k,1), &
            fields(k,4) * (C/sqrt(KAPPA)), matter(k,2)/KSCALE, matter(k,3)/(C*C*KSCALE), &
            matter(k,1), matter(k,4), matter(k,5), matter(k,6) * (C/sqrt(KAPPA)), scalar(k,1) * sqrt(B_coup)
        end do
      end do
      close(unit)
      return
    end if

    do s = 1, SDIV
      do m = 1, MDIV
        if (enthalpy(s,m) > enthalpy_min) then
          rho_0_val = n0_at_e(energy(s,m)) * MB
        else
          rho_0_val = 0.0_wp
        end if

        write(unit, fmt=data_fmt) s_gp(s), mu(m), alpha(s,m), gama(s,m), rho(s,m), &
          ww(s,m) * (C/sqrt(KAPPA)), pressure(s,m)/KSCALE, energy(s,m)/(C*C*KSCALE), &
          enthalpy(s,m), rho_0_val, velocity_sq(s,m), omg(s,m) * (C/sqrt(KAPPA)), &
          sphi(s,m) * sqrt(B_coup)
      end do
    end do

    close(unit)
  end subroutine initial_data_for_sacra_aei

end module exporter_mod
