module miscellaneous_mod
  use para_mod, only: wp, i_isco_m, i_isco_p, res, &
                      V_rr_m, V_rr_p, v_minus, v_plus, &
                      eos_file, chi, pi, C, G, KAPPA, MSUN, &
                      Omega_c, Omega_e, Omega_K, &
                      s_gp, s_pwr, SDIV, &
                      r_e, mass, Mb_goal, sphi_c
  use potential_qnm_mod, only: nonradial_mode_branch, nonradial_azimuthal_orders, &
    survey_nonradial_background
  use qnm_survey_route_mod, only: quasiradial_omega_per_hz
  implicit none

  integer :: quasiradial_status = -1, quasiradial_grid(2) = 0, quasiradial_trials(2) = -1, quasiradial_root_counts(2) = 0
  character(len=80) :: quasiradial_unavailable = 'survey has not run'
  complex(wp), allocatable :: quasiradial_mode_omega(:)
  real(wp), allocatable :: quasiradial_mode_tt(:), quasiradial_mode_shares(:,:)
  integer, allocatable :: quasiradial_mode_nodes(:,:)
  type(nonradial_mode_branch) :: nonradial_modes(2)

contains
  subroutine write_eq_profile(file_name, s_max, column1, column2, column3, column4, &
                            column5, column6, column7, column8, column9, column10, &
                            column11, column12, column13, column14, column15, column16)
    use para_mod, only : s_gp, s_pwr, SDIV
    implicit none
    character(*), intent(in) :: file_name
    integer, intent(in) :: s_max
    real(wp), intent(in) :: column1(:)
    real(wp), intent(in), optional :: column2(:), column3(:), column4(:), column5(:), &
                                    column6(:), column7(:), column8(:), column9(:), column10(:), &
                                    column11(:), column12(:), column13(:), column14(:), column15(:), &
                                    column16(:)
    integer :: s, unit, ios, nvals, n_points
    real(wp) :: row_values(99)

    if (s_max < 1) return
    if (s_max > SDIV) write(*,*) "write_eq_profile: s_max truncated for file ", trim(file_name)
    n_points = min(s_max, SDIV)

    if (size(column1) < n_points) then
      write(*,*) "write_eq_profile: column1 too short for file ", trim(file_name)
      return
    end if

    if (.not. check_column(column2,  "column2",  n_points)) return
    if (.not. check_column(column3,  "column3",  n_points)) return
    if (.not. check_column(column4,  "column4",  n_points)) return
    if (.not. check_column(column5,  "column5",  n_points)) return
    if (.not. check_column(column6,  "column6",  n_points)) return
    if (.not. check_column(column7,  "column7",  n_points)) return
    if (.not. check_column(column8,  "column8",  n_points)) return
    if (.not. check_column(column9,  "column9",  n_points)) return
    if (.not. check_column(column10, "column10", n_points)) return
    if (.not. check_column(column11, "column11", n_points)) return
    if (.not. check_column(column12, "column12", n_points)) return
    if (.not. check_column(column13, "column13", n_points)) return
    if (.not. check_column(column14, "column14", n_points)) return
    if (.not. check_column(column15, "column15", n_points)) return
    if (.not. check_column(column16, "column16", n_points)) return

    open(newunit=unit, file=file_name, status="replace", action="write", iostat=ios)
    if (ios /= 0) then
      write(*,*) "write_eq_profile: failed to open file ", trim(file_name)
      return
    end if

    do s = 1, n_points
      row_values = 0._wp
      nvals = 2
      row_values(1) = (s_gp(s)/(1._wp - s_gp(s)))**s_pwr
      row_values(2) = column1(s)
      if (present(column2))  then; nvals=nvals+1; row_values(nvals)=column2(s);  end if
      if (present(column3))  then; nvals=nvals+1; row_values(nvals)=column3(s);  end if
      if (present(column4))  then; nvals=nvals+1; row_values(nvals)=column4(s);  end if
      if (present(column5))  then; nvals=nvals+1; row_values(nvals)=column5(s);  end if
      if (present(column6))  then; nvals=nvals+1; row_values(nvals)=column6(s);  end if
      if (present(column7))  then; nvals=nvals+1; row_values(nvals)=column7(s);  end if
      if (present(column8))  then; nvals=nvals+1; row_values(nvals)=column8(s);  end if
      if (present(column9))  then; nvals=nvals+1; row_values(nvals)=column9(s);  end if
      if (present(column10)) then; nvals=nvals+1; row_values(nvals)=column10(s); end if
      if (present(column11)) then; nvals=nvals+1; row_values(nvals)=column11(s); end if
      if (present(column12)) then; nvals=nvals+1; row_values(nvals)=column12(s); end if
      if (present(column13)) then; nvals=nvals+1; row_values(nvals)=column13(s); end if
      if (present(column14)) then; nvals=nvals+1; row_values(nvals)=column14(s); end if
      if (present(column15)) then; nvals=nvals+1; row_values(nvals)=column15(s); end if
      if (present(column16)) then; nvals=nvals+1; row_values(nvals)=column16(s); end if
      write(unit,"(99es18.9e3)") row_values(1:nvals)
    end do

    close(unit)
  contains
    logical function check_column(col, name, n_points)
      implicit none
      real(wp), intent(in), optional :: col(:)
      character(*), intent(in)      :: name
      integer, intent(in)           :: n_points
      ! Default to OK
      check_column = .true.
      if (present(col)) then
        if (size(col) < n_points) then
            write(*,*) "write_eq_profile: ", trim(name), " too short for file."
            check_column = .false.
        end if
      end if
    end function check_column
  end subroutine write_eq_profile

  subroutine print_converged_block(rho0, ee)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use para_mod, only: wp, has_scalar, rho_uni, MB, C, KSCALE, &
                      r_ratio, Omega_c, pi, KAPPA, Omega_e, Omega_K, &
                      mass, mass_0, ang_mom, chi, B_coup, &
                      mphi_r, l_uni, sphi_c, sphi_m, &
                      I_inertia, M2, S3, M4, S5, M6, T_kin, mass_p, &
                      gh_status, gh_nodes, gh_spread, gh_coefficients, &
                      gh_fit_rmin, gh_fit_rmax, gh_fit_degree, &
                      r_e, r_circ, Fmax_h, h_center, donut, non_radial_modes, qnm_upper_edge_hz
  implicit none
  real(wp), intent(in) :: rho0, ee
  integer :: i, j, n, last, prop_unit, out_unit, ios, label_width, node_width, branch, degree, name_width
  character(len=32) :: gh_fit_bounds(2)
  character(len=32) :: mode_label
  character(len=18) :: frequency_shift, damping_shift
  character(len=32), allocatable :: node_pairs(:), mode_names(:)
  character(len=48), allocatable :: tt_estimates(:)
  real(wp), allocatable :: shares(:)
  logical, allocatable :: labelled(:), hidden(:), marked(:)
  character(len=*), parameter :: gh_spread_note = &
    '[Note: GH spread = max change for degree+1 or doubled inner radius; not a total error bound.]'

  ! Surveyed here, not in solution_properties, which also runs on every neutral-shooting retry.
  if (non_radial_modes) call survey_nonradial_background(qnm_upper_edge_hz*quasiradial_omega_per_hz, nonradial_modes)
  if (has_scalar) then
    open(newunit=prop_unit, file="./Cont/properties_st.dat", status="replace", action="write", iostat=ios)
  else
    open(newunit=prop_unit, file="./Cont/properties.dat", status="replace", action="write", iostat=ios)
  end if
  if (ios /= 0) then
    write(*,*) "print_converged_block: failed to open properties file"
    return
  end if

  write(gh_fit_bounds(1),"(F32.9)") gh_fit_rmin
  write(gh_fit_bounds(2),"(F32.9)") gh_fit_rmax
  do j = 1, 2
    gh_fit_bounds(j) = adjustl(gh_fit_bounds(j))
    last = verify(trim(gh_fit_bounds(j)), '0', back=.true.)
    if (gh_fit_bounds(j)(last:last) == '.') last = last - 1
    gh_fit_bounds(j) = gh_fit_bounds(j)(:last)
  end do

  if (len_trim(quasiradial_unavailable) == 0) then
    allocate(node_pairs(size(quasiradial_mode_omega)))
    do n = 1, size(node_pairs)
      write(node_pairs(n),"(A,I0,A,I0,A)") '(', quasiradial_mode_nodes(2,n), ',', quasiradial_mode_nodes(1,n), ')'
    end do
    ! With rotation, roots with 0 < f < 2 Omega/2pi and radial nodes on a ray are in the inertial band: counted only.
    hidden = Omega_e /= 0._wp .and. real(quasiradial_mode_omega,wp) > 0._wp .and. &
      real(quasiradial_mode_omega,wp) < 2._wp*max(Omega_c, Omega_e) .and. &
      (quasiradial_mode_nodes(1,:) /= 0 .or. quasiradial_mode_nodes(2,:) /= 0)
    node_width = max(5, maxval(len_trim(node_pairs), mask=.not. hidden))
    ! The TT outgoing-work estimate, where the survey supplies one, is secondary to the pole Im.
    allocate(tt_estimates(size(node_pairs)))
    tt_estimates = ''
    if (allocated(quasiradial_mode_tt)) then
      do n = 1, min(size(tt_estimates), size(quasiradial_mode_tt))
        if (ieee_is_finite(quasiradial_mode_tt(n))) write(tt_estimates(n),"(A,ES15.6,A)") &
          '   (TT estimate =', quasiradial_mode_tt(n)/quasiradial_omega_per_hz, ' Hz)'
      end do
    end if
    allocate(labelled(size(node_pairs)))
    labelled = .true.
    ! Without rotation overtone n has n radial nodes: a root repeating an earlier node count is not a radial mode.
    if (Omega_e == 0._wp) then
      j = -1
      do n = 1, size(node_pairs)
        labelled(n) = quasiradial_mode_nodes(1,n) > j .or. quasiradial_mode_nodes(1,n) < 0
        j = max(j, quasiradial_mode_nodes(1,n))
      end do
    end if
    write(mode_label,"(A,I0)") 'H', count(labelled)-1
    label_width = max(3, len_trim(mode_label))
    ! With rotation, l = 2k of the largest family share and n the equatorial nodes name F, Hn (l = 0), <l>f, <l>p<n>;
    ! '?' marks unequal ray node counts, a share <= 1/2 or a name repeated among the listed roots. The share follows.
    if (Omega_e /= 0._wp .and. allocated(quasiradial_mode_shares)) then
      allocate(mode_names(size(node_pairs)), shares(size(node_pairs)))
      do n = 1, size(mode_names)
        shares(n) = maxval(quasiradial_mode_shares(:,n))
        degree = 2*(maxloc(quasiradial_mode_shares(:,n), dim=1)-1)
        j = quasiradial_mode_nodes(2,n)
        if (.not. all(ieee_is_finite(quasiradial_mode_shares(:,n))) .or. .not. shares(n) > 0._wp .or. j < 0) then
          mode_names(n) = '?'
        else if (degree == 0) then
          mode_names(n) = 'F'
          if (j > 0) write(mode_names(n),"(A,I0)") 'H', j
        else if (j == 0) then
          write(mode_names(n),"(I0,A)") degree, 'f'
        else
          write(mode_names(n),"(I0,A,I0)") degree, 'p', j
        end if
      end do
      marked = [(mode_names(n) /= '?' .and. (quasiradial_mode_nodes(1,n) /= quasiradial_mode_nodes(2,n) .or. &
        .not. shares(n) > 0.5_wp .or. count(mode_names == mode_names(n) .and. .not. hidden) > 1), n = 1, size(shares))]
      name_width = maxval(len_trim(mode_names), mask=.not. hidden)
      do n = 1, size(mode_names)
        if (hidden(n)) cycle
        write(mode_label,"(2A,1X,F4.2)") repeat(' ',name_width-len_trim(mode_names(n)))//trim(mode_names(n)), &
          merge('?', ' ', marked(n)), shares(n)
        mode_names(n) = mode_label
      end do
      label_width = max(3, maxval(len_trim(mode_names), mask=.not. hidden))
    end if
  end if

  write(*,*) " ===================================="
  write(*,*) "              Converged              "
  do i = 1, 2
      if (i == 1) then
        out_unit = 6
      else
        out_unit = prop_unit
      end if
      write(out_unit,"(A18,ES18.9,A8,ES18.9)")  &
          "   Central rho =", rho0*MB,"g/cm^3", rho0*MB*rho_uni
      write(out_unit,"(A18,ES18.9,A10)")        &
          "Central energy =", ee/(C*C*KSCALE), "g/cm^3"
      write(out_unit,"(A18,ES18.9)")            "   Axial ratio =", r_ratio
      write(out_unit,"(A18,F18.9,A4)")          " Central Omega =", Omega_c/(2._wp*pi)*(C/sqrt(kappa)), "Hz"
      write(out_unit,"(A18,F18.9,A4)")          " Equator Omega =", Omega_e/(2._wp*pi)*(C/sqrt(kappa)), "Hz"
      if (.not. has_scalar) then
        write(out_unit,"(A18,F18.9,A4)")        "   Kepler Omega =", Omega_K/(2._wp*pi), "Hz"
      end if
      write(out_unit,"(A18,F18.9,A4)")          "      ADM Mass =", mass/MSUN, "M_o"
      write(out_unit,"(A18,F18.9,A16,ES18.9,A2)") &
          " Baryonic Mass =", mass_0/MSUN, "M_o ( binding =", (mass - mass_0)/MSUN, " )"
      write(out_unit,"(A18,F18.9,A10,F7.4,A2)") &
          " Ang. Momentum =", ang_mom, " ( chi =", chi, ")"
      if (has_scalar) then
        write(out_unit,"(A18,ES18.9)")         "    Coupling B =", B_coup
        write(out_unit,"(A18,ES18.9)")         "   Scalar mass =", sqrt(mphi_r*1.e10_wp/KAPPA)*l_uni
        write(out_unit,"(A18,ES18.9)")         "     varphi(0) =", sphi_c
        write(out_unit,"(A18,ES18.9)")         "    varphi_max =", sphi_m
        write(out_unit,"(A18,ES18.9)")         "  donutization =", donut
      endif
      write(out_unit,"(A18,F18.9)")             "   Slow rot. I =", I_inertia
      write(out_unit,"(A18,F18.9)")             "           T/W =", T_kin/abs(mass_p - mass + T_kin)
      write(out_unit,"(A18,F18.9,A4)")          "       Coord R =", r_e*sqrt(KAPPA)/1.e5_wp,"km"
      write(out_unit,"(A18,F18.9,A4)")          "       Areal R =", r_circ/1.e5_wp,"km"
      write(out_unit,"(A)") ""
      write(out_unit,"(A)") '         Geroch-Hansen moments'
      write(out_unit,"(A,I0,A,A,A,A,A,I0)")  '  ', gh_nodes, &
        ' nodes, fit r/r_e=[', trim(gh_fit_bounds(1)), ', ', trim(gh_fit_bounds(2)), &
        '], degree=', gh_fit_degree
      write(out_unit,"(A18,ES18.9)")            "     GH M2/M^3 =", M2
      write(out_unit,"(A18,ES18.9)")            "     GH S3/M^4 =", S3
      write(out_unit,"(A18,ES18.9)")            "     GH M4/M^5 =", M4
      if (gh_status == 0) then
        write(out_unit,"(A18,ES18.9)")          "  GH M2 spread =", gh_spread(1)
        write(out_unit,"(A18,ES18.9)")          "  GH S3 spread =", gh_spread(2)
        write(out_unit,"(A18,ES18.9)")          "  GH M4 spread =", gh_spread(3)
        write(out_unit,"(A18,ES18.9)")          "   GH asym M/M =", gh_coefficients(1)
        write(out_unit,"(A18,ES18.9)")          " GH asym J/M^2 =", gh_coefficients(2)
        write(out_unit,"(A18,ES18.9)")          "     GH B0/M^2 =", gh_coefficients(5)
        write(out_unit,"(A18,ES18.9)")          "     GH B2/M^4 =", gh_coefficients(6)
        write(out_unit,"(A18,ES18.9)")          "   GH nu20/M^3 =", gh_coefficients(3)
        write(out_unit,"(A18,ES18.9)")          "   GH nu40/M^5 =", gh_coefficients(4)
        write(out_unit,"(A18,ES18.9)")          "GH omega30/M^4 =", gh_coefficients(7)
      else if (gh_status == 6) then
        write(out_unit,"(A18,1X,A)")            "GH unavailable =", &
          'nonzero scalar field; vacuum-GR identities do not apply.'
      else
        write(out_unit,"(A18,1X,A)")            "GH unavailable =", &
          '1=input, 2=nodes, 3=rank, 4=nonfinite, 5=internal, -1=not extracted.'
      end if
!      write(out_unit,"(A18,F18.9)")             "        S5/M^6 =", S5
!      write(out_unit,"(A18,F18.9)")             "        M6/M^7 =", M6
      write(out_unit,"(/,A)") '           Axisymmetric modes'
      if (len_trim(quasiradial_unavailable) > 0) then
        write(out_unit,"(A,A)") ' unavailable = ', trim(quasiradial_unavailable)
      else
        write(out_unit,"(A,I0,A,I0,A,I0,A,I0,A)") &
          '  trials (', quasiradial_trials(1), ',', quasiradial_trials(2), '), ', &
          quasiradial_root_counts(2), ' incomplete windows'
        if (any(hidden)) write(out_unit,"(2X,I0,A,F0.1,A,F0.1,A,F0.1,A)") count(hidden), &
          ' inertial-band roots with radial nodes not listed, f = ', &
          minval(real(quasiradial_mode_omega,wp), mask=hidden)/quasiradial_omega_per_hz, ' - ', &
          maxval(real(quasiradial_mode_omega,wp), mask=hidden)/quasiradial_omega_per_hz, ' Hz (2 Omega/2pi = ', &
          2._wp*max(Omega_c, Omega_e)/quasiradial_omega_per_hz, ' Hz)'
        j = 0
        do n = 1, size(quasiradial_mode_omega)
          if (.not. labelled(n) .or. hidden(n)) cycle
          mode_label = 'F'
          if (j > 0) write(mode_label,"(A,I0)") 'H', j
          j = j + 1
          if (allocated(mode_names)) mode_label = mode_names(n)
          write(out_unit,"(6X,A,1X,A,1X,A,ES15.6,A,ES15.6,2A)") &
            repeat(' ',label_width-len_trim(mode_label))//trim(mode_label), node_pairs(n)(:node_width), &
            'f =', real(quasiradial_mode_omega(n),wp)/quasiradial_omega_per_hz, &
            ' Hz   Im =', aimag(quasiradial_mode_omega(n))/quasiradial_omega_per_hz, ' Hz', trim(tt_estimates(n))
        end do
        if (.not. all(labelled)) write(out_unit,"(A)") ' Further roots repeating a node count:'
        do n = 1, size(quasiradial_mode_omega)
          if (labelled(n)) cycle
          write(out_unit,"(6X,A,1X,A,1X,A,ES15.6,A,ES15.6,2A)") &
            repeat(' ',label_width), node_pairs(n)(:node_width), &
            'f =', real(quasiradial_mode_omega(n),wp)/quasiradial_omega_per_hz, &
            ' Hz   Im =', aimag(quasiradial_mode_omega(n))/quasiradial_omega_per_hz, ' Hz', trim(tt_estimates(n))
        end do
      end if
      write(out_unit,"(/,A)") '           Non-radial modes'
      if (.not. non_radial_modes) then
        write(out_unit,"(A)") ' unavailable = switched off (non_radial_modes)'
      else
        do branch = 1, size(nonradial_modes)
          associate(modes => nonradial_modes(branch))
            write(out_unit,"(A,SP,I0,SS)") ' m = ', nonradial_azimuthal_orders(branch)
            if (len_trim(modes%unavailable) > 0) then
              write(out_unit,"(A,A)") '  unavailable = ', trim(modes%unavailable)
              cycle
            end if
            write(out_unit,"(A,I0,A,I0,A,I0,A)") '  trials (', modes%trials(1), ',', modes%trials(2), &
              '), ', modes%incomplete_windows, ' incomplete windows'
            do n = 1, size(modes%omega)
              frequency_shift = '       unavailable'
              damping_shift = frequency_shift
              if (allocated(modes%truncation_shifts)) then
                if (ieee_is_finite(real(modes%truncation_shifts(n),wp)) .and. &
                    ieee_is_finite(aimag(modes%truncation_shifts(n)))) then
                  write(frequency_shift,"(ES12.3)") real(modes%truncation_shifts(n),wp)/quasiradial_omega_per_hz
                  write(damping_shift,"(ES12.3)") aimag(modes%truncation_shifts(n))/quasiradial_omega_per_hz
                end if
              end if
              write(out_unit,"(6X,A,I0,1X,A,I0,A,I0,A,1X,A,ES15.6,A,ES15.6,5A)") &
                'l=', modes%degrees(n), '(', modes%nodes(2,n), ',', modes%nodes(1,n), ')', &
                'f =', real(modes%omega(n),wp)/quasiradial_omega_per_hz, &
                ' Hz   Im =', aimag(modes%omega(n))/quasiradial_omega_per_hz, &
                ' Hz   df =', trim(frequency_shift), ' Hz   dIm =', trim(damping_shift), ' Hz'
            end do
          end associate
        end do
      end if
  end do

  write(*,*) " "
  write(*,*) "In code unit:"
  write(*,"(A6,ES18.9,2X,A4,ES18.9,2X,A5,ES18.9,2X,A8,ES18.9)")  &
      "h_c", h_center, "r_e", r_e, "Fmax", Fmax_h, "Omega_e", Omega_e*r_e
  write(*,*) " ===================================="
  if (gh_status == 0) then
    write(*,"(A)") gh_spread_note
    write(prop_unit,"(A)") gh_spread_note
  end if
  if (len_trim(quasiradial_unavailable) == 0) then
    do i = 1, 2
      out_unit = merge(6, prop_unit, i == 1)
      if (Omega_e == 0._wp) then
        write(out_unit,"(A)") '[Note: Omega = 0, Dirac gauge: real spectrum; Im is nonzero only for unstable modes.]'
      else
        write(out_unit,"(A)") '[Note: Imaginary parts are dominated by discretisation and are not converged.]'
        if (allocated(mode_names)) write(out_unit,"(A)") '[Note: names from the dominant degree l (its share of' // &
          ' the kinetic norm follows the name) and the equatorial nodes; ? marks unequal ray node counts,' // &
          ' a share <= 0.5 or a repeated name.]'
      end if
    end do
  end if
  close(prop_unit)
end subroutine print_converged_block
  
  subroutine log_kepler_sequence()
    integer :: i
    real(wp) :: min_Vrr

    min_Vrr = 1.e10_wp
    i_isco_m = 1
    do i = res, int(5._wp * real(res, wp) / 3._wp)
      if (min_Vrr > abs(V_rr_m(i))) then
        i_isco_m = i
        min_Vrr = abs(V_rr_m(i))
      endif
    enddo

    min_Vrr = 1.e10_wp
    i_isco_p = 1
    do i = res, int(5._wp * real(res, wp) / 3._wp)
      if (min_Vrr > abs(V_rr_p(i))) then
        i_isco_p = i
        min_Vrr = abs(V_rr_p(i))
      endif
    enddo

    open(771,file="./Cont/Kep_"//trim(adjustl(eos_file))//".log",position='append')
    write(771,"(99es18.9)") omega_c / 2._wp / pi * (C/sqrt(kappa)), &
                            chi, &
                            s_gp(i_isco_m) / (1._wp-s_gp(i_isco_m)), &
                            s_gp(i_isco_p) / (1._wp-s_gp(i_isco_p)), &
                            r_e*sqrt(KAPPA) / 1.e5_wp, &
                            mass / MSUN, &
                            (C/sqrt(kappa)) * v_minus(i_isco_m) / r_e, &
                            (C/sqrt(kappa)) * v_plus(i_isco_p) / r_e, &
                            ( Omega_e * (C/sqrt(kappa)) ) / Omega_K, Mb_goal, &
                            sphi_c
    close(771)
    Mb_goal = Mb_goal + 0.05_wp
  end subroutine log_kepler_sequence

  subroutine spectral_tail_fit(field, ell, r_e_current, coeff_leading, coeff_next, success)
    real(wp), intent(in) :: field(SDIV)
    integer, intent(in) :: ell
    real(wp), intent(in) :: r_e_current
    real(wp), intent(out) :: coeff_leading, coeff_next
    logical, intent(out) :: success

    integer, parameter :: tail_points_min = 6
    integer, parameter :: tail_points_max = 24
    integer :: start_idx, end_idx, idx, count, slope_count
    real(wp) :: ratio, radius_factor, radius_phys, sqrt_kappa
    real(wp) :: weight0, weight1, value
    real(wp) :: inv_exponent0, inv_exponent1
    real(wp) :: log_slope_sum, avg_slope, denom_log
    real(wp) :: radii_samples(tail_points_max), field_samples(tail_points_max)
    real(wp) :: weight_samples(tail_points_max), segment_slope(tail_points_max)
    logical :: segment_valid(tail_points_max)
    real(wp) :: slope_sum, weight_sum
    real(wp) :: fit_slope, slope_residual, fit_intercept, weight
    real(wp) :: sum_w, sum_wr, sum_wr2, sum_wf, sum_wrf, denom_fit
    real(wp) :: residual, residual_norm, field_norm, sanity_ratio
    real(wp) :: sum_num, sum_den, log_r, log_f
    integer :: effective_points
    real(wp) :: sum_sign

    coeff_leading = 0._wp
    coeff_next    = 0._wp
    success       = .false.

    if (SDIV <= 2) return

    sqrt_kappa = sqrt(KAPPA)
    end_idx = max(1, SDIV - 5)
    start_idx = max(1, end_idx - tail_points_max + 1)

    count = 0

    inv_exponent0 = -(ell + 1)
    inv_exponent1 = -(ell + 3)

    do idx = start_idx, end_idx
      ratio = s_gp(idx)
      if (ratio <= 0._wp .or. ratio >= 1._wp) cycle
      radius_factor = ratio / (1._wp - ratio)
      radius_phys = r_e_current * sqrt_kappa * radius_factor**s_pwr
      if (radius_phys <= 0._wp) cycle

      value = field(idx)
      if (count < tail_points_max) then
        count = count + 1
        radii_samples(count) = radius_phys
        field_samples(count) = value
      else
        cycle
      end if
    end do

    if (count < tail_points_min) return

    sum_sign = 0._wp
    do idx = 1, count
      sum_sign = sum_sign + field_samples(idx)
    end do
    if (sum_sign >= 0._wp) return

    segment_valid(:) = .false.
    segment_slope(:) = 0._wp
    log_slope_sum = 0._wp
    slope_count   = 0
    do idx = 2, count
      if (abs(field_samples(idx-1)) < epsilon(field_samples(idx-1)) .or. &
          abs(field_samples(idx)) < epsilon(field_samples(idx))) cycle
      if (field_samples(idx-1) * field_samples(idx) > 0._wp) then
        denom_log = log(radii_samples(idx)) - log(radii_samples(idx-1))
        if (abs(denom_log) <= tiny(1._wp)) cycle
        segment_slope(idx) = (log(abs(field_samples(idx))) - log(abs(field_samples(idx-1)))) / denom_log
        segment_valid(idx) = .true.
        log_slope_sum = log_slope_sum + segment_slope(idx)
        slope_count   = slope_count + 1
      end if
    end do
    if (slope_count > 0) then
      avg_slope = log_slope_sum / real(slope_count, wp)
      if (abs(avg_slope + real(ell + 1, wp)) > 0.4_wp) then
        coeff_leading = 0._wp
        coeff_next    = 0._wp
        success = .false.
        return
      end if
    end if

    weight_samples(:) = 1._wp
    effective_points = 0
    do idx = 1, count
      slope_sum = 0._wp
      weight_sum = 0._wp
      if (idx > 1 .and. segment_valid(idx)) then
        slope_sum = slope_sum + segment_slope(idx)
        weight_sum = weight_sum + 1._wp
      end if
      if (idx < count .and. segment_valid(idx + 1)) then
        slope_sum = slope_sum + segment_slope(idx + 1)
        weight_sum = weight_sum + 1._wp
      end if
      if (weight_sum > 0._wp) then
        fit_slope = slope_sum / weight_sum
        slope_residual = fit_slope + real(ell + 1, wp)
        weight_samples(idx) = 1._wp / (1._wp + (slope_residual / 0.2_wp)**2)
      else
        weight_samples(idx) = 1._wp
      end if
      if (abs(field_samples(idx)) <= tiny(1._wp)) weight_samples(idx) = 0._wp
      if (weight_samples(idx) > 1.e-6_wp) effective_points = effective_points + 1
    end do

    if (effective_points < tail_points_min) return

    sum_w   = 0._wp
    sum_wr  = 0._wp
    sum_wr2 = 0._wp
    sum_wf  = 0._wp
    sum_wrf = 0._wp
    do idx = 1, count
      if (weight_samples(idx) <= tiny(1._wp)) cycle
      log_r = log(radii_samples(idx))
      log_f = log(abs(field_samples(idx)))
      weight = weight_samples(idx)

      sum_w   = sum_w   + weight
      sum_wr  = sum_wr  + weight * log_r
      sum_wr2 = sum_wr2 + weight * log_r * log_r
      sum_wf  = sum_wf  + weight * log_f
      sum_wrf = sum_wrf + weight * log_r * log_f
    end do

    if (sum_w <= tiny(1._wp)) return

    denom_fit = sum_w * sum_wr2 - sum_wr * sum_wr
    if (abs(denom_fit) <= tiny(1._wp)) return

    fit_slope = (sum_w * sum_wrf - sum_wr * sum_wf) / denom_fit
    slope_residual = fit_slope + real(ell + 1, wp)
    if (abs(slope_residual) > 0.25_wp) return

    fit_intercept = (sum_wf - fit_slope * sum_wr) / sum_w

    coeff_leading = -exp(fit_intercept)
    if (abs(coeff_leading) <= tiny(1._wp)) return

    sum_num = 0._wp
    sum_den = 0._wp
    do idx = 1, count
      if (weight_samples(idx) <= tiny(1._wp)) cycle
      radius_phys = radii_samples(idx)
      value = field_samples(idx)
      weight0 = radius_phys**inv_exponent0
      weight1 = radius_phys**inv_exponent1
      weight = weight_samples(idx)
      residual = value - coeff_leading * weight0

      sum_num = sum_num + weight * weight1 * residual
      sum_den = sum_den + weight * weight1 * weight1
    end do

    if (sum_den > tiny(1._wp)) then
      coeff_next = sum_num / sum_den
    else
      coeff_next = 0._wp
    end if

    residual_norm = 0._wp
    field_norm    = 0._wp
    do idx = 1, count
      if (weight_samples(idx) <= tiny(1._wp)) cycle
      radius_phys = radii_samples(idx)
      value = field_samples(idx)
      weight0 = radius_phys**inv_exponent0
      weight1 = radius_phys**inv_exponent1
      weight = weight_samples(idx)
      residual = value - (coeff_leading * weight0 + coeff_next * weight1)
      residual_norm = residual_norm + weight * residual * residual
      field_norm    = field_norm    + weight * value * value
    end do

    if (field_norm > tiny(1._wp)) then
      sanity_ratio = residual_norm / field_norm
      if (sanity_ratio > 0.1_wp) then
        coeff_leading = 0._wp
        coeff_next    = 0._wp
        success = .false.
        return
      end if
    end if

    success = coeff_leading < 0._wp
  end subroutine spectral_tail_fit

  subroutine composite_richardson(field, ell, r_e_current, coeff_leading, coeff_next, success)
    real(wp), intent(in) :: field(SDIV)
    integer, intent(in) :: ell
    real(wp), intent(in) :: r_e_current
    real(wp), intent(out) :: coeff_leading, coeff_next
    logical, intent(out) :: success

    integer, parameter :: sample_points = 24
    integer :: start_idx, end_idx, idx, count, res_count
    real(wp) :: ratio, radius_factor, radius_phys, sqrt_kappa
    real(wp) :: sum_x, sum_xx, sum_y, sum_xy, denom
    real(wp) :: res_sum_x, res_sum_xx, res_sum_y, res_sum_xy, res_denom
    real(wp) :: residual, g_value, x_value
    real(wp) :: radius_vals(sample_points), field_vals(sample_points), x_vals(sample_points)

    coeff_leading = 0._wp
    coeff_next    = 0._wp
    success       = .false.

    if (SDIV <= 2) return

    sqrt_kappa = sqrt(KAPPA)
    end_idx = max(1, SDIV - sample_points)
    start_idx = max(1, end_idx - sample_points + 1)

    sum_x  = 0._wp
    sum_xx = 0._wp
    sum_y  = 0._wp
    sum_xy = 0._wp
    count  = 0

    do idx = start_idx, end_idx
      ratio = s_gp(idx)
      if (ratio <= 0._wp .or. ratio >= 1._wp) cycle
      radius_factor = ratio / (1._wp - ratio)
      radius_phys = r_e_current * sqrt_kappa * radius_factor**s_pwr
      if (radius_phys <= 0._wp) cycle

      g_value = field(idx) * radius_phys**(ell + 1)
      x_value = 1._wp / max(radius_phys*radius_phys, tiny(1._wp))

      count = count + 1
      if (count > sample_points) exit

      radius_vals(count) = radius_phys
      field_vals(count)  = field(idx)
      x_vals(count)      = x_value

      sum_x  = sum_x  + x_value
      sum_xx = sum_xx + x_value * x_value
      sum_y  = sum_y  + g_value
      sum_xy = sum_xy + x_value * g_value
    end do

    if (count < 3) return

    denom = count * sum_xx - sum_x * sum_x
    if (abs(denom) < 1.e-20_wp) return

    coeff_leading = (sum_y * sum_xx - sum_x * sum_xy) / denom
    if (coeff_leading >= 0._wp) then
      coeff_leading = 0._wp
      coeff_next    = 0._wp
      return
    end if

    res_sum_x  = 0._wp
    res_sum_xx = 0._wp
    res_sum_y  = 0._wp
    res_sum_xy = 0._wp
    res_count  = 0

    do idx = 1, count
      residual = field_vals(idx) - coeff_leading / radius_vals(idx)**(ell + 1)
      g_value  = residual * radius_vals(idx)**(ell + 3)
      if (abs(g_value) <= tiny(1._wp)) cycle

      res_count  = res_count + 1
      res_sum_x  = res_sum_x  + x_vals(idx)
      res_sum_xx = res_sum_xx + x_vals(idx) * x_vals(idx)
      res_sum_y  = res_sum_y  + g_value
      res_sum_xy = res_sum_xy + x_vals(idx) * g_value
    end do

    if (res_count >= 2) then
      res_denom = res_count * res_sum_xx - res_sum_x * res_sum_x
      if (abs(res_denom) > 1.e-20_wp) then
        coeff_next = (res_sum_y * res_sum_xx - res_sum_x * res_sum_xy) / res_denom
      end if
    end if

    success = .true.
  end subroutine composite_richardson

end module miscellaneous_mod
