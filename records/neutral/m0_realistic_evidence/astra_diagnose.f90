! DISPOSABLE DIAGNOSTIC, not production. 2026-11-16, accepted observations 2--5.
! State/sequence harness adapted from test_m0_radial; production operations are called.
! Retained as-run arithmetic. A_GREEN's crust_closure column is NOT evidence:
! its hard nodal cutoff and continuous cutoff have different boundary weights.
! A_FIRST_LAW is a frozen source-moment comparison, not an equilibrium correction.
program diagnose_m0_realistic
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, &
    solver_type, angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, &
    timing, disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, MSUN, &
    s_gp, S_E, DS, n_PT, neutral_equilibrium_tol, rho, gama, alpha, ww, enthalpy, &
    omg, mass, mass_0, energy, pressure, velocity_sq, initialize_theory, enthalpy_min, &
    MB, KAPPA, G, PI, log_h, log_e, log_p, log_n0, num_tab
  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h, n0_at_e, p_at_e_dual, tail_gamma
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use JFNK_mod, only: pack_relaxation_fields, unpack_relaxation_fields, relaxation_vector_size
  use analysis_mod, only: mass_radius
  use radial_neutral_mod, only: solve_radial_neutral, radial_baryon_compatibility
  use neutral_result_mod, only: NEUTRAL_OK
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use toolkit_mod, only: integrate_profiles, interp
  use spin_workspace_mod, only: compute_effective_d01gaf_weights, allocate_workspace, deallocate_workspace, &
    S_metric_rho, S_metric_gama, radial_quad_weights, weighted_gama_basis, &
    e_gsm_cache, e_rsm_cache, e2alpha_r2_cache, Acoup4_cache, dg_s_cache, dg_m_cache, &
    dr_s_cache, dr_m_cache, dww_s_cache, dww_m_cache, ds_s_cache, ds_m_cache, d2g_ss_cache, d2g_mm_cache, &
    s1_geom, s1_sq_geom, s2_geom, sgp4_geom
  use spin_integration_mod, only: get_all_targets, build_source_terms
  use spectral_hub_mod, only: gauss_legendre
  use brent_mod, only: brent_core
  use ad_mod, only: dual, dual_var
  implicit none
  real(wp) :: background_energy(3) = [2.0e15_wp, 2.6e15_wp, 3.2e15_wp]
  real(wp) :: fd_eps = 1.e-6_wp, dp_fraction = 1.e-5_wp, dp_check = 1.e-4_wp
  real(wp) :: kernel_bar, overlap_bar, baryon_bar, root_bar, fit_step, root_tol
  integer :: n_fit
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file, operation
  integer :: unit, ios, nb, n_state, n_fluid, case_id
  real(wp), allocatable :: xbase(:)
  real(wp) :: baseline_mass(2)
  real(wp) :: quadrature_h_target
  namelist /m0_radial/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, fd_eps, &
    dp_fraction, dp_check, kernel_bar, overlap_bar, baryon_bar, root_bar, fit_step, n_fit, root_tol

  call get_command_argument(1, parameter_file)
  call get_command_argument(2, operation)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'missing namelist'
  read(unit, nml=m0_radial, iostat=ios); close(unit)
  if (ios /= 0) error stop 'invalid namelist'
  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.; shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  call set_energy(background_energy(1))
  call make_grid
  call GridTrig
  nb = SDIV*MDIV; n_state = relaxation_vector_size(6)+1
  n_fluid = count(s_gp <= S_E)
  allocate(xbase(n_state))
  r_ratio = 1._wp
  write(*,'(A,A,1X,A,2I6)') 'OBSERVATION ', trim(operation), trim(equation_of_state), SDIV, MDIV
  call manufactured_check()
  select case (trim(operation))
  case ('sequence')
    call sphere
    do case_id = 1, 3
      call set_energy(background_energy(case_id))
      call rotation_solver
      call pack_state(xbase)
      baseline_mass = [mass_0,mass]
      call save_state(case_id,0,xbase)
      call sequence_observation(case_id,xbase,baseline_mass)
      call load_state(xbase)
    end do
  case ('baryon')
    do case_id = 1, 3
      call read_state(case_id,0,xbase,baseline_mass)
      call baryon_split(case_id,xbase,baseline_mass)
    end do
  case ('integrals')
    do case_id = 1, 3
      call integral_observation(case_id)
    end do
  case ('green')
    do case_id = 1, 3
      call green_observation(case_id)
    end do
  case default
    error stop 'unknown observation'
  end select
contains
  subroutine set_energy(energy_cgs)
    real(wp), intent(in) :: energy_cgs
    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  end subroutine set_energy

  subroutine pack_state(y)
    real(wp), intent(out) :: y(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    fields(:,:,1) = rho; fields(:,:,2) = gama; fields(:,:,3) = alpha
    fields(:,:,4) = ww; fields(:,:,5) = enthalpy; fields(:,:,6) = omg
    call pack_relaxation_fields(fields, y(1:n_state-1))
    y(n_state) = r_e
  end subroutine pack_state

  subroutine load_state(y, thermodynamics)
    real(wp), intent(in) :: y(:)
    logical, intent(in), optional :: thermodynamics
    real(wp), allocatable :: fields(:,:,:)
    integer :: ii, jj
    allocate(fields(SDIV,MDIV,6))
    call unpack_relaxation_fields(y(1:n_state-1), fields)
    rho = fields(:,:,1); gama = fields(:,:,2); alpha = fields(:,:,3)
    ww = fields(:,:,4); enthalpy = fields(:,:,5); omg = fields(:,:,6)
    r_e = y(n_state); h_center = y(4*nb+1); velocity_sq = 0._wp
    if (present(thermodynamics)) then
      if (thermodynamics) then
        ! Same EOS calls as spin_updates_mod:322, without changing frozen metric/H.
        energy = 0._wp; pressure = 0._wp
        do jj = 1, MDIV
          do ii = 1, n_fluid
            call pe_at_h(max(enthalpy(ii,jj),enthalpy_min),pressure(ii,jj),energy(ii,jj))
          end do
        end do
      end if
    end if
  end subroutine load_state

  subroutine save_state(k, j, y)
    integer, intent(in) :: k, j
    real(wp), intent(in) :: y(:)
    character(len=80) :: path
    integer :: io
    write(path,'(A,I0,A,I0,A)') 'state_',k,'_',j,'.bin'
    open(newunit=io,file=path,access='stream',form='unformatted',status='replace')
    write(io) y, [mass_0,mass], energy(:,1), pressure(:,1)
    close(io)
  end subroutine save_state

  subroutine read_state(k, j, y, masses)
    integer, intent(in) :: k, j
    real(wp), intent(out) :: y(:), masses(2)
    character(len=80) :: path
    integer :: io
    real(wp) :: ep(SDIV), pp(SDIV)
    write(path,'(A,I0,A,I0,A)') 'state_',k,'_',j,'.bin'
    open(newunit=io,file=path,access='stream',form='unformatted',status='old')
    read(io) y, masses, ep, pp
    close(io)
    call load_state(y)
    energy = spread(ep,2,MDIV); pressure = spread(pp,2,MDIV)
    mass_0 = masses(1); mass = masses(2)
  end subroutine read_state

  subroutine manufactured_check()
    real(wp) :: nodes(16), weights(16), exact, value, step, center
    real(wp) :: vals(n_fluid,2), result(2), ss(n_fluid), ff(n_fluid), flux_derivative(n_fluid)
    call gauss_legendre(16,nodes,weights)
    value = sum(weights*nodes**4); exact = 0.2_wp
    if (abs(value-exact)>1.e-13_wp) error stop 'manufactured Gauss polynomial'
    center = 0.7_wp; step = 1.e-4_wp
    value = ((center+step)**3-(center-step)**3)/(2._wp*step)
    if (abs(value-(3._wp*center**2+step**2))>1.e-11_wp) error stop 'manufactured sequence derivative'
    ss = s_gp(1:n_fluid); ff = ss**2*(S_E-ss)**2
    flux_derivative = (1._wp-2._wp*ss)*ff+ss*(1._wp-ss)* &
      (2._wp*ss*(S_E-ss)**2-2._wp*ss**2*(S_E-ss))
    vals(:,1) = ff; vals(:,2) = 3._wp*ff-flux_derivative
    call integrate_profiles(ss,vals,result)
    if (abs(result(1)-S_E**5/30._wp)>1.e-11_wp.or.abs(result(2)-3._wp*result(1))>1.e-11_wp) &
      error stop 'manufactured relabelling integral'
    write(*,'(A,3ES16.7)') 'MANUFACTURED polynomial, derivative, relabelling errors ', &
      sum(weights*nodes**4)-0.2_wp, value-(3._wp*center**2+step**2), result(2)-3._wp*result(1)
  end subroutine manufactured_check

  subroutine sequence_observation(k, y, base)
    integer, intent(in) :: k
    real(wp), intent(in) :: y(:), base(2)
    real(wp) :: fractions(3), dh, h0, plus(2), minus(2), centered(2,3), forward(2), backward(2), injection
    real(wp), allocatable :: yp(:), ym(:)
    integer :: j, ii, cells, clamp, ip, im
    fractions = [dp_check,dp_fraction,0.5_wp*dp_fraction]
    h0 = y(4*nb+1); injection = exp(h0+0.5_wp*(y(1)+y(nb+1)))
    allocate(yp(n_state),ym(n_state))
    do j = 1, 3
      dh = h0*fractions(j)
      call load_state(y); h_center = h0+dh; call rotation_solver; call pack_state(yp)
      plus = [mass_0,mass]; call save_state(k,2*j-1,yp)
      call load_state(y); h_center = h0-dh; call rotation_solver; call pack_state(ym)
      minus = [mass_0,mass]; call save_state(k,2*j,ym)
      centered(:,j) = (plus-minus)/(2._wp*dh)
      forward = (plus-base)/dh; backward = (base-minus)/dh
      cells = 0; clamp = 0
      do ii = 1, n_fluid
        ip = count(log_h<=log(max(yp(4*nb+ii),enthalpy_min)))
        im = count(log_h<=log(max(ym(4*nb+ii),enthalpy_min)))
        if (ip /= im) cells = cells+1
        if ((yp(4*nb+ii)>enthalpy_min).neqv.(ym(4*nb+ii)>enthalpy_min)) clamp = clamp+1
      end do
      write(*,'(A,I2,7ES19.10,2I5)') 'SEQUENCE k, fraction, Mbprime, Mprime, firstlaw, forward_M, backward_M, E, cells, clamps ', &
        k,fractions(j),centered(:,j)/MSUN,(centered(2,j)-injection*centered(1,j))/MSUN, &
        forward(2)/MSUN,backward(2)/MSUN,injection,cells,clamp
      write(*,'(A,I2,3ES19.10)') 'ONE_SIDED_MB k, fraction, forward, backward ',k,fractions(j),forward(1)/MSUN,backward(1)/MSUN
    end do
    write(*,'(A,I2,4ES19.10)') 'C_SUMMARY k, matched_gap_1e-5, matched_gap_half, mixed_minus_matched, half_minus_full_Mprime ', &
      k,abs(centered(2,2)-injection*centered(1,2))/abs(centered(2,2)), &
      abs(centered(2,3)-injection*centered(1,3))/abs(centered(2,3)), &
      (centered(2,1)-centered(2,2))/MSUN,(centered(2,3)-centered(2,2))/MSUN
  end subroutine sequence_observation

  subroutine baryon_split(k, y, base)
    integer, intent(in) :: k
    real(wp), intent(in) :: y(:), base(2)
    real(wp), allocatable :: psi(:), de(:,:), dsfield(:,:), relabel(:,:), direction(:), probe(:)
    real(wp), allocatable :: yp(:), ym(:)
    real(wp) :: rd, rs, rr, radius_response, shift, plus(2), minus(2), family, directional
    real(wp) :: slope(SDIV,3), unused(SDIV), dn_grid(n_fluid), d2n(n_fluid)
    real(wp) :: density(n_fluid), response(n_fluid), sound(n_fluid), hprime(n_fluid)
    real(wp) :: geom(n_fluid), jac(n_fluid), relsrc(n_fluid), chain(n_fluid), gridpart(n_fluid)
    real(wp) :: metricprime(n_fluid), wgt(n_fluid), baryon(n_fluid), transport(n_fluid), integral(1)
    real(wp) :: ep, pp, factor, bare_mass, band_chain, band_grid, split_closure, state_gap
    integer :: b, ii, n, status, jlo, jhi
    logical :: band(n_fluid)
    type(dual) :: pd
    n = 3*SDIV+n_fluid
    allocate(dsfield(SDIV,4),relabel(SDIV,4),direction(n_state),probe(n_state),yp(n_state),ym(n_state))
    call read_state(k,3,yp,plus); call read_state(k,4,ym,minus)
    family = (plus(1)-minus(1))/(2._wp*dp_fraction*y(4*nb+1))/MSUN
    call load_state(y,.true.)
    call solve_radial_neutral(y,fd_eps,rd,psi,status,eulerian=de)
    if (status/=NEUTRAL_OK) error stop 'neutral solve rejected'
    radius_response = psi(n)
    dsfield = 0._wp; direction = 0._wp
    do b = 1, 3
      dsfield(:,b) = psi((b-1)*SDIV+1:b*SDIV)
      do ii = 1, MDIV
        direction((b-1)*nb+(ii-1)*SDIV+1:(b-1)*nb+ii*SDIV) = dsfield(:,b)
      end do
      call deriv_s_and_ss_1d(y((b-1)*nb+1:(b-1)*nb+SDIV),slope(:,b),unused)
    end do
    dsfield(1:n_fluid-1,4) = psi(3*SDIV+1:n-1)
    do ii = 1, MDIV
      direction(4*nb+(ii-1)*SDIV+1:4*nb+ii*SDIV) = dsfield(:,4)
    end do
    direction(n_state) = y(n_state)*radius_response
    call radial_baryon_compatibility(y,dsfield,rs,status)
    if (status/=NEUTRAL_OK) error stop 'fixed-s rows rejected'
    rs = rs+3._wp*radius_response*base(1)
    relabel = (de-dsfield)/radius_response
    call radial_baryon_compatibility(y,relabel,rr,status)
    if (status/=NEUTRAL_OK) error stop 'relabelling rows rejected'
    shift = dp_fraction*y(4*nb+1)
    probe = y+shift*direction; call load_state(probe,.true.); call mass_radius; plus = [mass_0,mass]
    probe = y-shift*direction; call load_state(probe,.true.); call mass_radius; minus = [mass_0,mass]
    directional = (plus(1)-minus(1))/(2._wp*shift)/MSUN
    call load_state(y,.true.); call mass_radius
    state_gap = (mass_0-base(1))/MSUN
    write(*,'(A,I2,8ES19.10)') 'D_SPLIT k, Rd, reference, directional, Rs, Rd-Rs, Rs-directional, directional-reference, a ', &
      k,rd/MSUN,family,directional,rs/MSUN,(rd-rs)/MSUN,rs/MSUN-directional,directional-family,radius_response
    write(*,'(A,I2,3ES19.10)') 'D_IDENTITY k, Rm/3-Mb, closure, H_reload_Mb_minus_saved ', &
      k,(rr/3._wp-base(1))/MSUN,((rd-rs)-radius_response*(rr-3._wp*base(1)))/MSUN,state_gap
    do ii = 1, n_fluid
      call pe_at_h(max(y(4*nb+ii),enthalpy_min),pp,ep,number_response=response(ii))
      density(ii) = n0_at_e(ep)*MB*KSCALE*C**2
      response(ii) = response(ii)*MB*KSCALE*C**2
      pd = p_at_e_dual(dual_var(ep)); sound(ii) = pd%der
    end do
    call deriv_s_and_ss_1d(density,dn_grid,d2n)
    call compute_effective_d01gaf_weights(s_gp(1:n_fluid),wgt)
    transport = s_gp(1:n_fluid)*(1._wp-s_gp(1:n_fluid))
    hprime = -0.5_wp*(slope(1:n_fluid,1)+slope(1:n_fluid,2))
    metricprime = 2._wp*slope(1:n_fluid,3)+0.5_wp*(slope(1:n_fluid,2)-slope(1:n_fluid,1))
    geom = exp(2._wp*y(2*nb+1:2*nb+n_fluid)+0.5_wp*(y(nb+1:nb+n_fluid)-y(1:n_fluid)))
    jac = y(n_state)**3*s_gp(1:n_fluid)**2/(1._wp-s_gp(1:n_fluid))**4
    factor = 4._wp*PI*sqrt(KAPPA)*C**2/G/MSUN
    baryon = factor*jac*geom*density
    relsrc = -factor*transport*jac*geom*(response*hprime+density*metricprime)
    chain = -factor*transport*jac*geom*(response*hprime-dn_grid)
    gridpart = -factor*transport*jac*geom*(dn_grid+density*metricprime)-3._wp*baryon
    bare_mass = sum(wgt*baryon)
    band = .false.
    do ii = 1, n_fluid
      jlo = max(1,ii-3); jhi = min(n_fluid,ii+3)
      band(ii) = y(4*nb+jlo)>=0.02551_wp.and.y(4*nb+jhi)<=0.02551_wp
    end do
    band_chain = sum(wgt*chain,mask=band); band_grid = sum(wgt*gridpart,mask=band)
    split_closure = rr/MSUN-3._wp*base(1)/MSUN-sum(wgt*(chain+gridpart))-3._wp*(bare_mass-base(1)/MSUN)
    write(*,'(A,I2,7ES19.10)') 'D_NODE_SUM k, Rm-3Mb, chain, grid_IBP, mass_rule, closure, surface_Rm, EOS_surface_dn ', &
      k,rr/MSUN-3._wp*base(1)/MSUN,sum(wgt*chain),sum(wgt*gridpart),3._wp*(bare_mass-base(1)/MSUN), &
      split_closure,wgt(n_fluid)*relsrc(n_fluid),response(n_fluid)
    write(*,'(A,I2,4ES19.10)') 'D_FEATURE_BAND k, chain_band, chain_elsewhere, grid_band, grid_elsewhere ', &
      k,band_chain,sum(wgt*chain)-band_chain,band_grid,sum(wgt*gridpart)-band_grid
    do ii = n_fluid-12, n_fluid
      write(*,'(A,2I4,7ES18.9,L2)') 'D_NODE k,i,H,cs2,n,chain_slope,grid_slope,weighted_chain,weighted_grid,feature ', &
        k,ii,y(4*nb+ii),sound(ii),density(ii),response(ii)*hprime(ii),dn_grid(ii),wgt(ii)*chain(ii),wgt(ii)*gridpart(ii),band(ii)
    end do
    if (k==1.and.trim(equation_of_state)=='MPA1') then
      write(*,'(A,2ES19.10)') 'TABLE_TAIL H_join, Gamma ',exp(log_h(1)),tail_gamma
      do ii = 5181, 5186
        write(*,'(A,2I6,4ES19.10)') 'TABLE_FEATURE file_lines,H_left,H_right,Gamma_secant,cs2_secant ', &
          ii+1,ii+2,exp(log_h(ii)),exp(log_h(ii+1)),(log_p(ii+1)-log_p(ii))/(log_n0(ii+1)-log_n0(ii)), &
          (exp(log_p(ii+1))-exp(log_p(ii)))/(exp(log_e(ii+1))-exp(log_e(ii)))
      end do
    end if
  end subroutine baryon_split

  ! Independent cell-and-EOS-knot quadrature; unlike the whole-ray production
  ! surface_fitted_quadrature, the narrow EOS feature is a panel boundary.
  subroutine cell_integrals(order, result, panel_count, sampled_s, sampled_w, sampled_state)
    integer, intent(in) :: order
    real(wp), intent(out) :: result(2)
    integer, intent(out) :: panel_count
    real(wp), allocatable, intent(out), optional :: sampled_s(:), sampled_w(:), sampled_state(:,:)
    real(wp) :: boundaries(num_tab+SDIV+2), gx(order), gw(order), lo, hi, hlo, hhi, guess, knot
    real(wp) :: rr, gg, aa, hh, pp, ep, nn, ss, weight, scale_down, factor
    integer :: ii, jj, kk, count_bounds
    call gauss_legendre(order,gx,gw)
    count_bounds = 1; boundaries(1) = 0._wp
    do ii = 1, n_fluid-1
      lo = s_gp(ii); hi = s_gp(ii+1)
      hlo = smooth_enthalpy(lo); hhi = smooth_enthalpy(hi)
      if (hhi>hlo+64._wp*epsilon(hlo)*max(1._wp,abs(hlo))) then
        write(*,'(A,I5,6ES24.15)') 'B_MONOTONICITY cell,lo,hi,Hlo,Hhi,rho_left,rho_right ', &
          ii,lo,hi,hlo,hhi,rho(ii,1),rho(ii+1,1)
        error stop 'nonmonotone enthalpy in quadrature'
      end if
      do jj = num_tab, 1, -1
        quadrature_h_target = exp(log_h(jj))
        if (quadrature_h_target<=hhi.or.quadrature_h_target>=hlo) cycle
        guess = lo+(hi-lo)*(hlo-quadrature_h_target)/(hlo-hhi)
        scale_down = 1.e6_wp
        if (lo>0._wp) scale_down = guess/lo
        call brent_core(guess,hi/guess,scale_down,0._wp,knot,enthalpy_residual,relative_tol=epsilon(1._wp))
        if (knot<lo-1.e-12_wp.or.knot>hi+1.e-12_wp) error stop 'EOS panel root outside cell'
        knot = max(lo,min(hi,knot))
        if (knot<=boundaries(count_bounds)) cycle
        count_bounds = count_bounds+1; boundaries(count_bounds) = knot
      end do
      if (hi>boundaries(count_bounds)) then
        count_bounds = count_bounds+1; boundaries(count_bounds) = hi
      end if
    end do
    panel_count = count_bounds-1
    if (present(sampled_s)) allocate(sampled_s(panel_count*order),sampled_w(panel_count*order),sampled_state(panel_count*order,5))
    factor = 4._wp*PI*sqrt(KAPPA)*C**2/G/MSUN*r_e**3
    result = 0._wp
    do ii = 1, panel_count
      lo = boundaries(ii); hi = boundaries(ii+1)
      do kk = 1, order
        ss = lo+(hi-lo)*gx(kk)
        call interp(s_gp,rho(:,1),SDIV,ss,rr)
        call interp(s_gp,gama(:,1),SDIV,ss,gg)
        call interp(s_gp,alpha(:,1),SDIV,ss,aa)
        hh = max(enthalpy_min,h_center+0.5_wp*(rho(1,1)+gama(1,1)-rr-gg))
        call pe_at_h(hh,pp,ep)
        nn = n0_at_e(ep)*MB*KSCALE*C**2
        if (present(sampled_s)) then
          jj = (ii-1)*order+kk
          sampled_s(jj) = ss; sampled_w(jj) = (hi-lo)*gw(kk)
          sampled_state(jj,:) = [rr,gg,aa,pp,ep]
        end if
        weight = factor*(hi-lo)*gw(kk)*ss**2/(1._wp-ss)**4
        result(1) = result(1)+weight*exp(2._wp*aa+0.5_wp*(gg-rr))*nn
        result(2) = result(2)+weight*exp(2._wp*aa+gg)*(ep+3._wp*pp)
      end do
    end do
  end subroutine cell_integrals

  real(wp) function smooth_enthalpy(ss) result(hh)
    real(wp), intent(in) :: ss
    real(wp) :: rr, gg
    call interp(s_gp,rho(:,1),SDIV,ss,rr)
    call interp(s_gp,gama(:,1),SDIV,ss,gg)
    hh = h_center+0.5_wp*(rho(1,1)+gama(1,1)-rr-gg)
  end function smooth_enthalpy

  subroutine enthalpy_residual(ss, residual)
    real(wp), intent(in) :: ss
    real(wp), intent(out) :: residual
    residual = smooth_enthalpy(ss)-quadrature_h_target
  end subroutine enthalpy_residual

  subroutine integral_observation(k)
    integer, intent(in) :: k
    real(wp) :: masses(2,3), coarse(2,3), refined(2,3), slopes(2), coarse_slopes(2), old_slopes(2), injection, dh
    real(wp) :: y(n_state), max_state_disagreement, h0
    integer :: j, state_id, panels
    do j = 1, 3
      state_id = 0
      if (j>1) state_id = j+1
      call read_state(k,state_id,y,masses(:,j))
      if (j==1) then
        injection = exp(y(4*nb+1)+0.5_wp*(y(1)+y(nb+1)))
        h0 = y(4*nb+1)
      end if
      call mass_radius
      max_state_disagreement = maxval(abs([mass_0,mass]-masses(:,j)))/MSUN
      call cell_integrals(8,coarse(:,j),panels)
      call cell_integrals(16,refined(:,j),panels)
      write(*,'(A,3I6,7ES19.10)') 'B_STATE k,id,panels,Mb,M,Mb_change,M_change,quad_Mb_change,quad_M_change,reload_error ', &
        k,state_id,panels,refined(:,j),refined(:,j)-masses(:,j)/MSUN,refined(:,j)-coarse(:,j),max_state_disagreement
      if (trim(equation_of_state)=='neutral_N1_K100') then
        if (maxval(abs(refined(:,j)-masses(:,j)/MSUN))>1.e-6_wp) error stop 'N1 integral calibration'
      end if
    end do
    dh = dp_fraction*h0
    old_slopes = (masses(:,2)-masses(:,3))/(2._wp*dh)/MSUN
    slopes = (refined(:,2)-refined(:,3))/(2._wp*dh)
    coarse_slopes = (coarse(:,2)-coarse(:,3))/(2._wp*dh)
    write(*,'(A,I3,8ES19.10)') 'B_SLOPES k,new_Mbprime,new_Mprime,new_firstlaw,new_gap,old_firstlaw,delta_Mbprime,delta_Mprime,quad_firstlaw_change ', &
      k,slopes,slopes(2)-injection*slopes(1),abs(slopes(2)-injection*slopes(1))/abs(slopes(2)), &
      old_slopes(2)-injection*old_slopes(1),slopes-old_slopes, &
      slopes(2)-injection*slopes(1)-(coarse_slopes(2)-injection*coarse_slopes(1))
  end subroutine integral_observation

  ! Continuous-kernel reference on independent source samples. The production
  ! green_rho/green_multipole accept only the global nodal grid/weights; the
  ! nodal replica below is checked against get_all_targets before off-grid use.
  subroutine green_from_samples(points, weights, source, queries, result)
    real(wp), intent(in) :: points(:), weights(:), source(:,:), queries(:)
    real(wp), intent(out) :: result(:,:)
    real(wp) :: ss, qq, kernel_rho, kernel_gamma, ratio
    integer :: ii, jj
    result = 0._wp
    do jj = 1, size(queries)
      qq = queries(jj)
      do ii = 1, size(points)
        ss = points(ii)
        if (ss==0._wp) cycle
        if (ss<qq) then
          ratio = (1._wp-qq)/qq
          kernel_rho = ratio/(1._wp-ss)**2
          kernel_gamma = ratio**2*ss/(1._wp-ss)**3
        else
          kernel_rho = 1._wp/(ss*(1._wp-ss)); kernel_gamma = kernel_rho
        end if
        result(jj,1) = result(jj,1)+weights(ii)*kernel_rho*source(ii,1)
        result(jj,2) = result(jj,2)+weights(ii)*kernel_gamma*source(ii,2)
      end do
    end do
  end subroutine green_from_samples

  subroutine sampled_matter_source(points, state, source)
    real(wp), intent(in) :: points(:), state(:,:)
    real(wp), intent(out) :: source(:,:)
    integer :: first, last, ii, ii_sample
    real(wp) :: ss
    ! Derivative-free part of the existing source body is precisely its matter
    ! part. Its equality to full-source minus vacuum-source is checked below.
    dg_s_cache = 0._wp; dg_m_cache = 0._wp; dr_s_cache = 0._wp; dr_m_cache = 0._wp
    dww_s_cache = 0._wp; dww_m_cache = 0._wp; ds_s_cache = 0._wp; ds_m_cache = 0._wp
    d2g_ss_cache = 0._wp; d2g_mm_cache = 0._wp
    Acoup4_cache = 1._wp; ww = 0._wp; omg = 0._wp; velocity_sq = 0._wp
    do first = 1, size(points), SDIV
      last = min(size(points),first+SDIV-1)
      do ii = 1, SDIV
        ii_sample = min(last,first+ii-1); ss = points(ii_sample)
        rho(ii,:) = state(ii_sample,1); gama(ii,:) = state(ii_sample,2); alpha(ii,:) = state(ii_sample,3)
        pressure(ii,:) = state(ii_sample,4); energy(ii,:) = state(ii_sample,5)
        e_gsm_cache(ii,:) = exp(0.5_wp*state(ii_sample,2))
        e_rsm_cache(ii,:) = exp(-state(ii_sample,1))
        e2alpha_r2_cache(ii,:) = exp(2._wp*state(ii_sample,3))*r_e**2
        s1_geom(ii) = ss*(1._wp-ss); s1_sq_geom(ii) = s1_geom(ii)**2
        s2_geom(ii) = (ss/(1._wp-ss))**2; sgp4_geom(ii) = ss**4
      end do
      call build_source_terms(r_e)
      source(first:last,1) = S_metric_rho(1:last-first+1,1)
      source(first:last,2) = S_metric_gama(1:last-first+1,1)
    end do
  end subroutine sampled_matter_source

  subroutine green_observation(k)
    integer, intent(in) :: k
    real(wp) :: y(n_state), masses(2,3), independent(2,3), adm(3), adm_corrected(3)
    real(wp) :: source_full(SDIV,2), source_matter(SDIV,2), node_state(SDIV,5), source_check(SDIV,2)
    real(wp) :: raw_grid(SDIV,2), raw_gauss(SDIV,2), corrections(SDIV,2,2), source_patch(2)
    real(wp) :: target_full(SDIV,MDIV,4), target_vacuum(SDIV,MDIV,4), native_error, extraction_error
    real(wp) :: factor, injection, h0, dh, angle_factor, mass_correction, crust_raw(SDIV,2), crust_correction(SDIV,2)
    real(wp) :: native_replica(SDIV,2), slopes(2), slope_adm, slope_corrected
    real(wp), allocatable :: qs(:), qw(:), qstate(:,:), qsource(:,:), weights_crust(:)
    real(wp) :: gx(16), gw(16), manufactured_source(16,2), manufactured_result(2,2), queries(2)
    integer :: j, state_id, order_id, order, panels, ii
    call gauss_legendre(16,gx,gw)
    gx = S_E*gx; gw = S_E*gw
    manufactured_source(:,1) = gx**2*(1._wp-gx)**2
    manufactured_source(:,2) = gx**2*(1._wp-gx)**3
    queries = [0._wp,S_E]
    call green_from_samples(gx,gw,manufactured_source,queries,manufactured_result)
    if (abs(manufactured_result(1,1)-(S_E**2/2._wp-S_E**3/3._wp))>1.e-13_wp.or. &
        abs(manufactured_result(2,1)-(1._wp-S_E)*S_E**2/3._wp)>1.e-13_wp.or. &
        abs(manufactured_result(2,2)-(1._wp-S_E)**2*S_E**2/4._wp)>1.e-13_wp) error stop 'manufactured Green kernel'
    write(*,'(A,3ES19.10)') 'A_MANUFACTURED center_rho,surface_rho,surface_gamma errors ', &
      manufactured_result(1,1)-(S_E**2/2._wp-S_E**3/3._wp), &
      manufactured_result(2,1)-(1._wp-S_E)*S_E**2/3._wp, &
      manufactured_result(2,2)-(1._wp-S_E)**2*S_E**2/4._wp
    do j = 1, 3
      state_id = 0
      if (j>1) state_id = j+1
      call read_state(k,state_id,y,masses(:,j))
      if (j==1) then
        h0 = y(4*nb+1); injection = exp(h0+0.5_wp*(y(1)+y(nb+1)))
      end if
      call allocate_workspace
      angle_factor = 2._wp/PI*sum(weighted_gama_basis(:,1))
      call get_all_targets(r_e,0._wp,target_full(:,:,1),target_full(:,:,2),target_full(:,:,3),target_full(:,:,4))
      source_full(:,1) = S_metric_rho(:,1); source_full(:,2) = S_metric_gama(:,1)
      node_state(:,1) = rho(:,1); node_state(:,2) = gama(:,1); node_state(:,3) = alpha(:,1)
      node_state(:,4) = pressure(:,1); node_state(:,5) = energy(:,1)
      energy = 0._wp; pressure = 0._wp
      call get_all_targets(r_e,0._wp,target_vacuum(:,:,1),target_vacuum(:,:,2),target_vacuum(:,:,3),target_vacuum(:,:,4))
      source_matter(:,1) = source_full(:,1)-S_metric_rho(:,1)
      source_matter(:,2) = source_full(:,2)-S_metric_gama(:,1)
      call green_from_samples(s_gp,radial_quad_weights,source_matter,s_gp,raw_grid)
      native_replica(:,1) = -raw_grid(:,1)/exp(0.5_wp*y(nb+1:nb+SDIV))
      native_replica(:,2) = -angle_factor*raw_grid(:,2)/exp(0.5_wp*y(nb+1:nb+SDIV))
      native_error = maxval(abs(native_replica-(target_full(:,1,1:2)-target_vacuum(:,1,1:2))))
      if (native_error>1.e-10_wp) error stop 'Green nodal replica differs from production'
      factor = 0.5_wp*r_e*sqrt(KAPPA)*C**2/G/MSUN
      adm(j) = factor*sum(radial_quad_weights*source_full(:,1)/(1._wp-s_gp)**2)
      call sampled_matter_source(s_gp,node_state,source_check)
      extraction_error = maxval(abs(source_check-source_matter))/maxval(abs(source_matter))
      if (extraction_error>1.e-10_wp) error stop 'matter extraction differs from production'
      do order_id = 1, 2
        order = 8*order_id
        call load_state(y,.true.)
        call cell_integrals(order,independent(:,j),panels,qs,qw,qstate)
        allocate(qsource(size(qs),2),weights_crust(size(qs)))
        call sampled_matter_source(qs,qstate,qsource)
        call green_from_samples(qs,qw,qsource,s_gp,raw_gauss)
        corrections(:,1,order_id) = -(raw_gauss(:,1)-raw_grid(:,1))/exp(0.5_wp*y(nb+1:nb+SDIV))
        corrections(:,2,order_id) = -angle_factor*(raw_gauss(:,2)-raw_grid(:,2))/exp(0.5_wp*y(nb+1:nb+SDIV))
        mass_correction = factor*(sum(qw*qsource(:,1)/(1._wp-qs)**2)- &
          sum(radial_quad_weights*source_matter(:,1)/(1._wp-s_gp)**2))
        if (order_id==2) then
          weights_crust = 0._wp
          where (qs>=s_gp(n_fluid-12)) weights_crust = qw
          call green_from_samples(qs,weights_crust,qsource,s_gp,crust_raw)
          block
            real(wp) :: wg(SDIV), node_crust(SDIV,2)
            wg = 0._wp; wg(n_fluid-12:) = radial_quad_weights(n_fluid-12:)
            call green_from_samples(s_gp,wg,source_matter,s_gp,node_crust)
            crust_correction(:,1) = -(crust_raw(:,1)-node_crust(:,1))/exp(0.5_wp*y(nb+1:nb+SDIV))
            crust_correction(:,2) = -angle_factor*(crust_raw(:,2)-node_crust(:,2))/exp(0.5_wp*y(nb+1:nb+SDIV))
          end block
        end if
        deallocate(qs,qw,qstate,qsource,weights_crust)
      end do
      adm_corrected(j) = adm(j)+mass_correction
      write(*,'(A,2I4,9ES19.10)') 'A_GREEN k,state,native_error,source_error,max_drho,max_dgamma,quad_change,ADM,ADM_delta,ADM_minus_Komar,crust_closure ', &
        k,state_id,native_error,extraction_error,maxval(abs(corrections(:,1,2))),maxval(abs(corrections(:,2,2))), &
        maxval(abs(corrections(:,:,2)-corrections(:,:,1))),adm(j),mass_correction,adm(j)-masses(2,j)/MSUN, &
        maxval(abs(corrections(:,:,2)-crust_correction))
      call deallocate_workspace
    end do
    dh = dp_fraction*h0
    slopes = (independent(:,2)-independent(:,3))/(2._wp*dh)
    slope_adm = (adm(2)-adm(3))/(2._wp*dh)
    slope_corrected = (adm_corrected(2)-adm_corrected(3))/(2._wp*dh)
    write(*,'(A,I3,6ES19.10)') 'A_FIRST_LAW k,ADMprime,corrected_ADMprime,independent_Mbprime,ADM_minus_E_Mb,corrected_minus_E_Mb,Komar_minus_E_Mb ', &
      k,slope_adm,slope_corrected,slopes(1),slope_adm-injection*slopes(1), &
      slope_corrected-injection*slopes(1),slopes(2)-injection*slopes(1)
  end subroutine green_observation
end program diagnose_m0_realistic
