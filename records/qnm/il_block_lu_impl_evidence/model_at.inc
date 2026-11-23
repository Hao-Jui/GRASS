  subroutine model_at(energy_cgs, ratio)
    real(wp), intent(in) :: energy_cgs, ratio
    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
    r_ratio = 1._wp
    call sphere
    call rotation_solver
    rho0 = rho; gama0 = gama; alpha0 = alpha; ww0 = ww; enthalpy0 = enthalpy; omg0 = omg
    r_e0 = r_e; h_center0 = h_center
    call background(ratio)
  end subroutine model_at

  subroutine background(ratio)
    real(wp), intent(in) :: ratio
    rho = rho0; gama = gama0; alpha = alpha0; ww = ww0; enthalpy = enthalpy0; omg = omg0
    r_e = r_e0; h_center = h_center0
    r_ratio = ratio
    if (ratio < 1._wp) call rotation_solver
  end subroutine background
