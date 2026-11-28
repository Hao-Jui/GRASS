! Matter of the kept Green representation (green_evaluation_mod) at points: the rotation law solved at the point from
! the evaluated fields (uniform: Omega_e), the first integral there (uniform_background_enthalpy with the law's term)
! and the EOS. This is a consistent evaluation of the fields, not the matter the cell rule integrated (the EOS at each
! cell's cubic of the nodal first integral, solver rays only). It sits above spin_updates_mod, which keeps
! barotropic_enthalpy beside update_eos_and_velocity.
module green_matter_mod
  use precision_mod, only: wp
  implicit none
  private
  public :: green_evaluate_matter

contains

  ! fields as green_evaluate; matter(k,1:6) = enthalpy, pressure, energy, rest-mass density n0 MB, v**2 and the fluid's
  ! angular velocity, with the conventions of the nodal state (update_eos_and_velocity): v**2 > 1 is 0; beyond s_e the
  ! enthalpy floor and no pressure or energy; the enthalpy clamped to the floor; rest mass only above it. NaN where the
  ! fields are. Under a differential law the angular velocity is the law's root at the point, guessed from the nearest
  ! node; without a bracket it is that node's value (law_failures counts these). scalar: sphi and its s-derivative
  ! (green_evaluate), whose term B/4 (sphi**2 - sphi_c**2) the first integral carries.
  subroutine green_evaluate_matter(s, mu, fields, matter, status, law_failures, scalar)
    use para_mod, only: s_e, enthalpy_min, MB, r_e, Omega_e, Omega_c, solver_type, omg, s_gp, SDIV, has_scalar, &
      B_coup, sphi
    use para_mod, only: mu_nodes => mu
    use green_evaluation_mod, only: green_evaluate
    use perturbation_grid_mod, only: uniform_background_enthalpy
    use rotation_law_mod, only: rotation_law_enthalpy, law_specific_momentum, law_omega_c, ctx_exp2re2rho, &
      rotation_law_const_j, rotation_law_uryu
    use brent_mod, only: zbrent_rot
    use eos_mod, only: pe_at_h, n0_at_e
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    real(wp), intent(in) :: s(:), mu(:)
    real(wp), intent(out) :: fields(:,:), matter(:,:)
    integer, intent(out) :: status
    integer, intent(out), optional :: law_failures
    real(wp), intent(out), optional :: scalar(:,:)
    real(wp) :: h, p, e, v_sq, omega, omega_law, guess, F, mu_abs, point_scalar(size(s),2)
    integer :: k, node, ray, failures
    logical :: found

    if (size(matter,1) /= size(s) .or. size(matter,2) /= 6) error stop 'green_evaluate_matter: shape mismatch'
    failures = 0
    if (present(law_failures)) law_failures = 0
    call green_evaluate(s, mu, fields, status, scalar=point_scalar)
    if (present(scalar)) scalar = point_scalar
    if (status == 1 .or. status == 2) return
    ! The law's units are those of the iteration: angular velocities times r_e.
    law_omega_c = Omega_c*r_e
    do k = 1, size(s)
      if (ieee_is_nan(fields(k,2))) then
        matter(k,:) = fields(k,2)
        cycle
      end if
      mu_abs = abs(mu(k))
      omega = Omega_e
      if (trim(solver_type) /= "uniform") then
        node = min(SDIV, max(1, minloc(abs(s_gp-s(k)), 1)))
        ray = minloc(abs(mu_nodes-mu_abs), 1)
        guess = omg(node,ray)*r_e
        ctx_exp2re2rho = exp(2._wp*fields(k,1))
        ! A tolerance far below the nodal solves': the point's own root of the law.
        if (trim(solver_type) == "uryu") then
          call zbrent_rot(guess, r_e, fields(k,1), fields(k,4)*r_e, s(k), mu_abs, 1.e-13_wp*abs(guess), omega_law, &
            rotation_law_uryu, found)
        else
          call zbrent_rot(guess, r_e, fields(k,1), fields(k,4)*r_e, s(k), mu_abs, 1.e-13_wp*abs(guess), omega_law, &
            rotation_law_const_j, found)
        end if
        omega = omega_law/r_e
        if (.not. found) then
          failures = failures+1
          omega = guess/r_e
        end if
      end if
      h = uniform_background_enthalpy(r_e*s(k)/(1._wp-s(k)), mu_abs, fields(k,[2,1,3,4]), v_sq, omega)
      if (has_scalar) h = h+0.25_wp*B_coup*(point_scalar(k,1)**2-sphi(1,1)**2)
      F = 0._wp
      if (trim(solver_type) == "uryu") F = law_specific_momentum(omega*r_e, fields(k,4)*r_e, exp(2._wp*fields(k,1)), &
        s(k), mu_abs)
      h = rotation_law_enthalpy(h, omega*r_e, F)
      if (v_sq > 1._wp) v_sq = 0._wp
      p = 0._wp; e = 0._wp
      if (s(k) > s_e) then
        h = enthalpy_min
      else
        if (.not. (h > enthalpy_min)) h = enthalpy_min
        call pe_at_h(h, p, e)
      end if
      matter(k,:) = [h, p, e, 0._wp, v_sq, omega]
      if (h > enthalpy_min) matter(k,4) = n0_at_e(e)*MB
    end do
    if (present(law_failures)) law_failures = failures
  end subroutine green_evaluate_matter
end module green_matter_mod
