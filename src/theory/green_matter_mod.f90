! Matter of the kept Green representation (green_evaluation_mod) at points: the uniform-rotation first integral of the
! evaluated fields (uniform_background_enthalpy) and the EOS there. This is a consistent evaluation of the fields,
! not the matter the cell rule integrated (the EOS at each cell's cubic of the nodal first integral, solver rays only).
! It sits above spin_updates_mod, which keeps barotropic_enthalpy beside update_eos_and_velocity.
module green_matter_mod
  use precision_mod, only: wp
  implicit none
  private
  public :: green_evaluate_matter

contains

  ! fields as green_evaluate; matter(k,1:5) = enthalpy, pressure, energy, rest-mass density n0 MB, v**2 with the
  ! conventions of the nodal state (update_eos_and_velocity): v**2 > 1 is 0; beyond s_e the enthalpy floor and no
  ! pressure or energy; the enthalpy clamped to the floor; rest mass only above it. NaN where the fields are.
  subroutine green_evaluate_matter(s, mu, fields, matter, status)
    use para_mod, only: s_e, enthalpy_min, MB, r_e
    use green_evaluation_mod, only: green_evaluate
    use perturbation_grid_mod, only: uniform_background_enthalpy
    use eos_mod, only: pe_at_h, n0_at_e
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    real(wp), intent(in) :: s(:), mu(:)
    real(wp), intent(out) :: fields(:,:), matter(:,:)
    integer, intent(out) :: status
    real(wp) :: h, p, e, v_sq
    integer :: k

    if (size(matter,1) /= size(s) .or. size(matter,2) /= 5) error stop 'green_evaluate_matter: shape mismatch'
    call green_evaluate(s, mu, fields, status)
    if (status == 1 .or. status == 2) return
    do k = 1, size(s)
      if (ieee_is_nan(fields(k,2))) then
        matter(k,:) = fields(k,2)
        cycle
      end if
      h = uniform_background_enthalpy(r_e*s(k)/(1._wp-s(k)), abs(mu(k)), fields(k,[2,1,3,4]), v_sq)
      if (v_sq > 1._wp) v_sq = 0._wp
      p = 0._wp; e = 0._wp
      if (s(k) > s_e) then
        h = enthalpy_min
      else
        if (.not. (h > enthalpy_min)) h = enthalpy_min
        call pe_at_h(h, p, e)
      end if
      matter(k,:) = [h, p, e, 0._wp, v_sq]
      if (h > enthalpy_min) matter(k,4) = n0_at_e(e)*MB
    end do
  end subroutine green_evaluate_matter
end module green_matter_mod
