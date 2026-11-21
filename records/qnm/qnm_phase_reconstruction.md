# Record: phase reconstruction order test (sol high, 2026-11-21)

Dispatcher header: scratch-only measurement, no tracked source change. Numbers checked by the dispatcher against `logs/strict-f.log` and `logs/base-f.log` (ROOT/METRICS lines) and the patch. Relative links below point into the session scratch `l0fix/`, which is not kept.


**FAIL** · Strict F `1.399947814108 + 0.001452522491i` · complex-relative error `3.872815e-3` · imaginary fraction `1.037554e-3`.

Both strict bars were missed (error ≤ `5e-5`, imaginary fraction ≤ `1e-8`). Q1 selects the constrained monopole response. This measurement covers the specified nonrotating SLy_SRq model. [Design Q1](/Users/horay/ptmp/GRASS/records/qnm/qnm_l0_closure_design.md:29)

Both exports used dev HEAD `72bbd65e51cae08aff3bde95673ab274202442d1`. The brief named `05c118d`, and the intervening commit changed only `HANDOFF.md`. Checkout HEAD advanced to `6c37ea4` during the measurement. The EOS copies, strict background and units lines, and `Cont/checkTOV.dat` matched byte for byte. The strict donor used `7b3478128ac365f4792a64cb7f9e7147c3cf6daeadaf6baf1f7e65fc2b93df48` SLy_SRq, e_c = 2e15, nonrotating GR, 401×21, `SHOOT_2D`, `FIX2='neutral'`, tolerance `1e-12`, and 401×8 outgoing QNM with (8,0) trials.

## Changed lines

The [patch](intervention.patch) has the only source difference between the two exports. Original `src/qnm/quasiradial/displacement_qnm_mod.f90:533,540,544–545` moves the affine phase to each nonzero-weight stencil node. Original lines `12,595,599–601,715,719–728,790–796` switch pointwise reconstruction to the same weights and accumulate the phased native helicity coefficients before taking the frame at q. Node 1 retains the existing centre map with chi(0) = 1. The phase uses each stencil node's own radius.

Functions added · none. Reuse search `rg -n 'outgoing_factor\(|interp_stencil\(|call interp\(' src/qnm/quasiradial/displacement_qnm_mod.f90`. Existing interpolation and phase bodies are `toolkit_mod.f90:188–242` and `qnm_tensor_grid_mod.f90:159–170`. The same archived `production_root` driver was relinked in each export. The scratch identity option follows `tests/qnm/test_qnm_band_survey.f90:314–330`, uses a single equilibrium and the coefficient-form metric assembly for both routes, and checks exact Gram equality. The root polishes use the archived pointwise path and seed.

## Steps 1–4

| Step 1 | F omega | Complex-relative gap to base target | Nodes | Iterations | Status |
|---|---:|---:|---:|---:|---:|
| Base gate | 1.399947831144 + 0.001452534528i | 2.320759e-13 | 0 | 2 | 0, pass at 1e-9 |

| Step 2 omega | Relative Frobenius gap | Pointwise / affine status |
|---|---:|---:|
| 0.6 | 2.378578e-15 | 0 / 0 |
| 1.4 + 0.001i | 2.975393e-15 | 0 / 0 |
| 10.5 | 1.517930e-14 | 0 / 0 |

All three gaps passed the 1e-11 bar. The denominator was the pointwise Frobenius norm.

| Step 3 | F omega | Complex-relative error | Imaginary fraction | Nodes | Iterations | Status |
|---|---:|---:|---:|---:|---:|---:|
| Strict F | 1.399947814108 + 0.001452522491i | 3.872815e-3 | 1.037554e-3 | 0 | 2 | 0 |

Same-table OscillationTub F reference `1.405192439512`. [Reproduction record](../l0repro/qnm_l0_closure_repro.md)

| Step 4 | Re(F − base) | Im(F − base) |
|---|---:|---:|
| FAIL branch | −1.704e-8 | −1.204e-8 |

The first base attempt stopped before QNM at `sphere_mod.f90:217` because the archive lacked the `Cont/` output directory. Creating `Cont/` and `Res/` in the exports resolved the harness failure. The base gate then passed on its only completed polish. [Initial log](logs/base-f-missing-cont.log) · [Base](logs/base-f.log) · [Identity](logs/identity.log) · [Strict F](logs/strict-f.log)

## Resources

All commands ran serially via [locked.zsh](locked.zsh). Each export was built once with `cmake -B build -DCMAKE_BUILD_TYPE=Release` and `cmake --build build --target grass_lib -j 2`. Exact run and link commands are in the logs.

| Command log | Wall (s) | CPU (user + sys, s) | Peak RSS (bytes) |
|---|---:|---:|---:|
| [Base build](logs/base-build.log) | 33.85 | 35.42 + 8.42 | 337494016 |
| [Base link](logs/base-link.log) | 0.17 | 0.16 + 0.05 | 72499200 |
| [Base attempt before path fix](logs/base-f-missing-cont.log) | 0.30 | 0.14 + 0.01 | 9928704 |
| [Base F](logs/base-f.log) | 13.10 | 11.82 + 1.20 | 690503680 |
| [Intervention build](logs/intervention-build.log) | 33.03 | 34.56 + 7.95 | 336396288 |
| [Intervention link](logs/intervention-link.log) | 0.21 | 0.20 + 0.05 | 72712192 |
| [Three-frequency identity](logs/identity.log) | 14.30 | 13.22 + 0.86 | 3090350080 |
| [Strict F](logs/strict-f.log) | 12.58 | 11.39 + 1.15 | 690569216 |

The FAIL branch ended after the strict F polish. Loose-donor, H1–H3, and E1/E2 polishes were skipped. All changes are scratch-only. No tracked edit, commit, branch, or worktree.

## Intervention patch (scratch, not applied)

```diff
--- a/src/qnm/quasiradial/displacement_qnm_mod.f90
+++ b/src/qnm/quasiradial/displacement_qnm_mod.f90
@@ -9,7 +9,7 @@
   use precision_mod, only: wp
   use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE, NEUTRAL_LINEAR_FAILURE
   use lapack_interfaces_mod, only: zgemm
-  use toolkit_mod, only: interp, interp_stencil, n_order
+  use toolkit_mod, only: interp_stencil, n_order
   use stationary_metric_mod, only: stationary_point, prepare_point_geometry, circular_velocity, trace_reversed_stress
   use perturbation_grid_mod, only: surface_fitted_quadrature, uniform_background_enthalpy, field_jets, &
     angular_derivative_matrices, solve_block_system, block_row, block_sample_factor
@@ -530,19 +530,18 @@
     type(displacement_projection), intent(in) :: projection
     complex(wp), intent(in) :: lambda
     complex(wp), intent(out) :: matrix(:,:)
-    complex(wp) :: chi, column(setup%nt,10), scale
+    complex(wp) :: column(setup%nt,10), scale
     integer :: i, j, k, offset, node, index, n_mu
 
     n_mu = setup%grid%n_mu
     matrix = 0._wp
     do j = 1, n_mu
       do i = 1, setup%grid%n_s
-        chi = outgoing_factor(setup%x(i,j), setup%grid%r_e, setup%mass, lambda)
         column = projection%c0(:,:,i,j)+lambda*projection%c1(:,:,i,j)
         do offset = 1, size(projection%weights,1)
           if (projection%weights(offset,i,j) == 0._wp) cycle
-          scale = projection%weights(offset,i,j)*chi
           node = projection%first(i,j)+offset-1
+          scale = projection%weights(offset,i,j)*outgoing_factor(setup%grid%s(node), setup%grid%r_e, setup%mass, lambda)
           if (node == 1) then
             do k = 1, 10
               index = qnm_unknown_index(n_mu, setup%powers, k, node, j)
@@ -592,13 +591,14 @@
     type(block_row), pointer :: operator_terms(:,:)
     integer, allocatable, target :: local_first(:)
     integer, pointer :: block_first(:)
-    complex(wp) :: lambda, phase_lambda, frame(6,4,4,10), h(4,4), chi
+    complex(wp) :: lambda, phase_lambda, frame(6,4,4,10), h(4,4)
     complex(wp), parameter :: zero_h(4,4) = (0._wp, 0._wp)
     complex(wp) :: u_point(10)
     complex(wp) :: projection_column(setup%nt)
-    real(wp) :: nan, residual, local_rcond, local_isolation, density_weight, rr, re_part, im_part
-    real(wp) :: b_test(setup%nt), dj_test(setup%nt)
-    integer :: n_s, n_mu, nt, n, i, j, k, jj, index, band, n_factorizations
+    real(wp) :: nan, residual, local_rcond, local_isolation, density_weight, rr
+    real(wp) :: b_test(setup%nt), dj_test(setup%nt), weights(2*n_order+3)
+    complex(wp) :: phased_weights(2*n_order+3)
+    integer :: n_s, n_mu, nt, n, i, j, k, jj, index, band, n_factorizations, first, offset, node
     logical :: drop_metric, coefficient_path, finite, affine
 
     nan = ieee_value(1._wp, ieee_quiet_nan)
@@ -713,18 +713,30 @@
       do j = 1, n_mu
         do i = 1, n_s
           call quadrature_point(i, j)
+          if (.not. drop_metric) then
+            call interp_stencil(setup%grid%s, setup%x(i,j), first, weights)
+            do offset = 1, size(weights)
+              if (weights(offset) == 0._wp) cycle
+              node = first+offset-1
+              phased_weights(offset) = weights(offset)* &
+                outgoing_factor(setup%grid%s(node), setup%grid%r_e, setup%mass, phase_lambda)
+            end do
+          end if
           associate(maps => setup%quad_maps(i,j))
             b_test = -matmul(maps%displacement(1,:), setup%quad_xi(:,i,j,:))/maps%n
             dj_test = -matmul(maps%displacement(2,:), setup%quad_xi(:,i,j,:))
             do jj = 1, nt
               h = 0._wp
               if (.not. drop_metric) then
+                u_point = 0._wp
+                do offset = 1, size(weights)
+                  if (weights(offset) == 0._wp) cycle
+                  node = first+offset-1
+                  u_point = u_point+phased_weights(offset)*u_values(node,j,:,jj)
+                end do
                 do k = 1, 10
-                  call interp(setup%grid%s, real(u_values(:,j,k,jj), wp), n_s, setup%x(i,j), re_part)
-                  call interp(setup%grid%s, aimag(u_values(:,j,k,jj)), n_s, setup%x(i,j), im_part)
-                  h = h+cmplx(re_part, im_part, wp)*frame(1,:,:,k)
+                  h = h+u_point(k)*frame(1,:,:,k)
                 end do
-                h = chi*h
               end if
               call displacement_projection_column(setup, i, j, point, lambda, setup%quad_xi(:,i,j,jj), h, &
                 b_test, dj_test, projection_column, status)
@@ -787,12 +799,11 @@
       call displacement_grid_point(setup, i, j, point, density_weight)
     end subroutine grid_point
 
-    ! Geometry and state at quadrature node (i,j), with chi and the helicity frame there.
+    ! Geometry, state and helicity frame at quadrature node (i,j).
     subroutine quadrature_point(i, j)
       integer, intent(in) :: i, j
       call displacement_quadrature_point(setup, i, j, point, rr)
       if (drop_metric) return
-      chi = outgoing_factor(setup%x(i,j), setup%grid%r_e, setup%mass, phase_lambda)
       call helicity_frame_jets(rr, setup%grid%mu(j), frame)
     end subroutine quadrature_point
 
```
