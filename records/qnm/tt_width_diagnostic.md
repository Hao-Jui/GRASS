# Outgoing TT work at the native MPA1_SR F pole

This diagnostic asks where the spurious width enters the native pole. Damping readout is outside its scope.
[M] 2026-11-28 · archived GRASS 639defd native replay · 401 × 41 GREEN_CELL donor at each spin, receivers 401/801, 8 rays, trials (8,3), $M_b\simeq2M_\odot$.
[M] The χ=.025 anchor reproduced Im −13.835196/−6.339014 and the archived right-field gauge–constraint/TT ratios −253.66403/−31.95865 exactly as printed.

[D] Set $\omega_r=\Re\omega_p$, $N=y^\dagger S_\omega(\omega_p)x$, and $U_z$ to the phase-stripped outgoing envelope of the native metric response to trial $z$ at $\omega_r$.
[D] The real-axis identity $\operatorname{Im}_H S=(T_\infty EV)^\dagger W_\infty(T_\infty EV)$ gives the contribution $iK_J$. At first order $N\,\delta\omega_J=-i y^\dagger K_Jx$, so $\Gamma_J=-\Re[(\omega_r r_e^2/16)\sum_j w_j D_J(U_y,U_x)/N]$.
[D] $D_{\rm TT}(A,B)=\overline{A_{\rm TT}}:B_{\rm TT}$ uses both polarisations. $D_{\rm gc}=D_{\rm DeWitt}-D_{\rm TT}$, with $D_{\rm DeWitt}=\bar A_{ab}B^{ab}-\overline{\operatorname{tr} A}\operatorname{tr}B/2$. The $1/(32\pi)$ work current, $2\pi$ hemisphere measure, and $\lim r(1-s)=r_e$ fix the factor. Positive Im damps for $e^{i\omega t}$. [Work identity](im_fourterm_design.md#rotating-formulation-and-the-carrier-of-physical-damping) · [Normalisation](qnm_rotating_constrained_design.md#d3-work-returned-to-the-fluid)
[D] The registered bilinear form uses left field $U_y$ and right field $U_x$ on the same response graph. The right-field comparison uses $D_J(U_x,U_x)$ and $x^\dagger S_\omega x$. Both ratios are invariant to rescaling their eigenvectors. The remainder is defined as $\Gamma_{\rm pole}-\Gamma_{\rm TT}-\Gamma_{\rm gc}$.

[M] Endpoint widths in $10^{-9}$ code units. The last two columns use the right field alone. The calibrated references are from the design brief. [References](im_fourterm_design.md#predicted-error-against-physical-im)

| χ | Receiver | $\Gamma_{\rm pole}$ | $\Gamma_{\rm TT}$ | $\Gamma_{\rm gc}$ | Remainder | Calibrated | TT/calibrated | TT right | GC right |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.000 | 401 | -6.953394 | 2.87e-17 | -70906.843 | 70899.890 | 0 | — | 2.84e-17 | -83.596 |
| 0.000 | 801 | -0.649966 | 8.98e-17 | -70830.958 | 70830.308 | 0 | — | 8.89e-17 | -5.663 |
| 0.025 | 401 | -13.835196 | 0.696920 | -70874.367 | 70859.835 | 0.682145 | 1.02166 | 0.656605 | -166.562 |
| 0.025 | 801 | -6.339014 | 0.696784 | -70735.488 | 70728.452 | 0.682145 | 1.02146 | 0.656459 | -20.982 |
| 0.050 | 401 | -73.317246 | 11.159627 | -70656.449 | 70571.972 | 10.871219 | 1.02653 | 10.516631 | -283.415 |
| 0.050 | 801 | 0.873090 | 11.158397 | -70403.049 | 70392.763 | 10.871219 | 1.02642 | 10.515270 | -24.431 |
| 0.100 | 401 | 174.966716 | 179.166504 | -69028.894 | 69024.695 | 171.208541 | 1.04648 | 169.009439 | -70.125 |
| 0.100 | 801 | 172.647012 | 179.178529 | -68965.699 | 68959.168 | 171.208541 | 1.04655 | 169.021769 | -3.320 |
| 0.150 | 401 | 893.505086 | 912.281273 | -66397.017 | 66378.240 | 875.008113 | 1.04260 | 861.969854 | -35.634 |
| 0.150 | 801 | 876.590441 | 912.297646 | -66369.874 | 66334.167 | 875.008113 | 1.04262 | 861.986600 | -5.312 |

[M] **P1 passes.** All rotating $\Gamma_{\rm TT}$ are positive and within 4.66% of calibration. The right-field widths are 5.51–5.79% lower than the registered widths, still within 3.77% of calibration.
[M] **P2 passes to slow-rotation accuracy.** The three adjacent orders in $\Omega_e$ are 4.00687/4.02793/4.08063 at 401 and 4.00699/4.02819/4.08051 at 801. Maximum refinement change is 0.01947%.
[M] **P3 passes at numerical precision.** Sphere TT widths are $2.87\times10^{-26}$ and $8.98\times10^{-26}$ in code units, with native peak TT/full-envelope amplitude ratios $4.10\times10^{-13}$ and $8.71\times10^{-13}$.
[M] **P4 fails at both receivers.** At χ=.10 the TT–pole gaps are 4.200/6.532 against a native receiver change of 2.320. At χ=.15 the gaps are 18.776/35.707 against a change of 16.915.

[M] **Extraction.** Using the common vacuum shell $s\simeq.99$ ($r/r_e\simeq99$) in place of the endpoint raises rotating TT widths by 0.174–0.185% and multiplies $|\Gamma_{\rm gc}|$ by 9.29–9.58. The shell uses $[r(1-s)]^2$ in place of its limit $r_e^2$. The phase-stripped native radial-current check changes TT by at most 0.00304% at either cut across rotating cases.
[D] On a continued outgoing branch $h_{\rm TT}=a_{\rm TT}e^{-i\omega_r\phi}/r+O(r^{-2})$, so the exterior reaction has leading $-\partial_\phi h_{\rm TT}=+i\omega_r h_{\rm TT}+O(r^{-2})$. The leading traction sets the work and its sign. Additional traction terms are subleading on that branch. Manufactured incoming data reverse the leading sign.

[M] **Attribution.** Relative to χ=0, the registered GC changes by +32.48/+95.47 at χ=.025 and +250.39/+427.91 at χ=.05 (401/801). The corresponding changes in $\Gamma_{\rm pole}-\Gamma_{\rm TT}$ are −7.58/−6.39 and −77.52/−9.64. The remainder supplies the negative increments in this split.
[C] The TT signal supports the low-spin calibration. The raw gauge–constraint work and remainder almost cancel, even on the sphere. Their size, dependence on the left field, and radius sensitivity defeat an attribution of the native low-spin error to the boundary from this split.
[C] Unchecked: exact discrete Green pairing, the full finite-radius normal traction, independent rotating retarded continuation, and localization of the cancelling remainder. The split tests the continuum work form on native fields. Its residual alone cannot distinguish an interior defect from a boundary or projection mismatch.

[TSV](tt_width_diagnostic.tsv) · [Scratch evidence, controls and replay](tt_width_diagnostic_evidence.tar.zst) · [MD5](tt_width_diagnostic_evidence.md5)
