# Full-GR gauge: symbol and subsidiary system — 2026-11-15

Continuation of [G1 and run evidence](fullgr_gauge.md). Same notation and
scope; no explicit Einstein component or boundary condition is derived here.

## G2 — mixed-order symbol: PASS, with explicit fluid conditions

Fix finite m and omega; take a real nonzero meridional covector k_A.
Use derivative convention `partial_A -> k_A`, without a Fourier i.
`C=exp(2 alpha)>0`, `P=g^{AB}k_Ak_B=(k_r^2+k_theta^2/r^2)/C>0`.
In the script `cc0=mer[r,theta]=C`; an orthonormal meridional frame has
`k_x=k_r/sqrt(C)`, `k_y=k_theta/(r sqrt(C))`, hence P=k_x^2+k_y^2.

IL27–29 and Eq10 show delta T has at most one meridional derivative of h,V.
Eq30 has order2 in V and order2 in h through32. Directly extracting the
metric jets from the **imported** Eq10 body gives
`F_a^principal=(1/2) k_a h_uu`, `k_a=(0,k_r,k_theta,0)`, four zero residuals.
Thus the ordinary order2 fluid row is `H Q^{AB}k_Ak_B (V-h_uu/2)`.
There is no hidden order3 metric term in that row.

One valid Douglis–Nirenberg assignment is

| Object | Weight |
|---|---:|
| ten h columns | t_h=2 |
| V column | t_V=1 |
| ten reduced Einstein rows | s_E=0 |
| scalar IL30 row | s_fluid=1 |
| four Lorenz rows | s_C=-1 |

An entry's allowed order is s_row+t_column. In particular the order2 h
term in the scalar row is below its order3 allowance, while the order1 V
column in the Einstein rows remains principal. The square11-row symbol is

\[
 \mathsf P_{DN}(k)=
 \begin{pmatrix}
  -\tfrac12P\,\mathsf T&B(k)\\0&H Q^{AB}k_Ak_B
 \end{pmatrix},\qquad \mathsf T:h\mapsto\bar h.
\]

The matter column B(k) need not be computed: its value cannot change the
block-triangular determinant. Left-normalising the known invertible metric
block gives `Det[[I_10,b],[0,f]]-f=0` exactly for ten arbitrary entries of b.
Reuse the metric determinant `-P^10/1024` from
`m0_general_omega.md:180–182`, with the convention map in the first chunk:

\[
 \boxed{\det\mathsf P_{DN}(k)
       =-\frac{H}{1024}P^{10}Q^{AB}k_Ak_B.}
\]

This is a determinant of the square reduced bulk block, not of the
rectangular15-row constrained system. Lorenz must still be imposed.
For `G(k)z_ab=k_a z_b+k_b z_a`, exact matrix multiplication gives
`C(k)G(k)-P I_4=0` (16 zeros). Therefore all four Lorenz rows are independent
for **every** nonzero meridional k, including k_r=0 or k_theta=0. No radial
minor alone is being extrapolated to all directions. The metric/gauge
symbol remains independent of any ergosurface or the sign of g^{phi phi}.

In an orthonormal meridional frame the existing IL inverse yields

\[
 Q^{AB}=Q^{BA},\qquad \det Q_\perp=\frac{s}{D}=\frac{\Lambda}{s^2}.
\]

Both identities have exact zero remainders modulo the already verified IL33
integrability polynomial; no extra vorticity/pressure-gradient division.
In coordinates `det[Q^{AB}]=Lambda/(s^2 r^2 C^2)`.
The **local algebraic conditions**, without assigning their locations, are:

- The IL reconstruction chart requires finite smooth coefficients and
  H!=0, K!=0, s=sigma gamma!=0, D=det(M|u-perp)!=0.
  `D=s^3/Lambda` is the same inverse condition, not an additional equation.
- On that chart, the coupled meridional symbol loses rank exactly when
  `Q^{AB}k_Ak_B=0` for some nonzero real k (or if the regular metric/H
  assumptions fail). Four Lorenz rows remain rank4 there.
- For real frequency/background, Q_perp is real symmetric. It is definite
  iff Lambda>0, indefinite iff Lambda<0, using `det Q_perp=Lambda/s^2`.
  A negative-definite block is just as elliptic as a positive-definite one.
- For complex omega use the exact non-null condition on the complex
  quadratic form, not a real-sign/definiteness assertion. Nonzero det Q
  alone is insufficient: the form must have no nonzero **real** null k.
- With finite nonzero s,D, Lambda is finite nonzero. Lambda=0 is not an
  independent extra locus in this chart; D=0 corresponds to a pole of
  Lambda, and s=0 requires the singular-limit treatment owned by B.

For A=0 the explicitly checked scalar numerator is

\[
 Q(k,k)=\frac{s^2|k|^2-2(\omega^Ak_A)(\Omega^Bk_B)}
                  {s(s^2-2\Omega^a\omega_a)},\qquad
 \Lambda=\frac{s^2}{s^2-2\Omega^a\omega_a}.
\]

Here omega^a is IL vorticity, Omega^a the IL vector, distinct from omega and
the scalar angular velocity. IL33 makes the two meridional vectors parallel
when A=0. Where their common direction exists, the Q eigenvalues are1/s
along it and Lambda/s perpendicular to it; if either vector vanishes,
Q_perp=I/s and Lambda=1. This formula is not a scan over backgrounds.
For A!=0 the general determinant/complex quadratic-form criteria above
still hold; the barotropic numerator/eigenvalue specialisation does not.

General m changes the comoving coefficient s=gamma(omega+m Omega) and the
order0/1 Fourier/connection terms, including the IL31 antisymmetric-Q term.
It does **not** add a new meridional derivative or change the universal
metric determinant/rank. This statement fixes m while taking the meridional
symbol; it is not a simultaneous large-m characteristic limit.
There is no division by inertial-frame omega in the metric gauge. An
omega=0 mode with m!=0 can have s!=0; its IL denominators still need testing.

Falsifiers checked: loss of Lorenz row rank for an angular-only covector;
a surviving order3 metric-force term; failure of det Q_perp=s/D; dependence
of the triangular determinant on B. Exact residuals are zero. Indefinite Q
is explicitly retained as a fluid characteristic condition, not hidden by
the metric result. Counts alone prove neither solvability nor ellipticity.

ASSUMED (lane B): admissible regular patches and the treatment/position of
s=0, D=0, H=0, K=0 or a real-null meridional form in the target mode range.
The branch locations are UNVERIFIED here. No gauge alternative can be
justified merely by finding an intrinsic fluid characteristic outside a
specified target domain; G6 is not triggered by this conditional result.

Run4 validates the two explicit G2 assertions added at correctness review:
the arbitrary-column determinant factor and imported force-jet extraction.
Same all-groups command as chunk1, output `/tmp/grass_fullgr_gauge_run4.log`.
Estimate before launch: <0.25GiB from measured183MiB, cap4GiB; machine swap
2578.25MiB, latest Jetsam unchanged. PID63271, exit0, all G1–G5 pass.
Fresh geometry staged56663B, then deleted. Wall4.04s, time CPU3.04s,
time RSS189186048B, watchdog185MiB; kernel MaxMemoryUsed79392816B, swaps0.
All six G2 groups give exact scalar/vector/matrix zeros. This was final
assembled-driver validation after a code change, not another parameter run.
