(* green_jets W1 (2026-11-26, base 5178af0): radial jets of the cell rule's two-sided Green form,
   src/theory/green_evaluation_mod.f90:2-7, cell_green_mod.f90:210-225.
   D = I + O, I = r^-p Int_0^r t^(p+1) S dt, O = r^q Int_r^b t^(1-q) S dt (S the reduced source, b = r(SMAX)).
   Identities: D' = (-p I + q O)/r; D'' = (p(p+1) I + q(q-1) O)/r^2 - (p+q) S; the ODE they imply;
   the s and physical-r chain rules of the evaluator; the centre limit for each route's lowest multipole.
   Wall: 60 s per section; run only through Formosa developer/wolfram_run.sh -m 4. *)
$HistoryLength = 0;

SetAttributes[verifyIdentity, HoldRest];
verifyIdentity[label_String, wallSeconds_Integer, residuals_] := Module[{result},
  result = TimeConstrained[Check[residuals, $Failed], wallSeconds, $Aborted];
  ClearSystemCache[];
  Which[
    result === $Aborted, Print["FAIL ", label, " (timeout)"]; Exit[1],
    result === $Failed, Print["FAIL ", label, " (evaluation message)"]; Exit[1],
    VectorQ[result, Function[residual, residual === 0]], Print["PASS ", label],
    True, Print["FAIL ", label, " residuals: ", InputForm[Short[result, 5]]]; Exit[1]
  ]
];

inner[r_] := r^-p Integrate[t^(p + 1) S[t], {t, 0, r}];
outer[r_] := r^q Integrate[t^(1 - q) S[t], {t, r, b}];
green[r_] := inner[r] + outer[r];

verifyIdentity["(1) D' = (-p I + q O)/r: the source terms cancel", 60,
  {Simplify[D[green[r], r] - (-p inner[r] + q outer[r])/r, r > 0]}];

verifyIdentity["(2) D'' = (p(p+1) I + q(q-1) O)/r^2 - (p+q) S(r)", 60,
  {Simplify[D[green[r], {r, 2}] - ((p (p + 1) inner[r] + q (q - 1) outer[r])/r^2 - (p + q) S[r]), r > 0]}];

verifyIdentity["(3) r^2 D'' + (1+p-q) r D' - p q D = -(p+q) r^2 S", 60,
  {Simplify[r^2 D[green[r], {r, 2}] + (1 + p - q) r D[green[r], r] - p q green[r] + (p + q) r^2 S[r], r > 0]}];

(* The evaluator's compactified radius rhat = s/(1-s) and the physical R = r_e s/(1-s). *)
verifyIdentity["(4) d/ds and d2/ds2 of f(s/(1-s))", 60,
  {Simplify[D[f[s/(1 - s)], s] - Derivative[1][f][s/(1 - s)]/(1 - s)^2],
   Simplify[D[f[s/(1 - s)], {s, 2}] -
     (Derivative[2][f][s/(1 - s)]/(1 - s)^4 + 2 Derivative[1][f][s/(1 - s)]/(1 - s)^3)]}];

verifyIdentity["(5) d/dR, d2/dR2 from d/ds (radial_derivative_matrices form)", 60,
  Module[{g, sOfR},
    sOfR = R/(re + R); g = F[sOfR];
    {Simplify[D[g, R] - ((1 - s)^2/re Derivative[1][F][s] /. s -> sOfR), re > 0 && R > 0],
     Simplify[D[g, {R, 2}] - (((1 - s)^2/re)^2 Derivative[2][F][s] - 2 (1 - s)^3/re^2 Derivative[1][F][s] /.
       s -> sOfR), re > 0 && R > 0]}]];

(* Centre: the lowest multipole of each route (rho n=0, gama n=1, omega n=1, psi n=1; and q = 2 rows rho n=1,
   gama n=2, omega n=2) with a polynomial source. D'' has a finite limit at r -> 0 iff S(0) = 0 whenever q = 2. *)
centreLimit[pp_, qq_, src_] := Module[{dd},
  dd = (pp (pp + 1) r^-pp Integrate[t^(pp + 1) src, {t, 0, r}] +
        qq (qq - 1) r^qq Integrate[t^(1 - qq) src, {t, r, 1}])/r^2 - (pp + qq) (src /. t -> r);
  Limit[dd, r -> 0, Direction -> "FromAbove"]];
verifyIdentity["(6) centre limits finite for regular sources (S(0) = 0 on q = 2 rows)", 60,
  Module[{regular = c1 t + c2 t^2, general = c0 + c1 t + c2 t^2, rows},
    rows = {{1, 0, general}, {2, 0, general}, {3, 0, general}, {2, 2, regular}, {3, 2, regular},
      {4, 2, regular}, {5, 2, regular}};
    Boole[!FreeQ[#, Infinity | DirectedInfinity | Indeterminate]] & /@
      (centreLimit @@@ rows)]];

verifyIdentity["(7) a q = 2 row with S(0) /= 0 has a log-divergent D'' (wrong variant must fail)", 60,
  {Boole[FreeQ[centreLimit[2, 2, c0 + c1 t] /. {c0 -> 1, c1 -> 0}, Infinity | DirectedInfinity]]}];

Print["ALL PASS green_second_derivative"];
