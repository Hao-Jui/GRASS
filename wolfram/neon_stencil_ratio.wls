(* Pre-registered wall: 30 s.
   Identity: Exact Fourier symbol ratio of the 7-point 6th-order centered second difference
   (src/core/ope_eq_mod.f90:275-276) to the 3-point 2nd-order centered second difference,
   and exact optimal Richardson contraction factor for M_{r=1}^-1 M_{r=3}. *)

ClearAll["Global`*"];

(* Symbols for f(x_j) = exp(I j th), h = 1 *)
D2sym = Exp[-I th] - 2 + Exp[I th];
D6sym = (2 Exp[-3 I th] - 27 Exp[-2 I th] + 270 Exp[-I th] - 490
       + 270 Exp[I th] - 27 Exp[2 I th] + 2 Exp[3 I th])/180;

ratio = TrigReduce[Simplify[D6sym/D2sym]];
s = Sin[th/2]^2;
expected = 1 + 1/3 s + 8/45 s^2;

chkRatio = Simplify[TrigExpand[ratio - expected]] === 0;
rMin = expected /. th -> 0;
rMax = expected /. th -> Pi;
chkBounds = (rMin === 1) && (rMax === 68/45);

(* Optimal damped Richardson alpha = 2/(rMin + rMax) gives |1 - alpha*ratio| <= (rMax-rMin)/(rMax+rMin) *)
alphaOpt = 2/(rMin + rMax);
rhoRich = (rMax - rMin)/(rMax + rMin);
(* Optimal Chebyshev / GMRES asymptotic factor (sqrt(kappa)-1)/(sqrt(kappa)+1) *)
rhoCheb = (Sqrt[rMax/rMin] - 1)/(Sqrt[rMax/rMin] + 1);

chkRich = (alphaOpt === 90/113) && (rhoRich === 23/113);

Print["RATIO_FORMULA_EXACT: ", chkRatio];
Print["SPECTRUM_BOUNDS: [", rMin, ", ", rMax, "] (", N[rMax, 6], "), EXACT: ", chkBounds];
Print["OPTIMAL_ALPHA: ", alphaOpt, " RICHARDSON_RHO: ", rhoRich, " (", N[rhoRich, 6], ") CHEB_RHO: ", N[rhoCheb, 6]];

If[And[chkRatio, chkBounds, chkRich],
  Print["PASS"]; Exit[0],
  Print["FAIL"]; Exit[1]
];
