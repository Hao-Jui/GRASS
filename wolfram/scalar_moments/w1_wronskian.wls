(* Wall budget 55 s. Verify the native convention, derivative jump, ODE and compact source. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];

verify["W1", 55, Module[{z, ell, grow, decay, operator, gaps, residuals, s, u, re, gam, phi, flat,
    compact, divergence, cross, checkZero},
  checkZero[values_] := testComparison[values, {0, 0, 0}, If[values === {0, 0, 0}, 0, 1],
    values === {0, 0, 0}];
  operator[f_] := z^2 D[f, {z, 2}] + 2 z D[f, z] - (z^2 + ell (ell + 1)) f;
  gaps = Flatten[Table[
    beginCase[<|"identity" -> {"growing ODE", "decaying ODE", "Wronskian jump"}, "ell" -> ell|>];
    grow = iExact[ell, z]; decay = kExact[ell, z];
    residuals = caseValue["residuals",
      Together /@ {operator[grow], operator[decay], z^2 (grow D[decay, z] - decay D[grow, z]) + 1}];
    checkZero[residuals];
    residuals,
    {ell, 0, 20, 2}]];
  beginCase[<|"identity" -> {"flat compact operator", "divergence expansion", "conjugation"},
    "s power" -> 1, "fields" -> {"gamma(s,u)", "phi(s,u)"}|>];
  gam = gammaField[s, u];
  phi = phiField[s, u];
  (* r/re=s/(1-s) and r d/dr=s(1-s) d/ds. *)
  flat[f_] := (1 - s)^2/re D[(s/(1 - s))^2 (1 - s)^2 re D[f, s], s] +
    D[(1 - u^2) D[f, u], u];
  compact = s (1 - s) D[s (1 - s) D[gam, s], s] +
    s (1 - s) D[gam, s] + D[(1 - u^2) D[gam, u], u];
  divergence = Exp[-gam] ((1 - s)^2 D[Exp[gam] s^2 D[phi, s], s] +
    D[Exp[gam] (1 - u^2) D[phi, u], u]);
  cross = s^2 (1 - s)^2 D[gam, s] D[phi, s] + (1 - u^2) D[gam, u] D[phi, u];
  residuals = caseValue["residuals", {
    Together[flat[gam] - compact],
    Simplify[divergence - flat[phi] - cross],
    Simplify[flat[Exp[gam/2] phi]/Exp[gam/2] - flat[phi] - cross -
      phi (compact/2 + (s^2 (1 - s)^2 D[gam, s]^2 + (1 - u^2) D[gam, u]^2)/4)]}];
  checkZero[residuals];
  gaps = Join[gaps, residuals];
  {If[AllTrue[gaps, # === 0 &], 0, 1], AllTrue[gaps, # === 0 &]}
]];
