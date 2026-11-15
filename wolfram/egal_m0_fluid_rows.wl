(* Pointwise reference values for the axisymmetric fluid rows evaluated by
   src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90. From repository root:
   /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
     wolfram/egal_m0_fluid_rows.wl <section>
   Sections (one fresh kernel each, 600 s wall): known, neutral, discriminator, edge.
   Each rewrites its own marked block of tests/reference/axisymmetric_fluid_rows.ref.
   Record rows: records/qnm/m0_general_omega.md:110-131 (baryon row divided by
   u^t sqrt(-g)). Paper rows: ~/ptmp/Manuscript/GRASS/main.tex:118-131,409-428,507,
   717-748. Manufactured backgrounds are Taylor polynomials in x=r, y=theta about
   the point with dyadic coefficients (exact in binary); derived inputs are rounded
   to double here and the reference is evaluated on the rounded values. *)
$HistoryLength = 0;
ClearAll["Global`*"];
section = Last[$ScriptCommandLine];
If[! MemberQ[{"known", "neutral", "discriminator", "edge"}, section],
  Print["USAGE: egal_m0_fluid_rows.wl known|neutral|discriminator|edge"]; Exit[2]];
Print["SECTION=", section, " KERNEL_PID=", $ProcessID];
started = AbsoluteTime[];
refPath = FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName]], "tests", "reference",
  "axisymmetric_fluid_rows.ref"}];
prec = 40;
layout = "# r mu potentials(4,6) background(3,3) cs2 Re(s) Im(s) kind h(re/im,4,4,jet3) " <>
  "delta_potentials(4,3) fluid(re/im,7,jet3) rows(re/im,7); Fortran column-major order; " <>
  "kind 1 uses h, kind 2 builds h from delta_potentials";

taylor2[c_, p_] := c[[1]] + c[[2]] (x - p[[1]]) + c[[3]] (y - p[[2]]) + c[[4]] (x - p[[1]])^2/2 +
  c[[5]] (x - p[[1]]) (y - p[[2]]) + c[[6]] (y - p[[2]])^2/2;
taylor1[c_, p_] := c[[1]] + c[[2]] (x - p[[1]]) + c[[3]] (y - p[[2]]);
jets[f_, p_] := N[{f, D[f, x], D[f, y]} /. {x -> p[[1]], y -> p[[2]]}, prec];
atPoint[f_, p_] := N[f /. {x -> p[[1]], y -> p[[2]]}, prec];
toDouble[v_] := Rationalize[N[Re[N[v, prec]]], 0] + I Rationalize[N[Im[N[v, prec]]], 0];
dyadic[span_] := RandomInteger[{-span, span}]/64;
cdyadic[span_] := (RandomInteger[{-span, span}] + I RandomInteger[{-span, span}])/64;
fmt[v_] := Module[{w = N[v, 30], d, e},
  If[w == 0, "0.0", {d, e} = RealDigits[Abs[w], 10, 22];
    StringJoin[If[w < 0, "-", ""], "0.", IntegerString /@ d, "e", ToString[e]]]];
reim[list_] := Flatten[{Re[#], Im[#]} & /@ Flatten[{list}]];

(* main.tex:107-112 = record :75-76; coordinates (t, r, theta, phi). *)
metric[q_] := Module[{aa = Exp[q[[1]] + q[[2]]], bb = Exp[q[[1]] - q[[2]]] x^2 Sin[y]^2,
    cc = Exp[2 q[[3]]], w = q[[4]]},
  {{-aa + w^2 bb, 0, 0, -w bb}, {0, cc, 0, 0}, {0, 0, x^2 cc, 0}, {-w bb, 0, 0, bb}}];

(* Record rows, records/qnm/m0_general_omega.md line numbers per definition. *)
recordRows[g_, k_, s_, {n_, hh_, rot_}, cs2_, {xr_, xth_, vr_, vth_, drot_, dn_, dh_}, dropFlux_] :=
 Module[{ut, u, uc, huu, ktr, duu, du, duc, jj, en, dq, dj, de, rootg, beta, dbeta, flux},
  ut = (-(g[[1, 1]] + 2 rot g[[1, 4]] + rot^2 g[[4, 4]]))^(-1/2); (* :77-78 *)
  u = ut {1, 0, 0, rot}; uc = g.u;
  huu = u.k.u; ktr = Tr[Inverse[g].k]; (* :85-87, :110 *)
  duu = huu/2 + ut uc[[4]] drot; (* :112 *)
  du = {ut duu, ut vr, ut vth, rot ut duu + ut drot}; (* :113 *)
  duc = g.du + k.u; (* :114 *)
  jj = hh uc[[4]]; en = hh/ut; (* :118 *)
  dq = dh uc + hh duc; dj = dq[[4]]; (* :119 *)
  de = dh/ut - en duu; (* :120 *)
  rootg = Sqrt[-Det[g]]; beta = n ut rootg; (* :121 *)
  dbeta = ut rootg dn + beta (duu + ktr/2); (* :122 *)
  flux = If[dropFlux, 0, D[beta xr, x] + D[beta xth, y]];
  {vr - s xr, vth - s xth, (dbeta + flux)/(ut rootg), dj + xr D[jj, x] + xth D[jj, y], (* :126-128 *)
   s dq[[2]] + D[de, x] + jj D[drot, x] + dj D[rot, x], (* :129-130 *)
   s dq[[3]] + D[de, y] + jj D[drot, y] + dj D[rot, y],
   n dh - hh cs2 dn}]; (* :131, p_n = h c_s^2 (m0_general_omega_survey.md:65) *)

(* Paper quantities, main.tex line numbers per definition; uniform rotation. *)
paperFlow[q_, rot_] := Module[{vv = (rot - q[[4]]) x Sin[y] Exp[-q[[2]]]},
  {1/(Exp[(q[[1]] + q[[2]])/2] Sqrt[1 - vv^2]), (* :118-124 *)
   Exp[(q[[1]] - q[[2]])/2] x Sin[y] vv/Sqrt[1 - vv^2]}]; (* :127-131 *)
paperRows[q_, dq_, {n_, hh_, rot_}, cs2_, up_, drot_, {zr_, zth_}] :=
 Module[{ut, uphi, aa, bb, calH, calT, dlnut, duphi, f, rootg},
  {ut, uphi} = paperFlow[q, rot];
  aa = Exp[q[[1]] + q[[2]]]; bb = Exp[q[[1]] - q[[2]]] x^2 Sin[y]^2; (* :425-428 *)
  calH = ut^2 (-aa (dq[[1]] + dq[[2]]) + bb (rot - q[[4]])^2 (dq[[1]] - dq[[2]]) -
    2 bb (rot - q[[4]]) dq[[4]]); calT = 2 (dq[[1]] + 2 dq[[3]]); (* :717-722 *)
  dlnut = calH/2 + ut uphi drot; (* :724-726 *)
  duphi = uphi (dlnut + dq[[1]] - dq[[2]]) + ut bb (drot - dq[[4]]); (* :727-728 *)
  f = up + calH/2; (* :409-411 *)
  rootg = Exp[q[[1]] + 2 q[[3]]] x^2 Sin[y]; (* :507 *)
  <|"euler" -> {D[up, x] - drot D[ut uphi, x], D[up, y] - drot D[ut uphi, y]}, (* :733-735 *)
    "baryon" -> f/cs2 + dlnut + calT/2 + (D[n ut rootg zr, x] + D[n ut rootg zth, y])/(n ut rootg), (* :738-743 *)
    "angular" -> hh (f uphi + duphi) + zr D[hh uphi, x] + zth D[hh uphi, y], (* :745-748 *)
    "f" -> f, "ut" -> ut, "bb" -> bb|>];

caseLine[p_, pc_, bj_, cs2_, s_, kind_, kj_, dpc_, fj_, rows_] := StringRiffle[fmt /@ Join[
  {p[[1]], Cos[p[[2]]]}, Flatten[Transpose[pc]], Flatten[Transpose[bj]], {cs2, Re[s], Im[s], kind},
  reim[Table[kj[[c, a, b]], {c, 3}, {b, 4}, {a, 4}]], Flatten[Transpose[dpc]],
  reim[Transpose[fj]], reim[rows]], " "];
writeBlock[name_, body_] := Module[{lines, start, stop, block},
  lines = If[FileExistsQ[refPath], ReadList[refPath, String], {}];
  block = Join[{"# begin " <> name, layout}, body, {"# end " <> name}];
  start = FirstPosition[lines, "# begin " <> name, Missing[], {1}];
  If[MissingQ[start], lines = Join[lines, block],
    stop = FirstPosition[lines, "# end " <> name, Missing[], {1}];
    lines = Join[lines[[;; start[[1]] - 1]], block, lines[[stop[[1]] + 1 ;;]]]];
  Export[refPath, StringRiffle[lines, "\n"] <> "\n", "String"];
  Print["BLOCK=", name, " CASES=", Length[body]]];
timelike[g_, rot_, p_] := Module[{d = atPoint[-(g[[1, 1]] + 2 rot g[[1, 4]] + rot^2 g[[4, 4]]), p]},
  If[! (d > 0), Print["NOT_TIMELIKE ", d]; Exit[1]]];

(* Generic rotating background (non-equilibrium), general complex metric perturbation. *)
genericCase[seed_, nScale_, cs2Value_, dropFlux_] := Module[{p, pc, q, g, rot, bc, bg, cs2, s, kc, k, fc, fl, rows},
  SeedRandom[seed, Method -> "MersenneTwister"];
  p = {RandomInteger[{48, 96}]/64, ArcCos[RandomInteger[{-48, 48}]/64]};
  pc = Table[dyadic[16], {4}, {6}]; pc[[4, 1]] = RandomInteger[{2, 6}]/64;
  q = taylor2[#, p] & /@ pc; g = metric[q];
  bc = {{RandomInteger[{32, 64}]/64 nScale, dyadic[32], dyadic[32]},
    {RandomInteger[{64, 96}]/64, dyadic[32], dyadic[32]}, {RandomInteger[{10, 24}]/64, dyadic[16], dyadic[16]}};
  bg = taylor1[#, p] & /@ bc; rot = bg[[3]]; timelike[g, rot, p];
  cs2 = If[cs2Value === Automatic, RandomInteger[{8, 32}]/64, cs2Value];
  s = cdyadic[32];
  kc = Table[cdyadic[32], {10}, {3}];
  k = Normal[SymmetrizedArray[Thread[{{1, 1}, {1, 2}, {1, 3}, {1, 4}, {2, 2}, {2, 3}, {2, 4}, {3, 3},
    {3, 4}, {4, 4}} -> (taylor1[#, p] & /@ kc)], {4, 4}, Symmetric[{1, 2}]]];
  fc = Table[cdyadic[32], {7}, {3}]; fl = taylor1[#, p] & /@ fc;
  rows = atPoint[recordRows[g, k, s, bg, cs2, fl, dropFlux], p];
  caseLine[p, pc, bc, cs2, s, 1, Partition[#, 4] & /@ Transpose[jets[#, p] & /@ Flatten[k]],
    0 pc[[All, 1 ;; 3]], fc, rows]];

(* Equilibrium-consistent uniform rotation: h/u^t constant (main.tex:153-158). *)
neutralCase[seed_, rotating_] := Module[{p, pc, q, dpc, dq, rot, ut, uphi, hh, nc, n, cs2, upc, up, drc, drot,
    zc, z, vv, paper, f, kmat, bc, fc, en, rows, closed},
  SeedRandom[seed, Method -> "MersenneTwister"];
  p = {RandomInteger[{48, 96}]/64, ArcCos[RandomInteger[{-48, 48}]/64]};
  pc = Table[dyadic[16], {4}, {6}];
  If[rotating, pc[[4, 1]] = RandomInteger[{2, 6}]/64, pc[[4]] = ConstantArray[0, 6]];
  q = taylor2[#, p] & /@ pc;
  dpc = Table[dyadic[32], {4}, {3}]; dpc[[4, 1]] = RandomInteger[{8, 24}]/64;
  dq = taylor1[#, p] & /@ dpc;
  rot = If[rotating, RandomInteger[{10, 24}]/64, 0]; timelike[metric[q], rot, p];
  {ut, uphi} = paperFlow[q, rot];
  hh = (RandomInteger[{64, 96}]/64) ut/atPoint[ut, p];
  nc = {RandomInteger[{32, 64}]/64, dyadic[32], dyadic[32]}; n = taylor1[nc, p];
  cs2 = RandomInteger[{8, 32}]/64;
  upc = {dyadic[32], dyadic[32], dyadic[32]}; up = taylor1[upc, p];
  drc = {dyadic[32], dyadic[32], dyadic[32]}; drot = taylor1[drc, p];
  zc = Table[dyadic[32], {2}, {3}]; z = taylor1[#, p] & /@ zc;
  vv = {dyadic[32], dyadic[32]};
  paper = paperRows[q, dq, {n, hh, rot}, cs2, up, drot, z];
  f = paper["f"];
  kmat = D[metric[q + eps dq], eps] /. eps -> 0;
  bc = {nc, Map[toDouble, jets[hh, p]], {rot, 0, 0}};
  fc = Join[zc, {{vv[[1]], 0, 0}, {vv[[2]], 0, 0}}, {drc}, Map[toDouble, {jets[n f/cs2, p], jets[hh f, p]}, {2}]];
  en = atPoint[hh/ut, p];
  rows = {vv[[1]], vv[[2]], atPoint[n paper["baryon"], p], atPoint[paper["angular"], p],
    en atPoint[paper["euler"][[1]], p], en atPoint[paper["euler"][[2]], p], 0};
  If[! rotating,
    (* Brief's nonrotating reductions: Delta j = h u^t B (dOmega - domega), Euler = E d_A U. *)
    closed = atPoint[hh ut paper["bb"] (drot - dq[[4]]), p];
    If[Abs[rows[[4]] - closed] > 10^-30 || Max[Abs[rows[[5 ;; 6]] - en upc[[2 ;; 3]]]] > 10^-30,
      Print["NONROTATING_REDUCTION=FAIL"]; Exit[1]];
    Print["NONROTATING_REDUCTION=PASS"]; rows[[4]] = closed; rows[[5 ;; 6]] = en upc[[2 ;; 3]]];
  caseLine[p, pc, bc, cs2, 0, 2, Partition[#, 4] & /@ Map[toDouble, Transpose[jets[#, p] & /@ Flatten[kmat]], {2}],
    dpc, fc, rows]];

body = Switch[section,
  "known", Table[genericCase[100 + i, 1, Automatic, False], {i, 3}],
  "neutral", Table[neutralCase[200 + i, True], {i, 2}],
  "discriminator", Table[genericCase[100 + i, 1, Automatic, True], {i, 3}],
  "edge", {neutralCase[300, False], genericCase[301, 2^-40, 2^-20, False]}];
writeBlock[section, body];
Print["WALL_SECONDS=", Round[AbsoluteTime[] - started, 0.01]];
