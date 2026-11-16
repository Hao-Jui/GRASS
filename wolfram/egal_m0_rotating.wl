(* Exact identities behind the rotating m=0 neutral solver (records/neutral/m0_rotating.md).
   From repository root:
   /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 2 wolfram/egal_m0_rotating.wl A
   Replace A by B or C. One fresh kernel per identity, 600 s wall limit.
   Circular metric block (a,b,c) = (g_tt, g_tphi, g_phiphi) on meridional coordinates (x,y);
   uniform background rotation om0, first integral h = e0 u^t (e0 = E constant);
   metric perturbation entering u only through (htt, htp, hpp). *)
$HistoryLength = 0;
ClearAll["Global`*"];
identity = Last[$ScriptCommandLine];
If[! MemberQ[{"A", "B", "C"}, identity],
  Print["USAGE: egal_m0_rotating.wl A|B|C"]; Exit[2]];
Print["IDENTITY=", identity, " KERNEL_PID=", $ProcessID];
started = AbsoluteTime[];
zeros = <||>;
counterterms = <||>;
coords = {x, y};
den[a_, b_, c_, w_] := -a - 2 w b - w^2 c;
ut = 1/Sqrt[den[aa[x,y], bb[x,y], cc[x,y], om0]];
uphi = ut (bb[x,y] + om0 cc[x,y]);
hb = e0 ut;
jb = hb uphi;
fb = ut uphi;
(* Exact perturbed u^t, u_phi and j; eps-derivatives give the linear rows of
   axisymmetric_fluid_rows_mod.f90:62-70. *)
utP = 1/Sqrt[den[aa[x,y]+eps htt[x,y], bb[x,y]+eps htp[x,y], cc[x,y]+eps hpp[x,y], om0+eps dom[x,y]]];
uphiP = utP (bb[x,y]+eps htp[x,y] + (om0+eps dom[x,y]) (cc[x,y]+eps hpp[x,y]));
hP = hb + eps dh[x,y];
lin[expr_] := D[expr, eps] /. eps -> 0;
huu = ut^2 (htt[x,y] + 2 om0 htp[x,y] + om0^2 hpp[x,y]);
flow = huu/2 + fb dom[x,y];
deltaE = dh[x,y]/ut - (hb/ut) flow;
deltaJ = dh[x,y] uphi + hb (uphi flow + ut (htp[x,y] + om0 hpp[x,y]) + ut cc[x,y] dom[x,y]);
uu = dh[x,y]/hb - huu/2;
TimeConstrained[
Switch[identity,

"A",
(* A. Euler rows 5:6 in canonical form and the energy-form pairing. *)
zeros["A_FLOW_IS_DELTA_LN_UT"] = Simplify[lin[Log[utP]] - flow,
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
zeros["A_DELTA_E"] = Simplify[lin[hP/utP] - deltaE, den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
zeros["A_DELTA_J"] = Simplify[lin[hP utP uphiP/utP] - deltaJ,
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
rows56 = Table[D[deltaE, z] + jb D[dom[x,y], z], {z, coords}];
zeros["A_ROWS56_CANONICAL"] = Simplify[Total[(rows56 -
  e0 Table[D[uu, z] - dom[x,y] D[fb, z], {z, coords}])^2],
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
zeros["A_ENERGY_POTENTIAL"] = Simplify[deltaE + jb dom[x,y] - e0 uu,
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
(* Test displacement z1,z2 with weight w (beta incl. sqrt(-g)); the test trial's own
   local laws give deltaBeta = -div(w z) and deltaJtest = -z.grad j. Pointwise:
   w z.rows56 = div[(dE + j dOm) w z] + (dE + j dOm) deltaBeta + w dOm deltaJtest. *)
zv = {z1[x,y], z2[x,y]};
betaTest = -(D[w[x,y] z1[x,y], x] + D[w[x,y] z2[x,y], y]);
jTest = -zv . Table[D[jb, z], {z, coords}];
potential = deltaE + jb dom[x,y];
divergence = D[potential w[x,y] z1[x,y], x] + D[potential w[x,y] z2[x,y], y];
zeros["A_WEAK_EULER_IS_ENERGY_FORM"] = Simplify[w[x,y] zv . rows56 -
  (divergence + potential betaTest + w[x,y] dom[x,y] jTest),
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
(* Relabelings (zero beta and j change) contribute nothing to either factor. *)
zeros["A_RELABELING_COLUMN"] = Simplify[(potential betaTest + w[x,y] dom[x,y] jTest) /.
  {z1 -> Function[{p,q}, 0], z2 -> Function[{p,q}, 0]}];
(* Discriminator: without the first integral (h not e0 u^t) rows 5:6 are not E(dU - dOm dF). *)
counterterms["A_NO_FIRST_INTEGRAL_COUNTERTERM"] = Simplify[
  (D[dh[x,y]/ut - (hh[x,y]/ut) flow, x] + hh[x,y] uphi D[dom[x,y], x]) -
  (hh[x,y]/ut) (D[dh[x,y]/hh[x,y] - huu/2, x] - dom[x,y] D[fb, x]) /.
  {dh -> Function[{p,q}, 0], htt -> Function[{p,q}, 0], htp -> Function[{p,q}, 0],
   hpp -> Function[{p,q}, 0], dom -> Function[{p,q}, 1]}];
Print["A_VERDICT=projected Euler rows equal the energy pairing up to a zero-flux divergence"],

"B",
(* B. Metric-free local response: row 3 with xi=0 gives b = deltaBeta/beta = f/cs2 + F dOm,
   rows 4,7 give deltaJ = h f u_phi + kappa dOm, kappa = h u^t (c + u_phi^2). *)
kappa = hb ut (cc[x,y] + uphi^2);
zeros["B_KAPPA_IS_DJ_DOMEGA"] = Simplify[D[deltaJ /. dom[x,y] -> sv, sv] - kappa,
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
zeros["B_DJ_DH_IS_UPHI"] = Simplify[D[deltaJ /. dh[x,y] -> sv, sv] - uphi];
zeros["B_E_F_IS_J"] = Simplify[e0 fb - jb];
f = cs2 (bb0 - fb om);
dj = hb f uphi + kappa om;
density = e0 f bb0 + om dj;
kappaTilde = hb ut (cc[x,y] + uphi^2 (1 - cs2));
omHat = (dj - jb cs2 bb0)/kappaTilde;
zeros["B_LOCAL_DIAGONAL"] = Simplify[density - (e0 cs2 bb0^2 + kappaTilde omHat^2),
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
zeros["B_OMEGA_HAT_IS_LOCAL_DOMEGA"] = Simplify[omHat - om, den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
zeros["B_KAPPA_TILDE_POSITIVE"] = Boole[! TrueQ[Reduce[ForAll[{hv, uv, cv, pv, sv},
  hv > 0 && uv > 0 && cv > 0 && Element[pv, Reals] && 0 <= sv < 1,
  hv uv (cv + pv^2 (1 - sv)) > 0], Reals]]];
(* Discriminator: with the j-coupling of rows 3/4 dropped the cross term survives. *)
counterterms["B_CROSS_TERM_COUNTERTERM"] = Simplify[
  (e0 cs2 (bb0 - fb om) bb0 + om (kappa om)) - (e0 cs2 bb0^2 + kappaTilde ((kappa om - jb cs2 bb0)/kappaTilde)^2),
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0];
Print["B_VERDICT=metric-free local part is diagonal and positive for cs2<1"],

"C",
(* C. Row 3 solved for delta n with the barotropic chain rule grad n = (n/cs2) grad H and
   grad H = grad ln u^t: the Lagrangian enthalpy change is -cs2 times a bounded bracket. *)
gradLnUt = Table[D[Log[ut], z], {z, coords}];
gradLnRootg = {gr1[x,y], gr2[x,y]};
gradN = (nn[x,y]/cs[x,y]) gradLnUt;
xi = {x1[x,y], x2[x,y]};
divXi = D[x1[x,y], x] + D[x2[x,y], y];
row3[dn_, gn_] := dn + nn[x,y] (fl[x,y] + tr[x,y]/2) + nn[x,y] divXi +
  xi . (gn + nn[x,y] (gradLnUt + gradLnRootg));
dnSol = dn /. First[Solve[row3[dn, gradN] == 0, dn]];
fSol = cs[x,y] dnSol/nn[x,y];
bracket = fl[x,y] + tr[x,y]/2 + divXi + xi . (gradLnUt + gradLnRootg);
zeros["C_LAGRANGIAN_ENTHALPY"] = Simplify[fSol + xi . gradLnUt + cs[x,y] bracket,
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0 && nn[x,y] > 0 && cs[x,y] > 0];
zeros["C_GRAD_H_IS_GRAD_LN_UT"] = Simplify[Total[(Table[D[Log[hb], z], {z, coords}] - gradLnUt)^2],
  den[aa[x,y],bb[x,y],cc[x,y],om0] > 0 && e0 > 0];
zeros["C_SURFACE_LIMIT"] = Limit[cs[x,y] bracket /. cs[x,y] -> s, s -> 0];
(* Discriminator: grad n off the chain rule by k leaves Delta ln h = -k xi^1 cs2/n, finite at a
   surface where cs2/n -> q (N=1). *)
counterterms["C_CHAIN_RULE_COUNTERTERM"] = Simplify[
  (cs[x,y] (dn /. First[Solve[row3[dn, gradN + k {1, 0}] == 0, dn]])/nn[x,y] +
   xi . gradLnUt + cs[x,y] bracket) /. cs[x,y] -> q nn[x,y],
  nn[x,y] > 0 && q > 0];
Print["C_VERDICT=free surface Delta ln h = -cs2 [bounded] follows from row 3"],

_, Exit[2]
];
KeyValueMap[(Print[#1,"=",InputForm[#2]]; If[#2 =!= 0,Exit[1]])&,zeros];
KeyValueMap[(Print[#1,"=",InputForm[#2]]; If[#2 === 0,Exit[1]])&,counterterms];
Print["EXACT_ZEROS=",Length[zeros]," COUNTERTERMS=",Length[counterterms]];
Print["IDENTITY_",identity,"=PASS WALL_SECONDS=",N[AbsoluteTime[]-started]];
ClearSystemCache[];
,
600, Print["WALL_LIMIT=600 IDENTITY=",identity]; Exit[124]];
Exit[0];
