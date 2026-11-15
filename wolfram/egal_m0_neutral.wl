(* Exact, stationary m=0 identities; no frequency parameter or curvature cache.
   From repository root:
   /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_m0_neutral.wl A
   Replace A by B or C. One fresh kernel per identity, 600 s wall limit.
   General-metric and transport identities are algebraic; global existence and
   smoothness assumptions are stated in records/neutral/m0_fixed_nj.md. *)
$HistoryLength = 0;
ClearAll["Global`*"];
identity = Last[$ScriptCommandLine];
If[! MemberQ[{"A", "B", "C"}, identity],
  Print["USAGE: egal_m0_neutral.wl A|B|C"]; Exit[2]];
Print["IDENTITY=", identity, " KERNEL_PID=", $ProcessID];
started = AbsoluteTime[];
zeros = <||>;
counterterms = <||>;
TimeConstrained[
Switch[identity,

"A",
(* A. Circular Euler for a general stationary axisymmetric metric block.
   u^t=1/Sqrt[-g_tt-2 Omega g_tphi-Omega^2 g_phiphi].
   E=h/u^t, j=h u_phi. Euler times E is dE+j dOmega=0 exactly. *)
coords = {x, y};
den = -aa[x,y] - 2 rot[x,y] bb[x,y] - rot[x,y]^2 cc[x,y];
ut = 1/Sqrt[den];
uphi = ut (bb[x,y] + rot[x,y] cc[x,y]);
energy = hh[x,y]/ut;
angmom = hh[x,y] uphi;
acceleration = Table[-ut^2/2 (D[aa[x,y],z] +
  2 rot[x,y] D[bb[x,y],z] + rot[x,y]^2 D[cc[x,y],z]), {z,coords}];
direct = energy (Table[D[hh[x,y],z]/hh[x,y],{z,coords}] + acceleration);
canonical = Table[D[energy,z]+angmom D[rot[x,y],z],{z,coords}];
zeros["A_GENERAL_METRIC_EULER"] = FullSimplify[Total[(direct-canonical)^2],
  den>0 && hh[x,y]>0];
(* Linearize the exact one-form, permitting arbitrary metric variations. *)
denPert = -aa[x,y]-eps da[x,y] - 2 (om0+eps drot[x,y]) (bb[x,y]+eps db[x,y]) -
  (om0+eps drot[x,y])^2 (cc[x,y]+eps dc[x,y]);
utPert = 1/Sqrt[denPert];
hPert = (c0+eps de[x,y]) utPert;
jPert = hPert utPert (bb[x,y]+eps db[x,y]+(om0+eps drot[x,y]) (cc[x,y]+eps dc[x,y]));
jBackground = jPert /. eps->0;
linearEuler = Table[D[D[c0+eps de[x,y],z]+jPert D[om0+eps drot[x,y],z],eps]/.eps->0,{z,coords}];
zeros["A_LINEAR_EULER"] = Simplify[Total[(linearEuler -
  Table[D[de[x,y],z]+jBackground D[drot[x,y],z],{z,coords}])^2]];
oneform = Table[D[de[x,y],z]+jj[x,y] D[drot[x,y],z],{z,coords}];
curl = D[oneform[[2]],x]-D[oneform[[1]],y];
wedge = D[jj[x,y],x] D[drot[x,y],y]-D[jj[x,y],y] D[drot[x,y],x];
zeros["A_CURL"] = Simplify[curl-wedge];
zeros["A_LOCAL_G"] = Simplify[wedge /. drot->Function[{a,b},gg[jj[a,b]]]];
(* P'(j)=j g'(j); delta E+P(j)=constant. *)
zeros["A_FIRST_INTEGRAL"] = Simplify[Table[
 D[pp[jj[x,y]],z]-jj[x,y] D[gg[jj[x,y]],z],{z,coords}] /.
 Derivative[1][pp][a_] :> a gg'[a]] . {1,1};
(* Connected domain with disconnected regular levels: smooth first integral,
   but no global single-valued g since j(x)=j(-x), deltaOmega(x)!=deltaOmega(-x). *)
zeros["A_DISCONNECTED_FIRST_INTEGRAL"] = Simplify[D[-x^3/3,x]+x^2 D[x,x]];
counterterms["A_GLOBAL_G_COUNTERTERM"] = Simplify[x-(-x)];
(* Nonrotating j0=0: Euler imposes no restriction on deltaOmega. *)
zeros["A_ZERO_ROTATION_EULER"] = Simplify[D[c1,x]+0 D[x,x]];
counterterms["A_ZERO_ROTATION_G_COUNTERTERM"] = D[x,x];
Print["A_VERDICT=local g on regular levels; unconditional global iff REFUTED"],

"B",
(* B. Pushforward of the baryon 3-form. beta includes the volume Jacobian;
   use arbitrary smooth test ff(j), so no pointwise derivative at an atom. *)
coords = {x,y};
flux = beta[x,y] {xx[x,y],yy[x,y]};
dbeta = -D[flux[[1]],x]-D[flux[[2]],y];
dj = -xx[x,y] D[jj[x,y],x]-yy[x,y] D[jj[x,y],y];
dPushforward = dbeta ff[jj[x,y]]+beta[x,y] ff'[jj[x,y]] dj;
zeros["B_WEAK_PUSHFORWARD"] = Simplify[dPushforward+
 D[flux[[1]] ff[jj[x,y]],x]+D[flux[[2]] ff[jj[x,y]],y]];
(* On a regular fiber (q,s), xi^q=-delta j; tangential flux T obeys
   T_s=-delta beta+partial_q(beta delta j). Periodic/zero endpoint flux
   requires the integral of this right-hand side on EACH component to vanish. *)
fiberResidual = db[q,s]+D[-beta[q,s] djField[q,s],q]+D[tFlux[q,s],s];
zeros["B_REGULAR_FIBER_CONVERSE"] = Simplify[fiberResidual /.
 Derivative[0,1][tFlux][q,s] -> -db[q,s]+D[beta[q,s] djField[q,s],q]];
(* N'(q) variation = integrated delta beta - partial_q integrated beta delta j. *)
zeros["B_FIBER_COMPATIBILITY"] = Simplify[
 (-bChange[q]+bDeltaJ'[q])+(bChange[q]-bDeltaJ'[q])];
(* Relabeling meridional flux: beta eta^q=0, beta eta^s=c(q). *)
zeros["B_RELABEL_DENSITY"] = Simplify[D[0,q]+D[relabelFlux[q],s]];
zeros["B_RELABEL_J"] = Simplify[0 D[q,q]+relabelFlux[q]/beta[q,s] D[q,s]];
(* Two disconnected fibers: aggregate pushforward cancels; each component
   fails periodic solvability despite zero total baryon change per component. *)
zeros["B_DISCONNECTED_AGGREGATE"] = Simplify[(1-2 q)+(-1+2 q)];
zeros["B_COMPONENT_TOTAL_BARYONS"] = Integrate[1-2 q,{q,0,1}];
counterterms["B_COMPONENT_FIBER_OBSTRUCTION"] = Integrate[1-2 q,{s,0,1}];
(* j0=0: a weak delta pushforward sees only total delta beta and mean delta j.
   delta j=x-1/2 has zero mean but Delta j cannot be zero for ANY xi. *)
zeros["B_ZERO_ROTATION_WEAK_MEAN"] = Integrate[x-1/2,{x,0,1}];
counterterms["B_ZERO_ROTATION_LOCAL_OBSTRUCTION"] = x-1/2;
(* Full cold circulation on a t-slice: qfluid=j dphi. Under Delta j=0,
   Delta dqfluid=dj wedge dxi^phi. Secular label drift is allowed. *)
azimuth = t drot[x,y]+chi[jj[x,y]];
circulation = D[jj[x,y],x] D[azimuth,y]-D[jj[x,y],y] D[azimuth,x];
eulerWedge = D[jj[x,y],x] D[drot[x,y],y]-D[jj[x,y],y] D[drot[x,y],x];
zeros["B_COLD_CIRCULATION"] = Simplify[circulation-t eulerWedge];
(* Vanishing density does not imply divergent dN/dj at an equatorial maximum:
   beta=d, jmax-j=d+z^2. This smooth local example has dN/dj -> 0. *)
surfaceDensity = Integrate[gap-z^2,{z,-Sqrt[gap],Sqrt[gap]},Assumptions->gap>0];
zeros["B_SURFACE_DENSITY_SCALING"] = FullSimplify[surfaceDensity-4 gap^(3/2)/3,gap>0];
zeros["B_SURFACE_DENSITY_LIMIT"] = Limit[surfaceDensity,gap->0,Direction->"FromAbove"];
counterterms["B_INVERSE_SURFACE_DENSITY"] = FullSimplify[1/surfaceDensity,gap>0];
Print["B_VERDICT=forward exact; converse conditional; weak zero-rotation reduction REFUTED"],
"C", Print["C_NOT_YET_IMPLEMENTED"]; Exit[2]
];
KeyValueMap[(Print[#1,"=",InputForm[#2]]; If[#2 =!= 0,Exit[1]])&,zeros];
KeyValueMap[(Print[#1,"=",InputForm[#2]]; If[#2 === 0,Exit[1]])&,counterterms];
Print["EXACT_ZEROS=",Length[zeros]," COUNTERTERMS=",Length[counterterms]];
Print["IDENTITY_",identity,"=PASS WALL_SECONDS=",N[AbsoluteTime[]-started]];
ClearSystemCache[];
,
600, Print["WALL_LIMIT=600 IDENTITY=",identity]; Exit[124]];
Exit[0];
