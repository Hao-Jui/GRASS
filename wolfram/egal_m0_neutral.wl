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

"B", Print["B_NOT_YET_IMPLEMENTED"]; Exit[2],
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
