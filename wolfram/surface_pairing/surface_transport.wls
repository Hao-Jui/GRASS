(* Wall 30 s. Run with repository Wolfram RSS watchdog, at most 4 GiB. *)
$HistoryLength = 0;
ClearAll[s, a, h, q, m, b, shape, hshift, nshape, z, h0];
poly = (1-(s-a)/h) ((s-a)/h)^m;
wet = (a+h-s)^q;
trace = Assuming[h>0 && q>0 && Element[m,NonNegativeIntegers],
  FullSimplify[Limit[wet poly, s -> a+h, Direction -> "FromBelow"]]];
(* Scaled cut cell [0,1], wet power (1-z)^q, with arbitrary monomial regular factor. *)
mom1 = q Beta[m+1,q+1];
mom2 = If[m==0, 0, m Beta[m,q+2]]-(m+1) Beta[m+1,q+1];
left = KroneckerDelta[m,0];
momentCases = Table[FullSimplify[FunctionExpand[(mom1-mom2-left) /. m -> j], q>0], {j,0,9}];
(* Translate H at fixed test and cut geometry. The first variation of n follows from the chain rule. *)
variation = FullSimplify[D[nshape[shape[s]+z hshift[s]],z] /. z -> 0] -
   nshape'[shape[s]] hshift[s];
Print["ZERO_SURFACE_TRACE ", trace];
Print["HAT_TRANSPORT_MOMENTS ", momentCases];
Print["ENTHALPY_TRANSLATION ", variation];
Exit[If[{trace,momentCases,variation} === {0,ConstantArray[0,10],0}, 0, 1]];
