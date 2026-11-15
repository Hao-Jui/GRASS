(* W1: reality/reflection identity for the established six-field tensor.
   Basis tensor established by verify_sf_full_gauge.wls; not re-derived here.
   Real regular amplitudes are h,p,k,Lhat,Mhat,ahat. Estimate <0.5 GiB,600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
sn = Sin[theta];
bg = {{-aa + om^2 bb, 0, 0, -om bb}, {0, cc, 0, 0},
  {0, 0, r^2 cc, 0}, {-om bb, 0, 0, bb}};
tensor = {{-2 hh aa + 2 pp om^2 bb, I (ll + av om bb/sn^2), I mm/sn, -2 om pp bb},
  {I (ll + av om bb/sn^2), 2 kk cc, 0, -I av bb/sn^2},
  {I mm/sn, 0, 2 pp r^2 cc, 0}, {-2 om pp bb, -I av bb/sn^2, 0, 2 pp bb}};
phase = DiagonalMatrix[{1, I, I, 1}];
realAssumptions = Element[{aa,bb,cc,om,r,theta,hh,pp,kk,ll,mm,av},Reals];
realIdentity = Simplify[ComplexExpand[Im[phase.tensor.phase]], realAssumptions && 0 < theta < Pi];
reflection = DiagonalMatrix[{1,1,-1,1}];
reflected = tensor /. {theta -> Pi-theta, mm -> -mm};
reflectionIdentity = Simplify[reflected-reflection.tensor.reflection];
If[realIdentity =!= ConstantArray[0,{4,4}] || reflectionIdentity =!= ConstantArray[0,{4,4}],
  Print["SIX_FIELD_PHASE_REFLECTION=FAIL ",InputForm[{realIdentity,reflectionIdentity}]];Exit[1]];
Print["SIX_FIELD_PHASE_REFLECTION=PASS"];
Print["REAL_AMPLITUDES={h,p,k,Lhat,Mhat,ahat}; L=iLhat, M=iMhat/sin(theta), a=iahat/sin(theta)^2"];
Print["PARITY={even,even,even,even,odd,even}; axis factors pending W5, not assumed from reality"];
ClearSystemCache[];
