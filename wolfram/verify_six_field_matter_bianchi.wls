(* W6 source identification. Generic perfect-fluid divergence decomposition,
   first variation, and the off-shell trace-reversal correction. The full
   geometric identity is separately asserted in curvature_bianchi.
   Registered600 s; estimated RSS <1 GiB. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
(* Product-rule expansion before using any fluid equation. *)
gradEnergy = Array[energyGradient,4];
gradPressure = Array[pressureGradient,4];
acceleration = Array[accelerationComponent,4];
continuity = uBackground.gradEnergy+(energy+pressure)divergenceU;
euler = acceleration+(gradPressure+uCovariant(uBackground.gradPressure))/(energy+pressure);
directDivergence = uCovariant(uBackground.(gradEnergy+gradPressure))+
  (energy+pressure)(uCovariant divergenceU+acceleration)+gradPressure;
decomposition = Simplify[Expand[directDivergence-(energy+pressure)euler-uCovariant continuity]];
Print["MATTER_DECOMPOSITION=",InputForm[decomposition]];
If[decomposition =!= ConstantArray[0,4],Print["SIX_FIELD_MATTER_BIANCHI=FAIL energy convention"];Exit[1]];
(* Off shell, Q is the background trace-reversed residual and H its trace
   reversal. delta H = F+Z. These finite background terms must be included
   when interpreting numerical residual propagation. *)
qNames = {{qtt,qtr,qtth,qtph},{qtr,qrr,qrth,qrph},{qtth,qrth,qthth,qthph},{qtph,qrph,qthph,qphph}};
qResidual = Map[#[r,theta]&,qNames,{2}];
qTrace = Sum[gInverse[[a,b]]qResidual[[a,b]],{a,4},{b,4}];
hRaised = gInverse.hPerturbation.gInverse;
hQ = Sum[hRaised[[a,b]]qResidual[[a,b]],{a,4},{b,4}];
zCorrection = (gBackground hQ-hPerturbation qTrace)/2;
backgroundResidual = qResidual-gBackground qTrace/2;
backgroundCorrection = Table[
  Sum[hRaised[[a,c]](D[backgroundResidual[[a,b]],coordinates[[c]]]-
    Sum[connectionBackground[[d,c,a]]backgroundResidual[[d,b]]+
      connectionBackground[[d,c,b]]backgroundResidual[[a,d]],{d,4}]),{a,4},{c,4}]+
  Sum[gInverse[[a,c]](connectionVariation[[d,c,a]]backgroundResidual[[d,b]]+
    connectionVariation[[d,c,b]]backgroundResidual[[a,d]]),{a,4},{c,4},{d,4}]-
  Sum[gInverse[[a,c]](D[zCorrection[[a,b]],coordinates[[c]]]-
    Sum[connectionBackground[[d,c,a]]zCorrection[[d,b]]+
      connectionBackground[[d,c,b]]zCorrection[[a,d]],{d,4}]),{a,4},{c,4}],{b,4}] /. phi->0;
If[Expand[backgroundCorrection /. Thread[Flatten[qNames]->ConstantArray[Function[{r,theta},0],16]]] =!= ConstantArray[0,4],
  Print["SIX_FIELD_MATTER_BIANCHI=FAIL on-shell background reduction"];Exit[1]];
(* After the independently checked Euler elimination, delta(div T)_b=u_b C.
   C=du^r e_r+du^theta e_theta+i sigma de+(e+p)[div du+i sigma Tr(h)/2].
   It is generally nonzero before the projected continuity equation is solved. *)
continuityChange = velocityR energyR+velocityTheta energyTheta+I sigma energyChange+
  (energy+pressure)(divergenceVelocity+I sigma tracePerturbation/2);
Put[<|"background_correction"->backgroundCorrection,
  "matter_divergence_after_euler"->uCovariant continuityChange,
  "effective_matter_defect"->uCovariant continuityChange-backgroundCorrection/(8 Pi)|>,
  FileNameJoin[{stage,"six_field_matter_bianchi.wl"}]];
Print["SIX_FIELD_MATTER_BIANCHI=PASS perfect-fluid decomposition; explicit off-shell correction incl Z"];
Print["CONTINUITY_DEFECT=",InputForm[continuityChange]];
ClearSystemCache[];
