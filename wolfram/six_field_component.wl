(* W2 shared expression exporter; component-specific .wls files set component.
   Inactive LinearSolve/Part is exact Euler elimination, activated after numeric
   jet substitution; it avoids a redundant symbolic inverse expansion. *)
stageDirectory = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stageDirectory,"six_field_geometry.mx"}]];
componentName = StringJoin[({"t","r","th","ph"}[[#]]&) /@ component];
{firstIndex,secondIndex} = component;
existingComponent = FileNameJoin[{stageDirectory,"six_field_e_"<>componentName<>".wl"}];
If[FileExistsQ[existingComponent],
  previousComponent = Get[existingComponent];
  ricciVariation = previousComponent["ricci"] /.
    Thread[previousComponent["symbols"]->previousComponent["arguments"]],
ricciVariation = Expand[Sum[
  D[connectionVariation[[c,firstIndex,secondIndex]],coordinates[[c]]]-
  D[connectionVariation[[c,firstIndex,c]],coordinates[[secondIndex]]]+
  Sum[connectionVariation[[c,c,d]]connectionBackground[[d,firstIndex,secondIndex]]+
    connectionBackground[[c,c,d]]connectionVariation[[d,firstIndex,secondIndex]]-
    connectionVariation[[c,secondIndex,d]]connectionBackground[[d,firstIndex,c]]-
    connectionBackground[[c,secondIndex,d]]connectionVariation[[d,firstIndex,c]],{d,4}],{c,4}] /. phi->0]];
physicalVelocity = DiagonalMatrix[{1,I,I,1}].Table[
  Inactive[Part][Inactive[LinearSolve][eulerMatrixFull,eulerRhsFull],i],{i,4}];
metricAmplitude = hPerturbation /. phi->0;
huuAmplitude = Expand[uBackground.metricAmplitude.uBackground];
pressureChange = (energy+pressure)(uF[r,theta]+huuAmplitude/2);
energyChange = pressureChange/soundSpeedSquared;
covariantVelocityChange = gBackground.physicalVelocity+metricAmplitude.uBackground;
stressVariation = (energyChange+pressureChange)uCovariant[[firstIndex]]uCovariant[[secondIndex]]+
  (energy+pressure)(covariantVelocityChange[[firstIndex]]uCovariant[[secondIndex]]+
    uCovariant[[firstIndex]]covariantVelocityChange[[secondIndex]])+
  (energyChange-pressureChange)gBackground[[firstIndex,secondIndex]]/2+
  (energy-pressure)metricAmplitude[[firstIndex,secondIndex]]/2;
(* stationary_response:265-267 bypasses every fluid operation in vacuum.
   Its static branch:268-271 enforces normalisation directly, because the
   stationary Euler inverse is singular at Omega=omega=0. *)
staticPressureChange = (energy+pressure)huuAmplitude/2;
staticEnergyChange = staticPressureChange/soundSpeedSquared;
staticVelocity = {utExpression huuAmplitude/2,0,0,0};
staticCovariantVelocity = gBackground.staticVelocity+metricAmplitude.uBackground;
staticStressVariation = (staticEnergyChange+staticPressureChange)uCovariant[[firstIndex]]uCovariant[[secondIndex]]+
  (energy+pressure)(staticCovariantVelocity[[firstIndex]]uCovariant[[secondIndex]]+
    uCovariant[[firstIndex]]staticCovariantVelocity[[secondIndex]])+
  (staticEnergyChange-staticPressureChange)gBackground[[firstIndex,secondIndex]]/2+
  (energy-pressure)metricAmplitude[[firstIndex,secondIndex]]/2;
einsteinExpression = ricciVariation-8 Pi Piecewise[{{stressVariation,energy+pressure>0}},0];
staticExpression = ricciVariation-8 Pi Piecewise[{{staticStressVariation,energy+pressure>0}},0];
jetArguments = Join[Flatten[Table[{fun[r,theta],D[fun[r,theta],r],D[fun[r,theta],theta],
  D[fun[r,theta],{r,2}],D[fun[r,theta],r,theta],D[fun[r,theta],{theta,2}]},
  {fun,Join[backgroundFunctions,fieldFunctions,{uF}]}]],{r,theta,m,Omega,energy,pressure,soundSpeedSquared}];
jetSymbols = Array[sixJet,Length[jetArguments]];
jetRules = Thread[jetArguments->jetSymbols];
exported = einsteinExpression /. jetRules;
ricciExported = ricciVariation /. jetRules;
If[!FreeQ[exported,Derivative] || !FreeQ[exported,phi],
  Print["SIX_FIELD_COMPONENT_",componentName,"=FAIL unmapped derivative/phase"];Exit[1]];
Put[<|"component"->component,"arguments"->jetArguments,"symbols"->jetSymbols,
  "expression"->exported,"ricci"->ricciExported,
  "expression_unbranched"->((ricciVariation-8 Pi stressVariation)/.jetRules),
  "static_expression"->(staticExpression/.jetRules)|>,
  FileNameJoin[{stageDirectory,"six_field_e_"<>componentName<>".wl"}]];
Print["SIX_FIELD_COMPONENT_",componentName,"=PASS explicit expression with exact Euler elimination"];
Print["EXPRESSION_LEAVES=",LeafCount[exported]];
ClearSystemCache[];
