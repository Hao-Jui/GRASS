(* G1 reference generation from the staged W2 equations, validated by W7.
   Five smooth points x m2..5, including rotating vacuum. No geometry rederive.
   Registered600 s, estimated RSS <1 GiB. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
names = {"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
data = Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
jet[value_] := {value,D[value,r],D[value,theta],D[value,{r,2}],D[value,r,theta],D[value,{theta,2}]};
potentials = r^2({2/100,-1/100,1/100,2/1000}+
  {5/1000,3/1000,4/1000,8/10000}Cos[theta]^2)+{0,0,0,1/100};
background = {(potentials[[1]]+potentials[[2]])/2,
  (potentials[[1]]-potentials[[2]])/2+Log[r Sin[theta]],potentials[[3]],potentials[[4]]};
harmonic = r^m Sin[theta]^m;
fields = harmonic {3/100(1+17/100 r+7/100 Cos[theta]^2),
  -2/100(1+19/100 r+5/100 Cos[theta]^2),1/100(1+7/100 r^2+13/100 Cos[theta]^2),
  2/100 r(1+5/100 r^2+3/100 Cos[theta]^2),
  1/100 r^2 Sin[theta]^2 Cos[theta](1+3/100 r+11/100 Cos[theta]^2),
  1/100 Sin[theta]^2/r(1+13/100 r^2+17/100 Cos[theta]^2)};
trial = 7/100 harmonic(1+11/100 r^2+9/100 Cos[theta]^2);
jetExpressions = Flatten[jet /@ Join[background,fields,{trial}]];
potentialJets = jet /@ potentials;
fieldJets = jet /@ fields;
rows = {};
Do[
  pointRules = {r->{7/10,11/10,13/10,17/10,21/10}[[point]],
    theta->ArcCos[{1/10,1/4,37/100,3/5,4/5}[[point]]],m->mode};
  density = If[point==5,0,2/100]; pressureValue=If[point==5,0,1/1000];
  cs=If[point==5,0,1/10];
  values = N[Join[jetExpressions,{r,theta,m,2/25,density,pressureValue,cs}]/.pointRules,40];
  components = Table[
    componentData=Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
    result=Quiet[Activate[componentData["expression"]/.Thread[componentData["symbols"]->values]]];
    If[!NumberQ[result] || !FreeQ[result,Indeterminate|ComplexInfinity|DirectedInfinity],
      Print["SIX_FIELD_POINTWISE_EXPORT=FAIL ",name," ",mode," ",point];Exit[1]];
    {Re[result],Im[result]},{name,names}];
  row = N[Join[{mode,r,Cos[theta],2/25,density,pressureValue,cs}/.pointRules,
    Flatten[Transpose[potentialJets]/.pointRules],Flatten[fieldJets/.pointRules],
    jet[trial]/.pointRules,Flatten[components]],25];
  AppendTo[rows,row],{mode,2,5},{point,5}];
output=FileNameJoin[{DirectoryName[$InputFileName],"..","tests","neutral","six_field_points.dat"}];
stream=OpenWrite[output];
WriteString[stream,"20\n"];
Do[WriteString[stream,StringRiffle[(ToString[FortranForm[#]]& /@ row)," "],"\n"],{row,rows}];
Close[stream];
Print["SIX_FIELD_POINTWISE_EXPORT=PASS cases=20 components=200 precision=40 digits; vacuum included"];
ClearSystemCache[];
