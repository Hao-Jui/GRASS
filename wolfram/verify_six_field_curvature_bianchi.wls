(* W6 geometric identity, including all off-shell connection/background terms.
   Reuses W2 delta Ricci and connection stages. Only the zeroth-order curvature
   is new; it is staged once. Estimated RSS <2 GiB, registered600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
backgroundStage = FileNameJoin[{stage,"six_field_background_curvature.mx"}];
If[FileExistsQ[backgroundStage],Get[backgroundStage],
  ricciBackground = Table[Expand[Sum[
    D[connectionBackground[[c,a,b]],coordinates[[c]]]-D[connectionBackground[[c,a,c]],coordinates[[b]]]+
    Sum[connectionBackground[[c,c,d]]connectionBackground[[d,a,b]]-
      connectionBackground[[c,b,d]]connectionBackground[[d,a,c]],{d,4}],{c,4}]],{a,4},{b,4}];
  scalarBackground = Simplify[Sum[gInverse[[a,b]]ricciBackground[[a,b]],{a,4},{b,4}]];
  einsteinBackground = ricciBackground-gBackground scalarBackground/2;
  DumpSave[backgroundStage,{ricciBackground,scalarBackground,einsteinBackground}]];
ricciChange = ConstantArray[0,{4,4}];
Do[
  data = Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
  {a,b}=data["component"];
  ricciChange[[a,b]] = (data["ricci"] /. Thread[data["symbols"]->data["arguments"]])Exp[I m phi];
  ricciChange[[b,a]] = ricciChange[[a,b]],
  {name,{"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"}}];
raisedPerturbation = gInverse.hPerturbation.gInverse;
scalarChange = Sum[gInverse[[a,b]]ricciChange[[a,b]]-
  raisedPerturbation[[a,b]]ricciBackground[[a,b]],{a,4},{b,4}];
einsteinChange = ricciChange-hPerturbation scalarBackground/2-gBackground scalarChange/2;
errors = Table[
  divergenceChange = Sum[gInverse[[a,c]](D[einsteinChange[[a,b]],coordinates[[c]]]-
    Sum[connectionBackground[[d,c,a]]einsteinChange[[d,b]]+
      connectionBackground[[d,c,b]]einsteinChange[[a,d]],{d,4}]),{a,4},{c,4}];
  inverseChangeTerm = Sum[raisedPerturbation[[a,c]](D[einsteinBackground[[a,b]],coordinates[[c]]]-
    Sum[connectionBackground[[d,c,a]]einsteinBackground[[d,b]]+
      connectionBackground[[d,c,b]]einsteinBackground[[a,d]],{d,4}]),{a,4},{c,4}];
  connectionChangeTerm = Sum[gInverse[[a,c]](
    connectionVariation[[d,c,a]]einsteinBackground[[d,b]]+
    connectionVariation[[d,c,b]]einsteinBackground[[a,d]]),{a,4},{c,4},{d,4}];
  error = Simplify[Together[Expand[(divergenceChange-inverseChangeTerm-connectionChangeTerm)/Exp[I m phi]]]];
  Print["CURVATURE_BIANCHI_",b,"=",InputForm[error]];
  If[error =!= 0,Print["SIX_FIELD_CURVATURE_BIANCHI=FAIL component=",b];Exit[1]];
  ClearSystemCache[];error,{b,4}];
Print["SIX_FIELD_CURVATURE_BIANCHI=PASS arbitrary stationary axisymmetric background; full off-shell variation"];
Put[errors,FileNameJoin[{stage,"six_field_curvature_bianchi.wl"}]];
