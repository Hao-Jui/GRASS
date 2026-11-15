(* W7b: compare W2's independent h,k,p static equations to the established
   areal Regge-Wheeler operator, including the isotropic coordinate chain.
   Uses only staged operators. Registered600 s, estimated RSS <2 GiB. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
reference = Get[FileNameJoin[{stage,"six_field_rw_areal.wl"}]];
names = {"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
Get[FileNameJoin[{DirectoryName[$InputFileName],"six_field_static_pullback.wl"}]];
angular = Sin[theta]^2;
functions = {nu[R]/2,Log[R]+Log[Sin[theta]],Log[R/r],0,
  -H0[R] angular/2,K[R] angular/2,H2[R] angular/2,0,0,0,0};
backgroundRules = reference["background_rules"] /. r->R;
values = Join[Flatten[jet /@ functions],{r,theta,2,0,e[R],p[R],cs2[R]}] /. backgroundRules;
assumptions = R>0 && r>0 && R>2 m[R] && 0<theta<Pi && e[R]+p[R]>0;
jacobian = DiagonalMatrix[{1,radiusDerivative,1,1}];
referenceEquations = jacobian.(reference["equations"] /. {r->R,th->theta,ph->0}).jacobian;
errors = {};
Do[
  data = Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
  actual = data["static_expression"] /. Thread[data["symbols"]->values];
  {a,b} = data["component"];
  error = FullSimplify[actual-referenceEquations[[a,b]],assumptions];
  AppendTo[errors,error];
  Print["STATIC_RW_",name,"=",InputForm[error]];
  If[error =!= 0,Print["SIX_FIELD_STATIC_LIMIT=FAIL component=",name];Exit[1]];
  ClearSystemCache[],{name,names}];
Put[errors,FileNameJoin[{stage,"six_field_static_errors.wl"}]];
Print["SIX_FIELD_STATIC_LIMIT=PASS all ten components; H0=-2h,H2=2k,K=2p; isotropic-to-areal chain"];
