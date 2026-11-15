(* W4: derivative support and mixed-order classification from W2 expressions.
   Loads staged expressions, does not rederive the connection/Ricci tensor.
   Estimate <2 GiB,600 s. Principal coefficients are fluid-independent. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
names = {"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
fields = {"h","p","k","Lhat","Mhat","ahat"};
jetNames = {"value","r","theta","rr","rtheta","thetatheta"};
support = Association[];
coefficients = Association[];
Do[
  data = Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
  expression = data["ricci"];
  localSupport = {};
  localCoefficients = Table[
    coefficient = Simplify[Coefficient[expression,sixJet[24+6(f-1)+d]]];
    If[coefficient =!= 0 && d>=2,AppendTo[localSupport,{fields[[f]],jetNames[[d]]}]];
    coefficient,{f,6},{d,6}];
  AssociateTo[support,name->localSupport];
  AssociateTo[coefficients,name->localCoefficients];
  Print["DERIVATIVES ",name," ",InputForm[localSupport]],{name,names}];
(* Classification uses the coefficients, not the printed paper equations. *)
conditions = {
  coefficients["tt"][[1,4]] =!= 0 && coefficients["tt"][[1,6]] =!= 0,
  coefficients["thth"][[2,4]] =!= 0 && coefficients["thth"][[2,6]] =!= 0,
  coefficients["rr"][[3,4]] === 0 && coefficients["rr"][[3,2]] =!= 0 && coefficients["rr"][[3,6]] =!= 0,
  coefficients["tr"][[4,4]] === 0 && coefficients["tr"][[4,6]] =!= 0,
  coefficients["tth"][[5,4]] =!= 0 && coefficients["tth"][[5,6]] === 0,
  coefficients["rph"][[6,4]] === 0 && coefficients["rph"][[6,6]] =!= 0,
  coefficients["rth"][[6,6]] === 0};
Print["CLASSIFICATION_CHECKS=",InputForm[conditions]];
If[!And@@conditions,Print["SIX_FIELD_PRINCIPAL=FAIL"];Exit[1]];
Print["PAIRING={tt:h,thth:p,rr:k,tr:Lhat,tth:Mhat,rph:ahat}; sixth=rph (angular second derivative of ahat)"];
Print["SELF_PRINCIPAL=",InputForm[({#[[1]],coefficients[#[[1]]][[#[[2]],{2,4,6}]]}& /@
  {{"tt",1},{"thth",2},{"rr",3},{"tr",4},{"tth",5},{"rph",6}})]];
Put[<|"support"->support,"coefficients"->coefficients|>,FileNameJoin[{stage,"six_field_principal.wl"}]];
Print["SIX_FIELD_PRINCIPAL=PASS"];
ClearSystemCache[];
