(* W4 refutation check: self-parts do not imply coupled ellipticity.
   Staged coefficients only; estimated RSS <1 GiB, registered600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data = Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
traceRows = TrueQ[SixFieldAudit`traceRows];
constraintRows = TrueQ[SixFieldAudit`constraintRows];
allCoefficients = data["coefficients"];
names = {"tt","thth","rr","tr","tth","rph"};
If[constraintRows,names={"tt","rth","thph","tr","tth","rph"}];
If[traceRows,
  AssociateTo[allCoefficients,"angular_trace"->
    (allCoefficients["thth"]/(sixJet[67]^2 Exp[2sixJet[13]] )+
     allCoefficients["phph"]/Exp[2sixJet[7]])];
  names[[2]]="angular_trace"];
symbol = Table[With[{c=allCoefficients[name][[f]]},
  c[[4]] x^2+c[[5]] x y+c[[6]] y^2],{name,names},{f,6}];
scalarDeterminant = Factor[Det[symbol[[1;;3,1;;3]]]];
vectorDeterminant = Factor[Det[symbol[[4;;6,4;;6]]]];
fullDeterminant = Factor[Det[symbol]];
If[constraintRows,
  orders=Table[With[{c=allCoefficients[name][[f]]},
    Which[!And@@(TrueQ[#===0]&/@c[[4;;6]]),2,
      !And@@(TrueQ[#===0]&/@c[[2;;3]]),1,c[[1]]=!=0,0,True,-1]],{name,names},{f,6}];
  Print["CONSTRAINT_EQUATIONS=",names];
  Print["CONSTRAINT_DERIVATIVE_ORDERS=",InputForm[orders]];
  Print["CONSTRAINT_SECOND_ORDER_DETERMINANTS=",InputForm[{scalarDeterminant,vectorDeterminant,fullDeterminant}]];
  If[orders[[1,1]]!=2||orders[[2,2]]!=2||orders[[3,3]]!=1||
    orders[[4,4]]!=2||orders[[5,5]]!=2||orders[[6,6]]!=2,
    Print["SIX_FIELD_CONSTRAINT_SYMBOL=FAIL pairing"];Exit[1]];
  Put[<|"equations"->names,"orders"->orders,"symbol"->symbol|>,
    FileNameJoin[{stage,"six_field_constraint_symbol.wl"}]];
  Print["SIX_FIELD_CONSTRAINT_SYMBOL=PASS tt:h elliptic self-part; rtheta:p mixed radial-angular; thetaphi:k angular first order; tr:L angular2,tth:M radial2,rph:a angular2"];
  Print["BOUNDARY_SCOPE=Cartesian centre/axis/parity and decaying infinity from W5; no extra outer-k unknown or rr boundary row; mixed coupled conditioning must be measured"];
  Exit[0]];
If[traceRows,
  Print["TRACE_SCALAR_DETERMINANT=",InputForm[scalarDeterminant]];
  Print["TRACE_VECTOR_DETERMINANT=",InputForm[vectorDeterminant]];
  Print["TRACE_FULL_DETERMINANT=",InputForm[fullDeterminant]];
  Put[<|"symbol"->symbol,"scalar_determinant"->scalarDeterminant,
    "vector_determinant"->vectorDeterminant,"full_determinant"->fullDeterminant,
    "selected_equations"->names|>,FileNameJoin[{stage,"six_field_trace_symbol.wl"}]];
  If[scalarDeterminant===0 || vectorDeterminant=!=0 || fullDeterminant=!=0,
    Print["SIX_FIELD_TRACE_SYMBOL=FAIL rank discriminator"];Exit[1]];
  Print["SIX_FIELD_TRACE_SYMBOL=PASS scalar determinant nonzero polynomial; vector/full second-order rank remains deficient"];
  Exit[0]];
characteristicValue = Simplify[scalarDeterminant /. y->sixJet[67] x];
alternativeNames = {"tt","phph","rr"};
alternativeSymbol = Table[With[{c=data["coefficients"][name][[f]]},
  c[[4]] x^2+c[[5]] x y+c[[6]] y^2],{name,alternativeNames},{f,3}];
alternativeDeterminant = Factor[Det[alternativeSymbol]];
expectedAlternative = Exp[2 sixJet[1]+2 sixJet[7]-4 sixJet[13]] *
  (x^2+y^2/sixJet[67]^2)^2 y^2/sixJet[67]^2;
Print["SCALAR_SECOND_ORDER_DETERMINANT=",InputForm[scalarDeterminant]];
Print["VECTOR_SECOND_ORDER_DETERMINANT=",InputForm[vectorDeterminant]];
Print["FULL_SECOND_ORDER_DETERMINANT=",InputForm[fullDeterminant]];
Print["SCALAR_AT_y_eq_r_x=",InputForm[characteristicValue]];
Print["ALTERNATIVE_tt_phph_rr_DETERMINANT=",InputForm[alternativeDeterminant]];
If[scalarDeterminant === 0 || vectorDeterminant =!= 0 || fullDeterminant =!= 0 || characteristicValue =!= 0 ||
  Simplify[alternativeDeterminant-expectedAlternative] =!= 0,
  Print["SIX_FIELD_COUPLED_SYMBOL=FAIL discriminator"];Exit[1]];
Put[<|"symbol"->symbol,"scalar_determinant"->scalarDeterminant,
  "vector_determinant"->vectorDeterminant,"alternative_scalar_determinant"->alternativeDeterminant,
  "selected_equations"->{"tt","phph","rr","tr","tth","rph"}|>,
  FileNameJoin[{stage,"six_field_coupled_symbol.wl"}]];
Print["SIX_FIELD_COUPLED_SYMBOL=PASS coupled principal symbol is singular; individual equation types do not prove coupled ellipticity"];
Print["SELECTED_PAIRING={tt:h,phph:p,rr:k,tr:Lhat,tth:Mhat,rph:ahat}; phph removes oblique scalar characteristic rays"];
ClearSystemCache[];
