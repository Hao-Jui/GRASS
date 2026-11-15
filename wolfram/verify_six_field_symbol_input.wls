(* Harness discriminator: determinant formula versus a newline-terminated
   expected expression. Registered600 s; estimated RSS <0.2 GiB. *)
$HistoryLength=0;
ClearAll["Global`*"];
parsed = ToExpression["expected = Exp[v]\n (x^2+y^2/r^2)^2 y^2/r^2;",InputForm,HoldComplete];
Print["EXPECTED_INPUT_PARSE=",InputForm[parsed]];
expected = Exp[v]
 (x^2+y^2/r^2)^2 y^2/r^2;
inline = Exp[v]*(x^2+y^2/r^2)^2*y^2/r^2;
derived = Exp[v]*y^2*(y^2+x^2*r^2)^2/r^6;
Print["EXPECTED_ASSIGNED=",InputForm[expected]];
Print["INLINE_DETERMINANT_DIFFERENCE=",Simplify[inline-derived]];
If[expected =!= Exp[v] || Simplify[inline-derived] =!= 0,
  Print["SIX_FIELD_SYMBOL_INPUT=FAIL discriminator"];Exit[1]];
Print["SIX_FIELD_SYMBOL_INPUT=PASS formula agrees; newline terminated assignment"];
