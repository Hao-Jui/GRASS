(* Registered600s,estimate<0.3GiB,6GiB watchdog. W5 leading vacuum branches. *)
$HistoryLength=0;
Clear[r,m];
trace={{r^(m+2),r^(-m-1)},{r^(m+1)/(m+1),-r^(-m-2)/(m+2)}};
det=FullSimplify[Det[trace],Assumptions->r>0&&Element[m,Integers]&&m>=2];
If[FullSimplify[det+(2m+3)/((m+1)(m+2))]=!=0,
 Print["SIX_FIELD_VECTOR_BOUNDARY_TRACE=FAIL"];Exit[1]];
Print["SIX_FIELD_VECTOR_BOUNDARY_TRACE=PASS finite-R simultaneous L=M=0 removes both leading branches; determinant=",InputForm[det]];
Print["SCOPE=zero endpoint values approximate compactified infinity; not exact finite-R decaying Robin data"];
Exit[0];
