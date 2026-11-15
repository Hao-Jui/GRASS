(* Shared W5 ordinary spherical-coordinate jets and field substitution. *)
jets[value_] := {value,D[value,r],D[value,theta],D[value,{r,2}],
  D[value,r,theta],D[value,{theta,2}]};
fieldRules[values_] := Thread[fieldArguments->Flatten[jets /@ values]];
