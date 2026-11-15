(* W1 discriminator: nonzero imaginary cosecants versus missing domain refinement.
   Exact interior angle avoids coordinate poles. Estimate <0.5 GiB,600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
residual = {Im[Csc[theta]], Im[Csc[theta]^2]};
atInterior = FullSimplify[residual /. theta -> Pi/3];
expanded = FullSimplify[ComplexExpand[residual], 0 < theta < Pi];
Print["INTERIOR_EXACT=", InputForm[atInterior], "; REAL_DOMAIN=", InputForm[expanded]];
If[atInterior =!= {0,0} || expanded =!= {0,0}, Print["SIX_FIELD_REAL_DOMAIN=FAIL"];Exit[1]];
Print["SIX_FIELD_REAL_DOMAIN=PASS"];
ClearSystemCache[];
