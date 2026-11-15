(* Static verification boundary at the existing finite outer radius.
   Reuse the W7 areal operator, not a new curvature body. <0.5 GiB,600 s. *)
(* The asserted RW boundary relations are necessary. The three-field band
   reduction using them missed G2; they do not certify boundary sufficiency. *)
$HistoryLength=0;
ClearAll["Global`*"];
data=Get[FileNameJoin[{DirectoryName[$InputFileName],"stage","six_field_rw_areal.wl"}]];
angular=FullSimplify[data["equations"][[3,4]]/.ph->0];
expected=I Cos[th]Sin[th](H0[r]-H2[r]);
radial=FullSimplify[data["equations"][[2,3]]/.{H0->H,H2->H}/.
  K'[r]->H'[r]+H[r]*(2(m[r]+4 Pi r^3 p[r])/(r(r-2m[r])))];
If[FullSimplify[angular-expected]=!=0 || radial=!=0,
  Print["SIX_FIELD_STATIC_BOUNDARY=FAIL ",InputForm[{angular-expected,radial}]];Exit[1]];
Print["SIX_FIELD_STATIC_BOUNDARY=PASS outer thphi fixes k=-h; outer rtheta closes free p; no imposed p=0"];
