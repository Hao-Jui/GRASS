(* One identity: Eq85's compactified second derivative rewrite in the W2 rr
   principal group. Registered600s,estimate<0.3GiB,6GiB watchdog. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data=Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
ch=data["coefficients"]["rr"][[1,4]];
cp=data["coefficients"]["rr"][[2,4]];
If[Simplify[cp-2ch]=!=0,Print["SIX_FIELD_EQ85_CHAIN=FAIL rr ratio"];Exit[1]];
j=(1-s)^2/re; js=D[j,s];
rr[fs_,fss_]:=j^2 fss+j js fs;
old=rr[hs,hss]+2rr[ps,pss];
switched=Expand[old/.pss->(-hss)];
physical=-rr[hs,hss]+2js(j hs+j ps);
If[Expand[switched-physical]=!=0,
 Print["SIX_FIELD_EQ85_CHAIN=FAIL derivative transformation"];Exit[1]];
Print["SIX_FIELD_EQ85_CHAIN=PASS c_prr=2c_hrr; switched group=-h_rr+2 J_s(h_r+p_r), J_s=-2(1-s)/re"];
Print["RR_H_SECOND_COEFFICIENT=",InputForm[ch]];
Exit[0];
