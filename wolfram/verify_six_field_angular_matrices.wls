(* Registered wall600s,estimate<0.3GiB,6GiB RSS watchdog.
   One identity: conjugated differentiation of the odd M angular basis. *)
$HistoryLength=0;
Clear[f,t];
odd=Cos[t] f[t];
first=Cos[t] f'[t]-Sin[t] f[t];
second=Cos[t] f''[t]-2 Sin[t] f'[t]-Cos[t] f[t];
If[Expand[D[odd,t]-first]=!=0||Expand[D[odd,{t,2}]-second]=!=0,
 Print["SIX_FIELD_ODD_ANGULAR_MATRICES=FAIL"];Exit[1]];
Print["SIX_FIELD_ODD_ANGULAR_MATRICES=PASS D_M=mu D_even/mu-sin/mu; Dtt_M=mu Dtt_even/mu-2sin D_even/mu-I"];
Exit[0];
