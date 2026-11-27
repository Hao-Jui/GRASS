(* Wall: 60 s including startup. Leading exact-TOV displacement coefficient. *)
$HistoryLength = 0;
assume = d > 0 && b > 0 && energy > 0 && q >= 1 && gs > 0;
g = -4 Pi b^2 energy d^(q+1)/(q+1);
htt = -8 Pi b^2 energy xi d^(q+1)/(q+1);
rho = q energy xi d^(q-1);
deH = htt/2;
gaps = FullSimplify[{
    -D[g,d] - 4 Pi b^2 energy d^q,
    D[htt,{d,2}] + 8 Pi b^2 rho,
    deH - xi g,
    (d D[xi1 d^(-q),d] + q xi1 d^(-q)),
    (d D[xi1 d^(q+1),d] + q xi1 d^(q+1))/d^(q+1) - (2 q+1) xi1},
  assume];
wrongSign = FullSimplify[(deH + xi g)/xi != 0, assume && xi != 0];
Print["DISPLACEMENT_GAPS ", gaps, " WRONG_SIGN_DETECTED ", wrongSign];
If[gaps === ConstantArray[0, 5] && TrueQ[wrongSign], Print["PASS displacement_coefficient"], Exit[1]];
