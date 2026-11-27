(* Wall: 60 s including startup. Analytic GRASS EOS tail. *)
$HistoryLength = 0;
assume = a > 0 && k > 0 && q >= 1 && H > 0;
gamma = 1 + 1/q;
n = (a (Exp[H] - 1)/(gamma k q))^q;
p = k n^gamma;
e = a n + q p;
w = e + p;
cs2 = (1 - Exp[-H])/q;
gaps = FullSimplify[{w - a Exp[H] n, D[p, H] - w,
    D[e, H] - w/cs2, D[p, H]/D[e, H] - cs2}, assume];
Print["TAIL_GAPS ", gaps];
If[gaps === ConstantArray[0, 4], Print["PASS tail_response"], Exit[1]];
