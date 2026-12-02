(* Wall 30 s including startup. Positive two-term shift in the tail power.
   EQ:70,653. Verify the derivative certificate, whose integral has known endpoints. *)
$HistoryLength = 0;
certificate = D[t^(k + 1) (1 - f t)^q, t] -
  ((k + q + 1) t^k (1 - f t)^q - q t^k (1 - f t)^(q - 1));
proof = FullSimplify[certificate, 0 < t < 1 && 0 < f <= 1 && q >= 1 && k >= 0];
ClearSystemCache[];
If[TrueQ[proof === 0], Print["PASS tail_shift"]; Exit[0],
  Print["FAIL tail_shift ", InputForm[proof]]; Exit[1]];
