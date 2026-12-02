(* 30 s. Three triangular pivot chords wind more than a principal determinant increment. *)
$HistoryLength = 0;
pivot = 1-u+I u;
upper = {{pivot, u, 0}, {0, pivot, 2-I}, {0, 0, pivot}};
lower = {{1,0,0}, {u,1,0}, {0,-I u,1}};
joint = lower.upper;
ratios = (Diagonal[upper] /. u->1)/(Diagonal[upper] /. u->0);
lifted = Total[Arg /@ ratios];
principal = Arg[(Det[joint] /. u->1)/(Det[joint] /. u->0)];
chordSquared = ComplexExpand[Re[pivot]^2+Im[pivot]^2];
badChord = 1-2u;
(* A seam with unitary residual: each endpoint correction can be small per pivot but large in total. *)
seam = (4+3I)/5;
seamSize = Abs[seam-1];
checks = {
  Expand[Det[joint]-pivot^3] === 0,
  Expand[chordSquared - (1/2+2(u-1/2)^2)] === 0,
  lifted === 3 Pi/2, principal === -Pi/2, lifted-principal === 2 Pi,
  (badChord /. u->1/2) === 0,
  TrueQ[seamSize<1], Im[seam^6]<0, Re[seam^6]<0,
  (* det of the real representation cannot distinguish opposite complex phases *)
  Expand[Det[{{a,-b},{b,a}}] - (a^2+b^2)] === 0,
  (Det[{{a,-b},{b,a}}] /. {a->0,b->1}) === (Det[{{a,-b},{b,a}}] /. {a->0,b->-1})};
ClearSystemCache[];
If[And @@ checks, Print["PASS pivot_phase_lift"]; Exit[0],
  Print["FAIL pivot_phase_lift ",checks]; Exit[1]];
