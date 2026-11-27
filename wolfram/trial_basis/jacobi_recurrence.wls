(* Wall: 50 s including startup. Generalize the production alpha=0 recurrence. *)
$HistoryLength = 0;

gaps = Flatten[Table[
  previous = 1;
  current = ((alpha + beta + 2) z + alpha - beta)/2;
  Join[{Expand[current - JacobiP[1, alpha, beta, z]]}, Table[
    t = 2 j + alpha + beta;
    denominator = 2 j (j + alpha + beta) (t - 2);
    next = Expand[((t - 1) (t (t - 2) z + alpha^2 - beta^2) current -
        2 (j + alpha - 1) (j + beta - 1) t previous)/denominator];
    previous = current;
    current = next;
    Expand[next - JacobiP[j, alpha, beta, z]], {j, 2, 12}]],
  {alpha, {0, 1, 3/2, 7/3}}, {beta, {1/2, 3/2, 9/2, 19/2}}]];
Print["JACOBI_RECURRENCE ", Count[gaps, 0], "/", Length[gaps]];
If[AllTrue[gaps, SameQ[#, 0] &], Print["PASS jacobi_recurrence"]; Exit[0], Exit[1]];
