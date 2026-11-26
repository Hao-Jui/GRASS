(* Wall 30 s. Run with repository Wolfram RSS watchdog, at most 4 GiB. *)
$HistoryLength = 0;
ClearAll[r, e, p, nu, x, k, z1, z2, aa];
w = e[r]+p[r];
trMass = -4 Pi r^2 w x[r];
deltaE = -w (x'[r]+(2/r-nu'[r]) x[r])-e'[r] x[r];
chain = FullSimplify[(D[trMass,r]/(4 Pi r^2)-deltaE) /. p'[r] -> -w nu'[r], r>0];
boundary = Expand[k[r] D[trMass,r]+k'[r] trMass-D[k[r] trMass,r]];
green = Expand[z1[r] D[aa[r] z2'[r],r]-D[aa[r] z1'[r],r] z2[r] -
  D[aa[r](z1[r] z2'[r]-z1'[r] z2[r]),r]];
Print["CONTINUITY_TR_TT_AND_GREEN ", {chain,boundary,green}];
Exit[If[{chain,boundary,green} === {0,0,0}, 0, 1]];
