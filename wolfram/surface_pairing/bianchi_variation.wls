(* Wall 30 s. Run with repository Wolfram RSS watchdog, at most 4 GiB. *)
$HistoryLength = 0;
(* Formal mixed divergence with arbitrary defect. The geometry-specific contracted
   curvature identity is checked separately in egal_six_field.wl. *)
ClearAll[ee, de, conn, dc, deriv, dd, z];
n = 4;
div[b_] := Sum[deriv[a,b] + z dd[a,b], {a,n}] +
  Sum[(conn[a,a,c] + z dc[a,a,c]) (ee[c,b] + z de[c,b]) -
      (conn[c,a,b] + z dc[c,a,b]) (ee[a,c] + z de[a,c]), {a,n}, {c,n}];
linearDiv[b_] := Sum[dd[a,b], {a,n}] +
  Sum[conn[a,a,c] de[c,b] - conn[c,a,b] de[a,c] +
      dc[a,a,c] ee[c,b] - dc[c,a,b] ee[a,c], {a,n}, {c,n}];
residual = Table[Expand[(D[div[b],z] /. z -> 0) - linearDiv[b]], {b,n}];
Print["MIXED_BIANCHI_VARIATION ", residual];
Exit[If[residual === ConstantArray[0,n], 0, 1]];
