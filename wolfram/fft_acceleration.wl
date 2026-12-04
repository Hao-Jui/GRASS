(* Dispatcher only, through the 2 GiB Wolfram RSS watchdog. Exact arithmetic.
   Per-section wall limits in seconds. No production input or output files. *)
$HistoryLength = 0;
failedSections = {};
SetAttributes[checkIdentity, HoldAll];
checkIdentity[name_String, seconds_Integer, calculation_] := Module[{ok},
  ok = TimeConstrained[Check[calculation, False], seconds, $Aborted];
  If[TrueQ[ok], Print["PASS ", name],
    AppendTo[failedSections, name]; Print["FAIL ", name, " result=", ok]];
  ClearSystemCache[];
];
allZero[expr_] := AllTrue[Flatten[{expr}], TrueQ[Simplify[# == 0]] &];

(* D shifted-Jacobi channels, the two one-dimensional endpoint constraints,
   and the descending DCT-I with half endpoint coefficients. Wall 30 s. *)
checkIdentity["displacement_ray_coordinates", 30, Module[
  {x, mu, f, g, h, d = 4, jmax = 2, kmax = 2, poly, zonal, polar, slope,
   c, coeff, basis, lower, upper, native, recovered, i, j, k},
  (* Nonzero column norms can be absorbed into the arbitrary amplitudes. *)
  poly[j_, v_] := JacobiP[j, 0, v + 1/2, 2 x - 1];
  zonal[k_] := LegendreP[2 k, 3/5];
  polar[k_] := -4/5 (D[LegendreP[2 k, mu], mu] /. mu -> 3/5);
  slope[k_] := ((1-mu^2) D[LegendreP[2 k, mu], {mu, 2}] -
    mu D[LegendreP[2 k, mu], mu]) /. mu -> 3/5;
  c[j_, k_] := (-1)^(j+k) (3 + 2 j + k);
  f = Sum[c[j,k] zonal[k] x^k poly[j,2 k+1], {k,0,kmax}, {j,0,jmax}] +
    Sum[(k+2) 2 k x^(k-1) zonal[k], {k,1,kmax}];
  g = Sum[c[j,k] polar[k] x^k poly[j,2 k], {k,1,kmax}, {j,0,jmax}] +
    Sum[(k+2) x^(k-1) polar[k], {k,1,kmax}];
  h = Sum[c[j,k] slope[k] x^k poly[j,2 k], {k,1,kmax}, {j,0,jmax}] +
    Sum[(k+2) x^(k-1) slope[k], {k,1,kmax}];
  coeff[expr_] := Table[Simplify[2/d If[i == 0 || i == d, 1/2, 1]
    Total[Table[If[j == 0 || j == d, 1/2, 1] Cos[Pi i j/d]
      (expr /. x -> (1+Cos[Pi j/d])/2), {j,0,d}]]], {i,0,d}];
  basis = Table[ChebyshevT[i,2 x-1], {i,0,d}];
  lower = 3 {polar[1],slope[1]};
  upper = Last[coeff[c[jmax,kmax] x^kmax poly[jmax,2 kmax]]] {polar[kmax],slope[kmax]};
  native = {f,g,h};
  recovered = Prepend[lower + Total[Table[({coeff[g],coeff[h]}[[All,i+1]]) *
      (basis[[i+1]]-(-1)^i), {i,1,d-1}]] + upper (Last[basis]-(-1)^d),
    coeff[f].basis];
  allZero[native-recovered] && allZero[D[native-recovered,x]] &&
    !allZero[lower-{First[coeff[g]],First[coeff[h]]}]
]];

(* Transposed IL test at irregular fitted radii, including a repeat, zero
   and a signed zero-volume site. Physical radial units enter both sides. Wall 12 s. *)
checkIdentity["potential_ray_transpose", 12, Module[
  {x, rho, points = {0,1/7,3/5,3/5,4/5}, v = 2, re = 5/3, degree = 4,
   xmax = 16/25, basis, transform, values, slopes, volume, y, direct, lift,
   trial, ray, q, i, k, signed, data, moments, adjoint, wrong},
  basis = Table[ChebyshevT[i,2 x/xmax-1], {i,0,degree}];
  transform = Table[(-1)^(i+q) (1+i q)/(i+q), {i,2 (degree+1)}, {q,3}];
  values = Table[basis /. x -> rho^2, {rho,points}];
  slopes = Table[D[basis,x] /. x -> rho^2, {rho,points}];
  volume = {2,3,0,7,1}/11;
  y = Table[(q+i I)/(1+i q), {q,Length[points]}, {i,3}];
  signed = Table[volume[[q]] {1,-1,-1} y[[q]], {q,Length[points]}];
  trial = {rho^v basis, D[rho^v (basis /. x -> rho^2),rho]/re,
    rho^v basis};
  ray = Table[{(trial[[1]] /. x -> rho^2).Take[transform,degree+1],
    trial[[2]].Take[transform,degree+1], (trial[[3]] /. x -> rho^2).Take[transform,-degree-1]}
    /. rho -> points[[q]], {q,Length[points]}];
  direct = Total[Table[Transpose[ray[[q]]].signed[[q]], {q,Length[points]}]];
  data = 2 points^(v+1) signed[[All,2]]/re;
  moments = Transpose[values].data;
  adjoint = Table[(4 k/xmax) Total[Table[
    If[OddQ[k-i], If[i==0,1/2,1] moments[[i+1]],0], {i,0,k-1}]], {k,0,degree}];
  wrong = Table[(4 k/xmax) Total[Table[
    If[OddQ[k-i],moments[[i+1]],0], {i,0,k-1}]], {k,0,degree}];
  lift = Transpose[transform].Join[
    Transpose[values].(points^v signed[[All,1]]+v points^(v-1) signed[[All,2]]/re) +
    adjoint,
    Transpose[values].(points^v signed[[All,3]])];
  allZero[direct-lift] && !allZero[direct] && allZero[adjoint-Transpose[slopes].data] &&
    !allZero[wrong-adjoint]
]];

(* Two rays scatter to the same centre. W and Wr differ and the lapse,
   carrier and solved field contribute independent derivatives. Wall 15 s. *)
checkIdentity["displacement_return_jets", 15, Module[
  {e, v, w, wr, z, u, native, reduced, direct, fast, pieces, r, q, j, k, p},
  e = {{{1,2,-1},{0,1,3}}, {{2,0,1},{-1,1,1}}};
  v = {{{1,0},{2,1}}, {{1,2},{-1,1}}};
  w = {{{1/2,1/2,0},{0,1,0}}, {{1/3,0,2/3},{0,0,1}}};
  wr = {{{-1,1,0},{-2,2,0}}, {{-3,0,3},{-4,0,4}}};
  u = {{1+z I,z^2},{2-z,z+I},{z^2-I,1-z^2}};
  pieces[r_,q_] := Exp[-(r+q) z] ((r+q z) w[[r,q]]+(1-r z) wr[[r,q]]);
  native = Total[Flatten[Table[Outer[Times,v[[r,q]].e[[r]],pieces[r,q]], {r,2},{q,2}],1]];
  reduced = Table[Total[Table[Outer[Times,v[[r,q]],pieces[r,q]], {q,2}]], {r,2}];
  direct = Table[D[native.u,{z,j}] /. z->0, {j,0,2}];
  fast = Table[Total[Flatten[Table[Binomial[j,k] Transpose[e[[r]]].
    (D[reduced[[r]],{z,k}] /. z->0).(D[u,{z,j-k}] /. z->0), {k,0,j},{r,2}],1]], {j,0,2}];
  p = Transpose[e[[2]]].(reduced[[2]] /. z->0);
  allZero[direct-fast] && !allZero[p[[All,1]]] &&
    !allZero[D[native,z].D[u,z] /. z->0]
]];

(* Local signed discrete product moments on arbitrary native points. Wall 8 s. *)
checkIdentity["local_toeplitz_hankel", 8, Module[
  {x = {-1,-2/7,1/5,1/5,1}, w = {2,-3,0,1,4}, t, m, native, i, j},
  t = Table[(ChebyshevT[i,#] & /@ x), {i,0,8}];
  m = t.w;
  native = Take[t,5].DiagonalMatrix[w].Transpose[Take[t,5]];
  allZero[native-Table[(m[[1+i+j]]+m[[1+Abs[i-j]]])/2, {i,0,4},{j,0,4}]]
]];

(* Native-point transposed moments by a rational generating function.
   Each repeated coordinate keeps its own original signed weight. Wall 8 s. *)
checkIdentity["nonuniform_moment_series", 8, Module[
  {x = {-1,1/7,1/7,2/3,1}, w = {2,-I,3,0,1+I}, f, series, v, i},
  f = Together[w.((1-x v)/(1-2 x v+v^2))];
  series = Normal[Series[f,{v,0,9}]];
  allZero[Table[Coefficient[series,v,i]-w.(ChebyshevT[i,#] & /@ x),{i,0,9}]] &&
    Binomial[32,16] == 601080390
]];

(* Laurent variable v represents exp(i theta). No uniform frequency-grid
   assumption. The numerator cannot cancel the reciprocal poles. Wall 8 s. *)
checkIdentity["lobatto_five_harmonics", 8, Module[
  {v, c, h, a0, a1, a2, z, dry, reconstructed, reciprocal},
  z = c+h (v+1/v)/2;
  dry = a0+a1 z+a2 z^2;
  reconstructed = a0+c a1+(c^2+h^2/2) a2+
    h (a1+2 c a2) (v+1/v)/2+h^2 a2 (v^2+v^-2)/4;
  reciprocal = Together[1/(2+(v+1/v)/2)];
  allZero[Expand[dry-reconstructed]] &&
    PolynomialGCD[Numerator[reciprocal],Denominator[reciprocal]] === 1 &&
    Exponent[Denominator[reciprocal],v] == 2
]];

(* Independent exponential rates and a growing rational Schur pivot. Wall 10 s. *)
checkIdentity["carrier_and_schur_degree", 10, Module[
  {z, rates = {0,2,5}, v, a = {1,4,-1,2,3}, p = {1}, band, k},
  v = Table[D[Exp[-rate z],{z,k}] /. z->0, {k,0,2},{rate,rates}];
  AppendTo[p,z-First[a]];
  Do[AppendTo[p,Expand[(z-a[[k]]) Last[p]-p[[-2]]]], {k,2,Length[a]}];
  band = DiagonalMatrix[z-a]+DiagonalMatrix[{1,1,1,1},1]+DiagonalMatrix[{1,1,1,1},-1];
  Det[v] != 0 && allZero[Det[band]-Last[p]] &&
    (And @@ Table[Exponent[p[[k+1]],z] == k &&
      Exponent[PolynomialGCD[p[[k+1]],p[[k]]],z] == 0, {k,Length[a]}]) &&
    Det[{{0,1},{1,2}}] != 0
]];

(* Full commutator and disjoint-index displacement of angular derivative. Wall 8 s. *)
checkIdentity["angular_displacement", 8, Module[
  {x = {1,3,7,10,16}/19, w, z, d, comm, i, j, odd = {1,3,5}, even = {2,4}},
  w = Table[1/(Times @@ Delete[x[[i]]-x,i]), {i,Length[x]}];
  d = Table[If[i==j,0,w[[j]]/(w[[i]] (x[[i]]-x[[j]]))],{i,5},{j,5}];
  d -= DiagonalMatrix[Total /@ d];
  z = DiagonalMatrix[x]; comm = z.d-d.z;
  allZero[comm-Outer[Times,1/w,w]+IdentityMatrix[5]] &&
    MatrixRank[comm[[odd,even]]] == 1 && MatrixRank[comm] == 5 &&
    allZero[z.d.d-d.d.z-comm.d-d.comm]
]];

(* Native unnormalized x derivatives, y derivatives divided by k!.
   Two independent scalar channels can exceed scalar displacement rank. Wall 15 s. *)
checkIdentity["confluent_loewner_generators", 15, Module[
  {x,y,fs,l,lo,delta,expected,nodes = {-3,-1}, support = {2,4,5},
   i,k,g,r,rows,cols,rankExample},
  fs = {Function[t,t^3+2 t+1],Function[t,t^4-t^2]};
  l[g_] := Cancel[(fs[[g]][y]-fs[[g]][x])/(x-y)];
  lo[g_,i_,k_] := If[i<0 || k<0,0,D[l[g],{x,i},{y,k}]/k!];
  delta[g_,i_,k_] := (x-y) lo[g,i,k]+i lo[g,i-1,k]-lo[g,i,k-1];
  expected[g_,i_,k_] := KroneckerDelta[i,0] D[fs[[g]][y],{y,k}]/k!-
    KroneckerDelta[k,0] D[fs[[g]][x],{x,i}];
  rows = Tuples[{nodes,Range[2]}]; cols = support;
  rankExample = Table[delta[r[[2]],0,0] /. {x->r[[1]],y->k}, {r,rows},{k,cols}];
  allZero[Table[delta[g,i,k]-expected[g,i,k],{g,2},{i,0,2},{k,0,2}]] &&
    MatrixRank[rankExample] == 3
]];

If[failedSections === {}, Exit[0], Print["Failed sections: ",failedSections]; Exit[1]];
