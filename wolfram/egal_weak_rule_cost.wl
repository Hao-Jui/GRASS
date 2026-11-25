(* Weak-rule cost identities (records/qnm/weak_rule_cost.md). Usage: wolframscript -file egal_weak_rule_cost.wl <1..5> *)
section = ToExpression[Last[$ScriptCommandLine]];
If[section === 1, (
(* The displacement projection, given the unphased coefficient degrees of
   displacement_response_maps and displacement_projection_column. Each
   coefficient represents an independent trial/test/helicity component. *)
$HistoryLength = 0;
ClearAll["Global`*"];
nq = 3; nn = 4;
ip = Array[p, {nq, nn}]; u = Array[v, nn];
carrier = Table[(1-x[q]) Exp[-lam phi[q]], {q, nq}];
basis = Table[a[q] + lam b[q], {q, nq}];
fluid = Table[d[q] + lam^2 g[q], {q, nq}];
direct = Total[fluid + carrier basis (ip.u)];
onGrid = Total[Table[fluid[[q]] /. lam -> 0, {q,nq}]] +
   lam^2 Sum[g[q], {q,nq}] + ((carrier basis).ip).u;
(* Source moment redistribution to a receiving grid row. *)
source = Array[z, {nq, 2}]; moment = Array[h, {nn, nq}];
gridCarrier = Table[(1-y[j]) Exp[-lam psi[j]], {j,nn}];
directRhs = Table[Sum[moment[[j,q]] (source[[q,1]]+lam source[[q,2]])/gridCarrier[[j]], {q,nq}], {j,nn}];
rhs = ((moment.source[[All,1]])+lam (moment.source[[All,2]]))/gridCarrier;
ok = Expand[direct - onGrid] === 0 && And @@ (TrueQ[Expand[#] === 0]& /@ (directRhs-rhs));
Print[If[ok,"PASS weak_cost_1","FAIL weak_cost_1"]]; ClearSystemCache[]; Exit[If[ok,0,1]]
)];
If[section === 2, (
(* Nine-node barycentric action on complex data. The terms and denominator
   depend on x alone; the consuming code sums raw products in node order. *)
$HistoryLength = 0;
ClearAll["Global`*"];
len = 9; nodes = Range[0,8]; weights = Table[(-1)^k Binomial[8,k], {k,0,8}];
re = Array[r,len]; im = Array[v,len]; raw = Array[t,len];
linear = Expand[(raw.(re+I im) - raw.re - I raw.im)/den] === 0;
cardinal = Table[Product[If[j==k,1,(x-nodes[[j]])/(nodes[[k]]-nodes[[j]])], {j,len}], {k,len}];
normalised = (weights/(x-nodes))/Total[weights/(x-nodes)];
lagrange = And @@ (TrueQ[Cancel[#] === 0]& /@ (normalised-cardinal));
node = And @@ Flatten[Table[(cardinal[[k]] /. x -> nodes[[j]]) == KroneckerDelta[j,k], {j,len},{k,len}]];
ok = linear && lagrange && node;
Print[If[ok,"PASS weak_cost_2","FAIL weak_cost_2"]]; ClearSystemCache[]; Exit[If[ok,0,1]]
)];
If[section === 3, (
(* Each coordinate metric component is the product of a phased frame and
   a helicity field. Its value and first derivatives use only first jets. *)
$HistoryLength = 0;
ClearAll["Global`*"];
poly[c_] := c[1]+c[2] r+c[3] t+c[4] r^2/2+c[5] r t+c[6] t^2/2;
first[f_] := ({f,D[f,r],D[f,t]} /. {r->0,t->0});
full = first[poly[frame] poly[phase] poly[field]];
truncated = full /. {field[4]->0,field[5]->0,field[6]->0};
fromUnits = Sum[field[k] (truncated /. Table[field[j]->KroneckerDelta[k,j],{j,3}]),{k,3}];
ok = FullSimplify[full == fromUnits];
Print[If[TrueQ[ok],"PASS weak_cost_3","FAIL weak_cost_3"]]; ClearSystemCache[]; Exit[If[TrueQ[ok],0,1]]
)];
If[section === 4, (
(* Nonzero support of each radial derivative row is contained in its
   observed common half-bandwidth, including clipped endpoint rows. *)
$HistoryLength = 0;
ClearAll["Global`*"];
n = 11; reach = 4;
dr = Table[If[Abs[i-j]<=reach,d[i,j],0],{i,n},{j,n}]; field = Array[f,n];
bounded = Table[Sum[dr[[i,j]] field[[j]],{j,Max[1,i-reach],Min[n,i+reach]}],{i,n}];
ok = Expand[dr.field-bounded] === ConstantArray[0,n];
Print[If[ok,"PASS weak_cost_4","FAIL weak_cost_4"]]; ClearSystemCache[]; Exit[If[ok,0,1]]
)];
If[section === 5, (
(* Matrix-valued jet of A times the scalar multiple b I. Includes both
   first and all three symmetric second spatial derivatives. *)
$HistoryLength = 0;
ClearAll["Global`*"];
jet[f_] := ({f, D[f,r], D[f,t], D[f,{r,2}], D[D[f,r],t], D[f,{t,2}]} /. {r->0,t->0});
poly[c_] := c[1]+c[2] r+c[3] t+c[4] r^2/2+c[5] r t+c[6] t^2/2;
left = Table[poly[a[i,j]],{i,3},{j,3}]; right = poly[b];
direct = left.(IdentityMatrix[3] right);
component = Map[jet,direct,{2}];
scale = Map[jet[# right]&,left,{2}];
ok = And @@ Flatten[Map[TrueQ[Expand[#] === 0]&,component-scale,{3}]];
Print[If[ok,"PASS weak_cost_5","FAIL weak_cost_5"]]; ClearSystemCache[]; Exit[If[ok,0,1]]
)];
