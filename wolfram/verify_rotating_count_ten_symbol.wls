(* R5 symbol subidentity, 600s <=2GiB estimate, cap6GiB.
   Reuse R1/W4 coefficient matrices; distinct rectangular-rank operation. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data=Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
component=Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
names={"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
coefficients=data["coefficients"];
degree={0,1,1,2,2,2};rd={0,1,0,2,1,0};ad={0,0,1,0,1,2};
orders=Table[Max[Prepend[Table[If[coefficients[name][[j,d]]===0,-1,degree[[d]]],{d,2,6}],0]],
 {name,names},{j,6}];
flatRules={nuF->Function[{r,theta},0],alphaF->Function[{r,theta},0],
 psiF->Function[{r,theta},Log[r Sin[theta]]],omegaF->Function[{r,theta},0]};
flatCoefficients=FullSimplify[coefficients/.
 Thread[component["symbols"]->component["arguments"]]/.flatRules,r>0&&0<theta<Pi];
t={1,1,0,0,0,1};s=Max/@(orders-ConstantArray[t,10]);
symbol=Table[Sum[If[degree[[d]]==s[[i]]+t[[j]],
 flatCoefficients[names[[i]]][[j,d]]x^rd[[d]]y^ad[[d]],0],{d,2,6}],{i,10},{j,6}];
symbolPoint=FullSimplify[symbol/.{r->1,theta->Pi/2},Element[{x,y,m},Reals]];
gram=FullSimplify[ConjugateTranspose[symbolPoint].symbolPoint,Element[{x,y,m},Reals]];
determinant=Factor[Det[gram]];
Print["R5_TEN_WEIGHTS s=",s," t=",t," flat_equator_gram=",InputForm[determinant]];
Print["R5_TEN_RADIAL_RANK=",MatrixRank[symbolPoint/.{x->1,y->0}],
 " angular_rank=",MatrixRank[symbolPoint/.{x->0,y->1}]];
(* Any injective rectangular DN symbol has a nonzero tight six-row minor.
   For a given minor, admissible weight sum is >= its max assignment degree.
   Larger sums have no tight matching. At equality the determinant is the
   same top homogeneous part for every dual. Compare radial assignment
   degrees first, and compute only the potentially surviving top minors. *)
radialOrders=Table[Max[Prepend[Table[If[coefficients[name][[j,d]]===0,-1,rd[[d]]],{d,2,6}],0]],
 {name,names},{j,6}];
permutations=Permutations[Range[6]];
surviving={};certificates={};
Do[
 local=orders[[rows]];localRadial=radialOrders[[rows]];
 top=Max[Table[Sum[local[[i,p[[i]]]],{i,6}],{p,permutations}]];
 radialTop=Max[Table[Sum[localRadial[[i,p[[i]]]],{i,6}],{p,permutations}]];
 positiveMatchings=Select[permutations,And@@Table[local[[i,#[[i]]]]>0,{i,6}]&];
 If[positiveMatchings==={}||Max[Table[Sum[local[[i,p[[i]]]],{i,6}],{p,positiveMatchings}]]=!=top,
  Print["ROTATING_COUNT_TEN_SYMBOL=FAIL absent-entry certificate ",rows];Exit[1]];
 AppendTo[certificates,{rows,top,radialTop}];
 If[radialTop==top,AppendTo[surviving,{rows,top}]],{rows,Subsets[Range[10],{6}]}];
Print["R5_TEN_POTENTIAL_RADIAL_MINORS=",InputForm[surviving]];
If[Length[certificates]=!=210||surviving=!={},
 Print["ROTATING_COUNT_TEN_SYMBOL=FAIL all-weights obstruction"];Exit[1]];
Print["R5_TEN_ALL_WEIGHTS=PASS all210 minors have Dr<D, every D attained by a strictly positive derivative matching; no absent/value-only entry is used for the lower bound. Any admissible DN weight sum W_I>=D>Dr, so every pure-radial maximal principal minor vanishes. Ten-row operator is not injectively DN elliptic for any weights, on the generic rotating background. The same proof covers every six-row subset."];
Put[<|"orders"->orders,"s"->s,"t"->t,"flat_symbol"->symbol,
 "flat_point_gram_determinant"->determinant,"radial_certificates"->certificates|>,FileNameJoin[{stage,"rotating_count_ten_symbol.wl"}]];
Print["ROTATING_COUNT_TEN_SYMBOL=PASS exact rectangular symbol and all-weight radial noninjectivity"];
ClearSystemCache[];
