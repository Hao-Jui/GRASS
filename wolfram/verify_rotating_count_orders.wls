(* R1, 600 s, estimate <=2 GiB, cap6 GiB via Formosa watchdog.
   Reuse W4 coefficients; no geometry or component re-derivation.
   DN duality: top determinants at the maximum assignment order certify
   every possible admissible weight, not just the displayed assignment. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data=Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
coefficients=data["coefficients"];
names={"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
fields={"h","p","k","Lhat","Mhat","ahat"};
radialDegree={0,1,0,2,1,0};
angularDegree={0,0,1,0,1,2};
totalDegree=radialDegree+angularDegree;
orders=Association[];
Do[
  support=Table[Flatten[Position[coefficients[name][[j]],z_/;z=!=0,{1},Heads->False]],{j,6}];
  radial=Table[If[support[[j]]==={},-1,Max[radialDegree[[support[[j]]]]]],{j,6}];
  angular=Table[If[support[[j]]==={},-1,Max[angularDegree[[support[[j]]]]]],{j,6}];
  total=Table[If[support[[j]]==={},-1,Max[totalDegree[[support[[j]]]]]],{j,6}];
  AssociateTo[orders,name->total];
  Print["R1_ORDERS row=",name," fields=",fields," radial=",InputForm[radial],
    " angular=",InputForm[angular]," total=",InputForm[total]],{name,names}];
(* Euler elimination changes only value terms. Setting every absent entry
   to order0 is a conservative upper bound including those matter terms.
   An attaining matching with positive orders proves the bound is exact. *)
sets=<|"S_B"->{"tt","rth","thph","tr","tth","rph"},
  "S_P"->{"tt","thth","rr","tr","tth","rph"}|>;
results=Association[];
Do[
  rows=sets[set];
  orderMatrix=orders/@rows;
  upperOrders=Map[Max[0,#]&,orderMatrix,{2}];
  matchingOrders=Table[Sum[upperOrders[[i,permutation[[i]]]],{i,6}],
    {permutation,Permutations[Range[6]]}];
  assignmentOrder=Max[matchingOrders];
  matching=Permutations[Range[6]][[First[FirstPosition[matchingOrders,assignmentOrder]]]];
  s=ConstantArray[2,6];t=If[set==="S_B",{0,0,-1,0,0,0},ConstantArray[0,6]];
  If[!And@@Flatten[Table[s[[i]]+t[[j]]>=upperOrders[[i,j]],{i,6},{j,6}]] ||
    Total[s]+Total[t]=!=assignmentOrder ||
    !And@@Table[orderMatrix[[i,matching[[i]]]]>0,{i,6}],
    Print["ROTATING_COUNT_R1=FAIL assignment/dual certificate"];Exit[1]];
  weightedSymbol=Table[Sum[If[totalDegree[[d]]==s[[i]]+t[[j]],
    coefficients[rows[[i]]][[j,d]] x^radialDegree[[d]] y^angularDegree[[d]],0],{d,2,6}],
    {i,6},{j,6}];
  determinant=Factor[Det[weightedSymbol]];
  Print["R1_DN set=",set," orders=",InputForm[orderMatrix],
    " s=",s," t=",t," assignment_order=",assignmentOrder,
    " attaining_matching=",matching," determinant=",InputForm[determinant]];
  If[determinant=!=0,Print["ROTATING_COUNT_R1=FAIL zero-symbol hypothesis refuted"];Exit[1]];
  AssociateTo[results,set-><|"rows"->rows,"orders"->orderMatrix,"s"->s,"t"->t,
    "assignment_order"->assignmentOrder,"symbol"->weightedSymbol,"determinant"->determinant|>];
  Print["R1_DN_ALL_WEIGHTS=PASS ",set,
    " every optimal dual has the same top homogeneous determinant0; larger dual sum has no tight matching"],
  {set,Keys[sets]}];
(* Direction statements are row normal forms, not a diagonalised coupled
   evolution theorem. R2 determines sign and magnitude of the rr coefficient. *)
If[coefficients["rr"][[3,4]]=!=0 || coefficients["rr"][[3,2]]===0 ||
  coefficients["rr"][[3,6]]===0 || coefficients["tr"][[4,4]]=!=0 ||
  coefficients["rph"][[6,4]]=!=0 || coefficients["tth"][[5,6]]=!=0,
  Print["ROTATING_COUNT_R1=FAIL row normal directions"];Exit[1]];
Print["R1_DIRECTIONS=S_P rr: first radial evolution of k with angular diffusion; sign/domain in R2. Both sets tr/rph: second angular equations for Lhat/ahat; tth: second radial equation for Mhat. S_B rth: mixed radial/angular constraint; thph: first angular constraint for k coupled to mixed ahat derivatives. These are not six independent scalar evolution equations."];
Print["R1_ELLIPTICITY=neither raw S_B nor raw S_P is DN elliptic for any weights. All covectors are characteristic for their DN symbol; no coupled well-posed marching direction follows from self-parts."];
Print["R1_SCOPE=generic r>0,0<theta<Pi rotating background; order tables use Ricci value support, full matter can add order0 only. Axis/centre/static order drops need R3/R4. No third set selected."];
Put[results,FileNameJoin[{stage,"rotating_count_orders.wl"}]];
Print["ROTATING_COUNT_R1=PASS exact derivative orders; optimal DN duals and all-weight nonellipticity"];
ClearSystemCache[];
