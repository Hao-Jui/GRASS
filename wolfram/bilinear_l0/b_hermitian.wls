(* Dispatcher wall: at most 120 s including startup and shutdown. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "form.wl"}]];

g = DiagonalMatrix[{-a^2,b^2,radius^2,radius^2}];
gi = Inverse[g];
h = sphereTensor[{htt[t,r],htr[t,r],hrr[t,r],hang[t,r]},1];
k = sphereTensor[{ktt[t,r],ktr[t,r],krr[t,r],kang[t,r]},1];
basis = IdentityMatrix[4];
twoForms = (Outer[Times,basis[[#[[1]]]],basis[[#[[2]]]]] -
    Outer[Times,basis[[#[[2]]]],basis[[#[[1]]]]]) & /@ Subsets[Range[4],{2}];
sectional = Array[section,Length[twoForms]];
tidal[metric_] := Total[MapThread[#1 (#2.gi.metric.gi.Transpose[#2]) &,{sectional,twoForms}]];
ric = tidal[g];
checkIdentity["A(b) curvature potential is symmetric on arbitrary spherical off-shell fields",
  Expand[Tr[gi.k.gi.curvaturePotential[h,g,gi,ric,tidal[h]]] -
    Tr[gi.h.gi.curvaturePotential[k,g,gi,ric,tidal[k]]]]];
checkIdentity["A(b) fixed-current matter Hessian is symmetric on arbitrary off-shell backgrounds",
  Expand[matterHessian[lapse[r],scale[r],areal[r],rhoFluid[r],pFluid[r],sound[r],
    k,eta[t,r],h,xi[t,r],t,r] - matterHessian[lapse[r],scale[r],areal[r],rhoFluid[r],pFluid[r],sound[r],
    h,xi[t,r],k,eta[t,r],t,r]]];

(* Local real Hessian in value/radial/time jets. Its rows include both material
   and metric variables, so these factors test the mixed blocks as well. *)
variables = {amp,gravitySlope,phaseSlope,angle};
reals = And @@ (Element[#,Reals] & /@ variables);
jet[sign_] := {
  {amp Exp[-sign I frequency angle],0,0},
  {amp Exp[-sign I frequency angle] (gravitySlope-sign I frequency phaseSlope),
    amp Exp[-sign I frequency angle],0},
  {sign I frequency amp Exp[-sign I frequency angle],0,0},
  {0,0,1},
  {0,0,sign I frequency}
};
realHessian = Table[entry[Min[i,j],Max[i,j]],{i,5},{j,5}];
reals = reals && And @@ (Element[#,Reals] & /@ DeleteDuplicates[Flatten[realHessian]]);
pencil = Transpose[jet[-1]].realHessian.jet[1];
checkIdentity["A(b) analytic phase factors imply K(omega)=K(conjugate omega)^dagger",
  FullSimplify[Expand[pencil-ConjugateTranspose[pencil /. frequency -> Conjugate[frequency]]],
    reals]];
checkIdentity["A(b) arbitrary real-axis volume and mixed blocks are Hermitian",
  FullSimplify[Expand[pencil-ConjugateTranspose[pencil]],reals && Element[frequency,Reals]]];

(* Paired Schur identity in the direct action convention, with independent
   complex blocks, a nonzero indefinite outer load and a one-sided wrong variant. *)
anti[matrix_] := (matrix-ConjugateTranspose[matrix])/(2 I);
inner = {{3,1,0},{1,4,1-I},{0,1+I,-3}};
outer = {{-I,0,0},{0,0,0},{0,0,I}};
left = {{2,I},{1+I,3},{0,1}};
right = ConjugateTranspose[left];
direct = {{2,I},{-I,3}};
response = -LinearSolve[inner+outer,left];
schur = direct+right.response;
boundaryWork = ConjugateTranspose[response].anti[outer].response;
badResponse = -LinearSolve[inner+outer,left+{{0,0},{0,0},{I/10,0}}];
wrongGap = anti[direct+right.badResponse]-ConjugateTranspose[badResponse].anti[outer].badResponse;
checkIdentity["A(b) Schur anti-Hermitian work is boundary-only and an unpaired coupling fails",
  {anti[schur]-boundaryWork, If[wrongGap === ConstantArray[0,{2,2}],1,0]}];
Print["PASS A(b) ALL"];
