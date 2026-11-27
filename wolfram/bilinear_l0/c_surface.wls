(* Dispatcher wall: at most 120 s including startup and shutdown. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "form.wl"}]];

(* Local barotrope with gamma=1+1/q and positive surface rest enthalpy. *)
assumptions = depth>0 && q>0 && n0>0 && e0>0 && p0>0;
number = n0 depth^q;
energy = e0 depth^q+q p0 depth^(q+1);
pressure = p0 depth^(q+1);
sound2 = FullSimplify[D[pressure,depth]/D[energy,depth],assumptions];
coefficients = {pressure,energy+pressure,(energy+pressure) sound2};
checkIdentity["A(c) weak material coefficients have powers q+1, q, q+1",
  FullSimplify[coefficients/depth^q - {p0 depth,e0+(q+1) p0 depth,(q+1) p0 depth/q},assumptions]];
checkIdentity["A(c) the old Eulerian response does have power q-1",
  FullSimplify[((energy+pressure)/sound2)/depth^(q-1) -
    q (e0+(q+1) p0 depth)^2/((q+1) p0),assumptions]];
a = lapse[r]; b = scale[r]; radius = areal[r];
k = sphereTensor[{ktt[t,r],ktr[t,r],krr[t,r],kang[t,r]},1];
h = sphereTensor[{htt[t,r],htr[t,r],hrr[t,r],hang[t,r]},1];
matter = matterHessian[a,b,radius,energy,pressure,sound2,k,eta[t,r],h,xi[t,r],t,r];
scaled = Collect[FullSimplify[matter/depth^q,assumptions],depth];
checkIdentity["A(c) the entire affine material Hessian divided by depth^q is affine and finite",
  {FullSimplify[D[scaled,{depth,2}],assumptions], If[FreeQ[scaled,Indeterminate|ComplexInfinity],0,1]}];

(* Vacuum correction: there is nonzero Schwarzschild Weyl across the cut. *)
schwarzschildKretschmann = 48 mass^2/radiusOfCut^6;
checkIdentity["A(c) surface material weights vanish independently of nonzero vacuum curvature",
  {Limit[number,depth->0,Direction->"FromAbove",Assumptions->q>0 && n0>0],
    If[TrueQ[FullSimplify[schwarzschildKretschmann>0,mass>0 && radiusOfCut>2 mass]],0,1]}];
Print["PASS A(c) ALL"];
