(* Spherical m = 0 Im budget. Select one identity per fresh kernel.
   From the repository root, for example:
   gtimeout -k 5s 60s ~/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_m0_im_budget.wl pole_shift *)
budgetIdentity = Last[$ScriptCommandLine];

(* ::Section:: *)
(* pole_shift *)
If[budgetIdentity === "pole_shift",
  $HistoryLength=0;
  (* Differentiate the vanishing simple eigenvalue in left/right null coordinates.
     The determinant check retains nonsymmetric coupling to the other eigenvalue. *)
  s={{a w+e b,c w+e d},{f w+e g,h+j w+e k}};
  z=Det[s];
  slope=Cancel[-D[z,e]/D[z,w]/.{w->0,e->0}];
  gap=Cancel[slope+b/a]; wrong=Cancel[slope-b/a];
  Print["simple pole residual ",gap," opposite-sign control ",wrong];
  Exit[If[gap===0 && wrong=!=0,0,1]];
];

(* ::Section:: *)
(* weak_hat *)
If[budgetIdentity === "weak_hat",
  $HistoryLength=0;
  m={1627/1260,-4343/25200,43/1400,-109/25200,1/3150};
  (* Transpose of the row map on one arbitrary support cell, with a test q(i).
     No smoothness of the compactly supported load assumed. *)
  mono[x_,0]=1; mono[x_,k_]:=x^k;
  dual[k_]:=Expand[Sum[m[[Abs[j]+1]] ((1-t)mono[-j,k]+t mono[1-j,k]),{j,-4,4}]-mono[t,k]];
  v=Table[dual[k],{k,0,2}];
  Print["dual moment defects ",v];
  Exit[If[v[[1]]===0&&v[[2]]===0&&Expand[v[[3]]-(t-t^2-1/6)]===0,0,1]];
];

(* ::Section:: *)
(* jet_remainder *)
If[budgetIdentity === "jet_remainder",
  $HistoryLength=0;
  f=b0+b1 (s-a)+b2 (s-a)^2+b3 (s-a)^3;
  rem=Expand[f-(f/.s->a)-(s-a)(D[f,s]/.s->a)];
  gap=Expand[rem-b2 (s-a)^2-b3 (s-a)^3];
  Print["Taylor remainder ",gap," quadratic trigger ",Coefficient[rem,b2]];
  Exit[If[gap===0 && Coefficient[rem,b2]=!=0,0,1]];
];

(* ::Section:: *)
(* straddling_row *)
If[budgetIdentity === "straddling_row",
  $HistoryLength=0;
  (* In compact radius the leading vacuum-operator coefficient is A; d=s*-s.
     The field and its first derivative tend to zero on the dry side, eliminating delta masses. *)
  q=5/4; u=d^(q+1)/(a q(q+1));
  gap=FullSimplify[(a D[u,{d,2}]-d^(q-1))/d^(q-1),d>0&&a!=0];
  wrong=FullSimplify[(2a D[u,{d,2}]-d^(q-1))/d^(q-1),d>0&&a!=0];
  edge=Limit[{u,D[u,d]},d->0,Direction->"FromAbove"];
  Print["tail coefficient ",gap," traces ",edge," doubled amplitude ",wrong];
  Exit[If[gap===0 && wrong===1 && edge==={0,0},0,1]];
];

(* ::Section:: *)
(* restricted_metric *)
If[budgetIdentity === "restricted_metric",
  $HistoryLength=0;
  (* R restricts equations, P restricts fields. Test the Schur residual for arbitrary
     independent matrix entries, without assuming the two restrictions commute. *)
  aa=Array[a,{2,2}]; p=Array[z,{2,3}]; r=Array[y,{2,3}]; af=Array[f,{3,3}];
  bh=Array[b,2]; u=Array[x,3]; bf=af.u; coarse=Inverse[aa].bh;
  v=(bh-r.bf)+(r.af-aa.p).u;
  gap=Simplify[aa.(coarse-p.u)-v];
  Print["restriction split ",gap," RHS only wrong ",Expand[v-(bh-r.bf)]=!={0,0}];
  Exit[If[gap==={0,0}&&Expand[v-(bh-r.bf)]=!={0,0},0,1]];
];

(* ::Section:: *)
(* monopole_charge *)
If[budgetIdentity === "monopole_charge",
  $HistoryLength = 0;
  (* Linearize m=R(1-R'^2/g)/2 on a static spherical slice. *)
  m[x_] := (R[r]+x a[r]) (1-(R'[r]+x a'[r])^2/(g[r]+x h[r]))/2;
  dm = D[m[x],x]/.x->0;
  mr = dm-D[m[0],r] a[r]/R'[r];
  dr = a[r]+R'[r] xi[r];
  shift = {a[r]->a[r]+R'[r]z[r], a'[r]->a'[r]+R''[r] z[r]+R'[r] z'[r],
   h[r]->h[r]+z[r]g'[r]+2g[r]z'[r],xi[r]->xi[r]-z[r]};
  ward=Simplify[{(mr/.shift)-mr,(dr/.shift)-dr}];
  (* Geometric and EOS versions differ precisely by background mass slope. *)
  lhs=dm+xi[r] D[m[0],r]+4Pi R[r]^2 p[r] dr;
  rhs=mr+4Pi R[r]^2(e[r]+p[r])dr;
  split=Simplify[lhs-rhs-(D[m[0],r]/R'[r]-4Pi R[r]^2 e[r])dr];
  Print["CHARGE_SHIFT=",ward," MASS_SLOPE_SPLIT=",split];
  Exit[If[ward==={0,0} && split===0,0,1]];
];

(* ::Section:: *)
(* compression_group *)
If[budgetIdentity === "compression_group",
  $HistoryLength=0;
  (* Proper volume, Eulerian p,e from local density conservation, and their
     material corrections for independent donor pressure/energy derivatives. *)
  d=xp+(2/r-np)x; c=dl+(np+lp)x; vol=xp+(2/r+lp)x+dl;
  delta=-vol+(np/cs)xiR;
  lag={nh cs,nh}delta+{pr,er}xiR;
  remainder=lag+{hf cs,hf}(d+c);
  expected=(hf-nh){cs,1}(d+c)+{pr+nh np,er+nh np/cs}xiR;
  gap=Simplify[Join[{d+c-vol},remainder-expected]];
  Print["COMPRESSION_GROUP_GAP=",gap];Exit[If[gap==={0,0,0},0,1]];
];

(* ::Section:: *)
(* radial_work *)
If[budgetIdentity === "radial_work",
  $HistoryLength=0;
  (* Imaginary weak Euler work after tr/rr substitution, with an actual EOS and
     background jets independent of the TOV identities. Pointwise integrand
     after one integration by parts. All input scalars below are real. *)
  z=za+I zb; dz=da+I db; om=wr+I wi;
  x=z/k; comp=dz/k;
  u=f Conjugate[z]; du=f (Conjugate[dz]+(lp+2np)Conjugate[z]);
  hc=ca+I cb; nc=na+I nb; per=pa+I pb; eer=ea+I eb;
  dp=-ga comp-pr x+per; de=-enthal comp-er x+eer;
  dlam=-(np+lp)x+hc; dn=(2np+invr)dlam+mc dp+nc;
  force=u enthal (-om^2 kinetic x+dn)+u np (dp+de)-du dp;
  work=u enthal ((2np+invr)hc+nc)+(u(enthal mc+np)-du)per+u np eer +
        f/k (ga(lp+np-mc enthal)-(pr+enthal np))Conjugate[z] dz;
  mass=f enthal kinetic Abs[z]^2/k;
  gap=Simplify[ComplexExpand[Im[force-work]+2wr wi mass]];
  Print["RADIAL_WORK_GAP=",gap];Exit[If[gap===0,0,1]];
];

(* ::Section:: *)
(* phase_split *)
If[budgetIdentity === "phase_split",
  $HistoryLength=0;
  (* Exact noncommuting 2 x 2 manufactured rational example, including deliberate omission. *)
  ap={{1,I},{2,3}}; am={{3,-I},{1,2}}; bp={{2},{I}}; bm={{1},{-2I}};
  cp={{1+I,3}}; cm={{-I,1}}; q=DiagonalMatrix[{I,-1}];
  up=LinearSolve[ap,bp]; um=LinearSolve[am,bm];
  bterm=cp.LinearSolve[ap,bp-q.bm]; aterm=cp.LinearSolve[ap,q.am.um-ap.q.um]; cterm=(cp.q-cm).um;
  gap=Simplify[cp.up-cm.um-bterm-aterm-cterm];
  Print["RESOLVENT_GAP=",gap," OMIT_A=",aterm];
  Exit[If[gap==={{0}} && aterm=!={{0}},0,1]];
];

Print["Select an identity: pole_shift, weak_hat, jet_remainder, straddling_row, restricted_metric, monopole_charge, compression_group, radial_work, phase_split"];
Exit[2];
