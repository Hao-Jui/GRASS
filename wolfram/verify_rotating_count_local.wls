(* R4 analytic class, 600s, <=2GiB estimate, cap6GiB. Reuse W5's exact
   W2-to-flat substitution via its optional export hook, no re-derivation. *)
$HistoryLength=0;
ClearAll["Global`*"];
RotatingCount`ExportFlatOnly=True;
Catch[Get[FileNameJoin[{DirectoryName[$InputFileName],"verify_six_field_boundary.wls"}]],
 RotatingCount`ExportFlatOnly];
RotatingCount`ExportFlatOnly=False;
flatData=Get[FileNameJoin[{stage,"rotating_count_flat.wl"}]];
ricciFlat=flatData["ricci"];fieldArguments=flatData["arguments"];
gravityValues={r^q H[theta],r^q P[theta],r^q K[theta],0,0,r^(q-1)A[theta]};
gravity=FullSimplify[(ricciFlat/.fieldRules[gravityValues])/.r->1,
 0<theta<Pi&&Element[{q,m},Reals]];
vectorValues={0,0,0,r^q V[theta],r^(q+1)W[theta],0};
vector=FullSimplify[(ricciFlat/.fieldRules[vectorValues])/.r->1,
 0<theta<Pi&&Element[{q,m},Reals]];
Print["R4_FLAT_GRAVITY=",InputForm[Thread[names->gravity]]];
Print["R4_FLAT_VECTOR=",InputForm[Thread[names->vector]]];
(* Reuse W6 divergence, including its solved-row forcing, not a second
   coordinate divergence implementation. *)
bianchi=Get[FileNameJoin[{stage,"six_field_bianchi.wl"}]];
divergence=bianchi["divergence"]+bianchi["solved_residual_forcing"];
residualNames={ett,etr,etth,etph,err,erth,erph,ethth,ethph,ephph};
bgData=Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
backgroundFlat=Thread[bgData["arguments"][[1;;24]]->Flatten[jets/@{0,Log[r Sin[theta]],0,0}]];
residualB={0,0,0,0,r^(q-2)ra[theta],0,0,r^q rb[theta],0,r^q Sin[theta]^2 rc[theta]};
rulesB=Thread[Flatten[jets/@(#[r,theta]&/@residualNames)]->Flatten[jets/@residualB]];
divB=FullSimplify[(divergence/.backgroundFlat/.rulesB)/.r->1,
 0<theta<Pi&&Element[{q,m},Reals]];
expectedB={0,((q+2)ra[theta]-q(rb[theta]+rc[theta]))/2,
 (-ra'[theta]+rb'[theta]-rc'[theta])/2+Cot[theta](rb[theta]-rc[theta]),
 I m(rc[theta]-ra[theta]-rb[theta])/2};
assert["R4_B_RESIDUAL_BIANCHI",zeroQ[divB-expectedB],divB];
Print["R4_B_ALL_ANGULAR=PASS analytic class flat homogeneous branch: m!=0 gives rc=ra+rb; angular equation (sin(theta)*ra)'=0 and analytic axis remove ra; radial equation q*rb=0. Thus q!=0 branches satisfy all ten rows. q=0 is an excluded centre/nondecaying infinity integration sector, not a gauge family."];
residualP={0,0,0,0,0,r^(q-1)jj[theta],0,0,r^q Sin[theta]kk[theta],r^q Sin[theta]^2 cc[theta]};
rulesP=Thread[Flatten[jets/@(#[r,theta]&/@residualNames)]->Flatten[jets/@residualP]];
divP=FullSimplify[(divergence/.backgroundFlat/.rulesP)/.r->1,
 0<theta<Pi&&Element[{q,m},Reals]];
expectedP={0,jj'[theta]+Cot[theta]jj[theta]-q cc[theta]/2,
 (q+1)jj[theta]-cc'[theta]/2-Cot[theta]cc[theta]+I m Csc[theta]kk[theta],
 Sin[theta](kk'[theta]+2Cot[theta]kk[theta])+I m cc[theta]/2};
assert["R4_P_RESIDUAL_BIANCHI",zeroQ[divP-expectedP],divP];
cRule=cc->Function[{theta},2(jj'[theta]+Cot[theta]jj[theta])/q];
kRule=kk->Function[{theta},-I m jj[theta]/(q Sin[theta])];
jOperator=jj''[theta]+3Cot[theta]jj'[theta]-
 (q(q+1)+2+(m^2-1)Csc[theta]^2)jj[theta];
assert["R4_P_RESIDUAL_REDUCTION",zeroQ[(q expectedP[[3]]/.cRule/.kRule)+jOperator]];
assert["R4_P_RESIDUAL_AXIS_CONSTANT",zeroQ[(expectedP[[4]]/.cRule/.kRule)]];
jGegenbauer=Sin[theta]^(m-1)pol[Cos[theta]];
gegenbauer=FullSimplify[(jOperator/.jj->Function[{theta},Sin[theta]^(m-1)pol[Cos[theta]]])/
 Sin[theta]^(m-1),0<theta<Pi];
gegenbauerExpected=(1-Cos[theta]^2)pol''[Cos[theta]]-(2m+2)Cos[theta]pol'[Cos[theta]]-
 (q(q+1)+m(m+1))pol[Cos[theta]];
assert["R4_P_GEGENBAUER_ALL_DEGREES",zeroQ[gegenbauer-gegenbauerExpected],gegenbauer];
assert["R4_P_GEGENBAUER_EIGENVALUE",Expand[m(m+1)+n(n+2m+1)-(m+n)(m+n+1)]===0];
Print["R4_P_RESIDUAL_INDICIAL=PASS analytic-axis residuals jj=sin^(m-1)*GegenbauerC[n,m+1/2,cos(theta)], n odd>=1 by equatorial parity, j=m+n: q(q+1)+j(j+1)=0. Roots -1/2+/-i*sqrt(j(j+1)-1/4), both decay, neither analytic at centre. This verifies residual branches; metric lifting/existence is separate."];
(* Arbitrary scalar angular harmonic, no l cutoff. *)
scalarRules={H->Function[{theta},yy[theta]],P->Function[{theta},-yy[theta]],
 K->Function[{theta},-yy[theta]],A->Function[{theta},0]};
harmonicRule=yy''[theta]->-Cot[theta]yy'[theta]+(m^2 Csc[theta]^2-l(l+1))yy[theta];
scalarRows=FullSimplify[(gravity/.scalarRules)/.harmonicRule,0<theta<Pi];
assert["R4_SCALAR_ALL_L",zeroQ[scalarRows/.q->l]&&zeroQ[scalarRows/.q->-l-1],scalarRows];
Print["R4_SCALAR_BRANCH=PASS analytic class flat leading scalar q=l,-l-1, (h,p,k,a)=(Y,-Y,-Y,0), every l=m,m+2,...; one regular and one decaying harmonic. Static reduction reproduces inherited B flat determinant q*(lambda-q-q^2), with q=0 removed."];
(* Explicit all-j vector obtained from curl(v)=grad(psi), v_phi=0. *)
vectorRules={V->Function[{theta},Sin[theta]yy'[theta]/(I m)],
 W->Function[{theta},-q Sin[theta]^2 yy[theta]/(I m)]};
(* The vector ansatz differentiates Y once, so its second-order rows contain
   Y'''. Reuse the differentiated harmonic-rule route of the static count. *)
harmonicThird=yy'''[theta]->D[-Cot[theta]yy'[theta]+(m^2 Csc[theta]^2-l(l+1))yy[theta],theta];
vectorRows=FullSimplify[(vector/.vectorRules)/.harmonicThird/.harmonicRule,0<theta<Pi];
assert["R4_VECTOR_ALL_J",zeroQ[vectorRows/.q->l]&&zeroQ[vectorRows/.q->-l-1],vectorRows];
Print["R4_VECTOR_BRANCH=PASS analytic class flat leading vector q=j,-j-1, j=m+1,m+3,... by equator parity. Lhat has r^q, Mhat r^(q+1); one regular and one decaying harmonic. A gradient ambiguity preserving v_phi=0 has im*f=0, hence zero for m>=2."];
(* Reproduce the existing static scalar determinant, rather than substituting
   the rotating leading identities for the previously proved static count. *)
staticRules={H->Function[{theta},hs yy[theta]],P->Function[{theta},ps yy[theta]],
 K->Function[{theta},ks yy[theta]],A->Function[{theta},0]};
staticRows=FullSimplify[(gravity[[{1,6,9}]]/.staticRules)/.harmonicRule,0<theta<Pi];
staticRows=FullSimplify[staticRows/{yy[theta],yy'[theta],I m(Cot[theta]yy[theta]-yy'[theta])},0<theta<Pi];
staticMatrix=Table[Coefficient[staticRows[[i]],amp],{i,3},{amp,{hs,ps,ks}}];
assert["R4_STATIC_B_DETERMINANT",Factor[Det[staticMatrix]-q(l(l+1)-q-q^2)]===0,staticMatrix];
inheritedStatic=Get[FileNameJoin[{stage,"six_field_static_degree_counts.wl"}]];
assert["R4_STATIC_INHERITED_DETERMINANT",Factor[Det[inheritedStatic["B_matrix"]]-q(lambda-q-q^2)]===0];
Print["R4_STATIC_REDUCTION=PASS analytic class inherited scalar B determinant q*(lambda-q-q^2), regular scalar count1 per l; static result retained, not upgraded to rotating existence."];
(* A refusal discriminator for analytic existence, not an Einstein-fluid
   counterexample. The actual gauge radial coefficient is in staged R3. *)
gaugeData=Get[FileNameJoin[{stage,"rotating_count_gauge.wl"}]];
gaugeCentre=FullSimplify[gaugeData["radial_coefficient"]/.
 {psiF->Function[{r,theta},Log[r Sin[theta]]+r^2 beta2[theta]],
  alphaF->Function[{r,theta},r^2 alpha2[theta]]},r>0&&0<theta<Pi];
assert["R4_IRREGULAR_COEFFICIENT",zeroQ[gaugeCentre-2r^3(beta2[theta]-alpha2[theta])]];
formalCoefficient=-2^nn Pochhammer[mm/2,nn]/aa^(nn+1);
recurrence=FullSimplify[FunctionExpand[
 aa formalCoefficient-(mm+2nn-2)(formalCoefficient/.nn->nn-1)],
 Element[nn,Integers]&&nn>=1&&mm>0&&aa!=0];
assert["R4_ANALYTIC_REFUSAL_RECURRENCE",recurrence===0,recurrence];
ratio=FullSimplify[FunctionExpand[(formalCoefficient/.nn->nn+1)/formalCoefficient],
 Element[nn,Integers]&&nn>=0&&mm>0&&aa!=0];
assert["R4_ANALYTIC_REFUSAL_RATIO",FullSimplify[ratio-(mm+2nn)/aa]===0,ratio];
Print["R4_CONVERGENCE_DISCRIMINATOR=PASS r^3*f_r=aa*f+r^mm has unique formal coefficients -2^n*Pochhammer[mm/2,n]/aa^(n+1); successive ratio (mm+2n)/aa is unbounded, so radius0 for aa!=0,mm>0. This is not an exhibited physical failure; it refutes a formal-rank-only proof of analytic existence for an irregular centre."];
Put[<|"gravity"->gravity,"vector"->vector|>,FileNameJoin[{stage,"rotating_count_local.wl"}]];
Print["ROTATING_COUNT_R4=STOP analytic class rotating convergent branch counts unproved. All-angular flat leading identities and inherited static reduction pass, but rotating recurrence compatibility and a convergence majorant/structural cancellation of the r^3*d_r term are not established. Necessary indicial branches are not counts of convergent solutions. S_P extra residual branches have no certified metric lift here. Cannot infer free boundary data, square closure or global kernel. GR incomplete; Step N not authorised by the gate."];
ClearSystemCache[];
Exit[3];
