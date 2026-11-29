$HistoryLength = 0;

check[label_, test_] := (
  If[TrueQ[FullSimplify[test]], Print["PASS ", label], Print["FAIL ", label]; Exit[1]];
  ClearSystemCache[]);

(* ::Section:: *)
(* Peano representation and its first-derivative consequence, on complete centered rows. *)
Clear[h, y, z];
ds1 = {-1, 9, -45, 0, 45, -9, 1}/(60 h);
ds2 = {2, -27, 270, -490, 270, -27, 2}/(180 h^2);
c = {1/90, -23/180, 37/30, -23/180, 1/90};
hatNumerator = Expand[Total[Table[c[[j + 3]] z^(j + 2), {j, -2, 2}]] (1-z)^2];
check["translated hats give the native centered second difference",
  CoefficientList[hatNumerator, z] == h^2 ds2];
check["centered commute with multiplication by radius", Range[-3, 3] h ds2 == 2 ds1];
oneSided1 = {-147,360,-450,400,-225,72,-10}/(60 h);
oneSided2 = {812,-3132,5265,-5080,2970,-972,137}/(180 h^2);
check["wrongly extending the centered commutator to a one-sided row",
  Together[First[Range[0,6] h oneSided2-2 oneSided1]] == 49/(10 h)];

(* ::Section:: *)
(* Summed hat moments on one lattice cell; t is its local fractional coordinate. *)
Clear[t];
mom[n_] := Expand[Total[Table[c[[j+3]] ((1-t) (t+j)^n + t (t+j-1)^n), {j,-2,2}]]];
check["Bernoulli kernel moments through cubic",
  Table[mom[n], {n,0,3}] == {1, 0, -BernoulliB[2,t], -2 BernoulliB[3,t]}];
check["higher moments through fifth have zero mean",
  Table[Integrate[mom[n], {t,0,1}], {n,1,5}] == ConstantArray[0,5]];

(* ::Section:: *)
(* Only the first carrier derivative cancels in the bare centered Taylor comparison. *)
Clear[a, b, aSlope, chi, chiSlope, wx, dx, p, x];
rNorm = -(aSlope+a chiSlope/chi) p;
rLower = (b/2+a chiSlope/chi) p;
check["signed linear carrier cancellation", Expand[rNorm+rLower] == (b/2-aSlope) p];
check["wrong unpaired source alone retains carrier", Coefficient[Expand[rNorm], chiSlope] == -a p/chi];

(* ::Section:: *)
(* Bernoulli coefficient for normalisation and the distributional join sign. *)
Clear[h, x, w0, w1, g0, g1, g2, d];
weightTaylor = w0-d w1;
normalisationTaylor = -d g1+d^2 g2/2;
check["quadratic dual coefficient and signed Bernoulli term",
  -Coefficient[Expand[weightTaylor normalisationTaylor], d, 2] h^2 mom[2] ==
    h^2 (w1 g1+w0 g2/2) BernoulliB[2,t]];
check["two integrations by parts", D[BernoulliB[4,t],{t,2}]/12 == BernoulliB[2,t] &&
  (BernoulliB[4,0]-BernoulliB[4,1] == 0) && (BernoulliB[3,0]-BernoulliB[3,1] == 0)];
check["deposition kink phase", t(1-t)/2-1/12 == -BernoulliB[2,t]/2];

(* ::Section:: *)
(* Common physical carrier. Rows and columns use independent inverse lifts. *)
Clear[t11,t12,t21,t22,s11,s12,s21,s22,a11,a12,a21,a22,b1,b2,c1,c2];
aMat = {{a11,a12},{a21,a22}};
left = {{t11,t12},{t21,t22}};
right = {{s11,s12},{s21,s22}};
bMat = {{b1},{b2}};
cMat = {{c1,c2}};
carrierDelta = cMat . right . Inverse[left . aMat . right] . left . bMat - cMat . Inverse[aMat] . bMat;
check["two-sided carrier congruence", And @@ (Together[#] == 0 & /@ Flatten[carrierDelta])];

(* ::Section:: *)
(* Total-trace Green identity after Schur elimination on a constrained space. *)
Clear[aa,bb,cc,zr,zi,u1,u2,v1,v2,ta,tb];
$Assumptions = Element[{aa,bb,cc,zr,zi,u1,u2,v1,v2,ta,tb},Reals];
bulk = {{aa,I bb},{-I bb,cc}};
trace = {{ta,tb}};
impedance = {{zr+I zi}};
loaded = bulk + Transpose[trace].impedance.trace;
extension = {{1},{u2+I v2}};
amplitude = trace.extension;
work[m_] := (m-ConjugateTranspose[m])/(2 I);
check["loaded work on an arbitrary graph",
  work[ConjugateTranspose[extension].loaded.extension] ==
    ConjugateTranspose[amplitude].work[impedance].amplitude];
condensed = {{1},{-(loaded[[2,1]]/loaded[[2,2]])}};
schur = {{loaded[[1,1]]-loaded[[1,2]] loaded[[2,1]]/loaded[[2,2]]}};
check["Schur graph pulls back the full pencil",
  Simplify[ConjugateTranspose[condensed].loaded.condensed == schur,
    Assumptions -> $Assumptions && loaded[[2,2]] != 0]];
check["omitting the direct trace loses work",
  (work[ConjugateTranspose[extension].loaded.extension] -
    ConjugateTranspose[{{0,tb}}.extension].work[impedance].{{0,tb}}.extension /.
    {u2->0,v2->0,ta->1,tb->0,zi->1}) == {{1}}];
native = {{aa+I zi,u1+I u2},{-(v1+I v2),cc+I zr}};
sol = {{u1-I v1},{v2+I u2}};
check["unpaired native work ledger",
  First[First[work[ConjugateTranspose[sol].native.sol]]] ==
   zi Abs[sol[[1,1]]]^2 + zr Abs[sol[[2,1]]]^2 +
    Im[Conjugate[sol[[1,1]]] (native[[1,2]]-Conjugate[native[[2,1]]]) sol[[2,1]]]];
$Assumptions = True;

(* ::Section:: *)
(* Null-frame TT restriction, gauge cross-work, and inertia of unrestricted outgoing data. *)
Clear[ar,ai,br,bi,cr,ci,fr,fi,gr,gi,hr,hi,jr,ji,sr,si,pr,pi,qr,qi];
$Assumptions = Element[{ar,ai,br,bi,cr,ci,fr,fi,gr,gi,hr,hi,jr,ji,sr,si,pr,pi,qr,qi},Reals];
aN=ar+I ai; bN=br+I bi; cN=cr+I ci;
fN={fr+I fi,hr+I hi}; gN={gr+I gi,jr+I ji};
sN=sr+I si; pN=pr+I pi; qN=qr+I qi;
metricN={{0,-1,0,0},{-1,0,0,0},{0,0,1,0},{0,0,0,1}};
fieldN={{aN,bN,fN[[1]],fN[[2]]},{bN,cN,gN[[1]],gN[[2]]},
  {fN[[1]],gN[[1]],sN/2+pN,qN},{fN[[2]],gN[[2]],qN,sN/2-pN}};
deWitt[u_,v_] := Tr[ConjugateTranspose[u].metricN.v.metricN] -
  Conjugate[Tr[metricN.u]] Tr[metricN.v]/2;
physicalW = 2 (Abs[pN]^2+Abs[qN]^2);
subsidiary = (fieldN-metricN Tr[metricN.fieldN]/2)[[1]];
check["trace-reversed constraint has four independent entries",
  subsidiary == {aN,sN/2,fN[[1]],fN[[2]]}];
check["DeWitt work decomposes into TT and three gauge-subsidiary products",
  ComplexExpand[deWitt[fieldN,fieldN]-physicalW -
    2 Re[Conjugate[aN] cN-2 Conjugate[fN].gN+Conjugate[sN] bN]] == 0];
kCov={0,-1,0,0};
gaugeV={1-I,2+3 I,-5 I,2};
gaugeN=Outer[Times,kCov,gaugeV]+Outer[Times,gaugeV,kCov];
check["gauge pair can do work against subsidiary data",
  deWitt[gaugeN,fieldN] == 2 Conjugate[gaugeV].metricN.subsidiary];
independent = {ar,br,cr,fr,gr,hr,jr,sr,pr,qr};
coeff = ComplexExpand[deWitt[fieldN,fieldN]] /.
  Thread[{ai,bi,ci,fi,gi,hi,ji,si,pi,qi} -> 0];
dmat = Table[D[coeff,i,j]/2,{i,independent},{j,independent}];
dspectrum = Eigenvalues[dmat];
check["outgoing unrestricted form has six positive and four negative directions",
  Count[Sign /@ dspectrum,1] == 6 && Count[Sign /@ dspectrum,-1] == 4];
restrict = {ar->0,ai->0,fr->0,fi->0,hr->0,hi->0,sr->0,si->0};
check["physical quotient only after subsidiary constraint",
  (ComplexExpand[deWitt[fieldN,fieldN]-physicalW] /. restrict) == 0];
$Assumptions = True;

(* ::Section:: *)
(* Spin-divided strain error and pole continuation with an independent additive defect. *)
Clear[omegaSpin,ap,bp,ep];
$Assumptions = Element[{omegaSpin,ap,bp,ep},Reals];
check["degree of analytic spin-divided current and leakage",
  Expand[(omegaSpin^2 (ap+bp)+ep)^2-(omegaSpin^2 ap)^2] ==
  omegaSpin^4 (2 ap bp+bp^2)+2 omegaSpin^2 (ap+bp) ep+ep^2];
Clear[qw,rootTime,lossScale,slope,c0,c1,p0,p1,x0,err];
scalarPencil = c0+c1 (qw-x0)+I rootTime lossScale (p0+p1 (qw-x0))+err;
scalarRoot = qw /. First[Solve[scalarPencil==0,qw]];
denominatorW = D[scalarPencil,qw];
check["simple root derivative for outgoing load homotopy",
  Together[D[scalarRoot,rootTime] +
    ((I lossScale (p0+p1 (qw-x0)))/denominatorW /. qw->scalarRoot)] == 0];
check["independent additive defect enters at first order",
  Together[D[scalarRoot,err]+1/denominatorW] == 0];
$Assumptions = True;

(* ::Section:: *)
(* Fixed-areal compensation and the missing donor residual in spherical constraints. *)
Clear[r,alpha,nu,rho,p,w,dr,dm,dl,rr,ar,x];
areal = r Exp[alpha[r]];
uSlope = D[areal,r]/Exp[alpha[r]];
mValue = areal (1-uSlope^2)/2;
check["mass derivative of Green jets",
  Together[D[mValue,r]/D[areal,r] - (1-uSlope^2)/2 + r D[uSlope,r]] == 0];
check["off-shell gauge compensation", (dm-dr ar /. dm -> (4 Pi rr^2 rho+dx) ar /. dr -> 4 Pi rr^2 rho) ==
  dx ar];
massAtRadius = rr (1-Exp[-2 dl])/2;
mVar = D[massAtRadius,dl];
jMass = mVar varLambda+(dr+4 Pi rr^2 p)x;
cWork = varLambda+(nuR+dlR)x;
dLapse = nuR-Exp[2 dl](massAtRadius/rr^2+4 Pi rr p);
check["radial mass-lapse reduction with donor remainder",
  Together[cWork-Exp[2 dl] jMass/rr-dLapse x /. dr -> D[massAtRadius,rr]+mVar dlR] == 0];

(* ::Section:: *)
(* Flat residual Lorenz wave and the literal compactified end condition. *)
Clear[lambda, r, time, re, x, sEnd, h, tt];
gaugeTime = Exp[lambda (time-r)]/r;
check["generator solves the scalar time-component wave equation",
  Together[D[gaugeTime,{r,2}]+2 D[gaugeTime,r]/r-D[gaugeTime,{time,2}]] == 0];
eta = (1-x) Exp[-lambda re x/(1-x)];
check["outgoing time-time envelope",
  2 ((Exp[-lambda time] D[gaugeTime,time]) /. r -> re x/(1-x))/eta == 2 lambda/(re x)];
outer = Table[sEnd-j h,{j,0,6}];
six = Table[(-1)^j Binomial[6,j],{j,0,6}];
check["sixth difference rejects this exact outgoing gauge envelope",
  Together[six.(1/outer)-6! h^6/(Times @@ outer)] == 0 &&
  Sum[six[[j]], {j,1,7}] == 0];
check["positive signed raw outer residual for positive omega",
  (six.(1/outer) /. {sEnd -> 1,h -> 1/400}) > 0];

Print["ALL PASSED"];
