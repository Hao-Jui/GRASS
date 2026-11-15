(* General-frequency m=0 proofs. One section per fresh kernel; from repo root:
   /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 
     wolfram/egal_m0_general_omega.wl stage|bianchi|symbol
   1200 s per section; no EOS/model samples. s=-I frequency.
   Background curvature and tensor variations use the EXISTING source bodies,
   not a copied curvature engine; only the input perturbation is generalised.
   Temporary DumpSave stage: $TemporaryDirectory/grass_m0_general_omega/. *)
$HistoryLength = 0;
ClearAll["Global`*"];
section = Last[$ScriptCommandLine];
Print["SECTION=",section," KERNEL_PID=",$ProcessID];
started = AbsoluteTime[];
proofRoot = DirectoryName[$InputFileName];
cacheRoot = FileNameJoin[{$TemporaryDirectory,"grass_m0_general_omega"}];
stagePath = FileNameJoin[{cacheRoot,"geometry.mx"}];
sourcePath = FileNameJoin[{proofRoot,"egal_six_field.wl"}];
sourceExpressions = ReadList[sourcePath,HoldComplete[Expression]];
sourceSections=<||>; currentSource="";
Do[If[MatchQ[held,HoldComplete[Egal`egalSection[_String];]],
 currentSource=First[Cases[held,_String,Infinity]]; AssociateTo[sourceSections,currentSource->{}],
 If[currentSource!="",AssociateTo[sourceSections,currentSource->Append[sourceSections[currentSource],held]]]],
 {held,sourceExpressions}];
(* Import a single assignment verbatim from the established tensor engine.
   Resolve by held left-hand side so no source body executes while searching. *)
sourceAssignment[name_String] := Module[{target,matches,owner},
  target = ToExpression[name,InputForm,HoldComplete];
  owner=Which[name==="bg","verify_six_field_phases",
    MemberQ[{"raisedPerturbation","scalarChange","einsteinChange","ricciBackground",
      "scalarBackground","einsteinBackground","divergenceChange","inverseChangeTerm","connectionChangeTerm"},name],
      "verify_six_field_curvature_bianchi",
    name==="ricciVariation","six_field_component",True,"derive_six_field_geometry"];
  matches = Cases[sourceSections[owner],
    HoldPattern[Set[left_,right_]] /; HoldComplete[left]===target :>
      HoldComplete[Set[left,right]],Infinity];
  If[name==="ricciVariation",matches=Select[matches,!FreeQ[#,HoldPattern[connectionVariation]]&]];
  If[Length[matches]!=1,Print["SOURCE_ASSIGNMENT=FAIL ",name," count=",Length[matches]];Exit[2]];
  ReleaseHold[First[matches]]];
zeros=<||>; counterterms=<||>;
exact[name_String,expression_] := Module[{value=Simplify[Together[Expand[expression]]]},
  AssociateTo[zeros,name->value]; Print[name,"=",InputForm[value]];
  If[!TrueQ[value===0 || (ArrayDepth[value]>0 && Flatten[{value}]===ConstantArray[0,Length[Flatten[{value}]]])],
    Print["IDENTITY=FAIL ",name];Exit[1]]];
TimeConstrained[
Switch[section,

"stage",
(* Background: same four potentials as GRASS, nu=(gamma+rho)/2,
   psi=(gamma-rho)/2+Log[r Sin[theta]], alpha, frame dragging omegaF.
   Ten arbitrary symmetric amplitudes; no circularity restriction on delta g. *)
If[FileExistsQ[stagePath],Print["STAGE=REFUSE existing cache; reuse it"];Exit[2]];
If[!DirectoryQ[cacheRoot],CreateDirectory[cacheRoot]];
coordinates={t,r,theta,phi};
sourceAssignment["bg"];
sourceAssignment["backgroundRules"];
gBackground=bg/.backgroundRules;
sourceAssignment["gInverse"];
fieldFunctions=Array[qField,10];
pairs=Flatten[Table[{a,b},{a,4},{b,a,4}],1];
hPerturbation=ConstantArray[0,{4,4}];
Do[{a,b}=pairs[[i]];
 hPerturbation[[a,b]]=hPerturbation[[b,a]]=fieldFunctions[[i]][r,theta] Exp[s t],{i,10}];
sourceAssignment["gPerturbed"];
sourceAssignment["inversePerturbed"];
sourceAssignment["connectionSeries"];
sourceAssignment["connectionBackground"];
sourceAssignment["connectionVariation"];
exact["CONNECTION_SYMMETRY",connectionVariation-Transpose[connectionVariation,{1,3,2}]];
sourceAssignment["ricciBackground"];
sourceAssignment["scalarBackground"];
sourceAssignment["einsteinBackground"];
DumpSave[stagePath,{coordinates,gBackground,gInverse,hPerturbation,
 connectionBackground,connectionVariation,ricciBackground,scalarBackground,einsteinBackground,pairs}];
Print["STAGE_BYTES=",FileByteCount[stagePath]];
Print["STAGE=PASS background and full variation staged once"],

"bianchi",
(* Exact off-shell linearised contracted Bianchi, all four components.
   Import the same Ricci/divergence bodies used by the six-field proof;
   this time h is unrestricted and exp(s t), m=0. No background Einstein
   equation, equilibrium EOS, fluid equation or gauge condition is used. *)
If[!FileExistsQ[stagePath],Print["STAGE=MISSING"];Exit[2]];
Get[stagePath];
If[FreeQ[connectionVariation,s] || FreeQ[connectionVariation,_qField] ||
  FreeQ[ricciBackground,Derivative],Print["STAGE_CONTENT=FAIL"];Exit[2]];
Print["STAGE_CONTENT=PASS time derivatives, ten-field heads, nonflat background"];
ricciChange=ConstantArray[0,{4,4}];
Do[{firstIndex,secondIndex}=pair;
 sourceAssignment["ricciVariation"];
 ricciChange[[firstIndex,secondIndex]]=ricciVariation;
 ricciChange[[secondIndex,firstIndex]]=ricciVariation,
 {pair,pairs}];
sourceAssignment["raisedPerturbation"];
sourceAssignment["scalarChange"];
sourceAssignment["einsteinChange"];
Do[
 sourceAssignment["divergenceChange"];
 sourceAssignment["inverseChangeTerm"];
 sourceAssignment["connectionChangeTerm"];
 exact["BIANCHI_"<>ToString[b],
  (divergenceChange-inverseChangeTerm-connectionChangeTerm)/Exp[s t]];
 ClearSystemCache[],{b,4}];
Print["BIANCHI=PASS arbitrary four-potential background, ten amplitudes, arbitrary s"],

"symbol",
(* Frozen-coefficient full Einstein symbol, Lorenz reduction and gauge rank.
   Derivatives represented by k, so no Fourier i factors in this test. *)
sourceAssignment["bg"];
gBackground=bg; gInverse=Simplify[Inverse[bg]];
pairs=Flatten[Table[{a,b},{a,4},{b,a,4}],1];
amplitudes=Array[q,10]; tensor=ConstantArray[0,{4,4}];
Do[{a,b}=pairs[[i]]; tensor[[a,b]]=tensor[[b,a]]=amplitudes[[i]],{i,10}];
covector={kt,kr,kth,0}; raised=gInverse.covector;
k2=Simplify[covector.raised]; trace=Tr[gInverse.tensor];
bar=tensor-bg trace/2;
constraint=Simplify[raised.bar];
raw=Table[(-k2 tensor[[a,b]]-covector[[a]]covector[[b]]trace+
 covector[[a]](raised.tensor)[[b]]+covector[[b]](raised.tensor)[[a]]-
 bg[[a,b]](raised.tensor.raised-k2 trace))/2,{a,4},{b,4}];
gaugeTerm=Table[(covector[[a]]constraint[[b]]+covector[[b]]constraint[[a]]-
 bg[[a,b]](raised.constraint))/2,{a,4},{b,4}];
exact["LORENZ_REDUCED_SYMBOL",raw-gaugeTerm+k2 bar/2];
spatial=Simplify[k2/.kt->0];
exact["M0_MERIDIONAL_SYMBOL",spatial-(kr^2+kth^2/r^2)/cc];
reducedMatrix=Table[D[(-spatial bar/2)[[Sequence@@pairs[[i]]]],amplitudes[[j]]],{i,10},{j,10}];
exact["METRIC_SYMBOL_DETERMINANT",Factor[Det[reducedMatrix]]+spatial^10/2^10];
Print["METRIC_SYMBOL_DETERMINANT=",InputForm[Factor[Det[reducedMatrix]]]];
(* At a regular meridional covector the four gauge rows have rank four. *)
constraintMatrix=Table[D[constraint[[a]],amplitudes[[i]]],{a,4},{i,10}];
minor=Simplify[Det[constraintMatrix[[All,{2,5,6,7}]]]/.{kt->0,kth->0}];
Print["GAUGE_RANK_MINOR=",InputForm[minor]];
If[minor===0,Print["GAUGE_RANK=FAIL"];Exit[1]];
Print["SYMBOL=PASS ten elliptic metric rows, four independent gauge constraints"],

"fluid",
(* Normalisation and canonical Euler are checked independently of the
   metric field equations, for arbitrary rotation and metric perturbations. *)
sourceAssignment["bg"];
g=bg; gi=Simplify[Inverse[g]];
ut=1/Sqrt[aa-bb (rot-om)^2]; u=ut {1,0,0,rot}; uc=g.u;
pairs=Flatten[Table[{a,b},{a,4},{b,a,4}],1];
amplitudes=Array[q,10]; tensor=ConstantArray[0,{4,4}];
Do[{a,b}=pairs[[i]]; tensor[[a,b]]=tensor[[b,a]]=amplitudes[[i]],{i,10}];
huu=u.tensor.u;
dut=ut (huu/2+ut uc[[4]] drot);
du={dut,ut vr,ut vth,rot dut+ut drot};
exact["VELOCITY_NORMALISATION",2 uc.du+huu];
qcov=enthalpy uc;
dq=dh uc+enthalpy (g.du+tensor.u);
energy=enthalpy/ut; de=dh/ut-energy dut/ut; jj=qcov[[4]]; dj=dq[[4]];
exact["CANONICAL_ENERGY_VARIATION",dq[[1]]+rot dj+jj drot+de];
(* Product-rule Euler reduction without a field-equation substitution.
   qt+Omega*j=-E; background dE+j dOmega=0. *)
qt0=-en[x,y]-rotf[x,y] jf[x,y];
dqt=-denf[x,y]-rotf[x,y] djf[x,y]-jf[x,y] drotf[x,y];
Do[
 direct=sf dqA[z]-D[dqt,z]-rotf[x,y] D[djf[x,y],z]-drotf[x,y] D[jf[x,y],z];
 expected=sf dqA[z]+D[denf[x,y],z]+jf[x,y] D[drotf[x,y],z]+djf[x,y] D[rotf[x,y],z];
 exact["MERIDIONAL_EULER_"<>ToString[z],direct-expected],{z,{x,y}}];
(* Cold matter divergence: div T_b = n E_b + h u_b div(n u).
   dh is the spacetime gradient here; dp=n dh and de=h dn. *)
gh=Array[gradH,4]; gn=Array[gradN,4]; acc=Array[accel,4];
canonicalEuler=enthalpy acc+gh+uc (u.gh);
baryon=u.gn+nn divU;
directDiv=uc (u.(enthalpy gn+nn gh))+nn enthalpy (uc divU+acc)+nn gh;
exact["COLD_MATTER_BIANCHI",directDiv-nn canonicalEuler-enthalpy uc baryon];
(* Deliberately change ONLY the sign of the background dragging contribution
   -omega*g_phiphi in the angular momentum transport row. Everything else,
   including metric, normalisation and Euler divergence, stays unchanged.
   Thus j_wrong=j+2 h ut bb om. The wrong phi Euler loses the exact
   stress-divergence decomposition by n d/dtau(delta j_wrong-delta j).
   Differentiate the generic rotating algebra above; no special point/EOS. *)
djWrong=dj+2 bb (om ut dh+om enthalpy dut+enthalpy ut dom);
mutation=Factor[nn s ut (djWrong-dj)];
counterterms["FLIPPED_DRAGGING_EULER_BIANCHI"]=mutation;
Print["FLIPPED_DRAGGING_COUNTERTERM=",InputForm[mutation]];
If[mutation===0 || FreeQ[mutation,dom],Print["MUTATION=FAIL not discriminating"];Exit[1]];
Print["MUTATION=REJECTED generic rotating identity"],

_,Print["USAGE=stage|bianchi|symbol|fluid"];Exit[2]
];
ClearSystemCache[];
Print["EXACT_IDENTITIES=",Length[zeros]," SECTION=",section," RESULT=PASS"];
Print["ELAPSED_SECONDS=",N[AbsoluteTime[]-started,6]];
Exit[0],1200,Print["WALL_LIMIT=1200s"];Exit[124]];
