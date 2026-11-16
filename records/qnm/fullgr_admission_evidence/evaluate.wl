(* DISPOSABLE EVIDENCE TOOLING, lane M, not production. Existing outputs only.
   Run from repository root through Formosa wolfram_run.sh -m 4.
   Estimated peak <0.6 GiB; one model at a time. No new named functions.
   Optional first argument replaces the temporary neutral snapshot path.
   The exact M2 expressions are held-source imports, not duplicated bodies. *)
$HistoryLength=0;
ClearAll["Global`*"];
Print["EVIDENCE_START=",DateString[]," KERNEL_PID=",$ProcessID];
began=AbsoluteTime[]; cpuBegan=TimeUsed[];
root=Directory[]; out=DirectoryName[$InputFileName];
exactSource=ReadList[FileNameJoin[{root,"wolfram","egal_fullgr_admission.wl"}],HoldComplete[Expression]];
profileHeld=Cases[exactSource,HoldPattern[Set[grassRho2,right_]]:>HoldComplete[right],Infinity];
speedHeld=Cases[exactSource,HoldPattern[Set[grassSpeed2,right_]]:>HoldComplete[right],Infinity];
If[Length[profileHeld]!=1 || Length[speedHeld]!=1,Print["IMPORT=FAIL"];Exit[2]];
profileFormula=ReleaseHold[First[profileHeld]/.grassSpeed2->vsym]/.{
 Derivative[1,0][rp][r,theta]->rpr,
 Derivative[1,0][wd][r,theta]->rwr,
 Derivative[0,1][rp][r,theta]->-Sin[theta]pmu,
 Derivative[0,1][wd][r,theta]->-Sin[theta]wmu,
 ga[r,theta]->gval,rp[r,theta]->pval,al[r,theta]->aval,wd[r,theta]->wval};
profileFormula=profileFormula/.{r->1,Sin[theta]->Sqrt[1-msym^2],Cos[theta]->msym};
speedFormula=ReleaseHold[First[speedHeld]]/.{
 rp[r,theta]->pval,wd[r,theta]->wval,r->rsym,Sin[theta]->Sqrt[1-msym^2]};
neutralPath=If[Length[$ScriptCommandLine]>1,Last[$ScriptCommandLine],"/tmp/grass_admission_neutral.rst"];
models={
 {"N1-neutral",neutralPath,"binary","neutral_N1_K100",
 "eaf7b93cbb80a46ca9f20098611a627848d114f9abd82e285added22adcfa741"},
 {"N1-oblate","Cont/Gam2_K100_J1.43_Mb1.694_B0.00E+00_mphi0.00E+00_rhoc7.168E+14_sphim.000.dat","ascii","Gam2_K100",
 "9ad066d46415273627a3c325f821c4539df869366b533bff81d649c9b09c3d59"},
 {"MPA1","Cont/MPA1_J.61_Mb1.809_B0.00E+00_mphi0.00E+00_rhoc7.325E+14_sphim.000.dat","ascii","MPA1",
 "10c0fed8d52f895045189ac5b2d707d3f5cd8f3a4b9f6bb42adbac3c25e3a376"}};
cLight=2.99792458*10^10; grav=6.67408*10^-8;
lengthUnit=Sqrt[10^-15 cLight^2/grav];
metaRows={{"model","ns","nmu","spwr","r_e_km","e_c_g_cm3","axis_ratio","Omega_rad_s","rigid_relative_range","scalar_max","v2_reconstruction_defect","fluid_nodes","sha256"}};
summaryRows={{"model","variant","stencil_points","rho_min","s_min","mu_min","rho_max","s_max","mu_max","center","eq_min","eq_max","eq_last_fluid","pole_min","pole_max","pole_last_fluid","eq_last_s","pole_last_s"}};
bandRows={{"model","m","omega_lo_over_Omega","omega_hi_over_Omega","pattern_lo_over_Omega","pattern_hi_over_Omega","admitted_0minus","admitted_0plus","distance_from_0_to_excluded","signed_clearance_m_minus_R"}};
accuracyRows={{"model","max_abs_profile_change_3_vs_5","min_change_3_minus_5","max_change_3_minus_5","nearest_integer_clearance_5","nearest_integer_clearance_3","polynomial_weight_defect"}};
cutRows={{"model","s","r_over_re","mu","rho_k","is_last_fluid"}};
mutationRows={{"model","max_abs_profile_change","R_physical","R_zero_drag","band_m0_lo_physical","band_m0_hi_physical","band_m0_lo_wrong","band_m0_hi_wrong"}};
Do[
 {label,path,kind,eos,expectedHash}=model;
 If[!FileExistsQ[path],Print["INPUT=REFUSE missing ",path];Exit[2]];
 actualHash=IntegerString[FileHash[path,"SHA256"],16,64];
 If[actualHash=!=expectedHash,Print["INPUT=REFUSE hash ",label," ",actualHash];Exit[2]];
 Print["MODEL=",label," BEGIN bytes=",FileByteCount[path]];
 If[kind==="binary",
   stream=OpenRead[path,BinaryFormat->True];
   magic=FromCharacterCode[BinaryReadList[stream,"Byte",10]];
   hi=BinaryReadList[stream,"Integer32",6,ByteOrdering->-1];
   hm=BinaryReadList[stream,"Real64",5,ByteOrdering->-1];
   If[magic=!="GRASSRST01" || Take[hi,3]=!={1,64,10},Print["FORMAT=REFUSE"];Exit[2]];
   {ns,nm,spwr}=hi[[4;;6]];
   sg=BinaryReadList[stream,"Real64",ns,ByteOrdering->-1];
   mug=BinaryReadList[stream,"Real64",nm,ByteOrdering->-1];
   raw=BinaryReadList[stream,"Real64",10 ns nm,ByteOrdering->-1];Close[stream];
   If[Length[raw]!=10 ns nm,Print["FORMAT=REFUSE payload"];Exit[2]];
   reshaped=ArrayReshape[raw,{nm,ns,10}];
   fields=Table[Transpose[reshaped[[All,All,k]]],{k,10}];Clear[reshaped];
   re=hm[[1]]; reKm=re lengthUnit/10^5; omega=hm[[4]];
   omegaPhysical=omega cLight/lengthUnit; ec=hm[[2]]/10^-15; axisRatio=hm[[3]],
   imported=Import[path,"Table"];header=First[imported];rows=Rest[imported];
   {ns,nm,spwr}=Round[header[[1;;3]]];
   If[Dimensions[rows]=!={ns nm,13},Print["FORMAT=REFUSE ascii shape ",Dimensions[rows]];Exit[2]];
   grid=ArrayReshape[rows,{ns,nm,13}];
   sg=grid[[All,1,1]];mug=grid[[1,All,2]];
   fields=Table[grid[[All,All,k]],{k,{3,4,5,6,7,8,9,11,12,13}}];
   reKm=header[[4]];re=reKm*10^5/cLight;omega=header[[7]];
   omegaPhysical=omega;ec=header[[5]];axisRatio=header[[6]];
   Clear[imported,rows,grid]];
 If[spwr!=1 || ns<7 || nm<7 || Min[Differences[sg]]<=0 || Min[Differences[mug]]<=0 ||
   First[sg]!=0 || Abs[First[mug]]>10^-12 || Abs[Last[mug]-1]>10^-12 || omega<=0,
   Print["GRID=REFUSE ",label];Exit[2]];
 {aField,gField,pField,wField,pressure,energy,enthalpy,storedSpeed,fluidOmega,scalar}=fields;
 fluid=Position[Map[TrueQ[#>0]&,energy,{2}],True];
 If[Length[fluid]==0 || !FreeQ[fields,Indeterminate|ComplexInfinity|DirectedInfinity[_]],
   Print["FLUID=REFUSE empty/nonfinite"];Exit[2]];
 omegaSamples=Extract[fluidOmega,fluid];
 rigid=(Max[omegaSamples]-Min[omegaSamples])/omega;
 scalarMax=Max[Abs[Flatten[scalar]]];
 If[rigid>10^-10 || Max[Abs[omegaSamples/omega-1]]>10^-10 || scalarMax>10^-12,
   Print["MODEL=REFUSE nonrigid/nonGR ",label," ",rigid," ",scalarMax];Exit[2]];
 radius=re (sg/(1-sg))^spwr;
 rMatrix=Transpose[ConstantArray[radius,nm]];
 muMatrix=ConstantArray[mug,ns];
 speed=speedFormula/.{pval->pField,wval->wField,rotation->omega,rsym->rMatrix,msym->muMatrix};
 speedDefect=Max[Abs[Extract[speed-storedSpeed,fluid]]];
 speedNonzero=Select[fluid,Extract[storedSpeed,#]>10^-12&];
 speedRatios=Extract[speed,speedNonzero]/Extract[storedSpeed,speedNonzero];
 Print["SPEED_DIAGNOSTIC ",label," abs_defect=",speedDefect,
   " reconstructed_over_stored_range=",{Min[speedRatios],Max[speedRatios]}];
 If[Max[Extract[speed,fluid]]>=1,
   Print["SPEED=REFUSE ",label," ",speedDefect];Exit[2]];
 AppendTo[metaRows,{label,ns,nm,spwr,reKm,ec,axisRatio,omegaPhysical,rigid,scalarMax,speedDefect,Length[fluid],actualHash}];
 lastFluid=Table[Last[Select[Range[ns],energy[[#,col]]>0&]],{col,nm}];
 derivativeError=0.; profiles=<||>;
 Do[
   matrices={};
   Do[
     ng=Length[nodes];rules={};
     Do[
       left=Clip[i-Quotient[npoints,2],{1,ng-npoints+1}];ids=Range[left,left+npoints-1];
       local=nodes[[ids]]-nodes[[i]];scale=Max[Abs[local]];
       vandermonde=Table[If[power==0,ConstantArray[1.,npoints],(local/scale)^power],{power,0,npoints-1}];
       weights=LinearSolve[vandermonde,N[UnitVector[npoints,2]]]/scale;
       derivativeError=Max[derivativeError,Max[Abs[vandermonde.(weights scale)-N[UnitVector[npoints,2]]]]];
       rules=Join[rules,Thread[Transpose[{ConstantArray[i,npoints],ids}]->weights]],{i,ng}];
     AppendTo[matrices,SparseArray[rules,{ng,ng}]],{nodes,{sg,mug}}];
   {ds,dm}=matrices;
   rRho=Transpose[ConstantArray[sg(1-sg)/spwr,nm]] Normal[ds.pField];
   rDrag=Transpose[ConstantArray[sg(1-sg)/spwr,nm]] Normal[ds.wField];
   muRho=Normal[pField.Transpose[dm]];muDrag=Normal[wField.Transpose[dm]];
   (* Exact equatorial parity, not a fitted boundary derivative. *)
   muRho[[All,1]]=0.;muDrag[[All,1]]=0.;
   Do[
     workingW=If[variant==="physical",wField,ConstantArray[0.,{ns,nm}]];
     workingRDrag=If[variant==="physical",rDrag,ConstantArray[0.,{ns,nm}]];
     workingMuDrag=If[variant==="physical",muDrag,ConstantArray[0.,{ns,nm}]];
     workingSpeed=If[variant==="physical",speed,
       speedFormula/.{pval->pField,wval->workingW,rotation->omega,rsym->rMatrix,msym->muMatrix}];
     If[Max[Extract[workingSpeed,fluid]]>=1,Print["MUTATION=REFUSE nontimelike"];Exit[2]];
     (* Evaluate only fluid values: exterior v^2 may exceed1 and is irrelevant. *)
     rhoValues=Sqrt[profileFormula/.{gval->Extract[gField,fluid],pval->Extract[pField,fluid],
       aval->Extract[aField,fluid],wval->Extract[workingW,fluid],rotation->omega,
       vsym->Extract[workingSpeed,fluid],msym->Extract[muMatrix,fluid],
       rpr->Extract[rRho,fluid],rwr->Extract[workingRDrag,fluid],
       pmu->Extract[muRho,fluid],wmu->Extract[workingMuDrag,fluid]}];
     If[!VectorQ[rhoValues,NumericQ] || !FreeQ[rhoValues,_Complex|Indeterminate|ComplexInfinity|DirectedInfinity[_]],
       Print["PROFILE=REFUSE invalid"];Exit[2]];
     rhom=Normal[SparseArray[Thread[fluid->rhoValues],{ns,nm}]];
     lo=First[Ordering[rhoValues,1]];hiIndex=First[Ordering[rhoValues,-1]];
     loPoint=fluid[[lo]];hiPoint=fluid[[hiIndex]];
     eq=rhom[[1;;lastFluid[[1]],1]];pole=rhom[[1;;lastFluid[[-1]],-1]];
     AppendTo[summaryRows,{label,variant,npoints,Min[rhoValues],sg[[loPoint[[1]]]],mug[[loPoint[[2]]]],
       Max[rhoValues],sg[[hiPoint[[1]]]],mug[[hiPoint[[2]]]],rhom[[1,1]],
       Min[eq],Max[eq],Last[eq],Min[pole],Max[pole],Last[pole],sg[[lastFluid[[1]]]],sg[[lastFluid[[-1]]]]}];
     Print["PROFILE ",label," ",variant," points=",npoints," min=",Min[rhoValues],
       " max=",Max[rhoValues]," max_at=",hiPoint];
     AssociateTo[profiles,variant<>ToString[npoints]->rhoValues];
     If[npoints==5 && variant==="physical",
       Rband=Max[rhoValues];
       Do[AppendTo[bandRows,{label,m,-m-Rband,-m+Rband,
         If[m==0,"undefined",1-Rband/m],If[m==0,"undefined",1+Rband/m],
         If[m>Rband,"yes",If[m<Rband,"no","no"]],
         If[m>=Rband && m>0,"yes","no"],Max[m-Rband,0.],m-Rband}],{m,0,5}];
       selectedColumns=DeleteDuplicates[Round[1+(nm-1){0,1/4,1/2,3/4,1}]];
       Do[
         selectedRows=DeleteDuplicates[Join[Range[1,lastFluid[[j]],Max[1,Quotient[lastFluid[[j]],45]]],{lastFluid[[j]]}]];
         Do[AppendTo[cutRows,{label,sg[[i]],(sg[[i]]/(1-sg[[i]]))^spwr,mug[[j]],rhom[[i,j]],Boole[i==lastFluid[[j]]]}],{i,selectedRows}],
         {j,selectedColumns}]],
     {variant,If[label==="N1-neutral" && npoints==5,{"physical","zero_drag"},{"physical"}]}],
   {npoints,{5,3}}];
 p5=profiles["physical5"];p3=profiles["physical3"];
 AppendTo[accuracyRows,{label,Max[Abs[p3-p5]],Min[p3]-Min[p5],Max[p3]-Max[p5],
   Min[Abs[Range[0,5]-Max[p5]]],Min[Abs[Range[0,5]-Max[p3]]],derivativeError}];
 If[label==="N1-neutral",pWrong=profiles["zero_drag5"];
   AppendTo[mutationRows,{label,Max[Abs[pWrong-p5]],Max[p5],Max[pWrong],-Max[p5],Max[p5],-Max[pWrong],Max[pWrong]}];
   If[Max[Abs[pWrong-p5]]<10^-5,Print["M6=FAIL wrong dragging accepted"];Exit[1]]];
 Print["MODEL=",label," PASS peak_kernel_bytes=",MaxMemoryUsed[]];
 Clear[raw,fields,aField,gField,pField,wField,pressure,energy,enthalpy,storedSpeed,fluidOmega,scalar,
   rMatrix,muMatrix,speed,profiles,p5,p3,pWrong,rhom,rhoValues,matrices,ds,dm,rRho,rDrag,muRho,muDrag,
   workingW,workingRDrag,workingMuDrag,workingSpeed];
 ClearSystemCache[],{model,models}];
provenance="# Disposable lane M; start HEAD f8f3973bcc4a8968438f3bf4ca9156b0da338a9d; inputs/SHA256 in inventory.log; M2 exact profile source; fluid nodes energy>0; 5-point baseline, 3-point check; real omega only.\n";
Do[Export[FileNameJoin[{out,entry[[1]]}],provenance<>ExportString[entry[[2]],"TSV"],"Text"],
 {entry,{{"metadata.tsv",metaRows},{"profile_summary.tsv",summaryRows},{"excluded_bands.tsv",bandRows},
 {"accuracy.tsv",accuracyRows},{"profile_cuts.tsv",cutRows},{"zero_drag.tsv",mutationRows}}}];
ClearSystemCache[];

(* M5: printed table values at high arithmetic precision; this does not add
   digits to the stored data. Endpoint arithmetic is the literal scalar
   formula in eos_mod.f90:165-172, parameterised below, not a new EOS loader. *)
eosRows={{"EOS","row_interval","e_low_g_cm3","e_high_g_cm3","Gamma_logp_loge","N_from_Gamma","N_H_vs_logh","floor_logh","floor_H_mass_g_cm3"}};
endpointRows={{"EOS","PCHIP_endpoint_dloge_dloglogh","PCHIP_endpoint_dlogp_dloglogh","N_H_endpoint","PCHIP_endpoint_dlogp_dloge","N_from_endpoint_Gamma"}};
Do[
 stream=OpenRead["eos/"<>eosName<>".dat"];
 count=Read[stream,Number];tokens=ReadList[stream,Word,24];Close[stream];
 If[count<6 || Length[tokens]!=24 ||
   !AllTrue[tokens,StringMatchQ[#,RegularExpression["[+\\-]?[0-9.]+[Ee][+\\-]?[0-9]+"]]&],
   Print["EOS=REFUSE format ",eosName];Exit[2]];
 tab=Partition[ToExpression[StringReplace[#, {"E"->"`30*^","e"->"`30*^"}]]& /@ tokens,4];
 ev=tab[[All,1]];pv=tab[[All,2]]/cLight^2;ell=Log[tab[[All,3]]];hh=ev+pv;
 Do[
   gammaE=Log[pv[[i+1]]/pv[[i]]]/Log[ev[[i+1]]/ev[[i]]];
   nH=Log[hh[[i+1]]/hh[[i]]]/Log[ell[[i+1]]/ell[[i]]];
   AppendTo[eosRows,{eosName,ToString[i]<>"-"<>ToString[i+1],ev[[i]],ev[[i+1]],gammaE,
     1/(gammaE-1),nH,First[ell],First[hh]}],{i,1,5}];
 endpoints={};
 Do[
   {xx,yy}=xy;
   ha=xx[[2]]-xx[[1]];hb=xx[[3]]-xx[[2]];
   da=(yy[[2]]-yy[[1]])/ha;db=(yy[[3]]-yy[[2]])/hb;
   trial=((2 ha+hb)da-ha db)/(ha+hb);
   endpoint=MapThread[If[#1 #2<=0,0,If[#2 #3<0 && Abs[#1]>3 Abs[#2],3 #2,#1]]&,{trial,da,db}];
   AppendTo[endpoints,endpoint],
   {xy,{{Log[ell],Transpose[{Log[ev],Log[pv]}]},
         {Log[ev],List /@ Log[pv]}}}];
 nhEndpoint=({First[ev],First[pv]}.endpoints[[1]])/First[hh];
 AppendTo[endpointRows,{eosName,endpoints[[1,1]],endpoints[[1,2]],nhEndpoint,
   endpoints[[2,1]],1/(endpoints[[2,1]]-1)}];
 Print["EOS=",eosName," floor_logh=",N[First[ell],12]," N_H_endpoint=",N[nhEndpoint,12],
   " N_Gamma_endpoint=",N[1/(endpoints[[2,1]]-1),12]];
 ClearSystemCache[],{eosName,{"neutral_N1_K100","MPA1"}}];
Do[Export[FileNameJoin[{out,entry[[1]]}],provenance<>ExportString[entry[[2]],"TSV"],"Text"],
 {entry,{{"eos_low_density.tsv",eosRows},{"eos_endpoints.tsv",endpointRows}}}];
Print["EVIDENCE=PASS elapsed_s=",N[AbsoluteTime[]-began]," kernel_cpu_s=",TimeUsed[]-cpuBegan,
 " peak_kernel_bytes=",MaxMemoryUsed[]," KERNEL_PID=",$ProcessID];
Exit[0];
