(* Dispatcher wall: at most 120 s including startup and shutdown. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "form.wl"}]];

carrier = re/(r+re) Exp[-I frequency phase[r,re,mass]];
assumptions = re>0 && mass>=0 && Element[frequency,Reals];
checkIdentity["A(e) smooth physical scalar requires a nonzero slope of the original envelope",
  FullSimplify[(D[carrier,r]/carrier /. r -> 0)+1/re+I frequency (1+2 mass/re),assumptions]];

(* The mapped chart is even at the centre. Build the four global spherical
   shapes in Cartesian components before examining any polar coordinate factors. *)
position = {x,y,z};
chartRadius = Sqrt[re^2+position.position];
chart = 1-re/chartRadius;
regularCarrier = re/chartRadius Exp[-I frequency phase[chartRadius,re,mass]];
scalar = regularCarrier scalarShape[chart];
mixed = regularCarrier vectorShape[chart] position/chartRadius;
spatial = regularCarrier (isotropicShape[chart] IdentityMatrix[3] +
  anisotropicShape[chart] Outer[Times,position,position]/chartRadius^2);
origin = Thread[position -> 0];
checkIdentity["A(e) mapped Cartesian tensor is even/odd with isotropic centre and no scalar cusp",
  {FullSimplify[scalar-(scalar /. Thread[position -> -position]),assumptions],
    FullSimplify[mixed+(mixed /. Thread[position -> -position]),assumptions],
    FullSimplify[spatial-(spatial /. Thread[position -> -position]),assumptions],
    FullSimplify[Table[D[scalar,position[[i]]],{i,3}] /. origin,assumptions],
    FullSimplify[mixed /. origin,assumptions],
    FullSimplify[(spatial-Tr[spatial] IdentityMatrix[3]/3) /. origin,assumptions]}];

chart1D = centreCoordinate[r,re];
rhoC = centreRadius[r,re];
checkIdentity["A(e) isotropic centre powers and vanishing area-weighted weak boundary coefficients",
  {FullSimplify[Normal[Series[chart1D,{r,0,2}]]-r^2/(2 re^2),assumptions],
    FullSimplify[Normal[Series[r/rhoC,{r,0,2}]]-r/re,assumptions],
    FullSimplify[Normal[Series[r^2/rhoC^2,{r,0,3}]]-r^2/re^2,assumptions],
    FullSimplify[Normal[Series[r^2 D[regular[chart1D],r],{r,0,2}]],assumptions]}];
checkIdentity["A(e) mapped envelope is asymptotically the original carrier to leading order",
  {FullSimplify[Limit[(r+re)/rhoC,r->Infinity,Assumptions->assumptions]-1,assumptions],
    FullSimplify[Limit[phase[rhoC,re,mass]-phase[r,re,mass],r->Infinity,Assumptions->assumptions],assumptions]}];
mappedPhaseSlope = D[phase[rhoC,re,mass],r]-D[phase[r,re,mass],r];
mappedAmplitudeSlope = D[re/rhoC,r]/(re/rhoC) + 1/(r+re);
checkIdentity["A(e) mapped carrier changes the outgoing log slope at second order only",
  FullSimplify[{Limit[r^2 mappedPhaseSlope,r->Infinity,Assumptions->assumptions]+re^2/2,
    Limit[r^2 mappedAmplitudeSlope,r->Infinity,Assumptions->assumptions]+re},assumptions]];

Print["PASS A(e) ALL"];
