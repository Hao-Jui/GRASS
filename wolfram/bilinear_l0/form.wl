(* The two arguments are already the signed-frequency test and trial fields.
   Derivatives here act on physical fields before division by the carrier. *)
$HistoryLength = 0;

SetAttributes[checkIdentity, HoldRest];
checkIdentity[label_String, expressions_] := Module[{residual},
  residual = Check[expressions, $Failed];
  If[residual =!= $Failed && AllTrue[Flatten[{residual}], # === 0 &],
    Print["PASS ", label],
    Print["FAIL ", label, " residual=", InputForm[Short[residual, 5]]]; Exit[1]
  ]
];

tracePair[k_, h_, gi_] := Tr[gi.k.gi.h] - Tr[gi.k] Tr[gi.h]/2;

curvaturePotential[h_, g_, gi_, ric_, tidal_] := Module[{trh, scalar, ricH},
  trh = Tr[gi.h]; scalar = Tr[gi.ric]; ricH = ric.gi.h;
  -tidal - (ricH + Transpose[ricH])/2 + scalar h/2 + g Tr[gi.ric.gi.h]/2 +
    trh ric/2 - g scalar trh/4
];

(* Radial pullback at fixed coordinate baryon density. Return V^-1 times
   the mixed Hessian of the angularly integrated matter action divided by 4 Pi. *)
matterHessian[a_, b_, radius_, energy_, pressure_, sound2_, k_, eta_, h_, xi_, t_, r_] := Module[
  {gi, volume, vK, vH, aK, aH, vEta, vXi, aEta, aXi, vMixed, aMixed},
  gi = DiagonalMatrix[{-1/a^2, 1/b^2, 1/radius^2, 1/radius^2}];
  volume = a b radius^2;
  vK = Tr[gi.k]/2; vH = Tr[gi.h]/2;
  aK = -k[[1,1]]/(2 a^2); aH = -h[[1,1]]/(2 a^2);
  vEta = vK + D[eta,r] + D[volume,r] eta/volume;
  vXi = vH + D[xi,r] + D[volume,r] xi/volume;
  aEta = aK + D[a,r] eta/a;
  aXi = aH + D[a,r] xi/a;
  vMixed = vK vH - Tr[gi.k.gi.h]/2 + (eta D[volume vH,r] + xi D[volume vK,r] +
      eta xi D[volume,{r,2}])/volume + D[eta,r] (vH + xi D[volume,r]/volume) +
    D[xi,r] (vK + eta D[volume,r]/volume);
  aMixed = -aK aH + (eta D[a aH,r] + xi D[a aK,r] + eta xi D[a,{r,2}])/a -
    (h[[1,2]] D[eta,t] + k[[1,2]] D[xi,t] + b^2 D[eta,t] D[xi,t])/a^2;
  pressure vMixed - (energy + pressure) (aMixed + sound2 (aEta-vEta) (aXi-vXi))
];

sphereTensor[{tt_, tr_, rr_, angular_}, sinTheta_] := {
  {tt,tr,0,0}, {tr,rr,0,0}, {0,0,angular,0}, {0,0,0,angular sinTheta^2}
};

phase[r_, re_, mass_] := r + 2 mass Log[1+r/re];
centreRadius[r_, re_] := Sqrt[r^2+re^2];
centreCoordinate[r_, re_] := 1-re/centreRadius[r,re];
