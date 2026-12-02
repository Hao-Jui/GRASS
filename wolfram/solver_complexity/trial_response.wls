(* Wall 45 s including startup. Stacked product source of a single arbitrary
   trial jet, stationary_metric_mod:486-491, axisymmetric_fluid_rows_mod:75-92,
   displacement_qnm_mod:542-556,1626-1661. Upper tensor components precede
   the common linear helicity conversion, scalar weights and normalization. *)
$HistoryLength = 0;
metric = {{gtt, 0, 0, gtp}, {0, gr, 0, 0}, {0, 0, gt, 0}, {gtp, 0, 0, gpp}};
u = {ut, 0, 0, up};
uc = metric.u;
zeroVelocity = ConstantArray[0, 4];
upper[m_] := Flatten[Table[m[[i, j]], {i, 4}, {j, i, 4}]];
stress[de_, dp_, velocity_] := Module[{duc = metric.velocity},
  upper[(de + dp) Outer[Times, uc, uc] +
    (energy + pressure) (Outer[Times, duc, uc] + Outer[Times, uc, duc]) +
    (de - dp) metric/2]
];

(* At h=0 the meridional velocity lambda ut xi does not enter the three
   charge rows: g(phi,r)=g(phi,theta)=0. The first two drive coefficients
   contain the background gradients. The EOS charge row has zero drive. *)
regular[x_, lambda_] := Module[{drive, local, velocity, de, dp},
  drive = {a1 x[[1]] + a2 x[[2]] + number (x[[3]] + x[[4]]),
    j1 x[[1]] + j2 x[[2]]};
  local = -Array[inv, {3, 2}].drive;
  velocity = u (ut uc[[4]] local[[3]]) + ut {0, lambda x[[1]], lambda x[[2]], local[[3]]};
  de = enthalpy local[[1]] + enthalpy number ({ellr, ellt}.Take[x, 2])/cs2;
  dp = number local[[2]];
  stress[de, dp, velocity]
];

x = Array[xi, 4];
grad = {hr, ht, 0, 0};
direct = Join[stress[-grad.x, 0, zeroVelocity], regular[x, lambda]];
densityTensor = upper[Outer[Times, uc, uc] + metric/2];
densityColumns = -Outer[Times, densityTensor, grad];
regularColumns[z_] := Transpose[regular[#, z] & /@ IdentityMatrix[4]];
r0 = regularColumns[0];
r1 = regularColumns[1] - r0;
factored = Join[densityColumns, r0 + lambda r1].x;
residual = Expand /@ (direct - factored);

(* Dropping the slope loses the t-r stress of a unit radial displacement.
   Dropping the trace term from the density loses the rr component. *)
motionWitness = (energy + pressure) gr ut uc[[1]];
densityWitness = -hr gr/2;
controls = {
  (Expand /@ (r0[[All, 3]] - r0[[All, 4]])) === ConstantArray[0, 10],
  Map[Expand, r1[[All, 3 ;; 4]], {2}] === ConstantArray[0, {10, 2}],
  Expand[r1[[2, 1]] - motionWitness] === 0 && Expand[motionWitness] =!= 0,
  Expand[densityColumns[[5, 1]] - densityWitness] === 0 && Expand[densityWitness] =!= 0
};
ClearSystemCache[];
If[residual === ConstantArray[0, 20] && TrueQ[And @@ controls],
  Print["PASS trial_response"]; Exit[0],
  Print["FAIL trial_response ", InputForm[{residual, controls}]]; Exit[1]];
