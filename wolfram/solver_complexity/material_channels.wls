(* Wall 45 s including startup. The pointwise metric response of the displacement
   matter block, before its common scalar normalization. Coordinates are
   (t, azimuthal unit vector, cylindrical radial unit vector, axial unit vector).
   Only the two meridional scale factors coincide. See stationary_metric_mod
   lines 163-182,486-491 and axisymmetric_fluid_rows_mod lines 73-92. *)
$HistoryLength = 0;
metric = {{gtt, gtp, 0, 0}, {gtp, gpp, 0, 0}, {0, 0, gm, 0}, {0, 0, 0, gm}};
u = {ut, up, 0, 0};
uc = metric.u;
beta = (energy - pressure)/2;

unpack[v_] := {{v[[1]], v[[2]], v[[5]], v[[7]]},
  {v[[2]], v[[3]], v[[6]], v[[8]]},
  {v[[5]], v[[6]], (v[[4]] + v[[9]])/2, v[[10]]},
  {v[[7]], v[[8]], v[[10]], (v[[4]] - v[[9]])/2}};
pack[h_] := {h[[1, 1]], h[[1, 2]], h[[2, 2]], h[[3, 3]] + h[[4, 4]],
  h[[1, 3]], h[[2, 3]], h[[1, 4]], h[[2, 4]], h[[3, 3]] - h[[4, 4]], h[[3, 4]]};

(* varpi converts a normalized azimuthal index to the coordinate phi used in
   rows 3 and 4. Row 7 has zero metric drive. The map from those two drives to
   the three fluid variables is arbitrary, including fixed rotation. *)
response[h_, extraVelocity_] := Module[
  {hu, huu, trace, drive, local, flow, velocity, duc, de, dp},
  hu = h.u;
  huu = u.hu;
  trace = itt h[[1, 1]] + 2 itp h[[1, 2]] + ipp h[[2, 2]] +
    (h[[3, 3]] + h[[4, 4]])/gm;
  drive = {number (huu + trace)/2, enthalpy varpi (hu[[2]] + uc[[2]] huu/2)};
  local = -Array[inv, {3, 2}].drive;
  flow = huu/2 + ut varpi uc[[2]] local[[3]];
  velocity = u flow + {0, varpi ut local[[3]], 0, 0} + extraVelocity;
  duc = metric.velocity + hu;
  de = enthalpy local[[1]];
  dp = number local[[2]];
  pack[(de + dp) Outer[Times, uc, uc] +
    (energy + pressure) (Outer[Times, duc, uc] + Outer[Times, uc, duc]) +
    (de - dp) metric/2 + beta h]
];

v = Array[amplitude, 10];
zeroVelocity = ConstantArray[0, 4];
scalarInput = Join[Take[v, 4], ConstantArray[0, 6]];
scalarOutput = Take[response[unpack[scalarInput], zeroVelocity], 4];
mixed = beta IdentityMatrix[2] + (energy + pressure) Outer[Times, Take[uc, 2], Take[u, 2]];
channels = Join[scalarOutput, mixed.v[[5 ;; 6]], mixed.v[[7 ;; 8]], beta v[[9 ;; 10]]];
residual = Expand /@ (response[unpack[v], zeroVelocity] - channels);

(* A meridional velocity driven by the tt component violates the hypothesis.
   Its t-radial stress witnesses an off-block entry for generic fluid data. *)
bad = response[unpack[UnitVector[10, 1]], UnitVector[4, 3]][[5]];
witness = (energy + pressure) gm uc[[1]];
control = Expand[bad - witness] === 0 && Expand[witness] =!= 0;
ClearSystemCache[];
If[residual === ConstantArray[0, 10] && TrueQ[control],
  Print["PASS material_channels"]; Exit[0],
  Print["FAIL material_channels ", InputForm[{residual, control}]]; Exit[1]];
