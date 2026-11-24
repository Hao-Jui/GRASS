(* Unified m = 0 closure design checks (records/qnm/qnm_m0_unified_design.md). One section per identity. *)
saved = {};

(* ===== Section: momentum_numerator ===== *)
(* One identity: A N = s(s^2-2 r.w) I with independent meridional input
   vectors, as required by the stored floating-point coefficients. The older
   IL92 check reduces on the Euler integrability ideal. Wall 15 s, cap 1 GiB. *)
$HistoryLength = 0;
passed = TimeConstrained[
  source = ReadList[FileNameJoin[{DirectoryName[$InputFileName], "egal_il92_full_gr.wl"}],
    HoldComplete[Expression]];
  momentum = Cases[source, HoldPattern[Set[restM, rhs_]] :> HoldComplete[rhs], Infinity];
  numerator = Cases[source, HoldPattern[Set[restN, rhs_]] :> HoldComplete[rhs], Infinity];
  If[Length[momentum] != 1 || Length[numerator] != 1,
    Print["source matrix selection failed"]; Exit[2]];
  restEps = {{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}};
  restPhi = {0, 0, 1};
  restW = {wx, wy, 0}; restOm = {ox, oy, 0};
  restP = {px, py, 0}; restA = {0, 0, 0};
  defect = ReleaseHold[First[momentum]] . ReleaseHold[First[numerator]] -
    ss (ss^2 - 2 restW . restOm) IdentityMatrix[3];
  Map[Expand, defect, {2}] === ConstantArray[0, {3, 3}],
  15, False];
ClearSystemCache[];
Print["M0_MOMENTUM_NUMERATOR=", If[TrueQ[passed], "PASS", "FAIL"]];
saved = Append[saved, TrueQ[passed]];

(* ===== Section: surface_incidence ===== *)
(* One identity: the determinant of a two-receiver simple-pole residue minor.
   Analytic wall 15 s, watchdog 1 GiB. Generic scalar jet channel, not a donor
   measurement. potential_qnm_mod.f90:1065-1075,1090-1097. Cell coordinates
   absorb dr/dx; the weights absorb phase, stress output and signed moment. *)
$HistoryLength = 0;
passed = TimeConstrained[
  columns = {1, x^2};
  endpoints = {0, 1};
  weights = {wLeft, wRight};
  (* The same local pole is sampled at y. Each receiving row contracts
     the coefficient with its own value jet and its own first correction. *)
  residue = Table[
    weights[[i]] ((columns[[j]] + (y - x) D[columns[[j]], x]) /.
      x -> endpoints[[i]]), {i, 2}, {j, 2}];
  minor = Factor[Det[residue]];
  Print["two-receiver minor=", InputForm[minor]];
  Expand[minor - wLeft wRight (2 y - 1)] === 0,
  15, False];
ClearSystemCache[];
Print["M0_SURFACE_INCIDENCE=", If[TrueQ[passed], "PASS", "FAIL"]];
saved = Append[saved, TrueQ[passed]];

(* ===== Section: inband_census ===== *)
(* One spectral identity: the four simple poles, with their null vectors and
   first moments, of a rotating compressible Fourier block. Wall 30 s, 1 GiB.
   The imaginary pressure impedance is manufactured. *)
$HistoryLength = 0;
passed = TimeConstrained[Catch[
  soundSpeedK = Sqrt[1 + eta^2]/2;
  matrix = {{z, -I, 0, 0}, {I, z, 0, 0},
            {0, 0, z, -soundSpeedK}, {0, 0, -soundSpeedK, z-I eta}};
  eliminated = {1, 3};
  retained = {2, 4};
  blocks[mat_] := Module[{pivot, coupling, solved, feedback, border, slope},
    pivot = mat[[eliminated, eliminated]];
    If[MatrixRank[pivot, Tolerance -> 10^-12] != Length[eliminated],
      Print["inadmissible selected pivot"]; Throw[False, badPivot]];
    coupling = mat[[eliminated, retained]];
    feedback = mat[[retained, eliminated]];
    solved = LinearSolve[pivot, coupling];
    border = mat[[retained, retained]] - feedback . solved;
    (* The full matrix derivative is the identity for this Fourier mode. *)
    slope = IdentityMatrix[Length[retained]] + feedback . LinearSolve[pivot, solved];
    {pivot, solved, border, slope}];
  logSlope[point_, damping_] := Module[{pivot, solved, border, slope},
    {pivot, solved, border, slope} = blocks[N[matrix /. {z -> point, eta -> damping}]];
    Tr[LinearSolve[pivot, IdentityMatrix[Length[eliminated]]]] +
      Tr[LinearSolve[border, slope]]];
  radius = 0.12;
  checks = Flatten[Table[
    exactRoots = {-1, -1/2 + I damping/2, 1/2 + I damping/2, 1};
    centers = {-0.985, -0.515, 0.515, 0.985};
    Table[
      mat = N[matrix /. {z -> exactRoots[[j]], eta -> damping}];
      {pivot, solved, border, slope} = blocks[mat];
      null = Last[SingularValueDecomposition[border]][[All, -1]];
      state = ConstantArray[0. + 0. I, 4];
      state[[retained]] = null;
      state[[eliminated]] = -solved . null;
      state = Normalize[state];
      transverse = MemberQ[{1, 4}, j];
      (* Projector onto the expected full-state line, independent of phase. *)
      expected = Normalize[If[transverse, {I/exactRoots[[j]], 1, 0, 0},
        {0, 0, (soundSpeedK /. eta -> damping)/exactRoots[[j]], 1}]];
      defect = Norm[mat . state]/Norm[mat, Infinity];
      controlRank = MatrixRank[mat[[1 ;; 3, 1 ;; 3]], Tolerance -> 10^-12];
      atRoot = MatrixRank[border, Tolerance -> 10^-12] == 1 &&
        Abs[1 - Abs[Conjugate[expected] . state]] < 10^-12 &&
        defect < 10^-12 && controlRank == If[transverse, 2, 3];
      offsets = radius Exp[2. Pi I Range[0, points - 1]/points];
      samples = centers[[j]] + offsets;
      weights = offsets (logSlope[#, damping] & /@ samples);
      count = Mean[weights];
      moment = Mean[samples weights];
      Print["eta=", damping, " n=", points, " centre=", centers[[j]],
        " count=", InputForm[count], " pole=", InputForm[moment/count],
        " residual=", InputForm[defect], " pressure-only pivot rank=", controlRank];
      atRoot && Abs[count-1] < 10^-9 && Abs[moment/count-exactRoots[[j]]] < 5 10^-11,
      {j, Length[centers]}],
    {damping, {0, 1/10^8}}, {points, {32, 64}}]];
  And @@ checks, badPivot], 30, False];
ClearSystemCache[];
Print["M0_INBAND_CENSUS=", If[TrueQ[passed], "PASS", "FAIL"]];
saved = Append[saved, TrueQ[passed]];

Exit[If[And @@ saved && Length[saved] == 3, 0, 1]];
