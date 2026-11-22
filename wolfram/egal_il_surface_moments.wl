(* Identities W3 and W4 from records/qnm/il_surface_package_design.md:95-104.
    From the repository root, run each identity in a fresh kernel:
    /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_il_surface_moments.wl W3
    /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_il_surface_moments.wl W4 *)
ClearAll["Global`*"];
$HistoryLength = 0;
identity = Last[$ScriptCommandLine];
If[! MemberQ[{"W3", "W4"}, identity],
  Print["USAGE: egal_il_surface_moments.wl W3|W4"]; Exit[2]];

checks = {};
check[name_, condition_] := With[{passed = TrueQ[condition]},
  Print[name, " ", passed];
  AppendTo[checks, passed]];

Switch[identity,
  "W3", TimeConstrained[
    (* eos_mod.f90:151-160,491-521. Reuse the pressure and energy forms in
        egal_eos_tail.wl:4-7,21-24 with Gamma = 1 + 1/q. *)
    gamma = 1 + 1/q;
    pressure = tailK n^gamma;
    energy = a n + q pressure;
    enthalpy = a + (q + 1) pressure/n;
    cs2 = D[pressure, n]/D[energy, n];
    thermodynamics = FullSimplify[
      {energy + pressure - n enthalpy, cs2 - (enthalpy - a)/(q enthalpy)},
      a > 0 && n > 0 && tailK > 0 && q >= 1];
    check["W3_EOS_THERMODYNAMICS", thermodynamics === {0, 0}];

    (* H = a Exp[delta], with the join normalization from H - a proportional to n^(1/q). *)
    depth = Exp[delta] - 1;
    joinDepth = Exp[k1] - 1;
    density = nJoin (depth/joinDepth)^q;
    wetEnthalpy = a Exp[delta];
    fromEos = {q density wetEnthalpy^2/(wetEnthalpy - a), density wetEnthalpy};
    join = fromEos /. delta -> k1;
    powers = {q - 1, q};
    closedForms = join Exp[{2, 1} (delta - k1)] (depth/joinDepth)^powers;
    positive = a > 0 && nJoin > 0 && delta > 0 && k1 > 0 && q >= 1;
    (* All bases split by PowerExpand here are positive on the wet side. *)
    closedRatios = FullSimplify[PowerExpand /@ (fromEos/closedForms), positive];
    check["W3_W1_CLOSED_FORM", closedRatios[[1]] === 1];
    check["W3_W2_CLOSED_FORM", closedRatios[[2]] === 1];

    (* An O(d^3) term in delta contributes O(d^2) to expm1(delta)/d. *)
    deltaModel = sigma1 d + sigma2 d^2;
    slope = Limit[(Exp[deltaModel] - 1)/d, d -> 0, Direction -> "FromAbove",
      Assumptions -> sigma1 > 0 && Element[sigma2, Reals]];
    check["W3_EXPM1_DEPTH_SLOPE", slope === sigma1];
    quotient = FullSimplify[PowerExpand /@
      ((closedForms /. depth -> d scale)/d^powers), positive && d > 0 && scale > 0];
    (* The factored quotient is continuous at delta=0, scale=sigma1>0. *)
    limits = quotient /. {delta -> 0, scale -> slope};
    expected = join Exp[-{2, 1} k1] (sigma1/joinDepth)^powers;
    limitRatios = FullSimplify[PowerExpand /@ (limits/expected), positive && sigma1 > 0];
    check["W3_W1_SURFACE_LIMIT", limitRatios[[1]] === 1];
    check["W3_W2_SURFACE_LIMIT", limitRatios[[2]] === 1];

    wrongW1 = join[[1]] Exp[2 (delta - k1)] (depth/joinDepth)^q;
    wrongQuotient = FullSimplify[PowerExpand[(wrongW1 /. depth -> d scale)/d^(q - 1)],
      positive && d > 0 && scale > 0];
    check["CONTROL_W3_W1_EXPONENT_Q",
      (wrongQuotient /. {d -> 0, delta -> 0, scale -> slope}) === 0 &&
      FullSimplify[expected[[1]] > 0, positive && sigma1 > 0] === True],
    120, Print["TIMEOUT_W3"]; Exit[124]],

  "W4", TimeConstrained[
    (* toolkit_mod.f90:20-23,189-242. On the integer grid -8:8 the four open panels
        have nearest nodes -1,0,0,1. The window is centered at nearest-1 with radius 4.
        Offset zero is also a breakpoint of the hat factor. *)
    offsets = Range[-6, 4];
    breaks = {-1, -1/2, 0, 1/2, 1};
    panels = Partition[breaks, 2, 1];
    windows = Table[With[{nearest = Floor[Mean[panel] + 1/2]},
      Range[nearest - 5, nearest + 3]], {panel, panels}];
    signedBinomials = {1, -8, 28, -56, 70, -56, 28, -8, 1}/40320;
    (* Cardinal product adapted from green_split_probe.wls:3-4. *)
    cardinals = Table[
      Expand[Times @@ Table[If[node == other, 1, (y - other)/(node - other)],
        {other, window}]],
      {window, windows}, {node, window}];
    hatPieces = {1 + y, 1 + y, 1 - y, 1 - y};
    kernel = Table[Total[Table[With[{window = windows[[piece]], panel = panels[[piece]]},
      If[MemberQ[window, offset],
        Integrate[hatPieces[[piece]] cardinals[[piece, offset - First[window] + 1]],
          {y, panel[[1]], panel[[2]]}], 0]], {piece, Length[panels]}]],
      {offset, offsets}];
    check["W4_KERNEL_RATIONAL", AllTrue[kernel, MatchQ[#, _Integer | _Rational] &]];

    (* product_kernel, perturbation_grid_mod.f90:397-415. Multiply the code's
        barycentric terms by their common node product. The exact 8-point
        Gauss sum of a polynomial is the integral of its remainder modulo the
        shifted Legendre polynomial: the quotient vanishes at the Gauss nodes
        and the weights integrate degrees 0:7 exactly (spectral_hub_mod.f90:55-82).
        This compares the exact quadrature construction before Fortran roundoff. *)
    numerators = Table[Expand[signedBinomials[[node - First[window] + 1]] *
      (Times @@ Table[If[node == other, 1, y - other], {other, window}])],
      {window, windows}, {node, window}];
    barycentric = (#/Total[#] &) /@ numerators;
    shiftedLegendre = Expand[LegendreP[8, 2 t - 1]];
    codeKernel = Table[Total[Table[With[{window = windows[[piece]], panel = panels[[piece]]},
      If[MemberQ[window, offset], With[{left = panel[[1]], width = panel[[2]] - panel[[1]]},
        width Integrate[PolynomialRemainder[
          Expand[(hatPieces[[piece]] barycentric[[piece, offset - First[window] + 1]]) /.
            y -> left + width t], shiftedLegendre, t], {t, 0, 1}]], 0]],
      {piece, Length[panels]}]], {offset, offsets}];
    check["W4_KERNEL_FORTRAN_CONSTRUCTION", codeKernel === kernel];
    hatMoments = Table[If[EvenQ[m], 2/((m + 1) (m + 2)), 0], {m, 0, 9}];
    kernelMoments = Prepend[Table[kernel . (offsets^m), {m, 1, 9}], Total[kernel]];
    check["W4_KERNEL_MOMENTS_0_TO_8", Most[kernelMoments] === Most[hatMoments]];
    check["W4_KERNEL_DEGREE_9_NOT_EXACT", Last[kernelMoments] != Last[hatMoments]];
    linearRejected = {1/6, 2/3, 1/6} . {1, 0, 1} != hatMoments[[3]];

    (* surface_power_moments, perturbation_grid_mod.f90:451-509.
        Keep the real64 stopping tolerance in the exact-arithmetic transcription.
        The primitive is the one in qnm_surface_density_moments.wl:3-5. *)
    primitive[ratio_, exponent_] := (1 - ratio^exponent)/exponent;
    powerMoments[fraction_, order_, internal_] := Module[
      {one, values, coefficient, terms, degree, termDegree, ratio, primitives, binomial, j, l},
      one = If[MachineNumberQ[fraction], 1., 1];
      degree = If[internal, 2, 7];
      values = ConstantArray[0 one, degree + 1];
      If[fraction <= 0, Return[values]];
      ratio = one - fraction;
      If[fraction < If[internal, 1/4, 1/2],
        values = one/Range[degree + 1];
        coefficient = one;
        Do[
          coefficient = coefficient fraction;
          coefficient = coefficient (termDegree - order)/termDegree;
          terms = coefficient/(termDegree + Range[degree + 1]);
          values = values + terms;
          If[If[internal, Max[Abs[terms]] <= 2^-52 Max[Abs[values]],
            Max[Abs[terms]/values] <= 2^-52], Break[]],
          {termDegree, If[internal, 48, 96]}],
        If[internal,
          primitives = Table[primitive[ratio, order + j], {j, 0, 2}];
          values = {primitives[[1]], primitives[[1]] - primitives[[2]],
            primitives[[1]] - 2 primitives[[2]] + primitives[[3]]}/fraction^Range[3],
          Do[
            binomial = one;
            Do[
              values[[j + 1]] = values[[j + 1]] + binomial primitive[ratio, order + l];
              binomial = -binomial (j - l)/(l + 1),
              {l, 0, j}];
            values[[j + 1]] = values[[j + 1]]/fraction^(j + 1),
            {j, 0, degree}]]];
      values];
    workingPrecision = 70;
    fractions = {0, 1/10, 249/1000, 251/1000, 499/1000, 1/2, 501/1000, 9/10, 1};
    orders = {1, 5/4, 9/4, 3, 4};
    reference = Table[
      Table[N[Hypergeometric2F1[1 - order, k + 1, k + 2, fraction]/(k + 1), workingPrecision],
        {k, 0, 7}], {fraction, fractions}, {order, orders}];
    zeroLimit = 1/Range[8];
    check["W4_MU_ZERO_WIDTH_RETURN_AND_LIMIT", And @@ Table[
      powerMoments[0, order, False] === ConstantArray[0, 8] &&
      AllTrue[powerMoments[0., N[order], False], # == 0 &] &&
      Table[Limit[Hypergeometric2F1[1 - order, k + 1, k + 2, f]/(k + 1),
        f -> 0, Direction -> "FromAbove"], {k, 0, 7}] === zeroLimit,
      {order, orders}]];
    Do[
      cutoff = If[internal, 1/4, 1/2];
      lastDegree = If[internal, 2, 7];
      route = If[internal, "INTERNAL", "RETURNED"];
      errors = Table[
        {fractions[[i]], orders[[j]], k,
          With[{target = reference[[i, j, k + 1]], value = pair[[k + 1]]},
            Abs[(value - target)/target]]},
        {i, 2, Length[fractions]}, {j, Length[orders]},
        {pair, {If[machine,
          SetPrecision[powerMoments[N[fractions[[i]]], N[orders[[j]]], internal], workingPrecision],
          N[powerMoments[fractions[[i]], orders[[j]], internal], workingPrecision]]}},
        {k, 0, lastDegree}];
      Do[
        rows = Select[Flatten[errors, 3], If[series, First[#] < cutoff, First[#] >= cutoff] &];
        worst = First[MaximalBy[rows, Last]];
        label = StringRiffle[{"W4_MU", route, If[series, "SERIES", "PRIMITIVES"],
          If[machine, "MACHINE", "EXACT"]}, "_"];
        check[label, Last[worst] <= 10^-14];
        If[! TrueQ[Last[worst] <= 10^-14],
          Print[label, "_WORST {f,Q,k,relative error} ", N[worst, 8]]],
        {series, {True, False}}],
      {internal, {True, False}}, {machine, {True, False}}];

    (* Corrected moment on support, perturbation_grid_mod.f90:211-236.
        One-based indices map to the grid coordinates (i-1) h. *)
    supportBounds[depths_, threshold_, cut_] := With[
      {node = SelectFirst[Range[cut, 1, -1], depths[[#]] >= threshold &, 1]},
      {Max[2, node - 7], Min[Length[depths] - 1, cut + 6]}];
    smoothStep[u_?NumericQ] := Which[u <= 0, 0, u >= 1, 1,
      True, Exp[-1/u]/(Exp[-1/u] + Exp[-1/(1 - u)])];
    quadratic[s_] := 1 + s + s^2;
    surfaceCase[mesh_, theta_, order_, bumpLeft_] := Module[
      {surface, grid, cut, first, last, plateau, bumpRight, sample, nodal, padded, cellMoments,
        cellLeft, cellRight, upperDepth, lowerDepth, polynomial, coeffs, z, u,
        hatRight, hats, corrected, moments, sums, raw, active, wetNodes, i, m, k},
      grid = Range[0, 1, mesh];
      surface = 3/5 + theta mesh;
      cut = Length[Select[grid, # <= surface &]];
      {first, last} = supportBounds[surface - grid, 33/100, cut];
      plateau = 14/25;
      bumpRight = 13/20;
      sample[s_?NumericQ] := If[s <= bumpLeft || s >= surface, 0,
        (surface - s)^(order - 1) quadratic[s] smoothStep[(s - bumpLeft)/(plateau - bumpLeft)] *
          smoothStep[(bumpRight - s)/(bumpRight - 63/100)]];
      nodal = N[sample /@ grid, workingPrecision];
      padded = Join[ConstantArray[0, 6], nodal, ConstantArray[0, 4]];

      (* Moments of 1,u,u^2 in the cell coordinate u. The bump is identically
          one near the surface; integrate the plateau and cut cell in depth exactly. *)
      cellMoments = Table[
        cellLeft = grid[[i]];
        cellRight = grid[[i + 1]];
        Which[
          cellRight <= bumpLeft || cellLeft >= surface, {0, 0, 0},
          cellLeft < plateau,
          Table[NIntegrate[sample[cellLeft + mesh u] u^m, {u, 0, 1},
            WorkingPrecision -> workingPrecision, AccuracyGoal -> 50, PrecisionGoal -> 50,
            Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}], {m, 0, 2}],
          True,
          upperDepth = surface - cellLeft;
          lowerDepth = Max[0, surface - cellRight];
          Table[
            polynomial = Expand[quadratic[surface - z] ((upperDepth - z)/mesh)^m];
            coeffs = CoefficientList[polynomial, z];
            Total[Table[coeffs[[k + 1]] (upperDepth^(order + k) - lowerDepth^(order + k))/(order + k),
              {k, 0, Length[coeffs] - 1}]]/mesh, {m, 0, 2}]],
        {i, Length[grid] - 1}];
      hatRight = cellMoments[[All, 2]];
      hats = Join[cellMoments[[All, 1]] - hatRight, {0}] + Join[{0}, hatRight];
      corrected = Table[nodal[[i]] + If[first <= i <= last,
        hats[[i]] - kernel . padded[[i + 6 + offsets]], 0], {i, Length[grid]}];
      moments = mesh Table[Total[Flatten[Table[
        Binomial[m, k] (grid[[i]] - surface)^(m - k) mesh^k cellMoments[[i, k + 1]],
        {i, Length[cellMoments]}, {k, 0, m}]]], {m, 0, 2}];
      sums = mesh Table[corrected . ((grid - surface)^m), {m, 0, 2}];
      raw = mesh Total[nodal] - First[moments];
      wetNodes = Select[Range[Length[grid]], bumpLeft < grid[[#]] < surface &];
      active = Union[
        Select[Range[Length[grid]], grid[[#]] + mesh > bumpLeft && grid[[#]] - mesh < surface &],
        Flatten[Table[wetNodes - offset, {offset, offsets}]]];
      <|"Residual" -> sums - moments,
        "FullSupport" -> (grid[[first]] < bumpLeft && bumpRight < grid[[last]] &&
          AllTrue[active, first <= # <= last &]),
        "BareMassResidual" -> raw, "BareMassLeading" -> quadratic[surface] Zeta[1 - order, theta]|>];

    angles = {1/10, 1/2, 9/10};
    tailOrders = {1, 5/4, 3};
    spacings = {1/50, 1/100};
    cases = Table[surfaceCase[mesh, theta, order, bumpLeft],
      {bumpLeft, {6/25, 2/25}}, {theta, angles}, {order, tailOrders}, {mesh, spacings}];
    inside = Flatten[cases[[1]], 2];
    fullSupport = AllTrue[inside, #["FullSupport"] &];
    (* Exact partition of unity and reproduction by the two native hats on a cell. *)
    hatDefects = Table[Expand[(1 - u) z^m + u (z + h)^m - (z + h u)^m], {m, 0, 2}];
    Do[
      check["W4_R_M" <> ToString[m] <> "_EXACT",
        fullSupport && hatDefects[[m + 1]] === 0 && kernelMoments[[m + 1]] === hatMoments[[m + 1]] &&
        AllTrue[inside, Abs[#["Residual"][[m + 1]]] <= 10^-40 &]],
      {m, 0, 1}];
    (* E2/h^2 = Integral[f (u(1-u)-1/6)] + (Integral[f] - h Sum[f_i])/6.
        u(1-u)-1/6 has zero cell mean and sup norm 1/6. Subtract the cell's
        left value of f in the first integral and bound the left Riemann sum
        error in the second. Thus |E2| <= h^3 TV(f)/3. TV(f) <= 11 by the
        product bound: the depth power (including q=1's jump) has sup/TV <= 1,
        P has sup <= 3 and TV <= 2, and b has sup <= 1 and TV <= 2. *)
    check["W4_R_M2_ORDER_3",
      fullSupport && Expand[hatDefects[[3]] - h^2 u (1 - u)] === 0 &&
      kernelMoments[[3]] === 1/6 && Integrate[u (1 - u) - 1/6, {u, 0, 1}] === 0 &&
      And @@ Flatten[Table[Abs[cases[[1, i, j, k]]["Residual"][[3]]] <= 11 spacings[[k]]^3/3,
        {i, Length[angles]}, {j, Length[tailOrders]}, {k, Length[spacings]}]]];

    Do[
      {coarse, fine} = (#["Residual"][[m + 1]] &) /@ cases[[2, i, j]];
      Print["W4_EXTENDED_SUPPORT theta=", angles[[i]], " q=", tailOrders[[j]], " m=", m,
        " residuals=", N[{coarse, fine}, 10], " coarse/fine=",
        If[TrueQ[fine == 0], "undefined", N[coarse/fine, 10]]],
      {i, Length[angles]}, {j, Length[tailOrders]}, {m, 0, 1}];
    Do[
      Print["W4_BARE_MASS_MIDPOINT q=", tailOrders[[j]], " residuals=",
        N[(#["BareMassResidual"] &) /@ cases[[1, 2, j]], 10]],
      {j, Length[tailOrders]}];
    (* Offset Euler-Maclaurin gives the leading coefficient P at the surface
        times Zeta[1-q,theta].
        At the off-midpoint cuts require the sign and agreement within a factor
        of four at each mesh, allowing for the higher-order terms. *)
    bareRejected = And @@ Flatten[Table[
      With[{row = cases[[1, i, j, k]]},
        With[{leading = N[row["BareMassLeading"], workingPrecision]},
          Abs[leading] > 0 && 1/4 <= row["BareMassResidual"]/(spacings[[k]]^tailOrders[[j]] leading) <= 4]],
      {i, {1, 3}}, {j, Length[tailOrders]}, {k, Length[spacings]}]];
    check["CONTROL_W4_LINEAR_KERNEL_AND_BARE_MASS", linearRejected && bareRejected],
    600, Print["TIMEOUT_W4"]; Exit[124]]
];
ClearSystemCache[];
Exit[If[And @@ checks, 0, 1]];
