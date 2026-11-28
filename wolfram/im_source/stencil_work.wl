$HistoryLength = 0;

check[label_, expression_] := (
  If[TrueQ[FullSimplify[expression]], Print["PASS ", label], Print["FAIL ", label]; Exit[1]];
  ClearSystemCache[]);

(* ::Section:: *)
(* Radial trace work. The right-minus-left value is the distributional term. *)
left = a0 + a1 s + a2 s^2;
right = c0 + c1 s + c2 s^2;
weight = w0 + w1 s + w2 s^2;
panelWork = Integrate[weight D[left, s], {s, l, b}] + Integrate[weight D[right, s], {s, b, r}];
continuousWeakWork = (weight right /. s -> r) - (weight left /. s -> l) -
  Integrate[D[weight, s] left, {s, l, b}] - Integrate[D[weight, s] right, {s, b, r}];
check["interface sign", panelWork + (weight (right - left) /. s -> b) == continuousWeakWork];

(* ::Section:: *)
(* Uniform native stencil. The shift product is independent of the field and exact at the switch. *)
data = Array[u, 10, 0];
leftStencil = InterpolatingPolynomial[Transpose[{Range[0, 8], Take[data, 9]}], s];
rightStencil = InterpolatingPolynomial[Transpose[{Range[1, 9], Rest[data]}], s];
difference = Total[Table[(-1)^(9 - k) Binomial[9, k] data[[k + 1]], {k, 0, 9}]];
check["ninth difference trace", Expand[rightStencil - leftStencil -
  difference Product[s - k, {k, 1, 8}]/8!] == 0];

(* ::Section:: *)
(* At the native midpoint there are three shared nodes to the right. *)
check["signed midpoint coefficient", Product[11/2 - k, {k, 1, 8}]/8! == -45/32768];

(* ::Section:: *)
(* Low moments of a local cubic singularity after stencil differencing. *)
truncatedCubic[k_Integer] := If[k <= 0, 0, (k - z)^3];
cubicStencil[k_Integer] := Total[Table[(-1)^(9 - j) Binomial[9, j] truncatedCubic[k + j], {j, 0, 9}]];
check["isolated cubic trace moments", And @@ Table[
  Expand[Total[Table[If[power == 0, 1, k^power] cubicStencil[k], {k, -9, 1}]]] == 0, {power, 0, 4}]];

(* ::Section:: *)
(* Reproduction by the common value and derivative of the surface-power lift. *)
fg = (surface - s)^p;
raw = r0 + r1 s + r2 s^2;
corrected = raw + (fg - raw);
check["power lift value and derivative", corrected == fg && D[corrected, s] == D[fg, s]];

(* ::Section:: *)
(* The weighted surface term from the next power in the metric. *)
check["weighted surface scaling", FullSimplify[
  Exp[t]^(q + 1) Exp[t]^q Exp[t] == Exp[t]^(2 q + 2), Element[t, Reals]]];

(* ::Section:: *)
(* Schur first variation with left and right null vectors. *)
projected = den deltaOmega + deltaC U;
check["signed pole shift", (projected /. deltaOmega -> -deltaC U/den) == 0];

(* ::Section:: *)
(* Eulerian radial mass and energy from the Lagrangian mass constraint. *)
deltaMass = -4 Pi radius^2 pressure[radius] displacement[radius] -
  displacement[radius] (4 Pi radius^2 energy[radius]);
check["radial mass constraint",
  D[deltaMass, radius]/(4 Pi radius^2) ==
    -D[radius^2 (energy[radius] + pressure[radius]) displacement[radius], radius]/radius^2];

(* ::Section:: *)
(* Conversion from lambda=i omega. *)
check["frequency derivative", D[c0 + c1 I omega + c2 (I omega)^2, omega] ==
  I (c1 + 2 c2 I omega)];

(* ::Section:: *)
(* One-sided amplitude selection at a surface node. *)
dryDenominator = -2^p + 3;
wetDenominator = -1;
check["four-point tail denominators", {-2^p + 3*1^p, -1^p} == {dryDenominator, wetDenominator}];

(* ::Section:: *)
(* Third difference of a cubic spuriously counted as surface power. *)
check["cubic contamination across anchor switch", FullSimplify[
  (6 a h^3)/(h^p wetDenominator) - (6 a h^3)/(h^p dryDenominator) ==
    6 a h^(3 - p) (1/(2^p - 3) - 1), h > 0 && 2^p != 3]];

(* ::Section:: *)
(* The density branch of trace reversal gives the curvature of the helical lapse. *)
g = DiagonalMatrix[{-n0^2, g1, g2, g3}];
uUp = {1/n0, 0, 0, 0};
uDown = g . uUp;
densityStress = deltaE (Outer[Times, uDown, uDown] + g/2);
hss = -16 Pi densityStress/gSS;
check["lapse density curvature", -uUp . hss . uUp/2 == 4 Pi deltaE/gSS];

(* ::Section:: *)
(* Difference of the actual EOS-chain and acoustic logarithmic derivatives. *)
rhoH = rhoH0 + rhoH1 hh + rhoH2 hh^2;
numberE[e_] := n0 + n1 e + n2 e^2;
check["number EOS chain rule", D[numberE[rhoH], hh]/numberE[rhoH] ==
  (D[numberE[e], e] /. e -> rhoH) D[rhoH, hh]/numberE[rhoH]];

(* ::Section:: *)
(* A quadrature rule exact through cubic still has a fractional terminal moment. *)
check["terminal physical-power moment", FullSimplify[
  Integrate[d^(q - 1) d^(q + 1), {d, 0, h}, Assumptions -> h > 0 && q >= 1] ==
    h^(2 q + 1)/(2 q + 1), h > 0 && q >= 1]];

(* ::Section:: *)
(* Motion of a regular level set of the even rotating background. *)
level = level0 + levelS (s - s0) + spin^2 level2;
check["fixed enthalpy cut motion", (level /. s -> s0 - spin^2 level2/levelS) == level0];

(* ::Section:: *)
(* A triangular moment of u_ss is the three-node second difference. *)
primitive = u0 + u1 s + u2 s^2 + u3 s^3 + u4 s^4;
triangularMoment = Integrate[(1 + s/h) D[primitive, {s, 2}]/h, {s, -h, 0}] +
  Integrate[(1 - s/h) D[primitive, {s, 2}]/h, {s, 0, h}];
check["triangular identity", triangularMoment ==
  ((primitive /. s -> -h) - 2 (primitive /. s -> 0) + (primitive /. s -> h))/h^2];

(* ::Section:: *)
(* Five hats give the native seven-node second derivative after convolution. *)
threeNode = shift + 1/shift - 2;
fiveHats = threeNode (1 - threeNode/12 + threeNode^2/90);
nativeSeven = Total[MapThread[#1 shift^#2 &, {{2, -27, 270, -490, 270, -27, 2}, Range[-3, 3]}]]/180;
check["native hat convolution", Expand[fiveHats - nativeSeven] == 0];

(* ::Section:: *)
(* The linear carrier term cancels even on values sampled through a cut. *)
check["centred carrier commutator", Range[-3, 3] {2, -27, 270, -490, 270, -27, 2}/180 ==
  2 {-1, 9, -45, 0, 45, -9, 1}/60];

(* ::Section:: *)
(* Product identity for the compactified physical drift and translated moment. *)
check["remaining metric drift",
  a (b/a + 2 chiS/chi) firstMoment/2 - (aS + a chiS/chi) firstMoment ==
    (b/2 - aS) firstMoment];

(* ::Section:: *)
(* Coarsening the principal row transports its source through the same hats. *)
stencil[z_] := (z + 1/z - 2) (1 - (z + 1/z - 2)/12 + (z + 1/z - 2)^2/90);
polynomial[z_] := 1 - (z + 1/z - 2)/12 + (z + 1/z - 2)^2/90;
coarsen[z_] := (z + 2 + 1/z) polynomial[z^2]/(4 polynomial[z]);
check["principal two-grid identity",
  Together[stencil[shift^2]/4 - coarsen[shift] stencil[shift]] == 0];

(* ::Section:: *)
(* Undoing the outgoing carrier separates stress deposition from normalization. *)
check["stress and normalization transfer",
  a0 transferredNormalized - rawNative/chi ==
    (transferredRaw - rawNative)/chi + a0 (transferredNormalized - transferredRaw/(a0 chi))];

(* ::Section:: *)
(* Radial primitive of the fractional density response. *)
check["fractional curvature branch", FullSimplify[
  D[(surface - s)^(q + 1), {s, 2}] ==
    q (q + 1) (surface - s)^(q - 1), surface > s && q >= 1]];

(* ::Section:: *)
(* Nodal cell integration of a derivative jump on a cell of fractional phase. *)
linearKink[x_] := slope (x - offset h);
kinkError = h linearKink[h]/2 - Integrate[linearKink[x], {x, offset h, h}];
check["cell with an unresolved slope jump", kinkError == slope h^2 offset (1 - offset)/2];

(* ::Section:: *)
(* Removing the smooth endpoint term leaves the second Bernoulli polynomial. *)
check["phase dependent Bernoulli term",
  kinkError - slope h^2/12 == -slope h^2 (offset^2 - offset + 1/6)/2];

(* ::Section:: *)
(* The complete family of translated hats reproduces affine fields. *)
kernel[d_Integer] := If[Abs[d] <= 2, {1/90, -23/180, 37/30, -23/180, 1/90}[[d + 3]], 0];
branchWeight[j_Integer] := (1 - offset) kernel[-j] + offset kernel[1 - j];
check["translated hat sums",
  {Total[Table[branchWeight[j], {j, -2, 3}]],
   Total[Table[(offset - j) branchWeight[j], {j, -2, 3}]],
   Total[Table[(offset - j)^2 branchWeight[j], {j, -2, 3}]]} ==
    {1, 0, -(offset^2 - offset + 1/6)}];

Print["PASS ALL"];
Exit[0];
