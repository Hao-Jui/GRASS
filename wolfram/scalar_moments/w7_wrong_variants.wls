(* Wall budget 20 s. The wrong K normalization and native clipping must both fail. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];

verify["W7", 20, Module[{x, i, k, wrongK, raw, capped, normalizationGap, clipGap, retained, normalizationOK, clipOK},
  x = N[250, 58];
  beginCase[<|"wrong variant" -> "decaying Bessel normalization", "ell" -> 0, "x" -> 250|>];
  k = caseValue["native convention K", kRef[0, x]];
  wrongK = caseValue["wrong convention K", Sqrt[Pi/(2 x)] BesselK[1/2, x]];
  normalizationGap = Abs[wrongK/k - 1];
  normalizationOK = testComparison[wrongK, k, normalizationGap, normalizationGap > 1/2];
  beginCase[<|"wrong variant" -> "growing Bessel clipping", "ell" -> 0, "mr" -> 250, "mt" -> 250,
    "cap" -> 10^98|>];
  i = caseValue["unclipped growing Bessel", iRef[0, x]];
  raw = caseValue["unclipped kernel weight", x i k];
  capped = caseValue["clipped kernel weight", x Min[i, 10^98] k];
  retained = caseValue["clipped over unclipped", capped/raw];
  clipGap = 1 - retained;
  clipOK = testComparison[capped, raw, clipGap, clipGap > 99/100] &&
    testComparison[retained, {13/10^9, 14/10^9}, Abs[retained - 1335/10^11],
      13/10^9 < retained < 14/10^9];
  AssociateTo[$checkEvidence, "clipped weight retained fraction" -> N[retained, 12]];
  {Min[normalizationGap, clipGap], normalizationOK && clipOK}
]];
