$HistoryLength = 0;
ClearAll[n, g, k, a, hh, n1, p1, h1];
assumptions = n > 0 && g > 1 && k > 0 && a > 0 && n1 > 0 && p1 > 0 && h1 > 0;
p = k n^g;
e = a n + p/(g - 1);
h = a + g k n^(g - 1)/(g - 1);
identities = FullSimplify[{D[e, n] - h, D[p, n] - n D[h, n], e - n h + p}, assumptions];
join = {k -> p1/n1^g, a -> h1 - g p1/((g - 1) n1)};
continuity = FullSimplify[({p - p1, n - n1, h - h1, n D[p, n]/p - g} /. join) /. n -> n1, assumptions];
npower = 1/(g - 1);
nh = ((hh - a) (g - 1)/(g k))^npower;
surface = FullSimplify[{(nh hh)/(hh - a)^npower - hh ((g - 1)/(g k))^npower,
  (k nh^g)/(hh - a)^(npower + 1) - k ((g - 1)/(g k))^(g/(g - 1))},
  assumptions && hh > a];
zeros = Join[identities, continuity, surface];
Print["EOS_TAIL_EXACT ", zeros];
Print["Surface exponents e+p: ", npower, "; p: ", FullSimplify[npower + 1]];
ClearSystemCache[];

(* Density responses at the fluid surface; n here is the scaled rest-mass density. *)
cs2 = D[p, n]/D[e, n];
responses = {(e + p)/cs2, n/cs2};
responseForms = {h^2, h} n^(2 - g)/(g k);
responseIdentities = FullSimplify[responses - responseForms, assumptions];
subTwo = FullSimplify[Limit[responseForms, n -> 0, Direction -> "FromAbove",
  Assumptions -> 1 < g < 2 && a > 0 && k > 0]];
atTwo = FullSimplify[Limit[responseForms /. g -> 2, n -> 0, Direction -> "FromAbove"], a > 0 && k > 0];
aboveTwo = FullSimplify[Limit[responseForms, n -> 0, Direction -> "FromAbove",
  Assumptions -> g > 2 && a > 0 && k > 0]];
limitZeros = Join[responseIdentities, subTwo, atTwo - {a^2/(2 k), a/(2 k)}];
Print["EOS_SURFACE_RESPONSE_EXACT ", limitZeros];
Print["EOS_SURFACE_RESPONSE_GAMMA_GT_TWO ", aboveTwo];
ClearSystemCache[];
If[zeros === ConstantArray[0, 9] && limitZeros === ConstantArray[0, 6] &&
  aboveTwo === {Infinity, Infinity}, Exit[0], Exit[1]];
