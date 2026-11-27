(* Wall: 60 s including startup. Green primitive of a wet power on [0,1]. *)
$HistoryLength = 0;
assume = 0 < t < 1 && beta > 2;
curv[y_] := beta (beta-1) (1-y)^(beta-2);
left = Integrate[y curv[y], {y,0,t}, Assumptions -> assume];
right = Integrate[(1-y) curv[y], {y,t,1}, Assumptions -> assume];
b = (1-t) left + t right;
gaps = FullSimplify[{b + (1-t)^beta - (1-t), D[b,t] - (right-left),
    D[b,{t,2}] + curv[t]}, assume];
tm = 1/2;
generic = t (1-t) (1+t-tm)/(tm (1-tm));
genericGap = FullSimplify[generic - t (1-t)/(tm(1-tm))];
Print["BUBBLE_GAPS ", gaps, " SKEW_QUADRATIC_GAP ", genericGap];
If[gaps === {0,0,0} && genericGap =!= 0, Print["PASS bubble_primitive"], Exit[1]];
