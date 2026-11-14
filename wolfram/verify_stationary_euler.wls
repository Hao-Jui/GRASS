$HistoryLength = 0;
ClearAll[gt, gp, gr, gq, gtphi, ut, uphi, om, sig, rt, rp, qt, qp,
  htt, htp, hpp, ll, uu, ur, uq, hh, ff];
g = {{gt, 0, 0, gtphi}, {0, gr, 0, 0}, {0, 0, gq, 0}, {gtphi, 0, 0, gp}};
u = {ut, 0, 0, uphi};
uc = g.u;
(* W_ba=partial_b u_a-partial_a u_b+u_a partial_b ln ut-u_b partial_a ln ut. *)
w = {{0, -rt, -qt, 0}, {rt, 0, 0, rp}, {qt, 0, 0, qp}, {0, -rp, -qp, 0}};
metric = {{htt, I ll, 0, htp}, {I ll, 0, 0, 0}, {0, 0, 0, 0}, {htp, 0, 0, hpp}};
hh = u.metric.u;
ff = uu + hh/2;
phases = DiagonalMatrix[{1, I, I, 1}];
rows = DiagonalMatrix[{-I, -1, -1, -I}];
matrix = rows.(I sig g + Transpose[w]).phases;
rhs = rows.(-{0, ur, uq, I m uu} - I sig (metric.u + ff uc));
expected = {{sig gt, rt, qt, sig gtphi}, {rt, sig gr, 0, rp},
  {qt, 0, sig gq, qp}, {sig gtphi, rp, qp, sig gp}};
expectedRhs = {-sig (htt ut + htp uphi + ff uc[[1]]),
  ur - sig ll ut, uq, -m uu - sig (htp ut + hpp uphi + ff uc[[4]])};
phaseCheck = Simplify[matrix - expected] === ConstantArray[0, {4, 4}] &&
  Simplify[rhs - expectedRhs] === ConstantArray[0, 4];
normalization = Expand[ut (expectedRhs[[1]] + om expectedRhs[[4]]) + sig hh/2] /.
  {uphi -> om ut, m -> sig/(om ut)};
normalization = FullSimplify[normalization,
  ut^2 (gt + 2 om gtphi + om^2 gp) == -1];
If[phaseCheck && normalization === 0, Print["STATIONARY_EULER=PASS"],
  Print["STATIONARY_EULER=FAIL"]; Print[{phaseCheck, normalization}]; Exit[1]];
ClearAll[aa,bb,cc,rr,ww,h,ut,om];
background={{-aa+ww^2 bb,0,0,-ww bb},{0,cc,0,0},{0,0,rr^2 cc,0},{-ww bb,0,0,bb}};
metricGauge={{-2h(aa+ww^2 bb),I ll,0,2ww h bb},{I ll,-2h cc,0,0},
  {0,0,-2h rr^2 cc,0},{2ww h bb,0,0,-2h bb}};
uuvec={ut,0,0,om ut};
contractions=FullSimplify[{Tr[Inverse[background].metricGauge]+4h,
  uuvec.metricGauge.uuvec+2h(1+2bb(om-ww)^2 ut^2)} /.
  ut->1/Sqrt[aa-bb(om-ww)^2],aa>bb(om-ww)^2];
newtonianDet=Factor[Det[{{m om,2om,0},{2om,m om,0},{0,0,m om}}]];
If[contractions==={0,0} && Expand[newtonianDet-m(m^2-4)om^3]===0,
 Print["GAUGE_AND_M2_LIMIT=PASS"],Print[{contractions,newtonianDet}];Exit[1]];
ClearSystemCache[];
