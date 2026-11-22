$HistoryLength = 0;
Clear[s, x];
r = s/(1-s);
cardinals = Table[Times @@ Table[If[i == j, 1, (x-j)/(i-j)], {j,0,3}], {i,0,3}];
values = Range[0,3];
quarticError = Expand[cardinals.(values^4) - x^4];
rows = Flatten[Table[
  Module[{source, exponent, rawPower, rawError, productCoefficient, rawCoefficient},
    source = r^ell Exp[-r^2];
    exponent = ell + d - 2;
    rawPower = Max[4, 2 ell + d - 1];
    rawError = Expand[cardinals.(values^rawPower) - x^rawPower];
    productCoefficient = SeriesCoefficient[source,{s,0,4}] * Integrate[x^(exponent+1) quarticError,{x,0,1}];
    rawCoefficient = SeriesCoefficient[r^(exponent+1) source/(1-s)^2,{s,0,rawPower}] * Integrate[rawError,{x,0,1}];
    {ell,d,6,rawPower+1-exponent,productCoefficient,rawCoefficient}
  ],{ell,{0,2}},{d,3,5}],1];
expected = {{0,3,6,4},{0,4,6,3},{0,5,6,2},{2,3,6,4},{2,4,6,4},{2,5,6,4}};
Print["GREEN_PRODUCT_CENTRE ", rows];
Exit[If[rows[[All,;;4]] === expected && And@@Flatten[Map[# != 0&, rows[[All,5;;6]],{2}]],0,1]];
