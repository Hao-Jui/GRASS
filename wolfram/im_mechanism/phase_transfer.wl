(* NOT RUN here. Dispatcher wall 30 s under the RSS watchdog. *)
$HistoryLength=0;
interp={{1/2,1/2,0},{0,1/3,2/3}};
g=DiagonalMatrix[{1,2,I}];
q=DiagonalMatrix[{3,4}];
w=DiagonalMatrix[{2,7}];
v={3+I,2-I,1+2 I};
test={1+I,1};
physical=interp.g.v;
dual=ConjugateTranspose[interp.g].w.test;
gap=Simplify[Conjugate[test].w.physical-Conjugate[dual].v];
wrong=Simplify[Conjugate[test].w.q.interp.v-Conjugate[dual].v];
dd={{-1,1,0},{-1/2,0,1/2},{0,-1,1}};
jac=Inverse[g].dd.g;
dg=Simplify[g.jac.v-dd.g.v];
offDiagonal=(jac-dd)[[1,2]];
Print["TRANSFER_GAP=",gap," WRONG_POINT_PHASE=",wrong," DERIVATIVE_GAP=",dg];
Exit[If[gap===0 && wrong=!=0 && dg==={0,0,0} && offDiagonal=!=0,0,1]];
