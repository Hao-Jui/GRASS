(* NOT RUN here. Dispatcher wall 30 s under the RSS watchdog. *)
$HistoryLength=0;
(* Rescaling distance to h y. The first term is a derivative-jet error;
   the second is a singular correction to the product-rule integrand. *)
assumptions = h > 0 && k > 1;
integrands = {h^(k+1) (h y)^(k-1) h, (h y)^(2 k) h};
factored = h^(2 k+1) {y^(k-1),y^(2 k)};
gap = FullSimplify[integrands-factored,assumptions && y>0];
leading = FullSimplify[Integrate[factored,{y,0,1},Assumptions->assumptions],assumptions];
Print["SCALING_GAP=",gap," INTEGRATED=",leading]; Exit[If[gap==={0,0},0,1]];
