(* Shared W7 isotropic-to-areal derivative chain; consumes the staged operator. *)
radiusDerivative = R/r Sqrt[1-2 m[R]/R];
radialDerivative[expression_] := D[expression,r]+radiusDerivative D[expression,R];
jet[expression_] := {expression,radialDerivative[expression],D[expression,theta],
  radialDerivative[radialDerivative[expression]],D[radialDerivative[expression],theta],D[expression,{theta,2}]};
