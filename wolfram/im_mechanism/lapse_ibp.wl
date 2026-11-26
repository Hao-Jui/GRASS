(* NOT RUN here. Dispatcher wall 30 s under the RSS watchdog. *)
$HistoryLength=0;
assumptions = r > 0 && cs2 > 0;
flux = j[r] n[r] x[r] f[r];
rules = {j'[r] -> (lp+np+2/r) j[r], n'[r] -> -(1+1/cs2) np n[r]};
expected = j[r] n[r] (x[r] f'[r]+(x'[r]+(lp+2/r-np/cs2) x[r]) f[r]);
(* Native X_R=R_r xi, and its derivative combines with Lambda_R. *)
xi = q rr;
xiPrime = (rp q+rr qp)/rr;
areal = xiPrime+(gr/(2 grr rr)-rp/rr^2+2/r-nu/(cs2 rr)) xi;
native = qp+(gr/(2 grr)+2 rr/r-nu/cs2) q;
(* The time-shift parts of areal inertia and lapse combine to native inertia. *)
arealInertia = lambda^2 gRR (rr q+a)/alpha2+lambda (htr/rr-lambda gRR a)/alpha2;
nativeInertia = lambda^2 gRR rr q/alpha2+lambda htr/(rr alpha2);
gap = FullSimplify[{(D[flux,r]/.rules)-expected,areal-native,arealInertia-nativeInertia},assumptions];
Print["LAPSE_IBP_GAP=",gap]; Exit[If[gap==={0,0,0},0,1]];
