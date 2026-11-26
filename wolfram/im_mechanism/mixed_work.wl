(* NOT RUN here. Dispatcher wall 30 s under the RSS watchdog. *)
$HistoryLength=0;
(* The fluid test amplitudes below are already conjugated. lambda is pure imaginary. *)
z = ut uphi;
k = uphi z+ut gpp;
bMetric = -(huu+trh)/2-z omMetric;
omRule = First[Solve[cs bMetric uphi+k omMetric+uphi huu/2+hup==0,omMetric]];
test = b+z om;
testAngular = cs b uphi+k om;
eMetric = cs bMetric-huu/2;
weak = heat (test eMetric+ut testAngular omMetric+ut lambda hux);
minusStressHalf = -heat (b ((1+cs) huu+cs trh)/2+om (z huu+ut hup)-ut lambda hux);
gap = FullSimplify[(weak/.omRule)-minusStressHalf];
Print["MIXED_WORK_GAP=",gap]; Exit[If[gap===0,0,1]];
