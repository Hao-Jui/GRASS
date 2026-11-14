# Independent stationary-fluid equation check — 2026-11-13

The implemented canonical Euler inversion agrees with direct linearisation of
the covariant Euler equation and with the tensor inverse in SF Eq.26 when the
metric-gradient term in its forcing has coefficient1/2. The literal printed
SF Eq.24 forcing fails the same independent checks. This establishes a
formula inconsistency under the conventions below, not an author-code error
or a published erratum. No production source changed during this check.

Primary sources: [SF arXiv v2](https://arxiv.org/pdf/gr-qc/9705056), Eqs.20,
23--33; [published SF98](https://www.astro.auth.gr/~niksterg/papers/SF98.pdf).
The parent inspected rendered Eq.24: the two displayed metric forcing
coefficients are1 and1. The equation was not inferred from PDF text alone.

## Conventions and independent constructions

Signature -+++; coordinates (t,r,theta,phi); perturbations exp(+i m phi);
epsilon^(t r theta phi)=+1/sqrt(-g); uniform background Omega.
The displayed SF vorticity components independently calibrate epsilon.
Reversing epsilon consistently leaves Q unchanged. The background obeys the
local barotropic first integral d ln(h_specific)=d ln(u^t).

The metric tensor follows gauge73 plus reduction88:

    A=exp(2nu), B=exp(2psi), C=exp(2alpha)
    h_tt=-2h(A+omega^2 B), h_tphi=+2omega h B, h_tr=i Lhat
    h_rr=-2h C, h_thetatheta=-2h r^2 C, h_phiphi=-2h B.

The SF path computes Q from Eq.26 using four-dimensional epsilon, vorticity,
generalised Omega and the projected azimuthal unit vector. It computes all
covariant derivatives in delta F, independently of the canonical matrix.
The canonical path solves the four-row circulation form. A third path
substitutes the resulting velocity directly into the linearisation of

    a_a + q_a^b partial_b ln(h_specific)=0.

This third path constructs delta Gamma directly and uses Eq.33 for the
covariant velocity change. It does not call either inverse construction.

## Forcing derivation and rejected alternative

Write H=u^a u^b h_ab, f=delta P/(epsilon+P)=U+H/2 and
v^a=delta u^a-H u^a/2, with u_a v^a=0. Then

    delta u_a=g_ab v^b+h_ab u^b+H u_a/2.

Projecting the metric-dependent terms in delta a_a gives

    q_a^b [u^c nabla_c(h_bd u^d)
           - (1/2)u^c u^d nabla_b h_cd + H a_b].

Since a_b=-partial_b ln(h_specific), the forcing that enters
delta u^a=i Q^ab(partial_b f-delta F_b)+H u^a/2 is

    delta F_a=q_a^b[-u^c nabla_c(h_bd u^d)
                    +(1/2)u^c u^d nabla_b h_cd
                    +H partial_b ln(h_specific)].

The metric-gradient coefficient is1/2; the enthalpy-gradient coefficient is1.
Halving both is refuted independently: for constant conformal perturbation
h_ab=2c g_ab, delta u^a=-c u^a and constant f, delta a and delta q vanish.
The forcing would instead contain (2-2b)c partial_a ln(h_specific) if the
last coefficient were b; it vanishes only for b=1. The numerical script
also records the both-halved discrepancy rather than accepting it.

The literal Eq.24 mismatch already appears in a static weak-rotation flat
limit: h_tt=-2h gives delta F_r=-2 partial_r h, so its forcing is
partial_r(U+h), whereas direct Euler gives partial_r U. This cheap limit
identified the specific coefficient before changing the evidence script.

## Commands and measured results

CWD `/Users/horay/ptmp/GRASS`. Dispatcher ran both commands with
`sandbox_permissions=require_escalated` for macOS memory metrics, no
environment overrides. Fixed4D tensors at40-digit precision; pre-run
estimate<0.5 GiB. No further symbolic run is needed for this decision.

Initial literal-forcing discriminator, before adding the coefficient controls:

```sh
/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 2 wolfram/verify_sf_velocity_discriminator.wls > /private/tmp/grass-fmode-sf-velocity.log 2>&1
```

    SF_VELOCITY_DISCRIMINATOR=FAIL count=16
    curved_M5_SF23_VS_CANONICAL4=FAIL error=0.449093447078703...
    curved_M5_DIRECT_EULER=FAIL error=0.157255940315742...

Vorticity orientation, uniform-rotation vorticity relation and normalisation
passed. Thus the initial failure did not establish a production bug.
Measured2.03s wall,0.84s user+0.09s system,188399616B RSS,zero swaps.
Retained verbatim log: `sf_velocity_literal_initial.log`.

Final discriminating script retains literal forcing as diagnostic, evaluates
the independently derived forcing and both-halved alternative, checks h=0
Q calibration, and tests direct Euler with canonical and corrected-SF
velocities separately:

```sh
/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 2 wolfram/verify_sf_velocity_discriminator.wls > /private/tmp/grass-fmode-sf-velocity-corrected.log 2>&1
```

    curved_M5_LITERAL_SF24_VELOCITY vr=4.415652880468846... i
    curved_M5_CORRECTED_SF24_VELOCITY vr=3.047182974549069... i
    curved_M5_CANONICAL_VELOCITY vr=3.047182974549069... i
    curved_M5_LITERAL_SF24_DISAGREEMENT=0.449093447078703...
    curved_M5_BOTH_HALVED_DISAGREEMENT=0.000797943134650926...
    curved_M5_CORRECTED_SF23_VS_CANONICAL4=PASS error=0 at precision38.7
    curved_M5_ZERO_H_Q_CALIBRATION=PASS error=0 at precision38.8
    curved_M5_LITERAL_SF24_DIRECT_EULER=0.157255940315742...
    curved_M5_CANONICAL_DIRECT_EULER=PASS error=0 at precision39.1
    curved_M5_CORRECTED_SF_DIRECT_EULER=PASS error=0 at precision38.8
    SF_VELOCITY_DISCRIMINATOR=PASS

Every flat/curved case m=2,3,4,5 passes corrected-SF versus canonical,
normalisation, h=0 Q calibration and both direct Euler checks, tolerance1e-27.
The curved potentials match the polynomial in
`tests/neutral/test_stationary_metric.f90:158`; U,h,L are independent
nonconstant functions, all evaluated at r=1.3, cos(theta)=.37, Omega=.08.
Measured2.03s wall,0.91s user+0.11s system,189431808B RSS,zero swaps.
The watchdog printed a zero peak-tree estimate; the nonzero RSS above is
the independent `/usr/bin/time -l` maximum. No resource-cap inference uses
the watchdog's zero. Retained verbatim log: `sf_velocity_discriminator.log`.

Rebuild: run the final exact command through the same watchdog. Script:
`wolfram/verify_sf_velocity_discriminator.wls`. Original literal-only source
was superseded; its retained log records that initial observation.

## Scope and remaining benchmark discrepancy

Falsifiers checked: opposite epsilon convention, Q inversion error with h=0,
missing normalisation term, canonical matrix failing direct Euler, wrong
metric-gradient coefficient, and incorrectly halving the enthalpy term.
All were discriminated by separate calculations. Finite curved samples
certify this comparison, not every possible EOS/background or tensor ansatz.

This check excludes the tested canonical velocity equations as the source
of the observed relativistic m4/m5 discrepancy; it does not explain that
discrepancy or certify the metric BVP. Literal Eq.24 does not justify changing
production forcing away from the independently verified canonical equations.
Published SF Table3 has the same N=1, central energy .34 m4/m5 values as
arXiv (.0353/.0287 for T/|W| and .264/.240 for Omega_bar); publication-version
differences are refuted. SF Table1 full/truncated differences at energy .3
are under1% in T/|W|, so attributing the current5--8% discrepancy to the
two-field approximation is unsupported.

Subsequent parent observation, independently read from
`/private/tmp/grass-fmode-angular.log`: identical m5 equilibrium,801 radial
points, j_max4/k_max2, angular12 raw lambda=.0005654548151460432 versus
angular16 lambda=.02455604533295174. Model Omega_bar=.2303428965879578,
T/|W|=.02633534510959347; overlap=.9976087895. This changes a matrix
eigenvalue, not a physical frequency. The existing
angular observation used8.70s wall,8.53s user+.06s system,498319360B RSS,
zero swaps.

The subsequent single nearby model at axis ratio .8889831444997647 gives
Omega_bar=.2313380710855798 and raw lambda=.6595007374480124. The local
finite-difference slope is 662.1303944; the angular shift .02399059052
therefore implies delta Omega_bar=-3.6232426e-5, or -0.0157298%, by local
linearisation. This is an inference, not a global error bound. Doubling the
equilibrium angular grid from41 to81 at the original coordinates gives
Omega_bar=.2303575937680268, T/|W|=.02633877960154444 and raw
lambda=.009763953532641888. These tested angular changes are too small to
explain the4% spin discrepancy. No further grid sweep changes that decision.
Logs, parameter files and the two temporary driver diffs are retained in
`physical_fmode_evidence/`; reopen refinement only on evidence of a missed
angular scale or a new discretization defect.

The prior m2 surface-failure limit is superseded by the parent's28-trial
(j_max6/k_max3),401x12 measurement, independently read from
`/private/tmp/grass-fmode-m2-trial28.log`: continuity=.007735826747665763,
surface=.02708557987960552, T/|W|=.06850638637544097,
Omega_bar=.3507691402423730 at central energy .34. This passes the selected
local residual thresholds, while still differing from SF .0649/.344 by
about5.6%/2.0%; no Newtonian m2 branch identification was established here.
