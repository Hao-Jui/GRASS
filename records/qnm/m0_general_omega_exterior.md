# Outgoing small-frequency comparison and proof evidence

Continuation of [the boundary count](m0_general_omega_boundary.md), 2026-11-15.
This is the asymptotic analysis of the outgoing problem, not a replacement
real exterior closure or a proposed finite-radius boundary approximation.

## Small-frequency radiation

For a physical spherical master the leading large-radius equation is
`Z''+[omega^2-l(l+1)/R^2]Z=0`. At omega=0 its indicial equation factors as
`a(a-1)-l(l+1)=(a+l)(a-l-1)`: powers R^-l and R^(l+1).
The outgoing solution is `z h_l^(1)(z)`, z=omega R. From
[DLMF 10.52.1--2](https://dlmf.nist.gov/10.52), its two small-z branches have
coefficients `1/(2l+1)!!` and `-i(2l-1)!!`. Dividing by the decaying
coefficient gives the growing/decaying static-branch ratio

    i omega^(2l+1)/[(2l-1)!!(2l+1)!!].

The generic-l gamma-function recurrences for both coefficients are checked
exactly, with the elementary l=0 sine/cosine seed fixing normalization.
The first possible spin-two channel is l=2. Its exact flat outgoing solution
normalized to a unit static decaying coefficient is

    Z2=exp(i omega R)[R^-2-i omega/R-omega^2/3]
      =R^-2+omega^2/6+omega^4 R^2/24+i omega^5 R^3/45+O(omega^6).

The script checks the exact differential equation and the absence of odd
terms before omega^5. Thus the radiative near-region correction is order
omega^5, and the far-wave master amplitude is -omega^2/3. The radiative
metric strain is order omega^2/R for a bounded quadrupolar static moment.
This demonstrates vanishing, rather than cancelling a 1/omega far expansion.
It also distinguishes strain, radiation reaction, and energy flux: these
do not have the same power of frequency.

For a general rotating exterior the overlap region is
`max(Rstar,M,sqrt(|J|),multipole length scales) << R << 1/|omega|`.
The leading centrifugal equations above hold for asymptotic spin-two channels;
background multipoles mix them at subleading inverse-radius orders. Under
a bounded zero-frequency exterior transfer map after fixing ADM charges,
COM and gauge, a bounded static l moment gives outgoing master amplitude
O(omega^l). Conserved vacuum symplectic/Green flux is proportional to
omega times the amplitude squared. Therefore the anti-Hermitian exterior
response is O(omega^(2l+1)), first O(omega^5), possibly with higher-order
curvature-tail logarithms. Bounded static mixing among channels cannot create
a spin-two l=0 or l=1 radiation channel. This is the flux/matching argument
for the constrained stationary even limit. It assumes bounded transfer; it
does not establish that assumption at every residual-gauge/static resonance.
The omega->0 and R->infinity limits do not commute in the wave-zone series.

Verified exactly: flat matched coefficient, quadrupolar order, general leading
mass-log eikonal, spherical first far coefficient and outgoing Green flux.
Not symbolically derived: the full angular-coupled curved rotating exterior
transfer map, its tail coefficients, or its zero-frequency boundedness theorem.
Consequently an unconditional all-background omega^5 claim is UNVERIFIED.
Proposed ruling for the pre-registered exterior branch: retain the general
leading outgoing form and two-polarization data count; accept the bounded-
transfer stationary comparison with its explicit hypothesis, and leave the
stronger global exterior assertion open. No second gauge or parameter sweep
would resolve this exterior question. Reopen only if a later implementation
needs a finite-surface exact outgoing map or encounters a static/gauge pole.

## Characteristic and frequency checks

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl characteristics`.
`FLUID_CHARACTERISTIC_DETERMINANT=0`, `METRIC_FREQUENCY_DEGREE_AT_MOST_TWO`
is a 4x4 zero tensor, `KINEMATIC_LINEAR_COEFFICIENT=0`,
`DIPOLE_TENSOR_HARMONIC_ABSENT=0`; `EXACT_IDENTITIES=4`, exit 0.
PID 42762; 2.03 s wall, 0.09 s wrapper CPU, 94093312 B launcher RSS,
0 swaps. The short kernel is missed by the watchdog's 2 s RSS sampling.
The third s derivative checks the unrestricted metric operator, not only
its spherical specialization. The kinematic linear coefficient is -xi,
so this variable set is explicitly not an omega^2-only pencil.

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl radiation`.
Nine exact zeros: leading mass-log phase, first spherical inverse-radius
coefficient, static indicial factorization, both generic Bessel coefficient
recurrences, exact quadrupole wave equation, first odd quadrupole term,
far amplitude and outgoing Green flux. `EXACT_IDENTITIES=9`, exit 0.
No curved rotating transfer result is inferred from those zeros.
PID 43046; 2.02 s wall, 0.07 s wrapper CPU, 93847552 B launcher RSS,
0 swaps; short-kernel tree sampling limitation as above.

Falsifiers: a lower odd quadrupole power, a nonzero known-answer residual,
or zero outgoing Green boundary flux at nonzero real frequency. Each checked
and absent. The unproved bounded-transfer assumption has not been promoted
to a measured fact. The supplied stationary comparison is conditional on it.

Independent read-only derivation review agreed with the characteristic,
axis, l=1 and adjoint counts, and flagged the same exterior gap. The limits
record now separates its interior PASS from the conditional outgoing Limit B.
