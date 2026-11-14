# Independent m=3 branch evidence — 2026-11-13

Evidence only. No production component, solver run, build or symbolic job.
Saved at the dispatcher's request after the read-only audit. No inference for
m=2,4,5; their validation is separate.

## Verdict and limits

The saved N=1,m=3 chain supports identifying the reduced f-mode branch:
a matching Newtonian neutral threshold, linked continuation references,
nontrivial eigenfunctions with no observed interior mesh nodes, positive
radial-polynomial certificates on every stored angular ray, and isolated
near-zero projected eigenvalues. No measured branch switch was found.

The five chain models have central scaled energy densities
1.e-8 -> .01 -> .10 -> .20 -> .34. Each log names the preceding .dat as its
continuation reference. Minimum accepted physical-field overlaps:
.9890663, .9635384, .9885474, .9989491, .9853393.
The minimum is .9635384. The final printed overlap of approximately 1 is a
self-reference after acceptance; it is not the independent chain evidence.

The near-zero eigenvalue's DGGEV position changes from index 3 to index 4
between .01 and .10. Other final candidate eigenvalues remain separated
from zero (at .34 the nearest alternative is about -34.1621, versus the
selected -1.06428e-6). Smoothly changing normalized coefficient ratios and
the recorded field overlaps support index reordering, not a branch switch.
Endpoint spectra do not prove that no other branch exists between models.

Old eight-trial Newtonian result:
T/|W|=.07958380949, Omega_bar=6.69739620e-5.
Refined 401x12, 15-trial Newtonian result:
T/|W|=.07962122120, Omega_bar=6.69848904e-5,
local continuity=.0017894977, free-surface=.0172691621.
SF Table3 gives .0792 and 6.69e-5; Table2 also compiles N=1,m=3 Newtonian
T/|W| values .0794,.080,.0800 from other authors.
Source: https://arxiv.org/pdf/gr-qc/9705056 .
This is f-mode identification evidence for this branch, not a full-GR
approximation-error estimate.

Old Newtonian/.01 surface residuals .0480985/.0462799 against a .05 threshold
are marginal passes under the owner's 10% rule. The refined Newtonian surface
residual .0172692 is no longer marginal. The old chain predates the tighter
background-convergence setting; it establishes identity, not final accuracy.

The fixed-mass result has mass-target residual 3.64344e-8 and scaled neutral
residual 1.03150e-7; central scaled energy density .3133051 and coefficients
lie close to the continued relativistic branch. It started without a reference
file; this separate run is consistent with that branch, not an additional
independent continuation link.

## Read-only observations

| Saved model | Fluid points | Nonpositive delta_U | Radial sign changes |
| --- | ---: | ---: | ---: |
| branch3-1.e-8 | 711 | 0 | 0 |
| branch3-.01 | 715 | 0 | 0 |
| branch3-.10 | 736 | 0 | 0 |
| branch3-.20 | 746 | 0 | 0 |
| branch3-.34 | 750 | 0 | 0 |
| settled-newt15 | 2138 | 0 | 0 |
| settled-mass | 749 | 0 | 0 |

Nontriviality is explicit: all leading trial coefficients are positive and
nonzero, with finite positive delta_U values throughout the sampled fluid.
The coefficient/ray/first-fluid fixture is
`m3_branch_audit_inputs.json`; SHA256 values identify all seven .dat and
seven .log sources. Raw original sources remain under /private/tmp and may
be removed by the owning lane after its durable records are complete.

For each stored angular ray the actual Eq94 coefficients were factored as

```
delta_U = c00 * (r/re)^3 * (1-mu^2)^(3/2) * Q(t), t=(r/re)^2 .
```

Q was converted to Bernstein form on the interval from the centre to the
first vacuum grid point, which encloses the last positive-support point.
Every Bernstein coefficient was positive without subdivision. Minimum
normalized lower bounds, in the table's order:
.4873922385, .4352450494, .4203910103, .4420526771,
.4512085511, .8210054463, .4453709753.
Thus there is no hidden radial zero between stored radial nodes on these rays.
This is a floating-point polynomial positivity check with a large positive
margin, not interval arithmetic. It does not certify angular rays between the
stored samples or the continuum background's precise surface location.

A separate Eq94 reconstruction from each file's original coefficients at its
first fluid point matched written delta_U within a maximum relative
3.2795988147427124e-13. This checks coefficient indexing, Legendre phase and
radial rescaling. The supplied .mjs consolidates the executed functions.exec
JavaScript calculations; it was not separately rerun when archived because
the dispatcher requested no further calculations.

## Commands and outputs

The nodal scan was executed as:

```sh
/usr/bin/time -l awk 'function report(){if(name!="") printf "%s fluid=%d Umin=%.9g Umax=%.9g nonpositive=%d radial_sign_changes=%d\n",name,n,lo,hi,bad,changes} FNR==1{report();name=FILENAME;n=0;lo=1e300;hi=-1e300;bad=0;changes=0;lastmu=-1;prev=0} !/^#/ && NF==9 && $3>0 {n++;if($4<lo)lo=$4;if($4>hi)hi=$4;if($4<=0)bad++;if($2!=lastmu){prev=0;lastmu=$2}if(prev*$4<0)changes++;prev=$4} END{report()}' '/private/tmp/grass-fmode-branch3-1.e-8.dat' '/private/tmp/grass-fmode-branch3-0.01.dat' '/private/tmp/grass-fmode-branch3-0.10.dat' '/private/tmp/grass-fmode-branch3-0.20.dat' '/private/tmp/grass-fmode-branch3-0.34.dat' '/private/tmp/grass-fmode-settled-newt15.dat' '/private/tmp/grass-fmode-settled-mass.dat'
```

Key output:

```text
/private/tmp/grass-fmode-branch3-1.e-8.dat fluid=711 Umin=1.54679758e-05 Umax=78331.5659 nonpositive=0 radial_sign_changes=0
/private/tmp/grass-fmode-branch3-0.01.dat fluid=715 Umin=1.80444458e-08 Umax=82.9656337 nonpositive=0 radial_sign_changes=0
/private/tmp/grass-fmode-branch3-0.10.dat fluid=736 Umin=1.23125226e-08 Umax=38.4207748 nonpositive=0 radial_sign_changes=0
/private/tmp/grass-fmode-branch3-0.20.dat fluid=746 Umin=1.35139064e-08 Umax=36.6481545 nonpositive=0 radial_sign_changes=0
/private/tmp/grass-fmode-branch3-0.34.dat fluid=750 Umin=1.51853338e-08 Umax=38.1075675 nonpositive=0 radial_sign_changes=0
/private/tmp/grass-fmode-settled-newt15.dat fluid=2138 Umin=5.90953591e-07 Umax=84735.6227 nonpositive=0 radial_sign_changes=0
/private/tmp/grass-fmode-settled-mass.dat fluid=749 Umin=1.48870593e-08 Umax=37.7485903 nonpositive=0 radial_sign_changes=0
0.06 real 0.06 user 0.00 sys
time: sysctl kern.clockrate: Operation not permitted
```

The scan produced complete output; /usr/bin/time then returned exit 1 because
its kern.clockrate resource query was denied. Peak RSS unavailable; estimate
before dispatch <16 MiB. No solver/build/symbolic job was started.

First-fluid extraction and provenance commands:

```sh
awk 'FNR==1{done=0} !/^#/&&NF==9&&$3>0&&!done{print FILENAME,$1,$2,$4;done=1}' '/private/tmp/grass-fmode-branch3-1.e-8.dat' '/private/tmp/grass-fmode-branch3-0.01.dat' '/private/tmp/grass-fmode-branch3-0.10.dat' '/private/tmp/grass-fmode-branch3-0.20.dat' '/private/tmp/grass-fmode-branch3-0.34.dat' '/private/tmp/grass-fmode-settled-newt15.dat' '/private/tmp/grass-fmode-settled-mass.dat'
shasum -a 256 '/private/tmp/grass-fmode-branch3-1.e-8.dat' '/private/tmp/grass-fmode-branch3-0.01.dat' '/private/tmp/grass-fmode-branch3-0.10.dat' '/private/tmp/grass-fmode-branch3-0.20.dat' '/private/tmp/grass-fmode-branch3-0.34.dat' '/private/tmp/grass-fmode-settled-newt15.dat' '/private/tmp/grass-fmode-settled-mass.dat' '/private/tmp/grass-fmode-branch3-1.e-8.log' '/private/tmp/grass-fmode-branch3-0.01.log' '/private/tmp/grass-fmode-branch3-0.10.log' '/private/tmp/grass-fmode-branch3-0.20.log' '/private/tmp/grass-fmode-branch3-0.34.log' '/private/tmp/grass-fmode-settled-newt15.log' '/private/tmp/grass-fmode-settled-mass.log'
```

Rebuild from the compact fixture, or also verify/rescan raw files if retained:

```sh
node records/neutral/m3_branch_audit.mjs
node records/neutral/m3_branch_audit.mjs --raw
```

Node discovered at `/Users/horay/.nvm/versions/node/v22.22.2/bin/node`.
Estimated Node wrapper RSS <0.1 GiB. These reproduction commands were saved,
not executed in this lane. They write no files.

Subsequent parent validation: the exact `node ... --raw` command above was
executed under `/usr/bin/time -l`. All seven source hashes, nodal scans,
Bernstein certificates and reconstructions passed; maximum reconstruction
relative error3.2795988147427124e-13. Measured .14s wall, .04s user+.03s
system,62095360B RSS,zero swaps. Log:
`physical_fmode_evidence/checks/branch-reproduction.log`. Compressed raw modes
are now in `physical_fmode_evidence/modes/`; decompress to the original
`/private/tmp/grass-fmode-<name>.dat` names to rerun `--raw`. The default command
needs only the compact JSON fixture and remains independent of those paths.
