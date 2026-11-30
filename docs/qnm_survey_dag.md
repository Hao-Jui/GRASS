# Production QNM survey: quantity dependency graph

What the production mode analysis computes, from the equilibrium to the printed mode tables, as a graph of
quantities rather than routines. Route: `solution_properties` (`src/core/analysis_mod.f90`) → m = 0 displacement
survey (`survey_displacement_background`) and the m = ±2 potential (IL) surveys called from `print_converged_block`
(`src/core/miscellaneous_mod.f90`). Each row names the code that produces a quantity, the code that reads it, the
indices its value truly depends on, and how it depends on frequency. A quantity evaluated more often than its key
changes is repeated work; a quantity whose only reader is printed output is output work.

Line references are to dev `a7ee388` (after the directional TT readout, `7b5b9e3`). The graph was built by Astra on
the owner's 401 × 16-ray shoot at `850da43` and moved to `a7ee388` by the TT diff; measured counts and seconds for
every node are in `records/qnm/survey_scrutiny_astra.md` ("Dependency graph", "Measured wall"). Update a row when
its producer, consumer, key or frequency class changes.

## Notation

Paths below are relative to `src/`. D = `qnm/quasiradial/displacement_qnm_mod.f90`, I = `qnm/potential/potential_qnm_mod.f90`, T = `qnm/qnm_tensor_grid_mod.f90`, S = `qnm/qnm_mode_mod.f90`, G = `perturbation/perturbation_grid_mod.f90`, A = `core/analysis_mod.f90`, P = `core/miscellaneous_mod.f90`, E = `theory/rotation_solver_mod.f90`, H = `theory/spin_integration_mod.f90`, J = `core/shoot_solver_2d_mod.f90`. Other names are unique Fortran file stems. Here N is the number of radial shells, p the number of rays, b the interior block width, w its bulk radial reach, W the number of frequency windows and R the number of roots. The indices are e = solved field version, d = reported donor, m = native helicity sector (0 or +2), σ = reported sign, t = selected trial space, i = shell, j = ray, q/y = volume/cut point, z = **native complex** frequency, λ=iz, a = Re ω of a reported root, x = its certified vector, h = surrogate version (donor, sign, window/band, pass, support, multiplicity and full/remainder choice). Local field, row, column and derivative-order indices are implicit. A missing key denotes independence. For TT z=a. For the negative band z=−conjg(ω), I:571–572.

D denotes the m = 0 displacement sector and I (also IL) the m = ±2 potential sector. Rows for both signs of the potential survey use their common native operator. A dash in the λ column means independent of frequency.

**Output sinks.** O₀ = P:246–258 (selected trials, incomplete windows, F/H, node pair, frequency, signed Im and TT). O₂ = P:280–301 (signed band, trials, incomplete windows, degree, node pair, frequency, signed Im, df and dIm). Oₑ = the equilibrium/profile/constraint reports indicated below. These are terminal outputs for each donor. An O tag on a QNM quantity names its only downstream output on a shoot. Both tags indicate a shared numerical operation used in each sector. In a shoot, no starting-model O-tagged QNM quantity supplies a target-model quantity. Nodes that only populate unused public diagnostics have their own consumer annotation. P:263–266 is the alternate mode-row print for a sphere. Neither donor's mode report supplies another equilibrium, a survey of the other sector, or a later printed donor's modes. Refusal messages have their own leaves P:243–244,281–283.

## Graph

| Quantity | Producer | Consumers | True key | λ class |
|---|---|---|---|---|
| EOS tables, equilibrium mesh, angular weights and trigonometric tables | main:61–75, grid_mod:7–44,98–122 | starting_model_mod:38–69, E:82–116, G:509–560 | panel,EOS,grid | — |
| TOV profiles, surface mass/radius, cold seed fields and printed TOV k₂ Oₑ | sphere_mod:47–84,164–167,197–204,217–232<br>starting_model_mod:38–69 | next TOV step reads radius (sphere_mod:129–137), final seed→E:72–89<br>sphere_mod:49–51 prints k₂, P QNM branches never read it | EOS,hc,TOV pass,radial point | — |
| Iterate radius, Ω, EOS and velocity<br>Green source harmonics, prefix/suffix integrals, field targets and relaxed 2D metric | E:82–120<br>spin_updates_mod:24–420<br>H:375–393,499–594<br>spin_relaxation_mod:14–403 | E:126–138,183–204 checks/normalises fields<br>spin_updates_mod:63 uses next Green state<br>G:552–560,584–589 samples the final saved representation | e,iteration,equilibrium grid,harmonic | — |
| Fractional changes determining convergence<br>contraction ratios Oₑ | E:123–158,208–211 | E:82,134–138 for convergence<br>E:146–152 alone reads ratios on print cadence | e,iteration,field | — |
| EOS rest density and equatorial/polar slices<br>M,Mb,J,χ and radii | A:456–483,41–143,172<br>E:200 | J:205–224 uses Mb,χ for the next guess<br>D:245,I:692<br>A:359–366<br>Oₑ P:188–239 | e, grid → integrated scalars | — |
| Two shoot residuals F=(Mb/(M☉Mb_goal)−1,χ/χ_goal−1)<br>current and previous solver coordinates/history | J:49–68,128–135,197–236<br>shoot_mod:365–379 | J:110–125,262–269<br>shoot_mod:107–112,134,299–319<br>printed error Oₑ | e,shoot targets,current/previous x | — |
| Finite-difference Jacobian, Broyden updates, clamped Newton step and final field version | J:110–125,250–278<br>shoot_mod:299–319,365–379 | next residual shoot_mod:107 then final equilibrium/analysis :179–189 | ordered residual/coordinate history | — |
| Asymptotic moment fit, status/spreads and saved tail Oₑ | H:660–677,690 (from harmonic fields) | H:667,676 replaces moment_tail.dat for every state<br>P:215–238,313–315 prints GH for two donors | e,harmonic → moments/d | — |
| Restarts, Kepler velocity and equilibrium profiles Oₑ | H:714–739, A:174–200,356,392–404 | Res/res.rst, Cont/velocity.dat, Res/1dprofile.dat<br>cold starting_model_mod:38 skips restart | d,profile grid | — |
| Inertia and surface tidal y<br>Hamiltonian L₂ and GRV2 Oₑ | A:360–366,519–521,553<br>constraint_mod:17–102, H:598–615 | P:210 prints inertia<br>starting_model_mod:77–80 and main:98–100 print constraints<br>derived Love2 has no owner-shoot reader | d,diagnostic mesh → scalars | — |
| Unconsumed susceptibility/sound slopes, scalar mass component and GR donut diagnostic | A:129,135,334–354<br>H:711 | slopes have no reader, mass_s only feeds MRcurve, donut print gated by scalar at P:203–208 (MRcurve is another caller) | d,i<br>e | — |
| Compact s, μ, weights, Dμ<br>dimensional r, Dr,Drr and interpolated potentials O₀,O₂ | T:36–49 → G:509–560, from D:245,I:693 | D:254–259,272,334<br>I:703,724,1358 | mesh,p for dimensionless grid<br>d,i for radii<br>d,i,j for fields | — |
| Surface radius by ray, volume points x, EOS and volume weights O₀,O₂ | G:75–155 via D:272,I:724 | D:277–299,835<br>I:725–763 | d,q,j | — |
| Helicity powers, derivative matrices Dθ,Dθθ and radial block offsets O₀,O₂ | T:52–62,265–283,438–452,797<br>G:638–675 | T:511–517,557–580,801–810<br>G:812–825 | powers(m)<br>angular matrices(μ,power,parity)<br>offsets(N,p,powers) | — |
| Static zero-phase metric geometry, unit helicity tensors/gradients<br>sector coefficient tables V₀,V₁,V₂ O₀,O₂ | T:699–714 then :716–746<br>D:334,I:1358 | T:542–547 builds A<br>T:838–892 builds derivative actions directly from V and closure, called at D:1215 and I:1928 | common d,i,j<br>V adds m | —<br>V(λ)=V₀+λV₁+λ²V₂ |
| Outgoing phase φ=rₑs/(1−s)−2M log(1−s)<br>χ=(1−s)exp(−λφ), χ′,χ″ O₀,O₂ | T:139–174<br>D:896–908<br>I:1880–1889 | D:604–631,940–971<br>I:2040–2048,2174–2187<br>T:508 | d,s for φ<br>d,s,z for χ, independent of ray at fixed s | exp×affine factors |
| Wet mask, EOS/maps and metric response K to unit h<br>NUMBER cut moments O₀ | D:255–265,277–301,369–419,440–501 | D:625–631,656,835–869,1158–1187<br>cut-moment derivatives → D:1391–1396 → T:838–892 | d,i/q/y,j<br>numerical K trial-free | — |
| Displacement trials ξ (grid, cut, volume)<br>kinetic G, normalising transform, two radial label bases O₀ | D:266–319,1818–1824 | D:662,753,855,1261,1913<br>S:812 | t,coordinates for raw jets<br>d,t for G/transform and transformed trials | — |
| Charge tests b=−Lₙξ/n, δj=−Lⱼξ, c=−fluid(3,1)/h, zⱼ=δj−jc b<br>pressure and rotation responses O₀ | D:742–778 | D:785–798,845,868 | d,q,j for c and κ̃<br>d,t,q,j for b,δj,zⱼ | — at preparation |
| Stiffness D₀=Σw[Ec bbᵀ+zⱼzⱼᵀ/κ̃], E=maps%energy, jc=maps%j×c<br>unit-field C₀,C₁<br>lapse tests, values/slopes and stencil weights O₀ | D:785–798,831–874 (free rotation) | D:940–971,991–1013,1261–1290 | d,t (D₀ sums all q,j)<br>d,t,q,j for C/tests<br>weights d,q,j | — |
| Unphased sources B₀,B₁<br>phased B=(B₀+λB₁)/χ and differentiated sources<br>cut correction O₀ | D:640–675,826–830,896–908,590–638 | D:1163–1187,1208–1235<br>T:546 | d,t,i,j for B coefficients<br>d,t,i,j,z for actions<br>metric cut terms omit t | affine/χ, cut ratios |
| Weak matrices C,C′,C″ with interpolated radial-lapse term O₀ | D:915–971,979–1013 | D:1267–1290 | d,t,z (sum over q,j → metric columns) | χ times affine weak coeffs and derivatives |
| Potential wet mask, density response (e+p)/cₛ²<br>RESPONSE cut weights, support and trial jets O₂ | I:699–745,793–841<br>G:253–336 | I:1374–1393,1853–1882,2175 | d,i/q/y,j<br>density source columns add t,m | — |
| Potential trials V,Vᵣ,Vθ<br>nested-first volume Gram, transform and transformed density sources O₂ | I:716–723,749–782,807–841 | I:485–489,1399,1470,1473,1679,1855,1882,2022–2024,2064,324 | coords,m,t<br>d,m,t after volume weighting | — |
| Fluid velocity-response projectors, Coriolis poles, uᵗ,κ²<br>pole hull and branch clearance edge O₂ | potential_closure_mod:35–142<br>I:1406–1424,1451–1463,1542–1548,334–369 | I:928–953,1860,1996,2133<br>S: windows via I:238–241 | d,i/q/y,j for physical projectors<br>extrema over grid/volume sites add mΩ<br>lower edge adds σ, independent of t | — |
| Nodal and cut material residues Mₖ, source residues Bₖ, pointwise 3×33 weak maps and volume stencil O₂ | I:1392,1464–1507,1548–1589 | I:1860–1888,1996–2024,2085–2099,2135–2155 | d,m,i/q/y,j<br>B includes t, unit maps omit t | stored coeffs —<br>material and B rational<br>weak map affine+rational |
| Projected Cowling coefficient matrices (affine, corotation, inertial terms)<br>D(λ),D′,D″ O₂ | I:1637–1719,1725–1781,1962–2025 | I:2041–2064<br>S:792,1122,1535–1537 | coefficients d,m,t<br>evaluations add z | affine+pole physical sum<br>off-hull native finite paired-disk expansion contains square roots I:1745–1767, near-hull nodal sum |
| Local Doppler s=uᵗ(z+mΩ), sλ=−iuᵗ, margin, fₖ=1/(s−sₖ), f′,f″ O₂ | I:923–953,1860–1877,1996–2015,2133–2139 | I:962,1864,2085–2099,2164–2178 | d,m,i/q/y,j,z<br>sλ omits z | affine, modulus/admission, rational |
| Potential B,B′,B″ including density and finite surface moments O₂ | I:1841–1895,2174–2186 | I:1897–1900,1927–1931,1944–1952 | d,m,t,z,i,j | rational/χ with cut ratios |
| Unscaled centre A₁₁ and A₁ℓ O₀,O₂ | T:148–156,508–519 | G:815–824,942–973 | d,m,z for retained centre diagonal<br>d,grid,powers for off-centre mean derivative | A₁₁ scalar×I, affine through −λ(1+2M/rₑ)<br>A₁ℓ constant for ℓ>1 |
| Interior diagonal Aᵢᵢ, ray j←j (dry, wet, cut) O₀,O₂ | T:542–547,570–580<br>D:625–631,1391–1396<br>I:2085–2099,2175–2187 | G:815–824,942–973 | d,m,z,i,j<br>neither trial nor root ID | dry ≤quadratic. D wet adds static K<br>I wet adds pole residues. Cut adds χ(y)/χ(i) times static D or rational I moments |
| Same-shell off-ray Aᵢᵢ(j←k), j≠k O₀,O₂ | T:563–580,737–743<br>D:625–631<br>I:2085–2099,2175–2186 | G:815–824,942–973 | d,m,i,j,k<br>I wet/cut can add z | D constant, including cut<br>I dry constant, wet angular gradient rational, cut also carrier ratios |
| Interior off-shell Aᵢℓ on the same ray, ℓ≠i O₀,O₂ | T:468–483,570–580,739–743<br>D:625–631<br>I:2085–2099 | G:815–824,942–973 | d,m,i,ℓ,j<br>z where dynamic | dry radial ∂r principal transport ≤affine for same field, off-field constant<br>D bulk unchanged, D cut dynamic radial slot<br>I wet rational gradients, cut carrier moments |
| Interior off-shell opposite-ray Aᵢℓ(j←k) O₀,O₂ | T:540–541,563,570–580<br>D:1149<br>I:1892–1898,2119–2186 | G:815–824,942–973 | structural zero except mixed IL support d,m,z,i,ℓ,j,k | zero for D/nonmixed I<br>I mixed cut χ-ratios times rational response |
| Outer Aᴺ,ᴺ⁻ᵏ=cₖI, k=0…6<br>all other out-of-envelope Aᵢℓ O₀,O₂ | T:23,468–483,521–532 | G:909–925,942–973<br>TT reconstructed outer value D:1748 | (b,k) only for outer row<br>structural zeros by grid indices | constant, c=(1,−6,15,−20,15,−6,1), row scale 20 |
| Row maxima, scaled real/imaginary planes, checked original column sums O₀,O₂ | G:813–824,895–927 | G:942–973,833–850 | d,m,z,i and row<br>norm only for checked | generally nonholomorphic via abs/max |
| Pivot Pₖ=A⁽ᵏ⁾ₖₖ<br>normalised upper Uₖℓ=Pₖ⁻¹A⁽ᵏ⁾ₖℓ<br>trailing A⁽ᵏ⁺¹⁾ᵢℓ=A⁽ᵏ⁾ᵢℓ−A⁽ᵏ⁾ᵢₖUₖℓ → radial factor O₀,O₂ | G:942–976 | G:1014–1067<br>D:1217,1235 or I:1930,1950 | d,m,z,k,i,ℓ<br>independent of t and root<br>TT at a | inverse/Schur, varying pivots |
| Original row-scaled real-embedding inverse-norm estimate, rcond and refusal O₀,O₂ | G:819,839–853 | G:859 (solve gated by the refusal)<br>I:593–605<br>S:793–805,846–847,1206–1212 | d,m,z,checked<br>probe index and direction from DLACN2 | abs, norm, iterative inverse |
| Displacement U=A⁻¹B, U′=A⁻¹(B′−A′U), U″=A⁻¹(B″−2A′U′−A″U)<br>radial/field jets O₀ | D:1182–1236<br>T:776–811,838–892 | D:1267–1290,1324,1744–1748 | d,m=0,t,z,col,i,j<br>all rays coupled in A | inverse action |
| Potential U,U′,U″, surface/higher and interpolated 30-component jets O₂ | I:1897–1900,1918–1959,2026–2039 | I:1927–1931,1945–1951,2041–2049 | d,m=+2,t,z,col,i/j/q, all rays<br>σ absorbed in z | inverse action, three differentiated RHS as above |
| Displacement S=D₀+λ²G+CU, S′=2λG+C′U+CU′, S″=2G+C″U+2C′U′+CU″<br>exact Cowling part O₀ | D:1261–1290,1304–1305,1893 | S:792–826,1530–1542<br>D:1737–1742 | d,t,z<br>2G needs only d,t | polynomial + metric inverse |
| Potential S=D+ΣwχCU and first/second product-rule jets, reflected Sσ and Dσ O₂ | I:1962–2073,572,606–619 | S:792–826,843–860,1513–1537,2136–2150 | d,m,t,z<br>reflected view adds σ | material response + metric inverse<br>−conjg maps matrices and λ jets |
| Admitted trial index, retained Gram condition, active band and window boundaries O₀,O₂ | S:1864–1885,1957–1995,694–702,2027–2034<br>D:1772–1802, I:216–241,437–489 | S:1363–1368,1398–1415,1999,2034<br>D:181–182, I:287–290 | d,m for admitted t and condition<br>requested endpoints, hull and σ for band<br>band,W,k for window | — |
| Unit Lobatto nodes and physical knots<br>true sample, mandatory order, condition metadata O₀,O₂ | S:1363–1368,774–805,838–860 | S:1206–1212,1518–1542,2136–2145 | node count<br>band for physical coordinates<br>d,m,t,z for true sample<br>checked/order metadata | — for unit nodes<br>truth at complex z |
| True μ, normalised right x, isolation<br>checked slope i yᴴS′x/(yᴴGx) and exact correction where requested O₀,O₂ | S:297–325,812,826–828 | S:781,1206–1263,1324–1327,2126<br>x→ D:196,I:298 | d,m,t,z,job (R or L+R), independent of root ID | generalised eigenquantity |
| Normalised full/remainder samples and λ→band-coordinate derivatives<br>quadratic Cowling where exact O₀,O₂ | S:1513–1542 | S:1554,1568–1575 | d,m,t,band,z (and jet order), independent of fit pass | coefficients<br>D Cowling quadratic, I nonpolynomial |
| Supports, confluent Hermite–Loewner weights, full/remainder models, primary/guard gaps O₀,O₂ | S:1548–1599,2469–2699 | S:1561–1575,1610,1117–1127,1393 | h, no query or physical root ID | rational model plus Cowling/exact summand |
| Shifted confluent model factor, full spectrum, admissible candidates in ellipse O₀,O₂ | S:2348–2456,1033–1056 | S:1615–1624,1133,1393–1415 | h,regular model shift<br>independent of physical z | finite model pencil, eigenvalues |
| Active material pole distance and candidate diagnostic count (I) | I:575–588<br>S:1617–1619 | S:2009 public report<br>O₂ for distance queried by Taylor guard S:1288–1290 | d,m,z, active unit weak-residue mask I:582<br>no t,h | geometric min |
| Model matrix, scalar μ near a candidate and polished pole<br>primary/guard matches O₀,O₂ | S:1094–1127,1133–1168,1385–1448 | S:1225–1235,1393–1415,1425–1459,1184 | h,query ω for matrix/μ, initial seed for polish<br>Cowling component omits h | model rational + exact part<br>minimum-modulus eigenbranch |
| Held-out relative discrepancy | S:862–870 via :1117–1127 | S:2005 public report, no owner-shoot reader | h,z,truth S<br>exact summand omits h | norm |
| Certified root, vector, evaluated-frequency certificate, accepted correction and window status O₀,O₂ | S:1184–1311,1425–1459,725–727 | S:2033–2047,2124–2154<br>D:188–196<br>I:287–299 | d,σ,t,h,seed/ω<br>checked sample reusable, model slope/refusal history may change | checked μ plus slope from two model neighbours<br>optional Taylor |
| Measured local floor, retry and optional imaginary-axis search O₀,O₂ | S:1273–1311,2045–2056,2160–2196 | S:1202–1207,1241,2062–2069 | d,σ,t,attempt,complex stencil,ray direction | local scatter |
| Displacement radial anchor and two node counts<br>sorted in-band ω/node row O₀ | D:1818–1824,1900–1929<br>S:2124–2132,1837–1862<br>D:184–196 | S:2047 decides optional rays<br>D:196 → TT<br>P:151–177,246–258 | d,t,x, two designated rays<br>frequency only for band/order | — after x,ω |
| Secondary TT power at infinity, slope Re(xᴴ iS′x), width O₀ (since 7b5b9e3: one forward column A u = B x and one derivative-action column on the fresh LU at Re ω) | D:1737–1751<br>T:776–814,994–1023 | P:160–164,255–258<br>no certificate or target consumer | d,m=0,a for LU<br>d,t,a,x for action/slope<br>p angular amplitudes summed | inverse at Re ω only, squared norm |
| Potential node pair and dominant ℓ, sorted signed ω O₂ | I:639–663,314–331<br>S:2124–2132,1837–1862<br>I:287–299 | P:297–301 (trials/status P:280–286)<br>no later target quantity | d,m,t,x for degree, two-ray counts<br>σ and ω enter band/order<br>two extremal rays for counts, transform/inverse and Gram group norms for ℓ | — after x,ω |
| Restricted nested subpencil at evaluated z, Taylor shift to corrected ω, df,dIm O₂ | S:2136–2154<br>I:292–299 | P:290–301, no later target quantity | d,σ,t,z,corrected ω, nested columns | local Taylor with S′,S″<br>restricted eigenvalue slope |
| Published mode rows/headers O₀,O₂<br>stdout and replaced properties file | P:130–136,151–187,242–301 | final sinks. No output→shoot edge at J:205–224 | d,ordered root,σ for I | — |

## Structural readings

- **Output-only chains.** In a shoot, the starting model's complete O₀ and O₂ chains have no reader in the target
  model; they feed only the starting model's printed report. The target reads the starting equilibrium, not its modes.
- **Factor floor of the present formulation.** One native factor per distinct (donor, native m, z), shared by trial
  columns, derivative right-hand sides and condition probes. Training, certification and TT shifts were all distinct
  on the measured shoot (271 factors, 271 keys). Whole-factor reuse across z is excluded: the centre row A₁₁ is affine
  in λ against a λ-free centre-derivative entry (T:148–156,508–518), so a nearby factor is a different matrix.
- **Frequency classes.** m = 0 nodal material is λ-free; vacuum interior coefficients are quadratic in λ before row
  scaling; cut moments carry exponential-carrier ratios (not rational in λ); IL adds material-pole rational terms; the
  outer boundary row is constant. Same-shell off-ray m = 0 entries are constant, including on the cut: the basis of
  the untested static-minor elimination candidate (record §2).
- **Repeated values** (record §1): angular maps and shell partitions per window and column, donor grid and volume
  EOS draws built separately for m = 0 and m = ±2, static m = 0 couplings rebuilt per shift, the checked right
  eigenvector recomputed at direct acceptance. None changes the factor count.
- **Dependency span.** With every independent knot, root and TT readout as its own node, the longest chain runs
  through the target m = +2 survey (setup → slowest knot → primary/guard spectra and polish → checks → refit →
  last check → output). The code runs on one thread, so reordering alone saves nothing.
