# Independent opinion: spurious $\operatorname{Im}\omega$ on an exact background and a consistent discretisation

_Labels: `[D]` derived, `[M]` measured, `[C]` conjecture. `D`=`src/qnm/quasiradial/displacement_qnm_mod.f90`, `P`=`src/perturbation/perturbation_grid_mod.f90`, `S`=`src/perturbation/stationary_metric_mod.f90`, `M`=`src/qnm/qnm_metric_rows_mod.f90`, `T`=`src/qnm/qnm_tensor_grid_mod.f90`, `F`=`src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90`, `O`=`src/core/ope_eq_mod.f90`. All $\operatorname{Im}\omega$ in $10^{-9}$ code units._

## A. Verdict on the dispatcher's reading and violated discrete identities

1. **Right narrowly:** `[D]+[M]` Switching point supply `N` ($+43.36$) $\to$ `G`/`gb4` ($-77.37$, `S4` $-77.05$) breaks no local
   identity `N` satisfied: `G` improves every local check (`areal_lapse` $+16.58\to -0.26$, $\Lambda_R$ gap $-9.13\to 1.4\times 10^{-9}$,
   TOV connection–matter gap $6.7\times 10^{-3}\to 7.1\times 10^{-7}$; `tr_term_attribution.md:69-70`), sharing one scalar gradient
   across $B,C/D_0$ fails (`-18.1/-54.5/-41.7`; `metric_fluid_pairing.md:58-60`), and reflecting `B_grad` is linear (`:67`). The
   `+43 -> +1958` jump **did** break one identity—the 5-hat Peano identity $D_{7ss}[\phi]_i=\sum_{d=-2}^2 m_2(d)\langle\phi_{ss}\rangle_{i+d}$
   (`P:35-36,539-544`, `O:275-276`) pairing `point%ddg` (`S:521-524`) with matter (`P:397-466`)—restored by P2 (`surface_metric_rows.md:119`).
2. **Wrong baseline:** `[M]+[D]` Neither `G`/`gb4` ($-77.37$) nor `S4` ($-77.05$) used exact $H$ in `surface_product_quadrature`
   (`P:295-323`); all kept PCHIP nodal $H$ for $w_1\sim nh/c_s^2$. Exact $H$ shifted $\operatorname{Im}\omega$ by $+60.52$ in **both**
   `P2a -> P2b` ($+1958.49\to +2019.01$) and `L6 -> L8` ($+11.37\to +71.89$; `../core/green_jets.md:155-162`), yet was never tested on
   `S4`. Thus `S4` is a hybrid; true exact-data 801 $\operatorname{Im}\omega$ is predicted $\approx -77.05+60.52=-16.5$ `[C]`, not $-77$.
3. **Structurally incomplete:** `[D]` Shifts of $-120.7$ from $\Delta\ell_r\sim 5\times 10^{-6}$ in 8 cells (`metric_fluid_pairing.md:18,30`)
   and $+47.5$ at 802 from $\Delta s_*=2.4\times 10^{-9}$ (`tr_term_attribution.md:23,29`) stem from **four violated discrete identities** in both `N` and `G`:
   - **I1. Linearised Bianchi / constraint propagation** (`M:55-72`, `T:500-527`): `[D]` unconstrained 10-field Lorenz rows
     $\delta R_{ab}-\nabla_{(a}C_{b)}-8\pi\delta\bar{T}^{\text{metric}}_{ab}=8\pi\delta\bar{T}^{\text{disp}}_{ab}$ with outgoing
     $\chi=(1-s)e^{-i\omega\phi}$ (`T:139-174`) and 6th-difference outer row (`T:500-510`) never enforce $C_b=0$ or $(c,b_*)=0$.
     **Supported by #2, #5, #7** `[M]`: surface $\Delta B$ drives global interior `tr` work ($-86.9$ interior vs $-2.0$ in $8h$; `tr_term_attribution.md:37`, `metric_fluid_pairing.md:32`).
   - **I2. Broken reciprocity $C(\omega)\neq -B(\bar\omega)^\dagger L$ & one-sided $d^{q-1}$ density** (`D:458-461,505,679-680,722-748,840-848`,
     `P:397-466`, `F:87-88,180`): `[D]` strong-lapse IBP ($b_r Ef\to E\psi^r\partial_r f$) removes $nh/c_s^2\sim d^{q-1}$ from $C$, while
     $B$ still deposits Eulerian $\delta e_{\text{dens}}=-\frac{nh}{c_s^2}\ell_r\xi^r\sim d^{q-1}$ via 5-hat PCHIP moments and $D_0$ keeps
     $\frac{nh}{c_s^2}\ell_r^2(\xi^r)^2$ (cancelling $2(e+p)\ell_r\xi^r\nabla_\perp\cdot\xi$ only in continuum). **Supported by #1** (`+101->+30`),
     **#5 & #7** (`B_grad` frozen mixed work $+44.4$, `C_grad` $+0.009$, via Hermitian $\Delta D_0$; `metric_fluid_pairing.md:38,41,50`),
     **#6** (transport ansatz failed; `surface_pairing_design.md:247`), **#7 M3** (shared gradient spans $36.4$, jumps to $+151/+184/+168$ at 802; `:235-240`) `[M]`.
   - **I3. Non-self-adjoint collocated metric & missing SBP / product rule** (`O:240-277`, `T:139-160,542-554`): `[D]` 7-point
     `Dr,Drr` with factored $\chi$ breaks $[D_r,\chi]_{ij}\neq\chi'\delta_{ij}$ (`im_mechanism.md:30`), lacks SBP, and leaves $O(h^{q+2})$
     defects $A_i D_{7ss}[u]_i-D_i[Au_{ss}]$ (`surface_rows_design.md:69-71`). **Supported by #3, #4** (Peano), **#8** ($-77\to -3.1$ at
     $801\to 1601$, $\sim h^{4.6}$ not $h^6$; `im_trials_discriminator.md:10`), and 802's $+47.5$ jump `[M]`.
   - **I4. Indefinite outgoing Green form on $(v,w)$** (`qnm_lorenz_repair_design.md:35`): `[D]` at $\mathcal{I}^+$,
     $\mathcal{D}(u,u)=|u^{\text{TT}}|^2-2\operatorname{Re}(v^{*b}w_b)+w^*D_{ww}w$ pairs gauge $v_b$ **linearly** with subsidiary $w_b=-k^a\bar{u}_{ab}$.
     **Supported by #5, #7** (`B_grad` linearity) and **#8** (`(5,3)->(8,3)->(10,3)` gives `-71.0->-3.12->-3.05`; Euler residual drives $w_b$) `[M]`.

## B. Why $\operatorname{Im}\omega$ is hypersensitive while $\operatorname{Re}\omega$ is not, and what must hold EXACTLY

1. **The $\pm 0.1666677$ gauge cancellation:** `[D]` Outgoing $\chi=(1-s)e^{-i\omega\phi}$ ($\phi(0.5)=r_e+2M\ln 2\approx 0.351$,
   $\omega_0\phi(0.5)\approx 0.856\text{ rad}$) excites an $O(1)$ complex **residual Lorenz gauge wave** $(z^t,z^r)$ of zero radiation.
   In `F:80-91`, `D:679-680`, $h_{tt}=2\lambda g_{tt}z^t, h_{rt}=g_{tt}\partial_r z^t$ give momentum work $\lambda hu^th_{rt}=-\lambda E\partial_r z^t$
   (`-0.166667689`) cancelling lapse energy gradient $\partial_r(-\frac{1}{2}E(u^t)^2h_{tt})=+\lambda E\partial_r z^t$ (`+0.166667789`;
   `im_mechanism.md:87`, `metric_fluid_pairing.md:75`) across 7 digits `[M]`; $a=R_rz^r$ causes parallel 6–7 digit cancellation in polar-areal
   $tr$ (`tr_term_attribution.tsv:736-741`) `[D]+[M]`. Since $\operatorname{Re}\omega\approx 2.44$ rests on $O(1)$ fluid stiffness ($x^\dagger S'x\sim O(1)$),
   $O(10^{-7})$ shifts $\operatorname{Re}\omega$ by $1.5\times 10^{-7}$ relative (`metric_fluid_pairing.md:11-12`), invisible to $\operatorname{Re}$,
   while true $\operatorname{Im}\omega=0$ makes it a $100\%$ error `[D]`.
2. **Two amplification levers turning $\Delta\ell_r\sim 5\times 10^{-6}$ in 8 cells into $-120.7\times 10^{-9}$:**
   - **Leg 1 (`B_grad`, $-84.32$, measured $\Delta\operatorname{Im}/\Delta\operatorname{Re}=-1.099$; `metric_fluid_pairing.tsv:282-283`):** `[D]`
     Changing $\ell_r$ in $B$ (`D:505`) perturbs surface mass-shell load $\int_{8h}\frac{nh}{c_s^2}\Delta\ell_r\xi^r dV\sim 10^{-7}$ without
     matching $\delta u_r$, giving $\nabla_a\Delta(\delta T^a{}_t)=-i\omega\Delta(\delta e)\neq 0$. This drives the outgoing monopole subsidiary
     wave $(\Box\delta_t{}^a+R_t{}^a)C_a=-16\pi i\omega\Delta(\delta e)$, whose retarded Green's function $G_{\text{out}}(r,R_*)\propto\frac{\sin(\omega r)}{\omega r}\frac{e^{-i\omega r_*(R_*)}}{R_*}$
     carries the shell error smoothly across the interior (matching `tr_term_attribution.md:39-61`) with phase rotation
     $\operatorname{Im}G_{\text{out}}/\operatorname{Re}G_{\text{out}}\approx -\tan(\omega_0\phi(0.5))=-\tan(0.856)=-1.15$, reproducing measured $-1.099$ `[M]`.
   - **Leg 2 (`C_grad`, $-39.44$, measured $\Delta\operatorname{Im}/\Delta\operatorname{Re}=-0.12105$; `metric_fluid_pairing.tsv:291-296`):** `[D]`
     $\Delta D_0$ is real Hermitian (frozen Rayleigh shift $+0.009$; `metric_fluid_pairing.md:50`). For non-Hermitian $S(\omega_0)=H+iA$
     ($H=H^\dagger,A=\operatorname{Im}_H S=A^\dagger$), null vectors split as $x=x_0-iv, y=x_0+iv$ with $v=H_\perp^{-1}P_\perp(A+\gamma H')x_0$,
     so ANY Hermitian $\Delta D_0$ shifts $\operatorname{Im}\omega$ by
     $$\Delta(\operatorname{Im}\omega)_{\Delta D_0}=\frac{2\operatorname{Re}(v^\dagger\Delta D_0 x_0)}{x_0^\dagger H'x_0}-\Delta(\operatorname{Re}\omega)\frac{x_0^\dagger A'x_0-2\operatorname{Re}(v^\dagger H'x_0)}{x_0^\dagger H'x_0}.$$
     Surface $d^{q-1}$ weighting projects $\Delta D_0 x_0$ onto high-$j$ trials where native off-diagonal $A$ is huge
     ($\operatorname{Im}(Sx)_j/\operatorname{Re}(Sx)_j\approx +0.071$, $j=6..8$; `im_attribution_cell.tsv:112-116`), yielding universal
     $\Delta\operatorname{Im}/\Delta\operatorname{Re}\approx -0.121$ for all real symmetric $\Delta D_0$ (`C_grad` $-0.12105$, `C_eos_resp` $-0.12079$; `metric_fluid_pairing.tsv:291-340`) `[M]`.
3. **What must hold EXACTLY (to $10^{-15}$, not merely high order):** `[D]` **(E1) Exact interior Hermiticity at real $\omega$:**
   $\operatorname{Im}_H K_{\text{int}}=0$, $C(\omega)=B(\bar\omega)^\dagger$, $D_0=D_0^\dagger$, $G=G^\dagger$, forcing
   $\operatorname{Im}_H S=U^\dagger\operatorname{Im}_H\mathcal{B}_{\text{out}}U$ algebraically, cancelling $\pm 0.1667$ and Peano defects,
   and killing Leg 2 ($v=0$ when boundary work vanishes). **(E2) Exact outer-boundary flux law:** $\operatorname{Im}_H(-\mathcal{B}_{\text{out}})(u,u)=+\frac{\omega r_e^2}{32\pi}\int_{S^2}|u^{\text{TT}}|^2 d\Omega$
   on $w_b=-k^a\bar{u}_{ab}=0$, with $w_b$ suppressed by conserved matter + consistent FE Bianchi propagation.

## C. Structurally right discretisation at fixed grid

1. **Single discrete functional (de Donder EH + Lagrangian barotropic fluid):** `[D]` Derive ALL blocks ($A,B,C,D_0,G$) from ONE
   bilinear form—the second variation $\mathcal{Q}_{\text{GF}}=\mathcal{Q}_{\text{vol}}+\delta^2 I_{\text{mat}}+\mathcal{B}_{\mathcal{I}^+}$
   of $I_{\text{EH}}+I_{\text{mat}}-\frac{1}{32\pi}\int\sqrt{-g}\,C_b C^b$:
   - **Holomorphic phase-factored ansatz:** `[D]` Set $h_{ab}=\chi(s;+\omega)\sum_{I,k}u_{I,k}N_I(s,\mu)F^{(k)}_{ab}$, test
     $\tilde{h}_{ab}=\chi(s;-\omega)\sum_{I,k}\tilde{u}_{I,k}N_I(s,\mu)F^{(k)}_{ab}$ with $\chi(s;\omega)=(1-s)e^{-i\omega\phi(s)}$
     (`T:163-174`) and frame $F^{(k)}_{ab}$ (`T:67-115`). At real $\omega$, $\chi(s;-\omega)=\overline{\chi(s;+\omega)}$; at complex
     $\omega$ ($\operatorname{Im}\omega>0$), $e^{+i\omega\phi}e^{-i\omega\phi}\equiv 1$ cancels identically in $\mathcal{Q}_{\text{vol}}$.
   - **Metric interior $\mathcal{Q}_{\text{vol}}$ (replaces `T:512-572`):** `[D]` By the exact identity (on $G_{ab}=8\pi T_{ab}$,
     background $R_{ab}$–$T_{ab}$ terms cancel identically and $g^{ab}(R_{(a}{}^ch_{b)c}-R_{acbd}h^{cd})\equiv 0$)
     $$\mathcal{Q}_{\text{vol}}(\tilde{u},u)=-\frac{1}{32\pi}\int_\Omega\sqrt{-g}\Big[\mathcal{D}(\nabla_c\tilde{h},\nabla^c h)+2\tilde{h}^{ab*}R_{ac}h_b{}^c-2\tilde{h}^{ab*}R_{acbd}h^{cd}\Big]d^3x,$$
     $\mathcal{D}(v,w)=v_{ab}^*w^{ab}-\frac{1}{2}(g^{ab}v_{ab}^*)(g^{cd}w_{cd})$. Since $e^{\pm i\omega\phi}$ cancels, $\mathcal{Q}_{\text{vol}}=K_0+\omega K_1+\omega^2 K_2$
     with $K_0,K_1,K_2$ **Hermitian even off-shell**. As $\epsilon=1-s\to 0$, $\sqrt{-g}\,dr\,|\chi|^2\sim r_e^3\epsilon^{-2}ds$ while
     $g^{tt}+g^{rr}(\phi')^2=-7M^2/(2r^2)+O(r^{-3})=O(\epsilon^2)$, $\partial_r u=(\epsilon^2/r_e)\partial_s u$, $g^{\theta\theta}\sim\epsilon^2$: every integrand is $O(1)\,ds$, finite to $s=1$.
   - **Lagrangian matter $\delta^2 I_{\text{mat}}$ on fixed star $\Omega_0$ (Friedman–Schutz / Brown):** `[D]` Pull back $g+\epsilon h$
     along $\xi^a$ onto fixed worldlines ($\Delta J^a\equiv 0$, $\Delta_1 g_{ab}=h_{ab}+2\nabla_{(a}\xi_{b)}$):
     $$\delta^2 I_{\text{mat}}=\frac{1}{2}\int_{\Omega_0}\Big[\mathcal{E}^{abcd}\Delta_1\tilde{g}_{ab}^*\,\Delta_1 g_{cd}+2\sqrt{-g}\,T^{ab}\Big(\tfrac{1}{2}(\mathcal{L}_{\tilde{\xi}^*}h_{ab}+\mathcal{L}_\xi\tilde{h}_{ab}^*)+(\nabla_a\tilde{\xi}^*_c)(\nabla_b\xi^c)-R_{dbca}\tilde{\xi}^{*c}\xi^d\Big)\Big]d^3x,$$
     $$\mathcal{E}^{abcd}=\frac{\sqrt{-g}}{2}\Big[(e+p)u^a u^b u^c u^d-c_s^2(e+p)\gamma^{ab}\gamma^{cd}+p\big(g^{ab}g^{cd}-2g^{a(c}g^{d)b}\big)\Big],\quad \gamma^{ab}=g^{ab}+u^a u^b$$
     (dropping $O(\nabla_a T^{ab})$; still strictly Hermitian off-shell). For $m=0$, $\Delta\Omega=\lambda\xi^\phi$ is algebraic and
     eliminated locally per quadrature point ($\Delta j=0$). **All weights scale as $e+p\sim d^q$ or $p,c_s^2(e+p)\sim d^{q+1}$**: ZERO
     $1/c_s^2$, ZERO $d^{q-1}$ singularity, ZERO PCHIP fit, ZERO `surface_moment_rows`, ZERO lapse patch. One quadrature loop enforces
     $C(\omega)=B(\bar\omega)^\dagger$ and $D_0=D_0^\dagger, G=G^\dagger$ to $10^{-15}$.
2. **General $d^q$ surface, centre, and rotating rays (no special cases, no surface-fitted grid):** `[D]`
   - **Spaces:** Replace 7-point collocation by $C^0$ Lagrange FEs of fixed degree $p=2$ or $3$ on existing nodes $s_1\dots s_{n_s}$
     ($p$ panels/element: reach $p\le 3$, matching `solve_block_system`), tensored with existing $n_\mu=8$ basis `helicity_powers(m_mode,sector)`
     (`T:54-63`), integrated on $n_\mu^{\text{quad}}=2n_\mu$ Gauss–Legendre $\mu$-nodes (zero extra DOFs, alias-free for all $m$). At
     $s=0$, essential $u_k(0)=0$ ($q_k+p_k>0$) gives $r^2|\nabla u|^2=O(s^2)$; for $q_k+p_k=0$, $B_k e^{im\phi}$ is constant Cartesian
     ($\nabla_c h_{ab}=O(r)$) and $\sqrt{-g}\propto r^2$ gives natural $\partial_r u_k(0)=0$.
   - **Arbitrary oblate cuts:** On any element $[s_a,s_b]$ along $\mu_q$ containing $s_*(\mu_q)$ (or $s_{\text{join}}$), split
     quadrature at $s_*(\mu_q)$: dry sub-panel uses plain Gauss for vacuum $\mathcal{Q}_{\text{vol}}$; wet sub-panel uses product Gauss
     exact for $(s_*-s)^q\times\text{poly}$ with exact evaluated $H$ for **both** $T^{ab}\sim d^q$ and curvature $R_{ac},R_{acbd}\sim d^q$—continuous in $s_*(\mu_q)$, zero Peano mismatch.
3. **Exact outgoing condition at `SMAX` (replaces 6th-difference row `T:500-510`):** `[D]` Integrating $\mathcal{Q}_{\text{vol}}$ by
   parts leaves a boundary term at $s_{\max}=\text{SMAX}=1-10^{-9}$ (`tests/CI/para_panel.f90:106`) cancelled for smooth outgoing $u$ by
   $$\mathcal{B}_{\mathcal{I}^+}(\tilde{u},u)=-\frac{1}{32\pi}\int_{S^2}\sqrt{-g}\,g^{rr}|\chi|^2\Big(i\omega\phi'(r)+\frac{1}{r}\Big)\mathcal{D}(\tilde{u},u)\Big|_{s=\text{SMAX}}d\Omega=-i\omega B_{\mathcal{I}^+}+B_{\text{real}},$$
   leaving $O((1-\text{SMAX})^2)=O(10^{-18})$. Since $\mathcal{Q}_{\text{vol}}+\delta^2 I_{\text{mat}}+B_{\text{real}}$ is Hermitian
   at real $\omega$, $S(\omega)=\omega^2 G-D_0-C(\omega)A(\omega)^{-1}B(\omega)$ obeys $\operatorname{Im}_H S(\omega)=-\omega\,U^\dagger B_{\mathcal{I}^+}U$
   to $10^{-15}$, giving $\operatorname{Im}\omega=+P_\infty/(2E)>0$ directly off the pole.
4. **Constraint theorem & reduction on `801 x 8`:** `[D]` Since $\mathcal{D}|_{(v,w)}=\begin{pmatrix}0&-I_4\\-I_4&D_{ww}\end{pmatrix}$
   pairs $v_b$ off-diagonally with $w_b=-k^a\bar{u}_{ab}$, pinning $w_b(1)=0$ alone is singular and $v=w=0$ or reflecting $p_b=0$ creates
   ~150 cavity resonances. On the sphere ($u^{\text{TT}}=0$), the ONLY surviving $\operatorname{Im}\omega$ is $-\frac{\omega r_e^2}{16\pi}\int\operatorname{Re}(v^*w)\,d\Omega$
   from Euler residual $\nabla^a\delta T_{ab}$ and $O(h^{2p})$ FE Bianchi defect. On `801 x 8`, $\mathcal{Q}_{\text{GF}}$ reduces to one
   block-banded system $A(\omega)=K_0+\omega K_1+\omega^2 K_2-i\omega B_{\mathcal{I}^+}+A_{\text{mat}}(\omega)$ of identical DOF count
   ($10\times 801\times 8$, reach $\le 3$) for `solve_block_system` and Müller/Loewner pole finding (no new parameters). If `(8,3)`
   polynomial trials leave excess $w_b(1)$, $C^0$ wet-mesh radial fluid FEs drive $\nabla^a\delta T_{ab}$ to $O(h^{2p})$ `[C]`.
5. **Checkable assumptions:** `[D]` **(A1)** Asymptotic $g_{tt}=-1+2M/r-2M^2/r^2+O(r^{-3})$, $g_{rr}=1+2M/r+O(r^{-2})$, $g_{t\phi}=O(r^{-3})$.
   **(A2)** $q>0$ so $e,p\to 0$ at $\partial\Omega_0$ ($q=0$ strange stars need a jump term). **(A3)** Barotropic uniform rotation ($\Delta j=0$
   eliminates $\xi^\phi$ for $m=0$; for $m\neq 0$, keep $\xi^\phi$ in $\Delta_1 g_{ab}$—fixes the $m\neq 0$ pitfall). **(A4)** $n_\mu^{\text{quad}}\ge n_\mu+\lceil\max_k(q_k+p_k)/2\rceil$
   ($2n_\mu$) for alias-free `helicity_powers` at all $m$. **(A5)** At `(8,3)` on 801, Euler + off-shell + FE Bianchi work $2\operatorname{Re}(v^*(1)w(1))<10^{-9}$ `[C]`.

## D. Single cheapest falsifier of Proposal C

- **Measurement:** `[D]` On the existing 801 on-node MPA1_SR sphere (`(8,3)` trials, exact Green jets + exact $H$), assemble the 1D
  spherical ($\ell=0$, 4-field $h_{tt},h_{tr},h_{rr},h_{\theta\theta}$) restriction of $\mathcal{Q}_{\text{GF}}$ ($C^0$ $P_2$/$P_3$ FE
  on the 801 radial nodes, split product-Gauss wet/dry rule, natural $\mathcal{B}_{\mathcal{I}^+}$ at `SMAX`, $<0.1\text{ s}$/solve; $\ell=0$ decouples to $10^{-14}$).
- **Predictions:** `[D]+[C]` (i) $\operatorname{Im}_H K_{\text{int}}$, $\|C(\omega_0)-B(\omega_0)^\dagger\|$, and $\operatorname{Im}_H S(\omega_0)+\omega_0 U^\dagger B_{\mathcal{I}^+}U$
  all $<10^{-14}$; (ii) pole has **$|\operatorname{Im}\omega|\le 0.5\times 10^{-9}$** (expected $0.1\text{–}0.3\times 10^{-9}$ from
  `(8,3)->(10,3)` shift $0.069\times 10^{-9}$ in `im_trials_discriminator.md:10-11`, $>150\times$ below $-77\times 10^{-9}$), AND
  nodal $\leftrightarrow$ Green $\nabla\log u^t$ swap in last $8h$ moves $\operatorname{Im}\omega$ by **$|\Delta\operatorname{Im}|<10^{-10}$** (vs $-121\times 10^{-9}$).
- **Refutation:** `[D]` $|\operatorname{Im}\omega|>2\times 10^{-9}$ at `(8,3)` remaining $>2\times 10^{-9}$ at `(12,3)` on exact TOV
  refutes $\mathcal{Q}_{\text{GF}}$ (proving unconstrained FE Bianchi work $2\operatorname{Re}(v^*w)$ forces explicit constraint elimination).

## E. Uncertainties and which of the eight findings to re-check first

1. **Uncertainties:** `[C]` (i) **Off-shell sourcing of $w_b(1)$:** $G_{ab}-8\pi T_{ab}\neq 0$ ($10^{-7}$–$10^{-5}$ on sphere,
   $5\times 10^{-3}$ in oblate band at $\chi=0.50$ from `LMAX=10`; `../core/green_jets.md:141-143`) sources $C_b$ and $2\operatorname{Re}(v^*(1)w(1))$;
   its size at 801 and $\chi=0.10$ is uncomputed. (ii) Whether `(8,3)` trials suffice at $\chi=0.10$ or require $C^0$ wet-mesh fluid FEs.
   (iii) Whether `SMAX`$=1-10^{-9}$ vs exact $s=1$ differs at $O(10^{-9})$ for $\chi=0.10$–$0.50$.
2. **Re-check FIRST (Findings #7 & #1: bug in `metric_work_dual` `L`):** `[D]+[M]` In the continuum $C=-B^\dagger L_{\text{true}}$
   identically, so $\operatorname{Im}(u^\dagger L_{\text{true}} A u)$ must match $\operatorname{Im}(x^\dagger Cu)\approx +43\times 10^{-9}$
   (to $O(h^4)$), **NOT** $-0.06659330$ ($1.5\times 10^6\times$ too large; `im_mechanism.md:87`, `im_remainder.md:30`, `metric_fluid_pairing.md:48`).
   Worse, $B\to -L^{-1}C^\sharp$ (`T3`) broke spherical symmetry on an exact sphere (`tt_ratio` $3.5\times 10^{-13}\to 0.341$,
   $\Delta\operatorname{Re}=-0.325$; `im_mechanism.tsv:230,242`), impossible for $SO(3)$-equivariant $L_{\text{true}}$ (`T:966-991`).
   All splits using `metric_work_dual` in #1, #2, #7 (`E=C+B^\sharp L`, `B_frozen_work=+44.4`, `metric_Green=-0.0666`) are corrupted by a wrong $L$.
3. **Re-check SECOND (Findings #3 & #4: `S4 + exact H` untested):** `[M]+[C]` Run `S4` (`-77.05`, `surface_metric_rows.md:119`)
   with exact $H$ in `surface_product_quadrature` (`P:295-323`), rejected on broken `P2a`/`L6` (`../core/green_jets.md:155-162,231`)
   without testing `S4`. Predicted pole: **$\approx -16.5\times 10^{-9}$** (`-77.05+60.52`), testing the "-77" baseline in one 27 s run.
