# DISPOSABLE evidence tool: unprojected pointwise residuals of baryon conservation and Delta j = 0
# for the m=0 neutral mode on the ORIGINAL solver grid, from a dump of the existing solution.
# Independent of the solver's row body: own metric/velocity formulas, nonlinear central differences
# for the Eulerian changes, grid finite differences for the Lagrangian transport terms.
import sys, numpy as np
path = sys.argv[1]
heads = []
with open(path) as f:
    pos = 0
    for line in iter(f.readline, ''):
        if line.startswith('# SOLVE'):
            t = line.split(); heads.append((abs(float(t[7])), float(t[6]), f.tell(), t))
sel = min(h for h in heads if abs(h[1]-0.8) < 1e-9)
t = sel[3]; SD, MD = int(t[3]), int(t[4]); hc, lam, re, Om = float(t[5]), float(t[7]), float(t[8]), float(t[9])
with open(path) as f:
    f.seek(sel[2]); rows = [f.readline().split() for _ in range(SD*MD)]
act = np.array([r[2] == 'T' for r in rows]).reshape(MD, SD).T
def fl(x):
    try: return float(x)
    except ValueError: return np.nan
a = np.array([[fl(x) for x in r[3:28]] for r in rows]).reshape(MD, SD, -1).transpose(1, 0, 2)
s, mu = a[:,0,0], a[0,:,1]
rho, gam, alp, ww, H, omg = (a[:,:,k] for k in range(2, 8))
xr, xt, dxr, dxt = (a[:,:,k] for k in range(8, 12))
dlh, dOm, drho, dgam, dalp, dww = (a[:,:,k] for k in range(12, 18))
n, h, cs2, ut_s, uphi_s = (a[:,:,k] for k in range(18, 23))
r = (re*s/(1-s))[:,None]; sn = np.sqrt(1-mu**2)[None,:]
print(f"model: {SD}x{MD}, h_c {hc:.10f}, lambda {lam:.3e}, r_e {re:.6f}, Omega {Om:.6e}; active nodes {act.sum()}")

def geom(rho, gam, alp, w, Omega):
    f1 = np.exp(gam+rho); f2 = np.exp(gam-rho)*r**2*sn**2
    ut = 1/np.sqrt(f1-(Omega-w)**2*f2)
    return ut, ut*f2*(Omega-w), np.exp(2*alp+gam)*r**2*sn
ut, uphi, rootg = geom(rho, gam, alp, ww, Om)
A = act
print(f"known answer, own u^t and u_phi vs solver maps on active nodes: max rel {np.abs(ut/ut_s-1)[A].max():.2e}, {np.abs(uphi/uphi_s-1)[A].max():.2e}")
dn = n*dlh/cs2
def D_of(e):   # n u^t sqrt(-g) of the configuration perturbed by e
    u, _, g = geom(rho+e*drho, gam+e*dgam, alp+e*dalp, ww+e*dww, Om+e*dOm); return (n+e*dn)*u*g
def j_of(e):
    _, up, _ = geom(rho+e*drho, gam+e*dgam, alp+e*dalp, ww+e*dww, Om+e*dOm); return h*(1+e*dlh)*up
eps = 1e-6
dD = (D_of(eps)-D_of(-eps))/(2*eps); dj = (j_of(eps)-j_of(-eps))/(2*eps)
dD_lin_check = np.abs((D_of(2*eps)-D_of(-2*eps))/(4*eps)-dD)[A].max()/np.abs(dD)[A].max()
D0 = np.where(A, n*ut*rootg, 0.0); j0 = h*uphi

# spectral mu-derivative (barycentric, all nodes) and local 2nd-order mu-derivative on a node subset
def bary_D(x):
    N = len(x); w = np.array([1/np.prod([x[i]-x[k] for k in range(N) if k != i]) for i in range(N)])
    Dm = np.zeros((N, N))
    for i in range(N):
        for k in range(N):
            if i != k: Dm[i,k] = w[k]/w[i]/(x[i]-x[k])
        Dm[i,i] = -Dm[i].sum()
    return Dm
Dmu = bary_D(mu); ds = s[1]-s[0]; drds = ((1-s)**2/re)[:,None]
def d_s4(F):   # 4th-order central in s (interior), 2nd-order at the ends
    G = np.gradient(F, ds, axis=0, edge_order=2)
    G[2:-2] = (-F[4:]+8*F[3:-1]-8*F[1:-3]+F[:-4])/(12*ds); return G
def d_s_fluid(F):   # 2nd-order in s using fluid nodes only (one-sided at the last fluid node)
    G = np.full_like(F, np.nan)
    for jx in range(MD):
        idx = np.where(A[:,jx])[0]
        if len(idx) >= 3: G[idx,jx] = np.gradient(F[idx,jx], s[idx], edge_order=2)
    return G
def d_mu_fluid(F):  # 2nd-order in mu using fluid nodes only
    G = np.full_like(F, np.nan)
    for ix in range(SD):
        idx = np.where(A[ix,:])[0]
        if len(idx) >= 3: G[ix,idx] = np.gradient(F[ix,idx], mu[idx], edge_order=2)
    return G
def resid(scheme):
    if scheme == 'S':   # spectral mu, 4th-order s, all nodes
        ddr = lambda F: drds*d_s4(F); ddt = lambda F: -sn*(F @ Dmu.T)
    else:               # local 2nd order on fluid nodes only
        ddr = lambda F: drds*d_s_fluid(F); ddt = lambda F: -sn*d_mu_fluid(F)
    tb = [dD, ddr(D0*xr), ddt(D0*xt)]
    tj = [dj, xr*ddr(j0), xt*ddt(j0)]
    Rb, Rj = sum(tb), sum(tj)
    return Rb/sum(np.abs(x) for x in tb), Rj/sum(np.abs(x) for x in tj), tb, tj
# node classes: distance (in radial nodes) to the last active node of the ray; shell = radii where some ray has no fluid
last = np.array([np.where(A[:,jx])[0].max() if A[:,jx].any() else -1 for jx in range(MD)])
dist = np.where(A, last[None,:]-np.arange(SD)[:,None], -1)
full_rows = A[:, :MD-1].all(axis=1)           # every off-axis ray has fluid at this radius
i_shell = np.where(full_rows)[0].max()
interior = A & (np.arange(SD)[:,None] >= 3) & (np.arange(SD)[:,None] <= i_shell-4) & (np.arange(MD)[None,:] < MD-1)
print(f"radial nodes with fluid on all off-axis rays: 2..{i_shell+1} (s <= {s[i_shell]:.4f}); equatorial last node {last[0]+1}, polar-most active ray last node {last[MD-2]+1}")
print(f"linearity of the nonlinear difference (eps vs 2 eps): {dD_lin_check:.1e}")
def stats(x, m):
    v = np.abs(x[m]); v = v[np.isfinite(v)]
    return f"rms {np.sqrt((v**2).mean()):.2e} max {v.max():.2e} n {len(v)}" if len(v) else "none"
for sch, name in (('S', 'spectral-mu / 4th-order-s'), ('L', 'local 2nd-order, fluid nodes only')):
    rb, rj, tb, tj = resid(sch)
    print(f"\n[{name}] relative residual = |sum of terms| / sum |terms|")
    print(f"  interior (radial nodes 4..{i_shell-3}, all rays): baryon {stats(rb, interior)} | Delta j {stats(rj, interior)}")
    for lo, hi in ((0,0),(1,1),(2,2),(3,3),(4,7),(8,15),(16,400)):
        m = A & (dist >= lo) & (dist <= hi) & (np.arange(MD)[None,:] < MD-1) & (np.arange(SD)[:,None] >= 3)
        print(f"  nodes {lo:3d}..{hi:3d} from the ray's last fluid node: baryon {stats(rb, m)} | Delta j {stats(rj, m)}")
    print("  by ray (interior nodes), rms baryon / rms Delta j:")
    for jx in (0, 5, 10, 15, 20, 25, 30, 35, MD-2):
        m = interior & (np.arange(MD)[None,:] == jx)
        vb = rb[m]; vj = rj[m]
        print(f"    mu {mu[jx]:.4f}: {np.sqrt(np.nanmean(vb**2)):.2e} / {np.sqrt(np.nanmean(vj**2)):.2e}")
    if sch == 'S':
        m = interior
        sz = lambda x: np.sqrt(np.mean(x[m]**2))
        print(f"  term sizes (interior rms): baryon dD {sz(tb[0]):.3e}, d_r(D xi^r) {sz(tb[1]):.3e}, d_th(D xi^th) {sz(tb[2]):.3e}; "
              f"Delta j: dj {sz(tj[0]):.3e}, xi^r d_r j {sz(tj[1]):.3e}, xi^th d_th j {sz(tj[2]):.3e}")
        rbS, rjS = rb.copy(), rj.copy()
# discretization scale: analytic trial derivatives versus grid differences of xi; background first integral
dxr_fd = drds*d_s4(xr); dxt_fd = -sn*(xt @ Dmu.T)
m = interior
print(f"\nxi derivative, grid FD vs analytic trial derivative (interior): d_r xi^r rel rms {np.sqrt(np.mean((dxr_fd-dxr)[m]**2)/np.mean(dxr[m]**2)):.2e}, "
      f"d_th xi^th rel rms {np.sqrt(np.mean((dxt_fd-dxt)[m]**2)/np.mean(dxt[m]**2)):.2e}")
lnut = np.log(ut); gHr = drds*d_s4(H); gUr = drds*d_s4(lnut)
print(f"background first integral d_r H = d_r ln u^t on stored fields (interior): rel rms {np.sqrt(np.mean((gHr-gUr)[m]**2)/np.mean(gUr[m]**2)):.2e}")
print(f"delta Omega: mean {dOm[m].mean():.5e}, rel spread {dOm[m].std()/abs(dOm[m].mean()):.4f}")
