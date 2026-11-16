# DISPOSABLE: shape numbers of the m=0 neutral eigenfunction from the temporary dump.
import sys, numpy as np
blocks, cur = [], None
for l in open(sys.argv[1]):
    if l.startswith('# SOLVE'):
        t = l.split(); cur = dict(h=float(t[3]), axis=float(t[4]), lam=float(t[5]), re=float(t[6]), rows=[]); blocks.append(cur)
    else:
        cur['rows'].append([float(x) for x in l.split()])
for axis in (0.99, 0.8):
    b = min((b for b in blocks if abs(b['axis']-axis) < 1e-9), key=lambda b: abs(b['lam']))
    r = np.array(b['rows']); jj = r[:,0].astype(int); ii = r[:,1].astype(int)
    nmu, ns = jj.max(), ii.max()
    def grid(c):
        g = np.full((ns, nmu), np.nan); g[ii-1, jj-1] = r[:,c]; return g
    s, mu, zr, zt, dom, w = (grid(c) for c in (2,3,4,5,6,7))
    ok = (w > 0) & np.isfinite(zr)
    rad = b['re']*s/(1-s)
    # node count of zeta^r/r along each ray (interior nodes with weight > 0)
    nodes = []
    for j in range(nmu):
        m = ok[:,j]; q = zr[m,j]/rad[m,j]; q = q[np.abs(q) > 1e-6*np.abs(q).max()]
        nodes.append(int(np.sum(np.sign(q[1:]) != np.sign(q[:-1]))))
    # l=0 fraction at fixed fractional radius (row index), mass-weighted
    W = np.where(ok, w, 0.0); Z = np.where(ok, zr, 0.0)
    mean_i = (W*Z).sum(1)/np.maximum(W.sum(1), 1e-300)
    frac0 = (W.sum(1)*mean_i**2).sum()/(W*Z**2).sum()
    # theta displacement relative to radial (units of the stored trial fields)
    T = np.where(ok, zt, 0.0)
    D = np.where(ok, dom, 0.0); dbar = (W*D).sum()/W.sum()
    rms = np.sqrt((W*(D-dbar)**2).sum()/W.sum())
    print(f"axis {axis}: h_c {b['h']:.10f} lambda {b['lam']:.3e} rays {nmu} radial nodes/ray {ns}")
    print(f"  zeta^r/r sign changes per ray: min {min(nodes)} max {max(nodes)}")
    print(f"  l=0 fraction of zeta^r (mass-weighted): {frac0:.6f}")
    print(f"  delta Omega: mean {dbar:.6e} rms deviation {rms:.6e} rms/|mean| {rms/abs(dbar):.4f} min {D[ok].min():.4e} max {D[ok].max():.4e}")
    print(f"  rms zeta^theta-field / rms zeta^r-field: {np.sqrt((W*T**2).sum()/(W*Z**2).sum()):.4e}")
