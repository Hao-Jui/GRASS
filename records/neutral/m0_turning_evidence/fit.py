# DISPOSABLE: quadratic vertex of M_b(e_c), M(e_c) per window from the driver's POINT rows.
import sys, numpy as np
for tag, root in (("t401", 2.458308956e15), ("t801", 2.457941554e15)):
    rows = [l.split() for l in open(f"{sys.argv[1]}/{tag}/run.log") if l.startswith("POINT")]
    est = []
    for step in ("1.0E-03", "2.0E-03", "4.0E-03"):
        r = np.array([[float(x) for x in l[3:]] for l in rows if l[1] == step])
        x = r[:, 0] / root - 1.0
        for name, col in (("M_b", 3), ("M", 2)):
            for deg in (2, 3):
                c = np.polyfit(x, r[:, col], deg)
                d = np.polyder(c); v = [z.real for z in np.roots(d) if abs(z.imag) < 1e-14 and abs(z) < 0.05]
                v = min(v, key=abs)
                if deg == 2: est.append(root * (1 + v))
                print(f"{tag} step {step} {name:3s} deg {deg} vertex e_c {root*(1+v):.9e}  neutral-vertex {-v:+.3e}")
    est = np.array(est)
    print(f"{tag} quadratic estimates: min {est.min():.9e} max {est.max():.9e} spread {(est.max()-est.min())/root:.3e} "
          f"excess over highest {(root-est.max())/root:+.3e} over lowest {(root-est.min())/root:+.3e}")
