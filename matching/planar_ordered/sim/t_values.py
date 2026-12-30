import math, random
from areas import *
# 0. the arc formula against a grid (sanity of my own tool)
random.seed(1)
for trial in range(3):
    ds = [(random.uniform(-1, 1), random.uniform(-1, 1), random.uniform(0.3, 1.2)) for _ in range(5)]
    n = 1500; L = 2.3; cnt = 0
    import numpy as np
    g = (np.arange(n) + 0.5)/n*2*L - L; X, Y = np.meshgrid(g, g); m = np.zeros_like(X, bool)
    for cx, cy, R in ds: m |= (X-cx)**2 + (Y-cy)**2 < R*R
    print("union of 5 discs: arc formula %.6f  grid %.6f" % (union_area(ds), m.mean()*(2*L)**2))
# 1. the table of section 9
rows = [(0.3125, [(1.2, 0.9)], 1.7039213869, 2.2219555004, 7.5904320923e-02),
        (0.3125, [(1.2, 0.9), (1.5, -1.4)], 5.5745292005, 6.0601657490, 4.8592078575e-03),
        (0.3125, [(1.2, 0.9), (1.5, -1.4), (1.1, 2.6)], 6.7367160805, 7.2223526291, 1.1205444314e-03),
        (0.45, [(1.05, 1.1), (1.3, -1.9), (1.6, 3.0)], 5.9347410710, 6.3175326844, 1.4325165988e-03),
        (0.1, [(1.1, 2.0), (1.3, -2.0)], 5.6980943403, 7.1545357805, 1.1069029847e-02)]
for x, pts, u0, ud0, p0 in rows:
    u, d = ud(x, pts); k = len(pts); p = psi(k, u, d)
    print("x %.4f k %d  c %s b %.10f  u %.10f (%+.1e)  u+d %.10f (%+.1e)  psi %.10e (rel %+.1e)  in Omega %s" %
          (x, k, " ".join("%.10f" % cfun(x, s) for s, t in pts), bfun(x), u, u-u0, u+d, u+d-ud0, p, p/p0-1, in_omega(x, pts)))
# 2. blossom integrand
for (sg, ph, ta), ref in (((1.2, 2.0, 0.1), (0.685, 2.3333333333, 3.14, 35.3077930416, 2.8338672162e-03)),
                          ((2.0, 1.5, 0.5), (1.425, 4, 7.7, 186.2650284313, 7.3888418285e-05)),
                          ((1.05, 3.0, 0.02), (0.54625, 1.2666666667, 1.6, 12.1117101166, 3.5979101308e-02))):
    v = blossom(sg, ph, ta)
    print("blossom", (sg, ph, ta), " ".join("%.10g" % t for t in v), " diff", " ".join("%+.1e" % (a-b) for a, b in zip(v, ref)),
          " domain cos(phi) < 1/(2 sigma):", math.cos(ph) < 1/(2*sg))
# 3. integral of w over (0, 1/2] (Simpson) and the prefactors
def w(x): return 0.25*(1 - (1 + Darea(bfun(x))/PI)**(-1.5))
n = 2000; h = 0.5/n
S = w(0) + w(0.5) + sum((4 if i % 2 else 2)*w(i*h) for i in range(1, n)); print("integral of w over (0,1/2]: %.7f (spec 0.039433)" % (S*h/3))
from math import gamma
for k in (1, 2, 3): print("pref_%d = %.12f, 2 Gamma(k+3/2)/pi^(k+1/2) = %.12f" % (k, PREF[k], 2*gamma(k+1.5)/PI**(k+0.5)))
