# Monte Carlo check of the two formulas that c2nd.c starts from, against the definitions of section 4b:
#   c = 2 pi/3 + V(x_q) + |P(q)| + |S(q) with p1 < x2|,   P(q) = B(q) n {p1 < 0} \ B(0),  S(q) = B(q) n {p1 >= 0} \ B(0)
#   L = |P2| = |B(q2) n {p1 < 0} \ (B(0) u B(q))|
# The volumes are counted by random points; the formula values come from "c2nd 16 f" (float quadrature of
# 4 pi/3 - J0 + slab - J2 and cap - I0 - Jq + T3).  usage: python3 mc_formula.py [points] [samples]
# With RULE=W in the environment: rule W of PROOF_W.md; c has the extra volume |R n {x_q < p1 < x2}| and the second
# point may lie in B(0) to the right of q.
import sys, os, subprocess, numpy as np
W = os.environ.get('RULE', '') == 'W'
npt = int(sys.argv[1]) if len(sys.argv) > 1 else 8
ns = int(sys.argv[2]) if len(sys.argv) > 2 else 20000000
rng = np.random.default_rng(12345)
pts = []
while len(pts) < npt:
    xq, rq, x2, y2, z2 = rng.random(), rng.random(), rng.random(), 3*rng.random() - 1, rng.random()
    if xq*xq + rq*rq > 1: continue
    inS = x2*x2 + y2*y2 + z2*z2 >= 1 and (x2 - xq)**2 + (y2 - rq)**2 + z2*z2 <= 1
    inR = W and x2*x2 + y2*y2 + z2*z2 <= 1 and x2 > xq
    if inS or inR:
        pts.append((xq, rq, x2, y2, z2))
out = subprocess.run(['./c2nd', '16', 'f'], input=''.join('%.17g %.17g %.17g %.17g %.17g\n' % p for p in pts), capture_output=True, text=True).stdout.split('\n')
worst = 0
print('   x_q   rho_q     x2     y2     z2 |  c formula    c counted |  L formula    L counted')
for p, line in zip(pts, out):
    xq, rq, x2, y2, z2 = p; cf, Lf = [float(t) for t in line.split()[:2]]
    cnt_c = cnt_L = cnt_r = 0; done = 0
    while done < ns:
        m = min(4000000, ns - done); done += m
        u = rng.random((m, 3))*2 - 1
        P = u + np.array([xq, rq, 0.0])                      # uniform in the cube around q
        cnt_c += np.count_nonzero((np.sum(u*u, 1) <= 1) & (P[:, 0] < x2) & (np.sum(P*P, 1) > 1))
        if W: cnt_r += np.count_nonzero((np.sum(u*u, 1) <= 1) & (u[:, 0] > xq) & (u[:, 0] < x2))     # R between x_q and x2
        P = u + np.array([x2, y2, z2])                       # uniform in the cube around q2
        cnt_L += np.count_nonzero((np.sum(u*u, 1) <= 1) & (P[:, 0] < 0) & (np.sum(P*P, 1) > 1) & (np.sum((P - np.array([xq, rq, 0.0]))**2, 1) > 1))
    cm = 2*np.pi/3 + np.pi*(xq - xq**3/3) + 8.0*cnt_c/ns + 8.0*cnt_r/ns; Lm = 8.0*cnt_L/ns
    worst = max(worst, abs(cm - cf), abs(Lm - Lf))
    print('%6.3f %6.3f %6.3f %6.3f %6.3f | %10.5f %10.5f | %10.5f %10.5f' % (xq, rq, x2, y2, z2, cf, cm, Lf, Lm))
print('largest difference %.5f (one standard deviation of a count is about %.5f)' % (worst, 8*0.5/np.sqrt(ns)))
