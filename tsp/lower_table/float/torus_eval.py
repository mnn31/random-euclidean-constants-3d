# Value of a saved table on tori, from the points alone (counts by ball queries, pairs by a loop over neighbours,
# closed triples from the three nearest points), with our certified functional on the same points for comparison.
# usage: torus_eval.py table.json L seed1,seed2,...
import sys, json, math, numpy as np
from scipy.spatial import cKDTree
tab = json.load(open(sys.argv[1])); rho = np.array(tab['rho']); K = len(rho); L = float(sys.argv[2])
F = np.zeros((K+2, K+2, K+2))
for cl, v, _ in tab['table']: F[tuple(cl)] = v
res = []
for seed in [int(x) for x in sys.argv[3].split(',')]:
    rng = np.random.default_rng(1000 + seed); n = rng.poisson(L**3); P = rng.uniform(0, L, (n, 3)); T = cKDTree(P, boxsize=L)
    dd, ii = T.query(P, k=4); sh = np.searchsorted(rho, dd[:, 1:4], side='left') + 1; u = F[sh[:, 0], sh[:, 1], sh[:, 2]]
    def dist(i, j):
        d = P[i] - P[j]; d -= L*np.round(d/L); return math.sqrt((d*d).sum())
    def val(u):
        pen = 0.0; nb = T.query_ball_point(P, 2*max(u.max(), 0.01))
        for i in range(n):
            for j in nb[i]:
                if j > i:
                    e = u[i] + u[j] - dist(i, j)
                    if e > 0: pen += e
        G = 0.0
        for i in range(n):
            a, w = ii[i, 1], ii[i, 2]
            if i < a and i < w and set(ii[a, 1:3]) == {i, w} and set(ii[w, 1:3]) == {i, a}:
                G += max(min(u[i] + u[a] - dist(i, a), u[i] + u[w] - dist(i, w), u[a] + u[w] - dist(a, w)), 0)
        return 2*u.mean() - pen/n, G/n
    v, G = val(u); b, _ = val(0.5978*dd[:, 2] - 0.0465)
    res.append((v + G, b)); print("seed %d n %d: table %.6f (pair part %.6f, triples %.6f); u = 0.5978 d2 - 0.0465 on the same points %.6f; difference %.6f" % (seed, n, v + G, v, G, b, v + G - b), flush=True)
r = np.array(res); d = r[:, 0] - r[:, 1]
print("mean difference %.6f +- %.6f (%d tori); with the formula value 0.660376: %.5f" % (d.mean(), d.std(ddof=1)/math.sqrt(len(d)) if len(d) > 1 else 0, len(d), 0.660376 + d.mean()))
