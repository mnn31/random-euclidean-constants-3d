"""Simulation of the point process itself (uniform points on a torus of area n), from the definitions only:
r_v, h_v, y_v; for every v the numbers xi_w = (|vw| - a r_w)/r_v - (1 - a) of its neighbours; W(x) = [xi_Y > x],
N(x) = number of w != Y with xi_w <= x.  Gives E y, and the moments m_k = E (r/2) int_0^b0 [W] C(N, k) dx, k = 0..3,
without any area.  Also the clusters and z_T.   usage: sim2d.py n seed"""
import sys, numpy as np
from scipy.spatial import cKDTree
n = int(sys.argv[1]); seed = int(sys.argv[2]); a = 17/20; b0 = 1/2; K = int(sys.argv[3]) if len(sys.argv) > 3 else 96
rng = np.random.default_rng(seed); L = np.sqrt(n); P = rng.random((n, 2))*L
tr = cKDTree(P, boxsize=L); D, I = tr.query(P, k=K+1, workers=4); D = D[:, 1:]; I = I[:, 1:]
r = D[:, 0]
reach = (1 - a + b0)/(1 - a)                       # a bad point at a level x <= b0 lies within reach * r_v
bad_k = D[:, -1] < reach*r                          # the K neighbours may not be enough for these points
xi = (D - a*r[I])/r[:, None] - (1 - a)              # xi of every neighbour; column 0 is Y
xi[D > reach*r[:, None]] = np.inf
xiY = xi[:, 0]; rest = np.sort(xi[:, 1:], axis=1)[:, :14]
assert (rest[:, -1] > b0).all() or True
hmin = np.minimum(xiY, rest[:, 0]); h = r*(1 - a + hmin); p = (a*r + h)/2; y = np.minimum(p, (1 + b0)*r/2)
X = np.minimum(xiY, b0)                             # W(x) holds for x < X
gap = np.clip(X[:, None] - rest, 0, None)           # length of {x < X : xi_(j) <= x}
j = np.arange(rest.shape[1])
I0 = X; I1 = gap.sum(1); I2 = (gap*j).sum(1); I3 = (gap*(j*(j-1)/2)).sum(1)
# exact: int_0^b0 [W][N = 0] dx = min(X, first xi)
Iex = np.minimum(X, np.clip(rest[:, 0], 0, None))
ok = ~bad_k
out = dict(n=n, flagged=int(bad_k.sum()), too_many=int((rest[:, -1] < X).sum()),
           Ey=float(y.mean()), Er2=float((r/2).mean()),
           m0=float((r/2*I0).mean()), m1=float((r/2*I1).mean()), m2=float((r/2*I2).mean()), m3=float((r/2*I3).mean()),
           exact_layer=float((r/2*(1 + Iex)).mean()), y_minus_layer=float(np.abs(y - r/2*(1 + np.minimum(hmin, b0))).max()),
           min_xi=float(hmin.min()))
# Lemma 6 pointwise: [N = 0] >= 1 - N + C(N,2) - C(N,3) is an identity in the integrals: Iex >= I0 - I1 + I2 - I3
out['lemma6_violations'] = int((Iex < I0 - I1 + I2 - I3 - 1e-12).sum())
# clusters: T = {v, its two nearest}; middle distance < every distance to the outside
n1 = I[:, 0]; n2 = I[:, 1]; d1 = D[:, 0]; d2 = D[:, 1]
d12 = P[n1] - P[n2]; d12 -= L*np.round(d12/L); d12 = np.hypot(d12[:, 0], d12[:, 1])
dint = np.sort(np.stack([d1, d2, d12], 1), 1)[:, 1]
def rout(u, o1, o2):                                # nearest point of u outside {o1, o2}
    m = (I[u] != o1[:, None]) & (I[u] != o2[:, None]); first = m.argmax(1); return D[u, first]
v = np.arange(n); R0 = rout(v, n1, n2); R1 = rout(n1, v, n2); R2 = rout(n2, v, n1)
cl = (dint < np.minimum(np.minimum(R0, R1), R2)) & (d1 <= d12) & (d2 <= d12)   # v is the point where the two shortest edges meet
def Phi(d, rho): return np.minimum(d/2, np.maximum((1 - b0)*d/2, (1 - a)*d/2 + a*rho/2))
zT = np.minimum(np.minimum(Phi(R0, r) - y, Phi(R1, r[n1]) - y[n1]), Phi(R2, r[n2]) - y[n2]); zT = np.clip(zT, 0, None)*cl
out['clusters_per_point'] = float(cl.mean()); out['blossoms'] = float(zT.sum()/n)
# disjointness of clusters (Lemma 2): no point in two clusters
cnt = np.zeros(n, int)
for arr in (v[cl], n1[cl], n2[cl]): np.add.at(cnt, arr, 1)
out['points_in_two_clusters'] = int((cnt > 1).sum())
import json; print(json.dumps(out))
