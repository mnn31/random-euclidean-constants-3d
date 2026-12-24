# FLOAT: 3D analogue of Eriksson's "charge at the other endpoint" (ARR-2026-1R91C8S60G8JX89C, sec. 3):
# r_x = d1(x), h_x = min_{y!=x}(|x-y| - a r_y), p_x = (a r_x + h_x)/2. Feasible: p_x + p_y <= |xy|. So beta >= E p.
# Also the hybrid: u = lam * p with the L1 sum penalty.
import sys, numpy as np
from scipy.spatial import cKDTree
L=float(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2]))
n=rng.poisson(L**3); P=rng.random((n,3))*L; kd=cKDTree(P,boxsize=L)
dd,ii=kd.query(P,k=40); r=dd[:,1]
Ed1=0.5539603  # exact E d1, used to normalise sample noise
print(f"n={n}  sample E d1/2={r.mean()/2:.5f} (exact 0.27698)")
for a in [0.5,0.6,0.7,0.75,0.8,0.85,0.9,0.95,1.0]:
    h=np.min(dd[:,1:]-a*r[ii[:,1:]],axis=1)
    # check the kNN cutoff is safe: (1-a)*d_40 >= h  (or a=1: need d_40 - r_max ... flag)
    bad=np.mean(dd[:,-1]-a*r.max()<h)
    p=(a*r+h)/2
    print(f"a={a:.2f}  E p = {p.mean():.5f}  (normalised {p.mean()*Ed1/r.mean():.5f})  cutoff-unsafe frac {bad:.4f}")
