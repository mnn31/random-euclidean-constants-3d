# FLOAT ONLY. Poisson intensity 1 on a 3D torus of side L.
# (a) exact min perfect matching (networkx blossom on a kNN graph, k=12) -> beta_MM(3) estimate (length per point x 1/1? see below)
# (b) LP dual lower bounds: u = a d1 + b d2, repaired u'_v = u_v - 1/2 max_w (u_v+u_w-|vw|)_+  (feasible), E u' per point
# (c) fractional-matching LP ceiling = 1/2 * min assignment with no fixed points (scipy linear_sum_assignment)
# (d) upper: one round of mutual nearest neighbours (closed form check) + 3D column completion (worst-case bound)
# Normalisation: beta = lim M_n / n^{2/3} for n uniform points in [0,1]^3 = (E matching length)/(number of points) at intensity 1.
import sys, numpy as np, networkx as nx, time
from scipy.spatial import cKDTree
from scipy.optimize import linear_sum_assignment
L=float(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed)
n=rng.poisson(L**3); n-=n%2; P=rng.random((n,3))*L; kd=cKDTree(P,boxsize=L)
def dist(i,j):
    d=np.abs(P[i]-P[j]); d=np.minimum(d,L-d); return np.sqrt((d*d).sum(-1))
dd,ii=kd.query(P,k=25); d1=dd[:,1]; d2=dd[:,2]
out={}
# (a) exact matching on kNN graph (k=12 neighbours; check optimality is plausible by comparing k=12 vs k=16 on small runs)
if len(sys.argv)>3 and sys.argv[3]=='exact':
    t=time.time(); G=nx.Graph()
    for v in range(n):
        for k in range(1,13): G.add_edge(v,int(ii[v,k]),weight=-float(dd[v,k]))
    M=nx.max_weight_matching(G,maxcardinality=True)
    assert len(M)==n//2, "not perfect on kNN graph"
    out['MM']=sum(dist(a,b) for a,b in M)/n; out['t_exact']=time.time()-t
# (b) dual
best=(0,None)
for a in np.arange(0.4,1.01,0.05):
    for b in np.arange(0,0.41,0.05):
        u=a*d1+b*d2
        # violations only for w with |vw| < u_v+u_w <= u_v + max u ; search neighbours within u_v+umax
        umax=u.max(); pen=np.zeros(n)
        for v in range(n):
            nb=kd.query_ball_point(P[v],u[v]+umax)
            nb=[w for w in nb if w!=v]
            if nb:
                e=u[v]+u[nb]-dist(v,np.array(nb)); pen[v]=max(0,e.max())
        val=np.mean(u-0.5*pen)     # weak duality: |M| >= sum_v u'_v, so length per point >= mean(u')
        if val>best[0]: best=(val,(round(a,2),round(b,2)))
out['dual_best']=best
out['dual_trivial_d1/2']=np.mean(d1/2)
# (c) LP ceiling via assignment (dense, only for small n)
if n<=3000:
    D=np.full((n,n),1e9)
    for v in range(n):
        D[v,ii[v,1:]]=dd[v,1:]
    r,c=linear_sum_assignment(D); out['LP_ceiling']=D[r,c].sum()/2/n
# (d) mutual nearest neighbours, round 1
nn=ii[:,1]; mnn=nn[nn]==np.arange(n)
out['MNN_frac']=mnn.mean(); out['MNN_cost_per_pt']=(d1*mnn).sum()/2/n
print(f"L={L} n={n} seed={seed}",{k:(round(v,5) if isinstance(v,float) else v) for k,v in out.items()},flush=True)
