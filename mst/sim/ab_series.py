"""Reconstruct the Avram-Bertsimas truncated-series lower bound (SIMULATION): beta(d) = int_0^inf kappa(r) dr with
kappa(r) = sum_k (1/k) P(o in a component of size k) (components per point). Keeping k <= K gives a lower bound.
Estimated as (components of size <= K per point) on a Poisson torus. usage: ab_series.py d L seed"""
import sys, numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
d=int(sys.argv[1]); L=float(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]))
n=rng.poisson(L**d); P=rng.random((n,d))*L; kd=cKDTree(P,boxsize=L)
rs=np.linspace(0.01,2.6 if d==2 else 2.0,130); res=np.zeros((len(rs),5))
for i,r in enumerate(rs):
    pr=kd.query_pairs(r,output_type='ndarray')
    G=coo_matrix((np.ones(len(pr)),(pr[:,0],pr[:,1])),shape=(n,n))
    nc,lab=connected_components(G,directed=False); sz=np.bincount(lab)
    for K in range(1,6): res[i,K-1]=(sz<=K).sum()/n
lead=0.01   # kappa ~ 1 on [0,0.01]
for K in range(1,6): print(f"d={d} K<={K}: {lead+np.trapezoid(res[:,K-1],rs):.4f}")
