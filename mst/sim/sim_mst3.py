"""SIMULATION (guide only): 3D Poisson, intensity 1, periodic box side L. MST from the k=24 nearest-neighbour graph
(contains the MST whp; checked by connectivity). Prints MST length per point and the per-r component count kappa(r).
usage: sim_mst3.py L seed"""
import sys, numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, connected_components
L=float(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2]))
n=rng.poisson(L**3); P=rng.random((n,3))*L; kd=cKDTree(P,boxsize=L)
D,I=kd.query(P,k=25); r=np.repeat(np.arange(n),24); c=I[:,1:].ravel(); w=D[:,1:].ravel()
G=coo_matrix((w,(r,c)),shape=(n,n)).tocsr(); T=minimum_spanning_tree(G)
nc,_=connected_components(T,directed=False)
e=np.sort(T.data); print(f"n={n} components={nc} MST/pt={e.sum()/n:.5f}")
rs=np.linspace(0,2,81); kap=[1-np.searchsorted(e,x,side='right')/n for x in rs]
np.save(f"kappa3_{int(L)}_{sys.argv[2]}.npy",np.vstack([rs,kap]))
