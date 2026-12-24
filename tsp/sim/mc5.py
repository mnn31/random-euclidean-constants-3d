# Float Monte Carlo of the per-point cost of the period-4 rule with a saved choice table.
import numpy as np, sys
from fractions import Fraction as Fr
a=float(sys.argv[1]); m=int(sys.argv[2]); edges=np.array([float(Fr(e)) for e in sys.argv[3].split(',')])
CH=np.load('choice5_%s_%d.npy'%(sys.argv[1],m)); import itertools; rng=np.random.default_rng(int(sys.argv[4]))
ORD=list(itertools.permutations(range(1,5)))
tot=0; tot2=0; n=0
for _ in range(10):
    M=2_000_000
    u=rng.exponential(1,(M,5)); X=rng.random((M,6,2))*a
    Z=np.c_[np.zeros(M),np.cumsum(u,1)]/a**2; P=np.concatenate([X,Z[:,:,None]],2)
    cell=np.minimum((X/a*m).astype(int),m-1); c=cell[:,:,0]*m+cell[:,:,1]; b=np.searchsorted(edges,u)
    ch=CH[c[:,0],c[:,1],c[:,2],c[:,3],c[:,4],c[:,5],b[:,0],b[:,1],b[:,2],b[:,3],b[:,4]]
    cost=np.zeros(M)
    for oi,o in enumerate(ORD):
        sel=ch==oi; path=(0,)+o+(5,)
        cost[sel]=sum(np.linalg.norm(P[sel,path[k+1]]-P[sel,path[k]],axis=1) for k in range(5))
    tot+=cost.sum(); tot2+=(cost**2).sum(); n+=M
mu=tot/n; print("MC per-point cost of the same rule: %.6f +- %.6f"%(mu/5,np.sqrt(tot2/n-mu*mu)/np.sqrt(n)/5))
