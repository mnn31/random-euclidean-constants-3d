# Float value of a period-B block rule (B edges, B+1 points, interior order chosen from discretised data).
# Tables T[(i,j)][offset, bins between] = E[|p_i p_j| 1{bins} | offset] estimated by Monte Carlo (sample 1);
# the rule picks the order minimising the sum of table entries; its true cost is measured on sample 2.
import numpy as np, itertools, sys
B=int(sys.argv[1]); a=float(sys.argv[2]); m=int(sys.argv[3]); edges=np.array([float(e) for e in sys.argv[4].split(',')]); nb=len(edges)+1
rng=np.random.default_rng(9)
ORDS=list(itertools.permutations(range(1,B)))
def draw(M):
    u=rng.exponential(1,(M,B)); X=rng.random((M,B+1,2))*a
    Z=np.c_[np.zeros(M),np.cumsum(u,1)]/a**2; P=np.concatenate([X,Z[:,:,None]],2)
    cell=np.minimum((X/a*m).astype(int),m-1); b=np.searchsorted(edges,u)
    return P,cell,b
# tables keyed by gap count k, offset (di,dj), bins tuple -> mean of |dp| * 1{bins} given offset  (divide by P(offset))
S={}; N={}
for _ in range(int(sys.argv[5])):
    P,cell,b=draw(1_000_000)
    for i in range(B):
        for j in range(i+1,B+1):
            if (i,j)==(0,B): continue
            k=j-i; d=np.linalg.norm(P[:,j]-P[:,i],axis=1)
            di=np.abs(cell[:,j,0]-cell[:,i,0]); dj=np.abs(cell[:,j,1]-cell[:,i,1])
            key=(di*m+dj)*nb**k
            for t in range(k): key=key+b[:,i+t]*nb**(k-1-t)
            S.setdefault(k,np.zeros(m*m*nb**k)); N.setdefault(k,np.zeros(m*m*nb**k))
            S[k]+=np.bincount(key,d,m*m*nb**k); N[k]+=np.bincount(key,minlength=m*m*nb**k)
# E[|d| | offset, bins] * P(bins)  ~ but we only need, per tuple, sum over path edges of E[|d| | cells, bins]; use conditional means
Tm={k:np.where(N[k]>0,S[k]/np.maximum(N[k],1),0.0) for k in S}
P,cell,b=draw(2_000_000)
M=len(P); best=np.full(M,np.inf); choice=np.zeros(M,int)
for oi,o in enumerate(ORDS):
    path=(0,)+o+(B,); est=np.zeros(M)
    for t in range(B):
        i,j=sorted((path[t],path[t+1])); k=j-i
        di=np.abs(cell[:,j,0]-cell[:,i,0]); dj=np.abs(cell[:,j,1]-cell[:,i,1]); key=(di*m+dj)*nb**k
        for s in range(k): key=key+b[:,i+s]*nb**(k-1-s)
        est+=Tm[k][key]
    upd=est<best; best[upd]=est[upd]; choice[upd]=oi
cost=np.zeros(M); ideal=np.full(M,np.inf)
for oi,o in enumerate(ORDS):
    path=(0,)+o+(B,); c=sum(np.linalg.norm(P[:,path[t+1]]-P[:,path[t]],axis=1) for t in range(B))
    cost[choice==oi]=c[choice==oi]; ideal=np.minimum(ideal,c)
print("B=%d a=%.2f m=%d bins=%s | rule %.5f +- %.5f | ideal %.5f"%(B,a,m,sys.argv[4],cost.mean()/B,cost.std()/np.sqrt(M)/B,ideal.mean()/B),flush=True)
