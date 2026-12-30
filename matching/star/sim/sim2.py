# Fresh simulation for the 3D matching lower bound: the vertex rule p = (a r + h)/2 (Eriksson's rule in 3D), its capped
# form min(p, (1+b0) r/2) (Tiruviluamala), three ways to bound its mean (exact, first moment with the nearest point exact,
# first moment + star at the second nearest point), and the blossom term on single-linkage triples (Tiruviluamala).
# Poisson-like sample: n uniform points on a torus of volume n.  Output: one line of sums per run and value of a.
import numpy as np, sys, json
from scipy.spatial import cKDTree
n=int(sys.argv[1]); seed=int(sys.argv[2]); AS=[float(s) for s in sys.argv[3].split(',')]
DX=0.005; XMAX=0.60
rng=np.random.default_rng(seed); L=n**(1/3); P=rng.random((n,3))*L; tree=cKDTree(P,boxsize=L)
def neigh(idx,k):
    d,j=tree.query(P[idx],k=k+1,workers=4); return d[:,1:],j[:,1:]
K0=96; D,J=neigh(np.arange(n),K0); r=D[:,0].copy()
out={}
for a in AS:
    xmax=min(a,XMAX); m=1+xmax/(1-a); nb=int(round(xmax/DX))
    GE=np.zeros(nb+1); GW=np.zeros(nb+1); GN=np.zeros(nb+1); GS=np.zeros(nb+1)   # difference arrays over the bins of x
    tmin=np.empty(n)
    todo=np.arange(n); k=K0; Dk,Jk=D,J
    while len(todo):
        ok=Dk[:,-1]>=m*r[todo]
        if k>=n-1: ok[:]=True
        idx=todo[ok]; d=Dk[ok]; j=Jk[ok]
        if len(idx):
            rv=r[idx][:,None]; t=(d-a*r[j])/rv-(1-a)           # level at which the neighbour becomes bad
            t=np.maximum(t,0.0); ty=t[:,0]; tq=t[:,1]; tm=t.min(axis=1); tmin[idx]=tm
            w=r[idx]
            def add(G,lo,hi,wt):                                 # weight wt on the levels x in [lo, hi), cut at xmax
                lo=np.minimum(lo,xmax); hi=np.minimum(hi,xmax); s=hi>lo
                # exact integration over bins: use cumulative of piecewise constant indicator via bin fractions
                a0=lo[s]/DX; a1=hi[s]/DX; ww=wt[s]
                i0=np.floor(a0).astype(int); i1=np.floor(a1).astype(int); i1=np.minimum(i1,nb-1); i0=np.minimum(i0,nb-1)
                # bin i gets ww * (length of [lo,hi) inside bin i)/DX
                same=i0==i1
                np.add.at(G,i0[same],ww[same]*(a1[same]-a0[same]))
                ns=~same
                np.add.at(G,i0[ns],ww[ns]*(i0[ns]+1-a0[ns])); np.add.at(G,i1[ns],ww[ns]*(a1[ns]-i1[ns]))
                # full bins strictly between: difference array in a second pass
                np.add.at(FD,i0[ns]+1,ww[ns]); np.add.at(FD,i1[ns],-ww[ns])
            for name in 'EWNS':
                FD=np.zeros(nb+2)
                if name=='E': G=GE; add(G,np.zeros(len(idx)),tm,w)
                if name=='W': G=GW; add(G,np.zeros(len(idx)),ty,w)
                if name=='N':
                    G=GN; lo=t[:,1:].ravel(); hi=np.repeat(ty,t.shape[1]-1); add(G,lo,hi,np.repeat(w,t.shape[1]-1))
                if name=='S':
                    G=GS; lo=np.maximum(t[:,2:],tq[:,None]).ravel(); hi=np.repeat(ty,t.shape[1]-2); add(G,lo,hi,np.repeat(w,t.shape[1]-2))
                G[:nb+1]+=np.cumsum(FD)[:nb+1]
        todo=todo[~ok]
        if len(todo): k=min(4*k,n-1); Dk,Jk=neigh(todo,k)
    # blossoms on single-linkage triples, for a list of caps b0
    cand=np.sort(np.stack([np.arange(n),J[:,0],J[:,1]],axis=1),axis=1); cand=np.unique(cand,axis=0)
    def dist(u,v):
        dd=np.abs(P[u]-P[v]); dd=np.minimum(dd,L-dd); return np.sqrt((dd*dd).sum(axis=1))
    A,B,C=cand[:,0],cand[:,1],cand[:,2]; dAB,dAC,dBC=dist(A,B),dist(A,C),dist(B,C)
    dint=np.median(np.stack([dAB,dAC,dBC]),axis=0)
    def rout(u,o1,o2):                                           # nearest point of u outside the triple: among its first 3 neighbours
        jj=J[u,:3]; dd=D[u,:3]; msk=(jj!=o1[:,None])&(jj!=o2[:,None]); first=np.argmax(msk,axis=1); return dd[np.arange(len(u)),first]
    RA,RB,RC=rout(A,B,C),rout(B,A,C),rout(C,A,B); Rout=np.minimum(np.minimum(RA,RB),RC); sl=dint<Rout
    A,B,C,RA,RB,RC=A[sl],B[sl],C[sl],RA[sl],RB[sl],RC[sl]
    # disjointness check
    allv=np.concatenate([A,B,C]); assert len(np.unique(allv))==len(allv)
    B0=np.arange(0.0,xmax+1e-9,0.02); bl=[]; bl2=[]
    for b0 in B0:
        y=0.5*r*(1+np.minimum(tmin,b0))
        def phi(d,ru): return np.minimum(0.5*d,np.maximum(0.5*(1-b0)*d,0.5*(1-a)*d+0.5*a*ru))
        z=np.minimum(np.minimum(phi(RA,r[A])-y[A],phi(RB,r[B])-y[B]),phi(RC,r[C])-y[C]); bl.append(float(np.maximum(z,0).sum()))
        # the same with the upper bound Y_z in place of y at the third vertex (the one not on the shortest edge)
        T3=np.stack([A,B,C],axis=1); dd=np.stack([dBC[sl],dAC[sl],dAB[sl]],axis=1)      # distance opposite to each vertex
        third=np.argmax(dd==dd.min(axis=1)[:,None],axis=1)                              # vertex opposite to the shortest edge
        rr=dd.min(axis=1); ss=np.median(dd,axis=1)
        Yz=np.minimum(0.5*(1+a)*ss-0.5*a*rr,0.5*(1+b0)*ss)
        yy=np.stack([y[A],y[B],y[C]],axis=1); yy[np.arange(len(A)),third]=Yz
        z2=np.minimum(np.minimum(phi(RA,r[A])-yy[:,0],phi(RB,r[B])-yy[:,1]),phi(RC,r[C])-yy[:,2]); bl2.append(float(np.maximum(z2,0).sum()))
    out[str(a)]=dict(GE=GE[:nb].tolist(),GW=GW[:nb].tolist(),GN=GN[:nb].tolist(),GS=GS[:nb].tolist(),bl=bl,bl2=bl2,ntri=int(sl.sum()),xmax=xmax)
out['n']=n; out['sum_r']=float(r.sum()); out['seed']=seed
print(json.dumps(out))
