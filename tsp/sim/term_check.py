import sys, itertools, numpy as np
T=np.load(sys.argv[1]); F1lo,F1up,F2lo,F2up,Pf=T['F1lo'],T['F1up'],T['F2lo'],T['F2up'],T['Pf']; m=int(T['m']); a=float(T['a']); lam=a*a; NB=6
F1m=(F1lo+F1up)/2; F2m=(F2lo+F2up)/2
cnt={}
for c in itertools.product(range(m),repeat=4):
    k=(abs(c[1]-c[0]),abs(c[3]-c[2]),abs(c[2]-c[0]),abs(c[3]-c[1])); cnt[k]=cnt.get(k,0)+1
K=np.array(sorted(cnt)); w=np.array([cnt[tuple(k)] for k in K],float); W2=w[:,None]*w[None,:]
idx=[(K[:,i][:,None]*m+K[:,i][None,:]) for i in range(4)]
tt=np.zeros(4); tall=np.zeros(4)
for b1,b2,b3 in itertools.product(range(NB),repeat=3):
    parts=[F1lo[b1].ravel()[idx[0]]*Pf[b2]*Pf[b3],F1lo[b3].ravel()[idx[1]]*Pf[b1]*Pf[b2],F2up[b1,b2].ravel()[idx[2]]*Pf[b3],F2up[b2,b3].ravel()[idx[3]]*Pf[b1]]
    msk=(parts[0]+parts[1]-parts[2]-parts[3])>0
    mids=[F1m[b1].ravel()[idx[0]]*Pf[b2]*Pf[b3],F1m[b3].ravel()[idx[1]]*Pf[b1]*Pf[b2],F2m[b1,b2].ravel()[idx[2]]*Pf[b3],F2m[b2,b3].ravel()[idx[3]]*Pf[b1]]
    for i in range(4): tt[i]+=(W2*msk*mids[i]).sum(); tall[i]+=(W2*mids[i]).sum()
tt/=m**8; tall/=m**8
edges=np.array([0.12,0.3,0.6,1.0,1.8])/lam
rng=np.random.default_rng(int(sys.argv[2])); N=int(sys.argv[3]); S=np.zeros(4); S2=np.zeros(4); SA=np.zeros(4); n=0
while n<N:
    k=min(2_000_000,N-n); P=rng.random((k,4,2))*a; g=rng.exponential(1/lam,(k,3)); z=np.concatenate([np.zeros((k,1)),np.cumsum(g,1)],1)
    c=np.minimum((P/(a/m)).astype(int),m-1); b=np.searchsorted(edges,g,side='right'); b1,b2,b3=b.T
    d=lambda i,j: np.sqrt(((P[:,i]-P[:,j])**2).sum(1)+(z[:,i]-z[:,j])**2)
    ad=lambda i,j: (np.abs(c[:,i,0]-c[:,j,0]),np.abs(c[:,i,1]-c[:,j,1]))
    V=(F1lo[(b1,)+ad(0,1)]*Pf[b2]*Pf[b3]+F1lo[(b3,)+ad(2,3)]*Pf[b1]*Pf[b2]-F2up[(b1,b2)+ad(0,2)]*Pf[b3]-F2up[(b2,b3)+ad(1,3)]*Pf[b1]); A=V>0
    for i,(p,q) in enumerate([(0,1),(2,3),(0,2),(1,3)]):
        x=d(p,q); S[i]+=(x*A).sum(); S2[i]+=(x*x*A).sum(); SA[i]+=x.sum()
    n+=k
mu=S/n; se=np.sqrt(S2/n-mu**2)/np.sqrt(n)
for i,nm in enumerate(['|p0p1|','|p2p3|','|p0p2|','|p1p3|']): print(f"{nm}: tables(A) {tt[i]:.6f}  MC(A) {mu[i]:.6f}+-{se[i]:.6f}   tables(all) {tall[i]:.6f} MC(all) {SA[i]/n:.6f}")
