# toyO.py -- FLOATS ONLY. Toy test of Theorem O (Theorem 7B.1 of the text) and of its condition (A).
# The line with intensity lam; test region W = [0, L]; level k(p) = k0 + k1 p. A point of W is served if another point
# of the process lies nearer than its level. P(S) by simulation against exp(-J), J = integral over W of lam exp(-mu(W_p)) dp.
# k1 > 0: the places of a lower level are [0, p), so mu(W_p) = lam (k(p) + max(0, k(p) - p)).
# k1 = 0 breaks (A): no place has a lower level, mu(W_p) = 2 lam k0 (the formula without the condition).
# Also the bound without any order, exp(-mean number of unserved points).
import sys, numpy as np
rng=np.random.default_rng(12345); N=2000000
def sim(lam,L,k0,k1):
    kmax=k0+abs(k1)*L; lo,hi=-kmax,L+kmax; mean=lam*(hi-lo); n=rng.poisson(mean,N); m=int(n.max())+1
    X=lo+(hi-lo)*rng.random((N,m)); X[np.arange(m)[None,:]>=n[:,None]]=np.inf; X.sort(axis=1)
    gl=np.full((N,m),np.inf); gl[:,1:]=X[:,1:]-X[:,:-1]; gr=np.full((N,m),np.inf); gr[:,:-1]=X[:,1:]-X[:,:-1]
    gap=np.fmin(gl,np.where(np.isfinite(gr),gr,np.inf)); gap[~np.isfinite(X)]=0
    inW=(X>=0)&(X<=L); uns=inW&(gap>=k0+k1*np.where(np.isfinite(X),X,0)); ok=~uns.any(axis=1); p=ok.mean(); return p,(p*(1-p)/N)**0.5,uns.sum()/N
def bound(lam,L,k0,k1,order=True):
    p=(np.arange(200000)+0.5)*L/200000; k=k0+k1*p
    if k1>0 and order: mu=lam*(k+np.maximum(0,k-p))
    elif k1<0 and order: mu=lam*(k+np.maximum(0,k-(L-p)))
    else: mu=2*lam*k
    return float(np.exp(-(lam*np.exp(-mu)).sum()*L/200000))
print("lam L k0 k1 | P(S) simulated | Theorem O | without order | mean number of unserved")
for (lam,L,k0,k1) in [(1,1,0.5,0.2),(1,3,0.4,0.1),(2,2,0.2,0.3),(0.5,4,1.0,-0.2),(3,1,0.3,0.05),(1,2,1.0,0.001),(1,0.9,1.0,0.0),(1,2,0.5,0.0),(3,1,0.3,0.0),(2,0.5,1.0,0.0)]:
    p,se,mu_=sim(lam,L,k0,k1); b=bound(lam,L,k0,k1); b0_=bound(lam,L,k0,k1,False)
    print("%.1f %.1f %.2f %6.3f | %.5f +- %.5f | %.5f %s | %.5f %s | %.5f"%(lam,L,k0,k1,p,se,b,"ABOVE" if b>p+4*se else "below",b0_,"ABOVE" if b0_>p+4*se else "below",mu_))
