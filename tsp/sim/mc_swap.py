# Monte Carlo of E[G 1_A] for the set A chosen by swap_cert.py (same selection formula), to confirm
# that the certified lower bound sits below the truth.  Usage: python3 mc_swap.py tables.npz nblocks seed
import sys, numpy as np
T=np.load(sys.argv[1]); F1lo,F2up,Pf=T['F1lo'],T['F2up'],T['Pf']; a=float(T['a']); m=int(T['m']); lam=a*a
edges=np.array([0.12,0.3,0.6,1.0,1.8])/lam
rng=np.random.default_rng(int(sys.argv[3])); N=int(sys.argv[2]); tot=0.0; tot2=0.0; n=0; CH=2_000_000
while n<N:
    k=min(CH,N-n); P=rng.random((k,4,2))*a; g=rng.exponential(1/lam,(k,3))
    z=np.concatenate([np.zeros((k,1)),np.cumsum(g,1)],1)
    c=np.minimum((P/(a/m)).astype(int),m-1); b=np.searchsorted(edges,g,side='right')
    d=lambda i,j: np.sqrt(((P[:,i]-P[:,j])**2).sum(1)+(z[:,i]-z[:,j])**2)
    G=d(0,1)+d(2,3)-d(0,2)-d(1,3)
    ad=lambda i,j: (np.abs(c[:,i,0]-c[:,j,0]),np.abs(c[:,i,1]-c[:,j,1]))
    b1,b2,b3=b[:,0],b[:,1],b[:,2]
    V=(F1lo[(b1,)+ad(0,1)]*Pf[b2]*Pf[b3]+F1lo[(b3,)+ad(2,3)]*Pf[b1]*Pf[b2]-F2up[(b1,b2)+ad(0,2)]*Pf[b3]-F2up[(b2,b3)+ad(1,3)]*Pf[b1])
    x=G*(V>0); tot+=x.sum(); tot2+=(x*x).sum(); n+=k
mu=tot/n; se=np.sqrt(tot2/n-mu*mu)/np.sqrt(n); print(f"MC E[G 1_A] = {mu:.6f} +- {se:.6f}  ({n} blocks)")
