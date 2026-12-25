# Float check of single-gap table entries by Gauss-Legendre quadrature (not part of the proof).
import numpy as np, sys
a=1.6; G=int(sys.argv[1]); lam=a*a; w=a/G; edges=[0,0.4/lam,1.2/lam,np.inf]
xg,wg=np.polynomial.legendre.leggauss(40)
def piece(lo,hi): return 0.5*(hi-lo)*xg+0.5*(hi+lo), 0.5*(hi-lo)*wg
def tri():   # T = V - V' on [-1,1], density 1-|t|
    t1,w1=piece(-1,0); t2,w2=piece(0,1); t=np.concatenate([t1,t2]); ww=np.concatenate([w1*(1+t1),w2*(1-t2)]); return t,ww
t,tw=tri()
def gap(b):
    lo=edges[b]; hi=edges[b+1] if np.isfinite(edges[b+1]) else lo+40/lam; pts=[];wts=[]
    for k in range(60):
        z,wz=piece(lo+(hi-lo)*k/60,lo+(hi-lo)*(k+1)/60); pts.append(z); wts.append(wz*lam*np.exp(-lam*z))
    z=np.concatenate(pts); ww=np.concatenate(wts); return z,ww/ww.sum()
for (b,dx,dy) in [(2,3,3),(2,1,0),(0,2,2),(1,3,0),(2,0,0),(0,0,0)]:
    if dx>=G or dy>=G: continue
    z,zw=gap(b); X=dx*w+w*t; Y=dy*w+w*t
    R2=(X*X)[:,None]+(Y*Y)[None,:]; W2=tw[:,None]*tw[None,:]
    val=sum(zw[k]*(W2*np.sqrt(R2+z[k]**2)).sum() for k in range(len(z)))
    print("bin %d offset (%d,%d): quadrature %.8f"%(b,dx,dy,val))
