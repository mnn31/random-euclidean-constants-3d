"""Float checks (not part of the proof): (1) formula (2) by scipy quadrature; (2) simulation of the charge itself."""
import numpy as np, sys
from math import gamma, pi
from scipy.integrate import quad
from scipy.spatial import cKDTree
K=4*pi/3; a=0.75
def g(k,v): return K*gamma(k/3+1)*(K+v)**(-(k+3)/3)
def lens(R2,d): s=1+R2; return pi*(s-d)**2*(d*d+2*d*s-3*(1-R2)**2)/(12*d)
def outside(R2,d): return K*R2**3-lens(R2,d)
def Lam(x):
    b=1-x/a; B=outside(b,1.0); m=1+x/(1-a)
    def f(s):
        c=b+(s-1)/a; A=outside(c,s); U=(s*s+1-c*c)/(2*s); J=min(1,max(0,(1+U)/2))
        return s*s*J*(g(4,A)-g(4,A+B))
    I=quad(f,1,m,limit=200,epsabs=1e-13)[0]
    return max(0.0,g(1,0)-g(1,B)-4*pi*I)
I=quad(Lam,0,a,limit=200,epsabs=1e-12)[0]
print("float formula (2): %.6f"%(g(1,0)/2+I/2))
if len(sys.argv)>1:
    L=float(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2]))
    n=rng.poisson(L**3); P=rng.random((n,3))*L; kd=cKDTree(P,boxsize=L)
    d,_=kd.query(P,k=2); r=d[:,1]
    h=np.empty(n)
    for i in range(n):
        idx=kd.query_ball_point(P[i], r[i]/(1-a)+1e-9)
        idx=[j for j in idx if j!=i]
        dv=P[idx]-P[i]; dv-=L*np.round(dv/L); dist=np.linalg.norm(dv,axis=1)
        h[i]=np.min(dist-a*r[idx])
    p=(a*r+h)/2
    print("simulated E p = %.4f (n=%d); E r/2 = %.4f"%(p.mean(),n,r.mean()/2))
