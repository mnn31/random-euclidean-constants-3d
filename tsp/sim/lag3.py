# Float feasibility for beta_TSP(3) lower bounds (Poisson intensity 1 on a torus).
# Degree-2 Lagrangian: tour = 2 sum u_x + sum_{e in T} z_e,  z_xy = |xy| - u_x - u_y,
#   sum_{e in T} z_e >= (1/2) sum_x A(x),  A(x) = sum of the two smallest z_xy.  Valid for any real potentials u.
import numpy as np, sys
from math import gamma, pi
from scipy.spatial import cKDTree
c=4*pi/3
Ed=lambda k: gamma(k+1/3)/gamma(k)/c**(1/3)
print("E d1 %.6f  E d2 %.6f  E d3 %.6f   (d1+d2)/2 = %.6f"%(Ed(1),Ed(2),Ed(3),(Ed(1)+Ed(2))/2))
rng=np.random.default_rng(1); Lb=float(sys.argv[1]) if len(sys.argv)>1 else 40
N=rng.poisson(Lb**3); P=rng.random((N,3))*Lb; T=cKDTree(P,boxsize=Lb); K=int(sys.argv[2]) if len(sys.argv)>2 else 24
D,I=T.query(P,k=K+1); D=D[:,1:]; I=I[:,1:]
def bound(kap,cc,k):
    u=kap*D[:,k-1]+cc
    z=D-u[:,None]-u[I]
    z.sort(axis=1); A=z[:,0]+z[:,1]
    return (2*u+A/2).mean()
from scipy.optimize import minimize
for k in (1,2,3,4,6):
    r=minimize(lambda v: -bound(v[0],v[1],k),[0.3,0.0],method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-7))
    print("  u = kap d_%d + c: best %.5f at kap %.4f c %.4f"%(k,-r.fun,*r.x))
def bound2(a,b,cc):
    u=a*D[:,1]+b*D[:,2]+cc; z=D-u[:,None]-u[I]; z.sort(axis=1); return (2*u+(z[:,0]+z[:,1])/2).mean()
r=minimize(lambda v: -bound2(*v),[0.3,0.2,0.0],method='Nelder-Mead'); print("  u = a d2 + b d3 + c: best %.5f at"%(-r.fun),r.x)

def pairb(kap,cc,k):
    u=kap*D[:,k-1]+cc; pen=np.clip(u[:,None]+u[I]-D,0,None).sum(1)
    return (2*u-pen/2).mean()
for k in (1,2,3):
    r=minimize(lambda v: -pairb(v[0],v[1],k),[0.3,0.0],method='Nelder-Mead'); print("  UNCONSTRAINED pair penalty, u = kap d_%d + c: %.5f at kap %.4f c %.4f"%(k,-r.fun,*r.x))
