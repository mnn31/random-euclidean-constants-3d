# FLOAT: 3D analogue of Eriksson's Lemma 3 (two-ball first-moment exclusion), intensity 1.
#  E p = 1/2 E R + 1/2 int_0^a E[R 1{H > (1-a+x) R}] dx,  R = d1(0) with density 4 pi r^2 exp(-4 pi r^3/3).
#  P(H > (1-a+x)R | R=r) >= (1-e^{-B r^3}) (1 - int_1^m 4 pi r^3 s^2 J(s,c) e^{-A(s,c) r^3} ds),
#  b = 1-x/a, c = b+(s-1)/a, m = 1+x/(1-a), B = |B((1,0,0),b) \ B(0,1)|, A(s,c) = |B((s,0,0),c) \ B(0,1)|,
#  J(s,c) = (1+U)/2 with U = (s^2+1-c^2)/(2s)   (3D: cos(theta) is uniform on [-1,1]).
import numpy as np, sys
from math import pi, gamma
def lens(R1,R2,d):   # volume of B(0,R1) cap B(d e1,R2)
    R1,R2,d=np.broadcast_arrays(np.asarray(R1,float),np.asarray(R2,float),np.asarray(d,float)); out=np.zeros(R1.shape)
    full=d<=np.abs(R1-R2); out[full]=4*pi/3*np.minimum(R1,R2)[full]**3
    m=(~full)&(d<R1+R2); x,y,s=R1[m],R2[m],d[m]
    out[m]=pi*(x+y-s)**2*(s*s+2*s*y-3*y*y+2*s*x+6*x*y-3*x*x)/(12*s); return out
def outside(s,c): return 4*pi/3*c**3-lens(1.0,c,s)
gr,gw=np.polynomial.legendre.leggauss(200)
def layer(a,x,pointwise):
    b=1-x/a; m=1+x/(1-a) if a<1 else 50.0
    B=float(outside(1.0,b))
    s=1+(gr+1)/2*(m-1); ws=gw*(m-1)/2; c=b+(s-1)/a
    U=(s*s+1-c*c)/(2*s); J=(1+np.clip(U,-1,1))/2; A=outside(s,c)
    rmax=3.0; r=(gr+1)/2*rmax; wr=gw*rmax/2; dens=4*pi*r*r*np.exp(-4*pi*r**3/3)
    fail=4*pi*r**3*np.sum(ws*s*s*J*np.exp(-A[None,:]*r[:,None]**3),axis=1)
    lb=(1-np.exp(-B*r**3))*(1-fail)
    if pointwise: return np.sum(wr*dens*r*np.maximum(lb,0))
    return max(np.sum(wr*dens*r*lb),0.0)
ER=gamma(4/3)*(4*pi/3)**(-1/3)
for a in [float(t) for t in (sys.argv[1:] or [0.6,0.7,0.8,0.85,0.9,0.95])]:
    xs=np.linspace(0,a,401)[:-1]+a/800; dx=a/400
    v1=sum(layer(a,x,False) for x in xs)*dx; v2=sum(layer(a,x,True) for x in xs)*dx
    print(f"a={a:.3f}: certified-style  E p >= {ER/2+v1/2:.5f} (Eriksson [G]+ form)   {ER/2+v2/2:.5f} (pointwise-in-r max)")
