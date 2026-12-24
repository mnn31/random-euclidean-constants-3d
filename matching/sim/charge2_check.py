# reproduce Eriksson's planar Lemma 3 value (a = 17/20, x <= 12/25) with the same float code shape, as a check of charge3_float.py.
import numpy as np
from math import pi, sqrt
def lens2(R1,R2,d):
    R1,R2,d=np.broadcast_arrays(np.asarray(R1,float),np.asarray(R2,float),np.asarray(d,float)); out=np.zeros(R1.shape)
    full=d<=np.abs(R1-R2); out[full]=pi*np.minimum(R1,R2)[full]**2
    m=(~full)&(d<R1+R2); x,y,s=R1[m],R2[m],d[m]
    al=np.arccos((s*s+x*x-y*y)/(2*s*x)); be=np.arccos((s*s+y*y-x*x)/(2*s*y))
    out[m]=x*x*(al-np.sin(2*al)/2)+y*y*(be-np.sin(2*be)/2); return out
def outside(s,c): return pi*c**2-lens2(1.0,c,s)
gr,gw=np.polynomial.legendre.leggauss(200)
def layer(a,x):
    b=1-x/a; m=1+x/(1-a); B=float(outside(1.0,b))
    s=1+(gr+1)/2*(m-1); ws=gw*(m-1)/2; c=b+(s-1)/a
    U=(s*s+1-c*c)/(2*s); J=1-np.arccos(np.clip(U,-1,1))/pi; A=outside(s,c)
    rmax=4.0; r=(gr+1)/2*rmax; wr=gw*rmax/2; dens=2*pi*r*np.exp(-pi*r*r)
    fail=2*pi*r**2*np.sum(ws*s*J*np.exp(-A[None,:]*r[:,None]**2),axis=1)
    return max(np.sum(wr*dens*r*(1-np.exp(-B*r*r))*(1-fail)),0.0)
a=17/20; X=12/25; xs=np.linspace(0,X,2001); v=np.trapezoid([layer(a,x) for x in xs],xs)
print(f"2D: 1/4 + v/2 = {0.25+v/2:.6f}   Eriksson certified 68848456021124329303/251658240000000000000 = {68848456021124329303/251658240000000000000:.6f}")
