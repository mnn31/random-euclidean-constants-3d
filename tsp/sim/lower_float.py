# FLOAT evaluation of the pair-penalty Lagrangian lower bound
#   B = 2 lam E d2 + 2c - P/2,  P = P1 + P2,
#   P1 = 8 pi lam int_{t >= -2c/lam} e^{-V t^3} (lam t + 2c)^3/3 dt,
#   P2 = lam^2 int int_{al,be >= 0, s >= 0} 4 pi s^2 J(al, be; s) dal dbe,  s = lam (al+be) + 2c   [change of variables (s,al)->(al,be)]
import numpy as np, sys
from math import pi, gamma
from scipy.integrate import quad
V=4*pi/3
def lens(a,b,s):
    a,b,s=np.broadcast_arrays(a,b,s); out=np.zeros(a.shape)
    full=s<=np.abs(a-b); out[full]=V*np.minimum(a,b)[full]**3
    m=(~full)&(s<a+b); x,y,d=a[m],b[m],s[m]
    out[m]=pi*(x+y-d)**2*(d*d+2*d*(x+y)-3*(x-y)**2)/(12*d); return out
def J(a,b,s):
    A=V*a**3; B=V*b**3; m=lens(a,b,s); p0=np.exp(-(A+B-m))
    ia=s<a; ib=s<b
    return np.where(ia&ib,p0, np.where(ia,p0*(1+B-m), np.where(ib,p0*(1+A-m), p0*((1+A-m)*(1+B-m)+m))))
lam=float(sys.argv[1]) if len(sys.argv)>1 else 0.5978; c=float(sys.argv[2]) if len(sys.argv)>2 else -0.0465
Ed2=gamma(7/3)*V**(-1/3)
P1=8*pi*lam*quad(lambda t: np.exp(-V*t**3)*(lam*t+2*c)**3/3, -2*c/lam, 10, epsabs=1e-14, epsrel=1e-13)[0]
def P2_mid(N,R=2.6):
    h=R/N; g=(np.arange(N)+0.5)*h; AL,BE=np.meshgrid(g,g,indexing='ij'); S=lam*(AL+BE)+2*c
    val=np.where(S>0,4*pi*S**2*J(AL,BE,np.maximum(S,1e-300)),0); return lam**2*val.sum()*h*h
for N in (500,1000,2000):
    P2=P2_mid(N); print(f"N={N}: P1={P1:.7f} P2(mid)={P2:.7f}  B={2*lam*Ed2+2*c-(P1+P2)/2:.7f}")
