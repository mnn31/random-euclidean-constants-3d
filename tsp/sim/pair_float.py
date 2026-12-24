# Float evaluation of the pair-penalty Lagrangian lower bound with u = lam d2 + c (c < 0), from the formula:
# B = 2 lam E d2 + 2c - (1/2) int 4 pi s^2 Ephi(s) ds,  Ephi(s) = E (lam (X+Y) - kappa)_+, kappa = s - 2c > 0,
# X = d2(0) in Pi u {y}, Y = d2(y) in Pi u {0}, |y| = s.
# Ephi = 2 lam int_{q}^inf e^{-V a^3} da + lam int_0^q P(X>a, Y>q-a) da,  q = kappa/lam (> s, so P(X>a) = e^{-Va^3} there)
import numpy as np, sys
from math import pi, gamma
from scipy import integrate, special
V=4*pi/3
def lens(a,b,s):
    if s>=a+b: return 0.0
    if s<=abs(a-b): return V*min(a,b)**3
    return pi*(a+b-s)**2*(s*s+2*s*(a+b)-3*(a-b)**2)/(12*s)
def joint(a,b,s):
    A=V*a**3; B=V*b**3; m=lens(a,b,s); p0=np.exp(-(A+B-m)); ea=s<a; eb=s<b
    if ea and eb: return p0
    if ea: return p0*(1+B-m)
    if eb: return p0*(1+A-m)
    return p0*(1+(A-m)+(B-m)+(A-m)*(B-m)+m)
def tailint(q): return V**(-1/3)/3*special.gammaincc(1/3,V*q**3)*gamma(1/3)
def Ephi(s,lam,c):
    q=(s-2*c)/lam
    pts=sorted(set([x for x in (s,q-s) if 0<x<q]))
    return 2*lam*tailint(q)+lam*integrate.quad(lambda a: joint(a,q-a,s),0,q,points=pts or None,limit=200,epsabs=1e-13)[0]
def B(lam,c):
    Ed2=gamma(7/3)/V**(1/3)
    P=integrate.quad(lambda s: 4*pi*s*s*Ephi(s,lam,c),0,6,limit=400,epsabs=1e-12)[0]
    return 2*lam*Ed2+2*c-P/2
if __name__=="__main__":
    print("lam 0.598 c -0.0464: %.6f"%B(0.598,-0.0464))
    from scipy.optimize import minimize
    r=minimize(lambda v: -B(*v),[0.598,-0.0464],method='Nelder-Mead',options=dict(xatol=1e-5,fatol=1e-9))
    print("optimum %.7f at lam %.5f c %.5f"%(-r.fun,*r.x))
