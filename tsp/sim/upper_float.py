# FLOAT reference for f(a) = E sqrt(X^2+Y^2+Z^2), X,Y triangular on [-a,a], Z ~ Exp(rate a^2)
# (a) mpmath: closed form in z, E_Z sqrt(r^2+Z^2) = (pi r/2)(H_1(lam r) - Y_1(lam r)), lam = a^2, then 2D quad.
# (b) prototype of my trilinear (separately convex) UPPER scheme in float, to choose the grid.
import numpy as np, sys, mpmath as mp
mp.mp.dps=20
a=mp.mpf(sys.argv[1]) if len(sys.argv)>1 else mp.mpf('1.455'); lam=a*a
def kap(r):
    if r==0: return 1/lam
    return mp.pi*r/2*(mp.struveh(1,lam*r)-mp.bessely(1,lam*r))
# check kap against direct quad at one r
r0=mp.mpf('0.7'); print("kap check", kap(r0), mp.quad(lambda z: lam*mp.e**(-lam*z)*mp.sqrt(r0**2+z**2),[0,1,5,mp.inf]))
f=mp.quad(lambda x,y: 4*(a-x)*(a-y)/a**4*kap(mp.sqrt(x*x+y*y)),[0,a/2,a],[0,a/2,a])
print("f(a) mpmath =", mp.nstr(f,12))
