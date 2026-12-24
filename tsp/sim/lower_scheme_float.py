# FLOAT prototype of my rigorous cell scheme for P2 (to choose the grid). Not a certificate.
# Cell [a0,a1]x[b0,b1] in the (al,be) plane, s = lam(al+be)+2c in [s_lo, s_hi].
# J(al,be;s) <= J(a0,b0;s) (monotone in al, be at fixed s); in s, J(a0,b0;.) is nonincreasing except upward jumps at s=a0, s=b0
#   => J <= max( J(a0,b0;s_lo), J(a0,b0;a0+) [if a0 in (s_lo,s_hi]], J(a0,b0;b0+) [if b0 in (s_lo,s_hi]] ).
# Weight: lam^2 * 4 pi * int_cell s^2 (exact, cell clipped to nothing; cells with s_hi<=0 dropped).
import numpy as np, sys
exec(open('lower_float.py').read().split("lam=float")[0])
lam=0.5978; c=-0.0465
Ed2=gamma(7/3)*V**(-1/3)
P1=8*pi*lam*quad(lambda t: np.exp(-V*t**3)*(lam*t+2*c)**3/3, -2*c/lam, 10, epsabs=1e-14, epsrel=1e-13)[0]
def Jcase(a,b,s,ia,ib):          # J with the case forced (ia: "s<a", ib: "s<b")
    A=V*a**3; B=V*b**3; m=lens(a,b,s); p0=np.exp(-(A+B-m))
    return np.where(ia&ib,p0, np.where(ia,p0*(1+B-m), np.where(ib,p0*(1+A-m), p0*((1+A-m)*(1+B-m)+m))))
def P2_upper(N,R=2.4):
    h=R/N; g=np.arange(N)*h; A0,B0=np.meshgrid(g,g,indexing='ij'); A1=A0+h; B1=B0+h
    slo=lam*(A0+B0)+2*c; shi=lam*(A1+B1)+2*c
    keep=shi>0; slo_c=np.maximum(slo,1e-12)
    j=Jcase(A0,B0,slo_c,slo_c<A0,slo_c<B0)
    ja=np.where((A0>slo)&(A0<=shi), Jcase(A0,B0,np.maximum(A0,1e-12),np.zeros_like(A0,bool),A0<B0), 0)   # just after s passes a0
    jb=np.where((B0>slo)&(B0<=shi), Jcase(A0,B0,np.maximum(B0,1e-12),B0<A0,np.zeros_like(A0,bool)), 0)
    jm=np.maximum(j,np.maximum(ja,jb))
    sbar=lam*(A0+B0+h)+2*c; s2=sbar**2+lam**2*h*h/6          # exact mean of s^2 on the cell
    w=np.where(keep, np.where(slo>=0, s2, shi**2), 0)          # cells crossing s=0: bound by s_hi^2
    return lam**2*4*pi*np.sum(w*jm)*h*h
for N in (1000,2000,4000):
    P2=P2_upper(N); print(f"N={N}: P2_upper={P2:.6f}  B_lower={2*lam*Ed2+2*c-(P1+P2)/2:.6f}",flush=True)
