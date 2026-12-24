"""Float estimate of the 3D rule-R1 saving: proposals (2D integral, exact) and an upper bound on the rejected part
(Bonferroni lower bound on the extra empty volume), by Monte Carlo over z. Guide only."""
import numpy as np
from math import gamma, pi
rng=np.random.default_rng(1)
w=4*pi/3
J=lambda d: np.where(d<2, pi*(4+d)*(2-d)**2/12, 0.0)          # |B(0,1) n B(d e,1)|
def sigma(t,th):
    c=np.cos(th+pi/3); fs=1+t-np.sqrt(np.maximum(1+t*t-2*t*c,0))
    return np.where(th<2*pi/3, fs, 0.0)
# proposals: 8 pi^2 Gamma(7/3)/3 int t^2 sin(th) sigma a^{-7/3}, a = 2w - J(t), cos th <= t/2
N=2000; t=(np.arange(N)+.5)/N; th=(np.arange(N)+.5)/N*pi; T,TH=np.meshgrid(t,th,indexing='ij')
a=2*w-J(T); m=(np.cos(TH)<=T/2)
f=np.where(m, T**2*np.sin(TH)*sigma(T,TH)*a**(-7/3),0)
Sp=8*pi**2*gamma(7/3)/3*f.sum()*(1/N)*(pi/N)
print("proposal saving",Sp)
# rejection bound by MC: sample (t,th) from grid weights, z uniform in box [-1,2]x[-2,2]x[0,2] (doubled for z3<0)
M=4_000_000
idx=rng.choice(f.size,M,p=(f/f.sum()).ravel()); Tt=T.ravel()[idx]; Th=TH.ravel()[idx]
y2=np.array([1.0,0,0]); y1=np.stack([Tt*np.cos(Th),Tt*np.sin(Th),0*Tt],1)
lo=np.array([0.0,-1,0]); hi=np.array([2.0,1,1]); vol=np.prod(hi-lo)*2
z=lo+rng.random((M,3))*(hi-lo)
d0=np.linalg.norm(z,axis=1); d1=np.linalg.norm(z-y1,axis=1); d2=np.linalg.norm(z-y2,axis=1)
inZ=(d2>Tt)&(d2<1)&(d0>=1)&(d1>=1)
aa=2*w-J(Tt)
ex2=np.maximum(w-J(np.ones(M))-J(np.linalg.norm(y1-y2,axis=1)),0)     # |B2 \ (B0 u B1)| lower bound
exz=np.maximum(w-J(d0)-J(d1)-J(d2),0)
U=aa+ex2+exz
g=np.where(inZ, U**(-10/3),0)*vol
# ratio of rejected integrand to proposal integrand: Gamma(10/3) / Gamma(7/3) * a^{7/3} * g
ratio=gamma(10/3)/gamma(7/3)*aa**(7/3)*g
print("rejected saving upper bound (Bonferroni)",Sp*ratio.mean(),"+-",Sp*ratio.std()/np.sqrt(M))
print("fraction of z-samples in Z",inZ.mean())
