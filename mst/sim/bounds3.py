"""FLOAT estimates for 3D (guide only). Rescale so the threshold is 1 and the intensity is t = r^3.
 U0 : Gilbert-type, kappa(r) <= P(left half-ball empty) = exp(-t 2pi/3)
 U1 : plus one move: take the right-half-ball point with the smallest x (first in a scan by x) and probe its ball
      left of the plane, outside the half-ball of o.  kappa <= e^{-t 2pi/3} W1(t).
 L0 : kappa(r) >= 1 - (RNG edges of length <= r per point) = 1 - (8/5)(1 - exp(-5 pi r^3/12)), and >= P(o isolated).
 L1 : combine with P(o in a component of size k)/k for k = 1, 2 (isolated points and isolated pairs)."""
import numpy as np
from scipy import integrate
def lens2(a,b,d):   # area of intersection of discs radius a,b at distance d
    if d>=a+b: return 0.0
    if d<=abs(a-b): return np.pi*min(a,b)**2
    A=a*a*np.arccos((d*d+a*a-b*b)/(2*d*a)); B=b*b*np.arccos((d*d+b*b-a*a)/(2*d*b))
    C=0.5*np.sqrt(max(0,(-d+a+b)*(d+a-b)*(d-a+b)*(d+a+b))); return A+B-C
def probe(x,rho):
    f=lambda s: np.pi*(1-(s-x)**2) - lens2(np.sqrt(max(0,1-(s-x)**2)),np.sqrt(max(0,1-s*s)),rho)
    return integrate.quad(f,x-1,0,limit=100)[0] if x<1 else 0.0
xs=np.linspace(0,1,61); 
tab={}
def Wfail(t):
    V=lambda x: np.pi*(x-x**3/3)
    tot=np.exp(-t*V(1.0))
    g=[]
    for x in xs:
        rm=np.sqrt(max(0,1-x*x)); rh=np.linspace(0,rm,41)
        vals=[2*np.pi*p*t*np.exp(-t*V(x))*np.exp(-t*tab[(x,p)]) for p in rh]
        g.append(np.trapezoid(vals,rh))
    return tot+np.trapezoid(g,xs)
for x in xs:
    rm=np.sqrt(max(0,1-x*x))
    for p in np.linspace(0,rm,41): tab[(x,p)]=probe(x,p)
rs=np.linspace(0,2.5,251); w=4*np.pi/3
U0=np.trapezoid(np.exp(-rs**3*w/2),rs)
U1=np.trapezoid([np.exp(-r**3*w/2)*Wfail(r**3) for r in rs],rs)
# lower: isolated point e^{-w t}; isolated pair: 1/2 * int over partner within 1 of P(no other point in union of 2 balls radius 1)
def Vu(d): return 2*w - np.pi*(4+d)*(2-d)**2/12
def iso2(t): return 0.5*integrate.quad(lambda d: 4*np.pi*d*d*t*np.exp(-t*Vu(d)),0,1)[0]
L0=np.trapezoid([max(1-1.6*(1-np.exp(-5*np.pi*r**3/12)), np.exp(-w*r**3)) for r in rs],rs)
L1=np.trapezoid([max(1-1.6*(1-np.exp(-5*np.pi*r**3/12)), np.exp(-w*r**3)+iso2(r**3)) for r in rs],rs)
print(f"U0 Gilbert-type {U0:.4f}   U1 one-move {U1:.4f}   L0 RNG/isolated {L0:.4f}   L1 +pairs {L1:.4f}   trivial lower d1/2 {0.5*0.893515/ w**(1/3):.4f}")
