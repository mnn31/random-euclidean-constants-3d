# (1) Monte Carlo check of the bivariate formula J(al,be;s) = P(X>al, Y>be) (X = d2 of 0 in Pi u {y}, Y = d2 of y in Pi u {0});
#           (2) numerical check of my monotonicity claim: s -> J(al,be;s) nonincreasing except upward jumps at s = al, s = be.
import numpy as np
exec(open('lower_float.py').read().split("lam=float")[0])
rng=np.random.default_rng(5)
def mc(al,be,s,T=200000,Rb=3.0):
    y=np.array([s,0,0]); cnt=0
    for _ in range(T//2000):
        for _ in range(2000):
            n=rng.poisson(V*Rb**3); P=rng.normal(size=(n,3)); P/=np.linalg.norm(P,axis=1)[:,None]; P*=Rb*rng.random(n)[:,None]**(1/3)
            d0=np.sort(np.append(np.linalg.norm(P,axis=1),s))[:2]; dy=np.sort(np.append(np.linalg.norm(P-y,axis=1),s))[:2]
            cnt+= (d0[1]>al) and (dy[1]>be)
    return cnt/T
print("MC vs formula:")
for al,be,s in [(0.5,0.6,0.4),(0.5,0.6,0.55),(0.7,0.4,0.9),(0.3,0.3,0.2),(0.8,0.9,1.0),(0.6,0.6,0.6001)]:
    f=float(J(np.array(al),np.array(be),np.array(s)))
    m=mc(al,be,s,T=40000); print(f"  al={al} be={be} s={s}: formula {f:.4f}  MC {m:.4f} +- {np.sqrt(m*(1-m)/40000):.4f}")
bad=0; worst=0
for _ in range(3000):
    al,be=rng.random(2)*1.6
    s=np.linspace(1e-4,3.5,4001); Jv=J(np.full_like(s,al),np.full_like(s,be),s)
    d=np.diff(Jv); jump=(np.abs(s[1:]-al)<1e-3)|(np.abs(s[1:]-be)<1e-3)|(np.abs(s[:-1]-al)<1e-3)|(np.abs(s[:-1]-be)<1e-3)
    inc=d[~jump]; worst=max(worst,inc.max(initial=0))
    bad+= (inc>1e-13).any()
print(f"monotonicity: {bad} of 3000 random (al,be) show an increase away from s=al,be; max increase {worst:.2e}")
