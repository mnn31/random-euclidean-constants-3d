# tgeom.py: the volumes of geom.h computed another way (plain doubles): slices orthogonal to the axis y z, in which
# the balls about y and z and the lens are discs about one centre and the ball about x is one more disc; the areas
# are in closed form and the integral over the axis is done by scipy. Then: does every enclosure of tgeom hold them?
# usage: python tgeom.py path_to_tgeom [cases] [seed]      (TG_W=w: boxes of half width w, reference at a random triangle inside)
import sys, math, subprocess, numpy as np
from scipy.integrate import quad
def lens_area(R2,r2,h):
    if R2<=0 or r2<=0: return 0.0
    R=math.sqrt(R2); r=math.sqrt(r2)
    if h>=R+r: return 0.0
    if h<=abs(R-r): return math.pi*min(R2,r2)
    u1=(h*h+R2-r2)/(2*h*R); u2=(h*h+r2-R2)/(2*h*r)
    return R2*math.acos(max(-1,min(1,u1)))+r2*math.acos(max(-1,min(1,u2)))-0.5*math.sqrt(max(0.0,4*h*h*R2-(h*h+R2-r2)**2))
def vols(a,b,c,rho,r1,r2,r3):
    sx=(a*a+c*c-b*b)/(2*c); h=math.sqrt(max(a*a-sx*sx,0.0)); pos=lambda t: max(t,0.0)
    def parts(s):
        Ry=pos(r2*r2-s*s); Rz=pos(r3*r3-(c-s)**2); Rl=pos(min(rho*rho-s*s,rho*rho-(c-s)**2)); Rx=pos(r1*r1-(s-sx)**2)
        mn=min(Ry,Rz); mx=max(Ry,Rz)
        T=lens_area(mn,Rx,h); U=math.pi*mx+math.pi*Rx-lens_area(mx,Rx,h)
        Rin=min(mx,Rl); M=(math.pi*Rl-lens_area(Rl,Rx,h))-(math.pi*Rin-lens_area(Rin,Rx,h))
        return T,U,max(M,0.0)
    lo=min(-r2,c-r3,sx-r1,-rho)-1e-9; hi=max(r2,c+r3,sx+r1,c+rho)+1e-9
    br=sorted(set([-r2,r2,c-r3,c+r3,sx-r1,sx+r1,c-rho,rho,c/2,0.0,c,(c*c+r2*r2-r3*r3)/(2*c),(r2*r2-rho*rho+c*c)/(2*c),(c*c+rho*rho-r3*r3)/(2*c)]))   # ends of the discs and the places where two discs about the axis are equal
    out=[]
    for k in range(3):
        v,e=quad(lambda s: parts(s)[k],lo,hi,points=[t for t in br if lo<t<hi],limit=400,epsabs=1e-11,epsrel=1e-11); out.append(v)
    return out[0],out[1],out[2],out[1]+out[2]
exe=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 300; rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 1)
cases=[]
while len(cases)<n:
    a,b,c=sorted(rng.uniform(0.15,1.7,3))
    if c>=a+b-0.02: continue
    rho=b if rng.random()<0.7 else rng.uniform(0.6*c,1.5)
    if rho<=c/2+0.01: continue
    r=[rng.choice([0.0,rng.uniform(0.2,1.4),rng.choice([0.35,0.5,0.7,0.85,1.0,1.2,1.4])]) for _ in range(3)]
    q=lambda t: float(np.round(t*4096)/4096)        # exact doubles with few digits
    cases.append(tuple(q(t) for t in (a,b,c,rho,*r)))
inp=''.join(' '.join(repr(t) for t in cs)+'\n' for cs in cases)
import os
W=float(os.environ.get('TG_W','0'))
res=subprocess.run([exe],input=inp,capture_output=True,text=True).stdout.strip().split('\n')
def inside(cs):      # a random triangle inside the box of the case (rho moves with b if it was b)
    for _ in range(100):
        a,b,c=(cs[i]+rng.uniform(-W,W) for i in range(3)); rho=b if cs[3]==cs[1] else cs[3]+rng.uniform(-W,W)
        if a>0 and c<a+b and b<a+c and a<b+c and rho>c/2: return (a,b,c,rho)+cs[4:]
    return cs
bad=0; fail=0; wid=np.zeros(4); names=['intersection of three balls','union of three balls','lens minus balls','union with the lens']; worst=[0]*4
for cs,line in zip(cases,res):
    w=[float(t) for t in line.split()]; fail+=int(w[8]); ref=vols(*(inside(cs) if W>0 else cs))
    for k in range(4):
        lo,hi=w[2*k],w[2*k+1]; tol=1e-8
        if not (lo-tol<=ref[k]<=hi+tol): bad+=1; print("NOT INSIDE:",names[k],cs,lo,ref[k],hi)
        wid[k]+=hi-lo; worst[k]=max(worst[k],hi-lo)
print("cases",len(cases),"; values outside their enclosure:",bad,"; cases with an interval failure flag:",fail)
for k in range(4): print("  %-28s mean width %.2e, largest %.2e"%(names[k],wid[k]/len(cases),worst[k]))
