# direct.py -- direct enumeration for a small table (float), written without the programs A2 and B2:
#   pi_c by listing the counts of the shells; Phi(s) by listing all 4^(regions) count vectors; lens volumes by numerical integration of
#   the slices (not by the lens formula); Pair by Gauss-Legendre between all break points.
#   H at a triangle from the law of (sigma(D_1), sigma(D_2), sigma(D_3)) by inclusion and exclusion (no survival form), with union
#   volumes from a grid count in the plane of the triangle.
import sys, math, itertools
import numpy as np
from scipy import integrate
def rd(fn):
    t={}
    for l in open(fn):
        p=l.split()
        if not p or p[0][0]=='#': continue
        if p[0]=='K': K=int(p[1])
        elif p[0]=='RHO20': rho=[0.0]+[int(x)/20 for x in p[1:]]
        else: t[tuple(map(int,p[:3]))]=int(p[3])/1000
    return K,rho,t
K,rho,f=rd(sys.argv[1]); top=K+1; F=max(f.values()); om=4*math.pi/3
def sigma(d):
    for k in range(1,K+1):
        if d<=rho[k]: return k
    return top
def po(v,n): return math.exp(-v)*v**n/math.factorial(n) if n<3 else 1-math.exp(-v)*(1+v+v*v/2)
def cl(lst): s=sorted(lst)[:3]; s+= [top]*(3-len(s)); return tuple(s)
def pis():
    pi={}
    v=[om*(rho[k]**3-rho[k-1]**3) for k in range(1,K+1)]
    for n in itertools.product(range(4),repeat=K):
        pr=1.0; lst=[]
        for k in range(K): pr*=po(v[k],n[k]); lst+=[k+1]*n[k]
        c=cl(lst); pi[c]=pi.get(c,0)+pr
    return pi
def lens_num(r1,r2,s):
    if r1==math.inf: return om*r2**3
    if r2==math.inf: return om*r1**3
    if r1==0 or r2==0: return 0.0
    g=lambda x: math.pi*max(min(r1*r1-x*x,r2*r2-(x-s)**2),0.0)
    lo=max(-r1,s-r2); hi=min(r1,s+r2)
    if hi<=lo: return 0.0
    pts=sorted(set([lo,hi]+([ (s*s+r1*r1-r2*r2)/(2*s) ] if s>0 else [])))
    pts=[p for p in pts if lo<=p<=hi]
    return sum(integrate.quad(g,pts[i],pts[i+1],epsabs=1e-13,epsrel=1e-13)[0] for i in range(len(pts)-1))
regs=[(a,b) for a in range(1,top+1) for b in range(1,top+1) if (a,b)!=(top,top)]
def Phi(s):
    R=rho+[math.inf]
    I={(a,b): lens_num(R[a],R[b],s) for a in range(0,top+1) for b in range(0,top+1) if (a,b)!=(top,top)}
    V=[I[(a,b)]-I[(a-1,b)]-I[(a,b-1)]+(I[(a-1,b-1)]) for (a,b) in regs]
    sg=sigma(s); tot=0.0
    for n in itertools.product(range(4),repeat=len(regs)):
        pr=1.0
        for v,k in zip(V,n):
            pr*=po(max(v,0.0),k)
            if pr==0: break
        if pr<1e-18: continue
        l0=[sg]; ly=[sg]
        for (a,b),k in zip(regs,n): l0+=[a]*k; ly+=[b]*k
        tot+=pr*max(f[cl(l0)]+f[cl(ly)]-s,0.0)
    return tot
def pair():
    brk=sorted(set([round(i*0.005,6) for i in range(0,int(round(2*F/0.005))+1)]))
    xs,ws=np.polynomial.legendre.leggauss(3); tot=0.0
    for i in range(len(brk)-1):
        a,b=brk[i],brk[i+1]
        for x,w in zip(xs,ws):
            s=(a+b)/2+(b-a)/2*x; tot+=w*(b-a)/2*2*math.pi*s*s*Phi(s)
    return tot
def union_grid(C,rr,G=1600):
    xmin=min(C[i][0]-rr[i] for i in range(3)); xmax=max(C[i][0]+rr[i] for i in range(3)); ymin=min(C[i][1]-rr[i] for i in range(3)); ymax=max(C[i][1]+rr[i] for i in range(3))
    xs=xmin+(np.arange(G)+0.5)*(xmax-xmin)/G; ys=ymin+(np.arange(G)+0.5)*(ymax-ymin)/G; X,Y=np.meshgrid(xs,ys)
    Z=None
    for i in range(3):
        z=np.sqrt(np.maximum(rr[i]**2-(X-C[i][0])**2-(Y-C[i][1])**2,0)); Z=z if Z is None else np.maximum(Z,z)
    return 2*Z.sum()*(xmax-xmin)*(ymax-ymin)/G/G
def Hpoint(a,b,c):
    # vertex 1: sides a, b; vertex 2: sides a, c; vertex 3: sides b, c
    cx=(b*b-c*c+a*a)/(2*a); cy=math.sqrt(b*b-cx*cx); C=[(0,0),(a,0),(cx,cy)]
    sides=[(a,b),(a,c),(b,c)]; Rv=[max(x) for x in sides]; mv=[sigma(r) for r in Rv]; edge={(0,1):a,(0,2):b,(1,2):c}
    R=rho+[math.inf]; cache={}
    def S(u):
        if max(u)>top: return 0.0
        rr=tuple(max(Rv[i],R[u[i]-1]) for i in range(3))
        if rr not in cache: cache[rr]=math.exp(-union_grid(C,rr))
        return cache[rr]
    H=0.0; law=0.0
    for t in itertools.product(*[range(mv[i],top+1) for i in range(3)]):
        p=sum((-1)**sum(e)*S(tuple(t[i]+e[i] for i in range(3))) for e in itertools.product((0,1),repeat=3))
        fc=[f[cl([sigma(sides[i][0]),sigma(sides[i][1]),t[i]])] for i in range(3)]
        g=max(min(fc[i]+fc[j]-edge[(i,j)] for (i,j) in edge),0.0); H+=p*g; law+=p
    return H,law,S(tuple(mv))
if sys.argv[2]=='A':
    pi=pis(); spf=sum(pi[c]*f[c] for c in pi); P=pair()
    print('sum pi = %.12f, 2 sum pi f = %.12f, Pair = %.9f, 2 sum pi f - Pair = %.9f'%(sum(pi.values()),2*spf,P,2*spf-P))
else:
    a,b,c=map(float,sys.argv[3:6]); H,law,S0=Hpoint(a,b,c); print('H(%g,%g,%g) = %.9g   (law sums to %.9g, P(closed) = %.9g)'%(a,b,c,H,law,S0))
