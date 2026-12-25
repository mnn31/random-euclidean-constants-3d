#!/usr/bin/env python3
"""Float check of single entries of the table Fbar against a direct numerical integration over the true cells
   (midpoint rule on the four edge variables, Gauss-Legendre on the bins, Gauss-Laguerre on the last bin).
   usage: fcheck.py GEOM lam NB E_1 .. E_{NB-1} tablefile  (edges times 1/lam)"""
import sys, math, itertools, random
import numpy as np
geom=sys.argv[1]; lam=float(sys.argv[2]); NB=int(sys.argv[3]); edges=[0.0]+[float(x)/lam for x in sys.argv[4:4+NB-1]]+[math.inf]; tab=sys.argv[4+NB-1]
f=open(tab); NC,NBt,DM,MSB,NMS=map(int,f.readline().split()); f.readline(); FT={}
for l in f:
    ab,code,v=l.split(); FT[(int(ab),int(code))]=float(v)
# cells in Cartesian coordinates: corner and two edge vectors
cells=[]
if geom[0]=='s':
    G=int(geom[1:]); w=math.sqrt(lam)/G
    for i in range(G):
        for j in range(G): cells.append(((i*w,j*w),(w,0.0),(0.0,w)))
else:
    side=math.sqrt(2*lam/(3*math.sqrt(3))); w=side/2
    d=[(math.cos(math.radians(120*r)),math.sin(math.radians(120*r))) for r in range(4)]
    for r in range(3):
        for i in range(2):
            for j in range(2):
                cells.append(((w*(i*d[r][0]+j*d[r+1][0]),w*(i*d[r][1]+j*d[r+1][1])),(w*d[r][0],w*d[r][1]),(w*d[r+1][0],w*d[r+1][1])))
# sanity: the cells have equal area lam/NC
for c in cells:
    ar=abs(c[1][0]*c[2][1]-c[1][1]*c[2][0]); assert abs(ar-lam/NC)<1e-12, (ar,lam/NC)
def lateral(A,B,M):
    u=(np.arange(M)+0.5)/M; S,T,S2,T2=np.meshgrid(u,u,u,u,indexing='ij')
    (oa,e1,e2),(ob,f1,f2)=cells[A],cells[B]
    X=oa[0]+S*e1[0]+T*e2[0]-ob[0]-S2*f1[0]-T2*f2[0]; Y=oa[1]+S*e1[1]+T*e2[1]-ob[1]-S2*f1[1]-T2*f2[1]
    return (X*X+Y*Y).ravel()
gx,gw=np.polynomial.legendre.leggauss(12); lx,lw=np.polynomial.laguerre.laggauss(24)
def binnodes(b):
    lo,hi=edges[b],edges[b+1]
    if math.isinf(hi): z=lo+lx/lam; wt=lw*math.exp(-lam*lo); return z,wt/wt.sum()
    z=0.5*(lo+hi)+0.5*(hi-lo)*gx; wt=gw*np.exp(-lam*z); return z,wt/wt.sum()
def exact1(A,B,word,M):
    r2=lateral(A,B,M); Z=np.zeros(1); W=np.ones(1)
    for b in word:
        z,wt=binnodes(b); Z=(Z[:,None]+z[None,:]).ravel(); W=(W[:,None]*wt[None,:]).ravel()
    tot=0.0
    for z,wt in zip(Z,W): tot+=wt*np.sqrt(r2+z*z).mean()
    return tot
def exact(A,B,word):
    a=exact1(A,B,word,16); b=exact1(A,B,word,32); return (4*b-a)/3      # midpoint rule, extrapolated
random.seed(7); worst=1e9; best=-1e9; n=0
tests=[]
for it in range(10):
    A=random.randrange(NC); B=random.randrange(NC); l=random.choice([1,1,2]); word=[random.randrange(NB) for _ in range(l)]
    tests.append((A,B,word))
tests+= [(0,0,[0]),(0,0,[NB-1]),(0,NC-1,[0]),(3,7 % NC,[NB-1,NB-1])]
for A,B,word in tests:
    cnt=[0]*NB
    for b in word: cnt[b]+=1
    code=0
    for b in reversed(range(NB)): code=code*MSB+cnt[b]
    t=FT[(A*NC+B,code)]; e=exact(A,B,word); d=t-e; worst=min(worst,d); best=max(best,d); n+=1
    if n<=6 or d<0: print("cells %2d %2d bins %s: table %.7f  direct %.7f  table - direct %+.2e"%(A,B,word,t,e,d))
print("%d entries: table - direct between %+.2e and %+.2e"%(n,worst,best))
