#!/usr/bin/env python3
"""Reference for small settings (float, not a certificate), written separately from colcert.c.
   1. reads the table Fbar that colcert wrote (env DUMPF) and solves the finite problem of the note on the states that
      can be reached from the start states, in the plain form (5.1) with states before the decision;
   2. simulates the resulting rule on a Poisson column with the true geometry and true distances.
   usage: ref.py GEOM lam B DM NB E_1/T .. E_{NB-1}/T tablefile [npoints]     (bin edges as real numbers times 1/lam)
"""
import sys, math, random, itertools
import numpy as np

geom=sys.argv[1]; lam=float(sys.argv[2]); B=int(sys.argv[3]); DM=int(sys.argv[4]); NB=int(sys.argv[5])
edges=[0.0]+[float(x)/lam for x in sys.argv[6:6+NB-1]]+[math.inf]; tabfile=sys.argv[6+NB-1]; NPTS=int(sys.argv[7+NB-1]) if len(sys.argv)>7+NB-1 else 400000

# ---------- geometry (Cartesian), written from the description of the cells ----------
if geom[0]=='s':
    G=int(geom[1:]); NC=G*G; a=math.sqrt(lam); wc=a/G
    def sample():
        x=random.random()*a; y=random.random()*a
        return x,y,min(int(x/wc),G-1)*G+min(int(y/wc),G-1)
else:
    NC=12; side=math.sqrt(2*lam/(3*math.sqrt(3)))          # regular hexagon of area lam: area = (3 sqrt 3 / 2) side^2
    hw=side/2
    # the hexagon has centre 0 and a vertex on the positive x axis. Rhombus r (r = 0, 1, 2) has its 120 degree corner at
    # the centre and edges along the directions 120 r and 120 (r + 1) degrees; each is cut into 4 rhombi of edge side/2.
    dirs=[(math.cos(math.radians(120*r)),math.sin(math.radians(120*r))) for r in range(4)]
    def sample():
        while True:
            x=(2*random.random()-1)*side; y=(2*random.random()-1)*side*math.sqrt(3)/2
            # inside the hexagon?
            if abs(y)<=side*math.sqrt(3)/2 and math.sqrt(3)*abs(x)+abs(y)<=math.sqrt(3)*side: break
        ang=math.degrees(math.atan2(y,x))%360.0; r=min(int(ang//120),2)
        (ax,ay),(bx,by)=dirs[r],dirs[r+1]
        det=ax*by-ay*bx; s=(x*by-y*bx)/det; t=(ax*y-ay*x)/det          # (x,y) = s*dir_r + t*dir_{r+1}
        i=min(int(s/hw),1); j=min(int(t/hw),1)
        return x,y,r*4+i*2+j

# ---------- table ----------
f=open(tabfile); NCt,NBt,DMt,MSB,NMS=map(int,f.readline().split()); pbar=list(map(float,f.readline().split()))
assert (NCt,NBt,DMt)==(NC,NB,DM)
FT={}
for l in f:
    ab,code,v=l.split(); FT[(int(ab),int(code))]=float(v)
def Fbar(cA,cB,bins):
    cnt=[0]*NB
    for b in bins: cnt[b]+=1
    code=0
    for b in reversed(range(NB)): code=code*MSB+cnt[b]
    return FT[(cA*NC+cB,code)]
pb=[math.exp(-lam*edges[b])-(math.exp(-lam*edges[b+1]) if b<NB-1 else 0.0) for b in range(NB)]
assert all(abs(pb[b]-pbar[b])<1e-12 for b in range(NB)), (pb,pbar)

# ---------- states before the decision ----------
# s = (f, ((lag, cell) of the buffer, newest first), cell of the current point, bins (g_K, g_{K-1}, ...) as far as the largest lag)
def choices(s):
    f_,U,cc,bins=s
    if U[-1][0]==DM: return [len(U)-1]
    return list(range(len(U)))
def cost(s,k):
    f_,U,cc,bins=s; l,cu=U[k]
    lo,hi=min(f_,l),max(f_,l)          # gaps between the ranks K-hi and K-lo: g_{K-hi+1..K-lo} = bins[lo..hi-1]
    return Fbar(cc,cu,bins[lo:hi])
def step(s,k,d):
    f_,U,cc,bins=s; l,cu=U[k]; cn,bn=d
    U2=((0,cn),)+tuple((x+1,c) for i,(x,c) in enumerate(U) if i!=k)
    f2=l+1; L=max(f2,U2[-1][0])
    return (f2,U2,cu,((bn,)+bins)[:L])
starts=[]
for cells in itertools.product(range(NC),repeat=B+1):
    for bins in itertools.product(range(NB),repeat=B):
        starts.append((B,tuple((i,cells[i]) for i in range(B)),cells[B],bins))
ids={}; order=[]
for s in starts:
    if s not in ids: ids[s]=len(order); order.append(s)
D=[(c,b) for c in range(NC) for b in range(NB)]
succ=[]; costs=[]; i=0
while i<len(order):
    s=order[i]; i+=1; row=[]; crow=[]
    for k in choices(s):
        crow.append(cost(s,k)); nx=[]
        for d in D:
            t=step(s,k,d)
            if t not in ids: ids[t]=len(order); order.append(t)
            nx.append(ids[t])
        row.append(nx)
    succ.append(row); costs.append(crow)
NS=len(order); print("states reached from the start states:",NS,flush=True)
maxu=max(len(r) for r in succ)
SU=np.zeros((NS,maxu,len(D)),dtype=np.int32); CS=np.full((NS,maxu),np.inf)
for i in range(NS):
    for k in range(len(succ[i])): SU[i,k,:]=succ[i][k]; CS[i,k]=costs[i][k]
P=np.array([pb[b]/NC for (c,b) in D])
h=np.zeros(NS); g=0
for it in range(3000):
    q=CS+np.where(np.isfinite(CS),(h[SU]*P).sum(axis=2),0.0)
    t=q.min(axis=1); r=t-h; g=0.5*(r.min()+r.max()); h=t-t.min()
    if r.max()-r.min()<1e-10: break
print("finite problem, plain form: g = %.8f  (residual range %.1e, %d sweeps)"%(g,r.max()-r.min(),it+1),flush=True)
pol=q.argmin(axis=1)

# ---------- simulation of this rule with true distances ----------
random.seed(int(__import__("os").environ.get("SEED","12345")))
def newpoint(z):
    gap=random.expovariate(lam); x,y,c=sample()
    b=max(i for i in range(NB) if gap>=edges[i])
    return (x,y,z+gap),c,b
pts=[]; cells=[]; gbin=[]; z=0.0
for k in range(B+1):
    p,c,b=newpoint(z); z=p[2]; pts.append(p); cells.append(c); gbin.append(b)      # ranks 1..B+1 are indices 0..B; gbin[i] = bin of the gap below index i
cur=0; U=list(range(B,0,-1))        # newest first
tot=0.0; n=0; missing=0
for stepno in range(NPTS):
    K=len(pts)-1
    s=(K-cur,tuple((K-r,cells[r]) for r in U),cells[cur],None)
    L=max(s[0],s[1][-1][0]); bins=tuple(gbin[K-j] for j in range(L)); s=(s[0],s[1],s[2],bins)
    if s not in ids: missing+=1; break
    k=choices(s)[pol[ids[s]]]; u=U[k]
    tot+=math.dist(pts[cur],pts[u]); n+=1
    cur=u; U.pop(k)
    p,c,b=newpoint(z); z=p[2]; pts.append(p); cells.append(c); gbin.append(b); U.insert(0,len(pts)-1)
print("simulation: %d steps, mean edge length per point %.5f (states not in the reached set: %d); points per unit height / lam = %.4f"%(n,tot/n,missing,len(pts)/z/lam))
