# Float check of the buffer rule on a small instance (float, not a proof):
# (1) build the finite problem exactly as the proof text describes it, solve it by value iteration;
# (2) simulate the resulting policy on a real Poisson column and compare the average step length with g.
import numpy as np, sys, itertools
a=float(sys.argv[1]); G=int(sys.argv[2]); B=int(sys.argv[3]); DM=int(sys.argv[4]); edges=[float(x) for x in sys.argv[5].split(',')]
lam=a*a; w=a/G; E=[0.0]+[e/lam for e in edges]+[np.inf]; NB=len(E)-1
pb=[np.exp(-lam*E[b])-np.exp(-lam*E[b+1]) if np.isfinite(E[b+1]) else np.exp(-lam*E[b]) for b in range(NB)]
rng=np.random.default_rng(7); NS=400000
V=rng.uniform(size=(4,NS)); Uq=rng.uniform(size=(DM+1,NS))
def gapsample(b,i):   # inverse cdf of Exp(lam) conditioned on bin b, common random numbers in slot i
    lo=np.exp(-lam*E[b]); hi=np.exp(-lam*E[b+1]) if np.isfinite(E[b+1]) else 0.0
    return -np.log(lo-Uq[i]*(lo-hi))/lam
Fc={}
TAB={}
import os
if os.environ.get('TABLE'):
    for line in open(os.environ['TABLE']):
        v=line.split(); cnt=tuple(int(x) for x in v[:NB]); vals=[float(x) for x in v[NB:]]
        for c2 in range(G*G): TAB[(cnt,c2//G,c2%G)]=vals[c2]
def F(dx,dy,bins):
    key=(min(dx,dy),max(dx,dy),tuple(sorted(bins)))
    if TAB: return TAB[(tuple(bins.count(b) for b in range(NB)),dx,dy)]
    if key not in Fc:
        X=key[0]*w+w*(V[0]-V[1]); Y=key[1]*w+w*(V[2]-V[3]); Z=sum(gapsample(b,i) for i,b in enumerate(key[2]))
        Fc[key]=float(np.sqrt(X*X+Y*Y+Z*Z).mean())
    return Fc[key]
def off(c1,c2): return abs(c1//G-c2//G), abs(c1%G-c2%G)
# state: (U as sorted tuple of (lag, cell)), (f, cellc), bins tuple (bins[i] = bin of the gap below the rank of lag i)
def allowed(U):
    return [U[-1]] if U[-1][0]==DM else list(U)
def step(s,u,d):
    U,(f,cc),bins=s; cell,b=d
    U2=tuple(sorted([(0,cell)]+[(l+1,c) for (l,c) in U if (l,c)!=u])); f2=u[0]+1
    L=max(U2[-1][0],f2); bins2=((b,)+bins)[:L]
    return (U2,(f2,u[1]),bins2)
def cost(s,u):
    U,(f,cc),bins=s; lo,hi=min(f,u[0]),max(f,u[0]); return F(*off(cc,u[1]),bins[lo:hi])
data=[(c,b) for c in range(G*G) for b in range(NB)]; pd=np.array([pb[b]/G**2 for c,b in data])
# start states: c = rank 1, U = ranks 2..B+1, all cells and bins
idx={}; lst=[]
def add(s):
    if s not in idx: idx[s]=len(lst); lst.append(s)
    return idx[s]
for cells in itertools.product(range(G*G),repeat=B+1):
    for bins in itertools.product(range(NB),repeat=B):
        add((tuple(sorted((l,cells[l]) for l in range(B))),(B,cells[B]),bins))
nstart=len(lst); i=0; acts=[]
while i<len(lst):
    s=lst[i]; A=[]
    for u in allowed(s[0]): A.append((u,cost(s,u),np.array([add(step(s,u,d)) for d in data])))
    acts.append(A); i+=1
n=len(lst); print("states",n,"table entries",len(Fc),flush=True)
h=np.zeros(n)
for it in range(4000):
    hn=np.array([min(c+pd@h[nx] for (u,c,nx) in A) for A in acts]); dlt=hn-h; h=hn-hn.min()
    if dlt.max()-dlt.min()<1e-10: break
g=0.5*(dlt.max()+dlt.min()); print("value iteration: g = %.9f (span %.1e, %d sweeps), max h %.3f"%(g,dlt.max()-dlt.min(),it,h.max()),flush=True)
import os
if os.environ.get('HROUND'): h=np.round(h/float(os.environ['HROUND']))*float(os.environ['HROUND']); print('h rounded to multiples of',os.environ['HROUND'])
pol=[min(A,key=lambda t:t[1]+pd@h[t[2]])[0] for A in acts]
# inequality (5.1) with this h, float
gs=max(min(c+pd@h[nx] for (u,c,nx) in A)-h[k] for k,A in enumerate(acts)); print("left side of (5.1), max over states: %.5f"%gs)
# direct simulation with real coordinates
rng2=np.random.default_rng(11); NSTEP=int(sys.argv[6]) if len(sys.argv)>6 else 1000000; M=NSTEP+B+5
gap=rng2.exponential(1/lam,M+1); S=np.cumsum(gap); xy=rng2.uniform(0,a,(M+1,2))   # index k-1 holds rank k
cellk=(np.floor(xy[:,0]/w).astype(int)*G+np.floor(xy[:,1]/w).astype(int)); bink=np.searchsorted(np.array(E[1:-1]),gap,side='right')
K=B+1; c=1; s=(tuple(sorted((K-r,int(cellk[r-1])) for r in range(2,B+2))),(B,int(cellk[0])),tuple(int(bink[K-1-i]) for i in range(B)))
tot=0.0; maxdisp=0; seen=set([1]); order_ok=True
for t in range(1,NSTEP+1):
    u=pol[idx[s]]; r=K-u[0]
    tot+=np.sqrt(((xy[r-1]-xy[c-1])**2).sum()+(S[r-1]-S[c-1])**2)
    if not (t+B-DM<=r<=t+B): order_ok=False
    c=r; s=step(s,u,(int(cellk[K]),int(bink[K]))); K+=1
print("simulation: average step %.5f over %d steps; displacement bound held: %s"%(tot/NSTEP,NSTEP,order_ok))
# plain order for comparison (B = 1 rule): mean distance of consecutive points
print("plain consecutive order: %.5f"%np.sqrt(((xy[1:]-xy[:-1])**2).sum(1)+gap[1:]**2).mean())
