#!/usr/bin/env python3
"""ref.py -- slow reference for mcheck.c, written separately (states as tuples, a dictionary for h, no symmetry).
   python3 ref.py F.txt B DM a  E_1 lam  E_2 lam ... [--n points]   with F.txt written by  DUMPF=F.txt TABLEONLY=1 mcheck ...
   1. Monte Carlo values of some table entries F(d; bins) from the geometry itself (points uniform in hexagons
      found by rejection, gaps exponential and conditioned on their bins).
   2. The decision problem of section 6 by value iteration in floating point: its value g.
   3. A run of the rule on a random column: mean true edge length per point (must be <= g up to noise)."""
import sys, math, random, itertools
NRUN=400000
if '--n' in sys.argv: i=sys.argv.index('--n'); NRUN=int(float(sys.argv[i+1])); del sys.argv[i:i+2]
fn=sys.argv[1]; B=int(sys.argv[2]); DM=int(sys.argv[3]); a=float(sys.argv[4]); edges=[0.0]+[float(x) for x in sys.argv[5:]]
L=open(fn).read().split('\n')
NC,NB,DMt,ND=map(int,L[0].split()); assert DM<=DMt and NB==len(edges)
cm=list(map(int,L[1].split())); cells=[(cm[2*i],cm[2*i+1]) for i in range(NC)]
pq=list(map(float,L[2].split())); pbar=pq[:NB]; qbar=pq[NB]
F={}
for l in L[3:]:
    t=l.split()
    if t and t[0]=='F': F[(int(t[1]),int(t[2]),tuple(int(x) for x in t[3:3+NB]))]=float(t[-1])
lam=a*a; w=math.sqrt(2*math.sqrt(3)*a*a/(9*NC)); s3=math.sqrt(3)
edges=[e/lam for e in edges]+[math.inf]
rho=round((-3+math.sqrt(9+12*(NC-1)))/6); assert NC==3*rho*rho+3*rho+1
assert sorted(cells)==sorted((i,j) for i in range(-rho,rho+1) for j in range(-rho,rho+1) if i*i+i*j+j*j<=rho*rho)
def centre(m): return (w*1.5*m[0], w*(s3/2*m[0]+s3*m[1]))          # z(m) = w (m0 f0 + m1 f1)
NEI=[(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]
def hexpoint(rng):                                                    # uniform in the hexagon Hx, by rejection
    while True:
        x=rng.uniform(-w,w); y=rng.uniform(-w,w)
        if all(x*x+y*y<=(x-c[0])**2+(y-c[1])**2 for c in NC6): return x,y
NC6=[centre(n) for n in NEI]
def gap(rng,b):                                                       # Exp(lam) conditioned on bin b
    lo,hi=edges[b],edges[b+1]
    u=rng.random(); elo=math.exp(-lam*lo); ehi=0.0 if hi==math.inf else math.exp(-lam*hi)
    return -math.log(elo-u*(elo-ehi))/lam
def binof(g):
    for b in range(NB):
        if g<edges[b+1]: return b
rng=random.Random(12345)
print("1. table entries against Monte Carlo (value of the table, Monte Carlo mean, 3 standard errors)")
tests=[((0,0),(0,)),((1,0),(0,)),((0,1),(NB-1,)),((1,-1),(0,0)),((2*rho,0),(0,)),((-rho,2*rho),(NB-1,0)),((1,1),(0,NB-1,0)),((0,0),(NB-1,)*min(DM,3))]
worst=0
for d,word in tests:
    cnt=[0]*NB
    for b in word: cnt[b]+=1
    key=(d[0],d[1],tuple(cnt))
    if key not in F: continue
    n=200000; s=s2=0.0; cz=centre(d)
    for _ in range(n):
        p=hexpoint(rng); q=hexpoint(rng); z=sum(gap(rng,b) for b in word)
        v=math.sqrt((cz[0]+p[0]-q[0])**2+(cz[1]+p[1]-q[1])**2+z*z); s+=v; s2+=v*v
    mean=s/n; se=math.sqrt((s2/n-mean*mean)/n)
    print("   d=%s bins=%s: table %.6f  Monte Carlo %.6f +- %.6f  %s"%(d,word,F[key],mean,3*se,"ok" if abs(F[key]-mean)<=4*se+1e-4 else "DIFFERENT"))
    worst=max(worst,(F[key]-mean)/se)
# ---- 2. the decision problem ----
def choices(state,m,b):
    """state = (tuple of (lag, cell index) by decreasing lag, tuple of bins: bins[j-1] = bin of the gap between lag j and lag j-1).
       returns the list of (cost, next state)."""
    pts,bins=state
    W=[(l+1,c) for (l,c) in pts]+[(0,m)]; nb=(b,)+bins
    old=bool(W) and W[0][0]==DM
    out=[]
    if len(W)<=B and not old:
        mu=W[0][0]; out.append((0.0,(tuple(W),nb[:mu])))
    for i in range(len(W)):
        if old and i>0: break
        for j in range(i+1,len(W)):
            (l1,c1),(l2,c2)=W[i],W[j]                                  # l1 > l2: rank of W[i] is the smaller one
            cnt=[0]*NB
            for x in range(l2+1,l1+1): cnt[nb[x-1]]+=1
            d=(cells[c1][0]-cells[c2][0],cells[c1][1]-cells[c2][1])
            rest=tuple(W[k] for k in range(len(W)) if k!=i and k!=j)
            mu=rest[0][0] if rest else 0
            out.append((F[(d[0],d[1],tuple(cnt))],(rest,nb[:mu])))
    return out
states=[]
for k in range(0,B+1):
    for lags in itertools.combinations(range(DM-1,-1,-1),k):
        mu=lags[0] if k else 0
        for cs in itertools.product(range(NC),repeat=k):
            for bs in itertools.product(range(NB),repeat=mu):
                states.append((tuple(zip(lags,cs)),bs))
print("2. decision problem: %d states"%len(states))
h={s:0.0 for s in states}
data=[(m,b) for m in range(NC) for b in range(NB)]
def Th(s): return sum(qbar*pbar[b]*min(c+h[t] for c,t in choices(s,m,b)) for m,b in data)
for sweep in range(400):
    new={s:Th(s) for s in states}
    res=[new[s]-h[s] for s in states]; lo,hi=min(res),max(res)
    mn=min(0.5*(new[s]+h[s]) for s in states)
    h={s:0.5*(new[s]+h[s])-mn for s in states}
    if hi-lo<1e-11: break
print("   value g in [%.10f, %.10f] after %d sweeps"%(lo,hi,sweep+1))
# ---- 3. a run of the rule ----
n=NRUN
state=((),()); pos={}; tot=0.0; z=0.0; tot2=0.0; nb_=0; blk=0.0; BL=2000
for t in range(1,n+1):
    g=rng.expovariate(lam); z+=g; m=rng.randrange(NC); p=hexpoint(rng); cz=centre(cells[m]); P=(cz[0]+p[0],cz[1]+p[1],z)
    b=binof(g)
    before={l+1:pos[l] for l in pos}; before[0]=P
    c,nxt=min(((c+h[s2],i,s2) for i,(c,s2) in enumerate(choices(state,m,b))))[0::2]
    keep={l for (l,_) in nxt[0]}
    gone=[before[l] for l in before if l not in keep]
    if gone:
        assert len(gone)==2
        e=math.dist(gone[0],gone[1]); tot+=e; blk+=e
    pos={l:before[l] for l in keep}; state=nxt
    if t%BL==0: tot2+=(blk/BL)**2; nb_+=1; blk=0.0
mean=tot/n; se=math.sqrt(max(tot2/nb_-mean*mean,0)/nb_)
print("3. run of the rule, %d points: mean edge length per point %.5f +- %.5f (3 standard errors); value g %.5f  %s"%(n,mean,3*se,hi,"ok" if mean<=hi+3*se else "ABOVE g"))
