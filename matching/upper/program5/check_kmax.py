#!/usr/bin/env python3
"""Slow reference for the lag-set rule (KMAX) of mnext.c: states as tuples, no symmetry, no index arithmetic.
usage: check_kmax.py tablefile B DM x_1,..,x_{NB-1} [k_0,k_1,..] [wK:MU:B,..] [sim=N a=AN/AD]
With sim=N the rule found (best decision for h) is then run on N random points with true distances: points
uniform in the cluster of hexagons (found by rejection), gaps exponential; the mean edge length per point is
printed. It must agree with the value up to sampling error (the table rounds up, by less than 1e-4).
The table file is written by  DUMPT=file mnext ... -t  (same cells and bins). Prints the range of
(T h - h) after a damped value iteration; it must contain the float value of mnext for the same setting."""
import sys, math
from itertools import combinations
tab=sys.argv[1]; B=int(sys.argv[2]); DM=int(sys.argv[3]); xe=[0.0]+[float(x) for x in sys.argv[4].split(',')]
NB=len(xe); KM=[B]*DM; WC=[]; NSIM=0; AA=1.8
for a in sys.argv[5:]:
    if a.startswith('sim='): NSIM=int(a[4:])
    elif a.startswith('a='): x,y=a[2:].split('/'); AA=int(x)/int(y)
    elif a.startswith('w'): WC=[tuple(int(x) for x in r.split(':')) for r in a[1:].split(',')]
    else: KM=[int(x) for x in a.split(',')]
cells=[]; F={}
for ln in open(tab):
    t=ln.split()
    if t[0]=='C': cells.append((int(t[1]),int(t[2])))
    else: F[(int(t[1]),int(t[2]),tuple(int(x) for x in t[3:3+NB]))]=float(t[-1])
C=len(cells)
p=[math.exp(-xe[b])-(math.exp(-xe[b+1]) if b<NB-1 else 0.0) for b in range(NB)]
def allowed(lags,word=None):            # lags: tuple, decreasing; word: the stored bins (first lags[0] of them count)
    if len(lags)>B: return False
    if not lags: return True
    if not (lags[0]<DM and len(lags)<=KM[lags[0]]): return False
    for (wk,wm,wb) in WC:
        if word is not None and len(lags)>=wk and lags[0]>=wm and any(b>wb for b in word[:lags[0]]): return False
    return True
def cost(ci,cj,bins):
    cnt=[0]*NB
    for b in bins: cnt[b]+=1
    return F[(cells[ci][0]-cells[cj][0],cells[ci][1]-cells[cj][1],tuple(cnt))]
# all states: (lags, cells, word) with word[q] = bin of the gap of lag q, q < mu
states=[]
def words(mu):
    if mu==0: yield (); return
    for w in words(mu-1):
        for b in range(NB): yield w+(b,)
def celltuples(k):
    if k==0: yield (); return
    for c in celltuples(k-1):
        for m in range(C): yield c+(m,)
for k in range(B+1):
    for lam in combinations(range(DM-1,-1,-1),k):
        if not allowed(lam): continue
        mu=lam[0] if lam else 0
        for w in words(mu):
            if not allowed(lam,w): continue
            for cs in celltuples(k): states.append((lam,cs,w))
h={s:0.0 for s in states}
def decide(s,b,m,h):
    """best decision at state s for a new point (bin b, cell m): (value, pair or None, next state)"""
    lam,cs,w=s; w2=(b,)+w; L=[l+1 for l in lam]+[0]; cc=cs+(m,); best=(math.inf,None,None)
    if allowed(tuple(L),w2):
        ns=(tuple(L),cc,w2[:L[0]]); best=(h[ns],None,ns)
    n=len(L)
    for i in range(n):
        for j in range(i+1,n):
            rest=tuple(L[z] for z in range(n) if z!=i and z!=j)
            if not allowed(rest,w2): continue
            rc=tuple(cc[z] for z in range(n) if z!=i and z!=j)
            ns=(rest,rc,w2[:rest[0]] if rest else ())
            v=cost(cc[i],cc[j],w2[L[j]:L[i]])+h[ns]
            if v<best[0]: best=(v,(i,j),ns)
    return best
def T(s,h):
    lam,cs,w=s; tot=0.0
    for b in range(NB):
        w2=(b,)+w
        L=[l+1 for l in lam]+[0]
        for m in range(C):
            cc=cs+(m,); best=math.inf
            if allowed(tuple(L),w2):
                v=h[(tuple(L),cc,w2[:L[0]])]; best=min(best,v)
            n=len(L)
            for i in range(n):
                for j in range(i+1,n):
                    rest=tuple(L[z] for z in range(n) if z!=i and z!=j)
                    if not allowed(rest,w2): continue
                    rc=tuple(cc[z] for z in range(n) if z!=i and z!=j)
                    v=cost(cc[i],cc[j],w2[L[j]:L[i]])+h[(rest,rc,w2[:rest[0]] if rest else ())]
                    best=min(best,v)
            assert best<math.inf
            tot+=p[b]/C*best
    return tot
for it in range(400):
    lo=math.inf; hi=-math.inf; h2={}
    for s in states:
        t=T(s,h); r=t-h[s]; lo=min(lo,r); hi=max(hi,r); h2[s]=h[s]+0.5*r
    m=min(h2.values()); h={s:v-m for s,v in h2.items()}
    if hi-lo<2e-7: break
print(f"reference: {len(states)} states, B={B} DM={DM} KMAX={KM} WCAP={WC}: T h - h in [{lo:.9f}, {hi:.9f}] after {it+1} sweeps")

if NSIM:
    import random
    rnd=random.Random(12345)
    lamc=AA*AA; wside=math.sqrt(2*math.sqrt(3)*lamc/(9*C))
    def centre(m):                       # cell (i,j) -> w [(i-j) u + (i+2j) v], u = (1,0), v = (1/2, sqrt3/2)
        i,j=cells[m]; P=i-j; Q=i+2*j; return (wside*(P+Q/2), wside*Q*math.sqrt(3)/2)
    cen=[centre(m) for m in range(C)]
    def newpoint():
        m=rnd.randrange(C)
        while True:
            p=rnd.uniform(-1,1); q=rnd.uniform(-1,1)
            if abs(p+q)<=1: break
        return m,(cen[m][0]+wside*(p+q/2), cen[m][1]+wside*q*math.sqrt(3)/2)
    s=((),(),()); pts=[]; z=0.0; tot=0.0; tot2=0.0; nblock=0; blk=0.0
    for t in range(NSIM):
        x=rnd.expovariate(1.0); b=max(i for i in range(NB) if xe[i]<=x); z+=x/lamc
        m,xy=newpoint(); pts.append((xy[0],xy[1],z))
        v,pair,ns=decide(s,b,m,h)
        if pair:
            i,j=pair; d=math.dist(pts[i],pts[j]); tot+=d; blk+=d
            pts=[pts[u] for u in range(len(pts)) if u!=i and u!=j]
        s=ns
        if (t+1)%10000==0: tot2+=(blk/10000)**2; nblock+=1; blk=0.0
    mean=tot/NSIM; se=math.sqrt(max(tot2/nblock-mean*mean,0)/nblock)
    print(f"run of the rule on {NSIM} points (a = {AA}): mean edge length per point {mean:.5f} +- {se:.5f}; value above: [{lo:.5f}, {hi:.5f}]")
