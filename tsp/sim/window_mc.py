# Float only: column tour with a local reordering window. In each column, points sorted by z; the path may use any
# order in which every point moves at most k places from its z-rank (k = 0 is the plain column tour). Exact DP over
# such permutations for k = 1 (adjacent swaps, non-overlapping) and k = 2 (window permutations by DP on states).
import numpy as np, itertools, sys
rng=np.random.default_rng(7)
def colpts(a,L):
    n=rng.poisson(a*a*L); P=np.c_[rng.random(n)*a,rng.random(n)*a,np.sort(rng.random(n)*L)]
    return P
def plain(P): return np.linalg.norm(np.diff(P,axis=0),axis=1).sum()
def dp_window(P,k):
    # DP over permutations pi with |pi(i)-i| <= k: state = (position i, set of used indices among window, last index)
    n=len(P); D=lambda i,j: np.linalg.norm(P[i]-P[j])
    from functools import lru_cache
    import sys; sys.setrecursionlimit(100000)
    # forward DP with dict states: key (frozenset used beyond pos-k.., last)
    cur={(frozenset(),-1):0.0}
    for pos in range(n):
        nxt={}
        for (used,last),cost in cur.items():
            for j in range(max(0,pos-k),min(n,pos+k+1)):
                if j in used: continue
                # every index < pos-k must already be used
                u2=used|{j}
                if any((t not in u2) for t in range(max(0,pos-k),pos-k+1) if t<=pos-k and t>=0) and pos-k>=0 and (pos-k) not in u2: continue
                u2=frozenset(t for t in u2 if t>pos-k)
                c=cost+(D(last,j) if last>=0 else 0.0)
                key=(u2,j)
                if c<nxt.get(key,1e18): nxt[key]=c
        cur=nxt
    return min(cur.values())
a=float(sys.argv[1]); L=float(sys.argv[2])
for k in (0,1,2):
    tot=0; cnt=0
    for rep in range(int(sys.argv[3])):
        P=colpts(a,L); tot+=(plain(P) if k==0 else dp_window(P,k)); cnt+=len(P)
    print("a=%.2f k=%d  cost per point %.5f"%(a,k,tot/cnt),flush=True)
