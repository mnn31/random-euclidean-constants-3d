import sys, numpy as np
T=np.load(sys.argv[1]); a=float(T['a']); m=int(T['m']); lam=a*a; h=a/m
edges=np.array([0,0.12,0.3,0.6,1.0,1.8,np.inf])/lam
rng=np.random.default_rng(3); N=20_000_000
def tri(d,n): return (d+rng.random(n)-rng.random(n))*h
bad=0
for (dx,dy) in [(0,0),(1,0),(0,1),(2,3),(5,7)]:
    X=tri(dx,N); Y=tri(dy,N); g1=rng.exponential(1/lam,N); g2=rng.exponential(1/lam,N)
    for b in range(6):
        s=np.sqrt(X**2+Y**2+g1**2)*((g1>=edges[b])&(g1<edges[b+1])); mu,se=s.mean(),s.std()/np.sqrt(N)
        ok=T['F1lo'][b,dx,dy]<=mu+4*se and mu-4*se<=T['F1up'][b,dx,dy]; bad+=not ok
        if not ok or (dx,dy)==(0,0): print(f"F1 d=({dx},{dy}) b={b}: lo {T['F1lo'][b,dx,dy]:.6f} MC {mu:.6f}+-{se:.6f} up {T['F1up'][b,dx,dy]:.6f} {'OK' if ok else 'FAIL'}")
    z=g1+g2
    for b in range(6):
        for bp in range(6):
            sel=(g1>=edges[b])&(g1<edges[b+1])&(g2>=edges[bp])&(g2<edges[bp+1])
            s=np.sqrt(X**2+Y**2+z**2)*sel; mu,se=s.mean(),s.std()/np.sqrt(N)
            ok=T['F2lo'][b,bp,dx,dy]<=mu+4*se and mu-4*se<=T['F2up'][b,bp,dx,dy]; bad+=not ok
            if not ok: print(f"F2 d=({dx},{dy}) b={b},{bp}: lo {T['F2lo'][b,bp,dx,dy]:.6f} MC {mu:.6f}+-{se:.6f} up {T['F2up'][b,bp,dx,dy]:.6f} FAIL")
print("failures:",bad)
