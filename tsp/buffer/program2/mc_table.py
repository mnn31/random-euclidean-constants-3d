# Float spot check of the certified table (not part of the proof): Monte Carlo values of some entries.
# usage: mc_table.py table.txt a G edges(in units of 1/lam, comma separated) [entries] [samples]
import numpy as np, sys
tab=sys.argv[1]; a=float(sys.argv[2]); G=int(sys.argv[3]); edges=[float(x) for x in sys.argv[4].split(',')]
ne=int(sys.argv[5]) if len(sys.argv)>5 else 12; NS=int(sys.argv[6]) if len(sys.argv)>6 else 4000000
lam=a*a; w=a/G; E=[0.0]+[e/lam for e in edges]+[np.inf]; NB=len(E)-1
rows=[l.split() for l in open(tab)]; rng=np.random.default_rng(5)
worst=0; low=0
for t in range(ne):
    r=rows[rng.integers(len(rows))] if t>=NB else rows[t]; cnt=[int(x) for x in r[:NB]]; c2=int(rng.integers(G*G)); dx,dy=c2//G,c2%G; val=float(r[NB+c2])
    V=rng.uniform(size=(4,NS)); X=dx*w+w*(V[0]-V[1]); Y=dy*w+w*(V[2]-V[3]); Z=0
    for b in range(NB):
        for _ in range(cnt[b]):
            lo=np.exp(-lam*E[b]); hi=np.exp(-lam*E[b+1]) if np.isfinite(E[b+1]) else 0.0
            Z=Z-np.log(lo-rng.uniform(size=NS)*(lo-hi))/lam
    d=np.sqrt(X*X+Y*Y+Z*Z); m=d.mean(); se=d.std()/np.sqrt(NS)
    print("bins %s offset (%d,%d): table %.6f  Monte Carlo %.6f +- %.6f  table - MC = %+.6f"%(cnt,dx,dy,val,m,se,val-m))
    worst=max(worst,val-m); low=min(low,(val-m)/se)
print("largest table - MC: %.6f; most negative (table - MC)/se: %.2f"%(worst,low))
