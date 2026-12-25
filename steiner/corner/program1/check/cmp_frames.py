# Ratio table: per frame and class, (value printed by a rej3s run) / (simulated value on the blocks that run evaluated).
# usage: cmp_frames.py label logfile rfile sim1.npz ...     prints one line per run
import numpy as np, sys
label,log,rf=sys.argv[1:4]; sims=sys.argv[4:]
hdr=open(rf).readline().split(); nb=int(hdr[4]); ev=np.zeros((nb+1,nb+1),bool)
for l in open(rf):
    if l[0]=='#': continue
    t=l.split()
    if np.isfinite(float(t[5])): ev[int(t[0]),int(t[1])]=True
prog=np.array([[float(u) for u in l.split(':')[1].split()] for l in open(log) if l.startswith(' frame')])
acc=[]
for f in sims:
    z=np.load(f); N=int(z['N']); R=z['rows']; c=R[:,0].astype(int); g=R[:,3]; fr=R[:,4:16].reshape(-1,4,3).sum(2)
    bx=np.floor(R[:,1]*nb).astype(int)+nb//2; br=np.floor(R[:,2]*nb).astype(int); e=ev[bx,br]
    acc.append([[(g*fr[:,f_])[(c==j)&e].sum()/N for j in (1,2,3)] for f_ in range(4)])
acc=np.array(acc); m=acc.mean(0); s=acc.std(0,ddof=1)/np.sqrt(len(acc))
out=[]; low=0
for f_ in range(4):
    for j in range(3):
        if m[f_,j]==0 and prog[f_,j]==0: out.append("  -  "); continue
        if m[f_,j]==0: out.append(" inf "); continue
        r=prog[f_,j]/m[f_,j]; out.append("%5.2f"%r); low+= prog[f_,j] < m[f_,j]-3*s[f_,j]
print("%s | %s | below simulation: %d"%(label," ".join(out),low))
