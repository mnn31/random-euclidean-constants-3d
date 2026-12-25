# How noisy is the rule's value in truth.py? For the probe points where the program's value is lowest against the
# first look, the rule's value is recomputed with 4 independent sample sets of 4,000,000 points each.
# usage: noise.py truth.py probes.txt probe_output.txt cachefile [how many]
import sys, numpy as np
tp,pf,of,cf=sys.argv[1:5]; K=int(sys.argv[5]) if len(sys.argv)>5 else 25
sys.argv=['x','none']; exec(open(tp).read().split('if sys.argv[1]=="snap":')[0])
P={}
for l in open(of):
    t=l.split()
    if t and t[0]=="PROBE": P[int(t[1])]=[float(u) for u in t[2:7]]
CA={int(l.split()[0]):[float(u) for u in l.split()[1:4]] for l in open(cf)}
cand=[]; pts={}
for l in open(pf):
    t=l.split(); i,c,fr,kind,bx,br,kk=[int(u) for u in t[:7]]; r=float(t[7]); kt,kp=divmod(kk,NT)
    pts[i]=((bx-NB//2+0.5)/NB,(br+0.5)/NB,fr,r,2*np.pi/3*kt/NT,np.pi*kp/NT)
    for j in range(3):
        if CA[i][j]>0 and P[i][j]>0: cand.append((P[i][j]/CA[i][j],i,j))
cand.sort(); worst=1e9
for q,i,j in cand[:K]:
    x,rho,fr,r,th,ph=pts[i]; v=[truth(x,rho,fr,r,th,ph,nsamp=4000000,seed=31337+97*s+i)[0][j] for s in range(4)]
    m=np.mean(v); se=np.std(v,ddof=1)/2; rr=P[i][j]/m; worst=min(worst,rr)
    print("point %d frame %d class E%d: first look %.3f; program/rule = %.4f, relative error of the rule %.4f"%(i,fr,j+1,q,rr,se/m),flush=True)
print("smallest ratio after the recomputation: %.4f"%worst)
