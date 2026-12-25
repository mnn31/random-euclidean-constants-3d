# Draws real conflicts from a simulation of the point process: pairs (c, c') of corners of F sharing an edge with
# g(c') > g(c). For each it prints: class of c, frame, kind, shape (x, rho) of c, and the position of the fourth
# point z in the frame (r, th, ph), all computed from the raw coordinates. Up to K conflicts per (frame, class, kind).
# usage: sim_points.py N seed K > points.txt
import numpy as np, sys
from scipy.spatial import cKDTree
from collections import defaultdict
N=int(sys.argv[1]); seed=int(sys.argv[2]); K=int(sys.argv[3]); rng=np.random.default_rng(seed); L=N**(1.0/3)
P=rng.random((N,3))*L; kd=cKDTree(P,boxsize=L); D,I=kd.query(P,k=4)
nn=I[:,1]; y2=I[:,2]; d2=D[:,2]
def vec(p,q):
    w=P[q]-P[p]; w-=L*np.round(w/L); return w
def gain3(A,B,C):
    if (A*A+B*B-C*C)/(2*A*B)<=-0.5: return 0.0
    if (A*A+C*C-B*B)/(2*A*C)<=-0.5: return B-C
    if (B*B+C*C-A*A)/(2*B*C)<=-0.5: return A-C
    s=(A+B+C)/2; ar=np.sqrt(max(s*(s-A)*(s-B)*(s-C),0.0))
    return A+B-np.sqrt((A*A+B*B+C*C)/2+2*np.sqrt(3)*ar)
prop=(nn[nn]==np.arange(N))&(D[nn,2]>=d2)
inn=defaultdict(list)
for p in range(N): inn[nn[p]].append(p)
F={}
for v in range(N):
    nb=set(inn[v]); nb.add(nn[v]); nb=sorted(nb)
    cand=[(nb[i],nb[j]) for i in range(len(nb)) for j in range(i+1,len(nb))]
    if prop[v]: cand.append(tuple(sorted((nn[v],y2[v]))))
    for a,b in set(cand):
        wa=vec(v,a); wb=vec(v,b); A=np.sqrt(wa@wa); B=np.sqrt(wb@wb)
        if A>B: a,b,wa,wb,A,B=b,a,wb,wa,B,A
        g=gain3(A,B,np.sqrt(((wa-wb)**2).sum()))
        if g>0: F[(v,a,b)]=g
E=defaultdict(list)
for key in F:
    v,a,b=key; E[(min(v,a),max(v,a))].append(key); E[(min(v,b),max(v,b))].append(key)
seen=defaultdict(int); keys=list(F.keys()); rng.shuffle(keys)
for key in keys:
    v,a,b=key; g=F[key]; Aa=nn[a]==v; Ab=nn[b]==v; Oa=nn[v]==a
    c=1 if (Aa and Ab) else 2 if (Oa and Ab and not Aa) else 3
    wa=vec(v,a); wb=vec(v,b); B=np.sqrt(wb@wb); x=wa@wb/(B*B); rho=np.sqrt(max(wa@wa/(B*B)-x*x,0.0))
    for sh,base in ((a,0),(b,2)):
        e=(min(v,sh),max(v,sh))
        for k2 in E[e]:
            if k2==key or F[k2]<=g: continue
            q=k2[0]; p=sh if q==v else v; z=[u for u in k2 if u!=v and u!=sh][0]; o=b if sh==a else a
            fr=base+(0 if q==v else 1); kind=0 if nn[z]==q else 1 if nn[q]==z else 2
            if seen[(fr,c,kind)]>=K: continue
            seen[(fr,c,kind)]+=1
            wp=vec(q,p); Lq=np.sqrt(wp@wp); ee=wp/Lq; wz=vec(q,z); wo=vec(q,o)
            r=np.sqrt(wz@wz)/Lq; th=np.arccos(np.clip(wz@ee/np.sqrt(wz@wz),-1,1))
            zp=wz-(wz@ee)*ee; op=wo-(wo@ee)*ee; cg=zp@op/np.sqrt((zp@zp)*(op@op))
            ph=np.arccos(np.clip(-cg if fr<2 else cg,-1,1))      # frames v->a, a->v: the third point is on the side cos ph < 0
            print(c,fr,kind,"%.17g %.17g %.17g %.17g %.17g %.17g %.17g"%(x,rho,r,th,ph,g,F[k2]))
