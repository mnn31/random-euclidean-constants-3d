# Check of the 3D corner rule by direct simulation of the point process (no formula of the proof note is used).
# Poisson-like sample (N uniform points on a torus of volume N). The family F and the classes are built from the
# rule text: nearest neighbours, proposers, corners. For every corner c = (v; a, b) of F, |va| < |vb|, it stores
#   class (1, 2, 3), the shape (x, rho) = coordinates of (a - v)/|b - v| along and across b - v, the gain g,
#   and the number of corners c' of F sharing an edge with c with g(c') > g(c), split by
#     frame: 0 = c' has apex v and shares va, 1 = apex a shares va, 2 = apex v shares vb, 3 = apex b shares vb,
#     kind of the other edge qz of c': 0 = IN (NN(z) = q), 1 = OUT (NN(q) = z, not IN), 2 = CUT (neither).
# usage: sim_frames.py N seed out.npz
import numpy as np, sys
from scipy.spatial import cKDTree
from collections import defaultdict
d=3; N=int(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed); L=N**(1.0/d)
P=rng.random((N,d))*L; kd=cKDTree(P,boxsize=L); D,I=kd.query(P,k=4)
nn=I[:,1]; y2=I[:,2]; d2=D[:,2]
def vec(p,q):
    w=P[q]-P[p]; w-=L*np.round(w/L); return w
def gain3(A,B,C):                       # sides |va|, |vb|, |ab|; gain of the corner at v
    if (A*A+B*B-C*C)/(2*A*B)<=-0.5: return 0.0
    if (A*A+C*C-B*B)/(2*A*C)<=-0.5: return B-C      # wide angle at a: tree = va + ab
    if (B*B+C*C-A*A)/(2*B*C)<=-0.5: return A-C      # wide angle at b: tree = vb + ab
    s=(A+B+C)/2; ar=np.sqrt(max(s*(s-A)*(s-B)*(s-C),0.0))
    return A+B-np.sqrt((A*A+B*B+C*C)/2+2*np.sqrt(3)*ar)
prop=(nn[nn]==np.arange(N))&(D[nn,2]>=d2)           # NN(y1(x)) = x and B(y1(x), d2(x)) holds only x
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
        C=np.sqrt(((wa-wb)**2).sum()); g=gain3(A,B,C)
        if g>0: F[(v,a,b)]=(g,wa@wb/(B*B),A/B)
E=defaultdict(list)
for key in F:
    v,a,b=key; E[(min(v,a),max(v,a))].append(key); E[(min(v,b),max(v,b))].append(key)
rows=[]
for key,(g,x,t) in F.items():
    v,a,b=key; Aa=nn[a]==v; Ab=nn[b]==v; Oa=nn[v]==a
    c=1 if (Aa and Ab) else 2 if (Oa and Ab and not Aa) else 3 if (prop[v] and Oa and y2[v]==b and not Ab) else 0
    assert c>0
    cnt=[0]*12
    for sh,other in ((a,0),(b,2)):
        e=(min(v,sh),max(v,sh))
        for k2 in E[e]:
            if k2==key or F[k2][0]<=g: continue
            q=k2[0]; z=[u for u in k2 if u!=v and u!=sh][0]
            fr=other+(0 if q==v else 1)
            kind=0 if nn[z]==q else 1 if nn[q]==z else 2
            cnt[3*fr+kind]+=1
    rows.append([c,x,np.sqrt(max(t*t-x*x,0.0)),g]+cnt)
np.savez_compressed(sys.argv[3],N=N,rows=np.array(rows))
print("N %d seed %d corners %d main/pt %.5f"%(N,seed,len(rows),sum(r[3] for r in rows)/N),flush=True)
