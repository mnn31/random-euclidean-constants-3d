# Simulation of the 3D dominant corner rule on a Poisson process (written from sections 1, 3, 4 of the proof note).
# Args: n seed [NB]. Float only; not part of the certificate.
# Poisson points on a torus of side L = n^(1/3). Outputs per point: main (sum of g over F), accepted, classes,
# and the union-bound count  sum_c g(c) * #{c' in F sharing an edge, g(c') > g(c)}  split by class and row.
import numpy as np, sys
from scipy.spatial import cKDTree
from collections import defaultdict
n=int(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed)
L=n**(1/3); P=rng.random((n,3))*L; T=cKDTree(P,boxsize=L)
dd,ii=T.query(P,k=3); y1=ii[:,1]; y2=ii[:,2]; d1=dd[:,1]; d2=dd[:,2]; NN=y1
def dist(i,j):
    d=np.abs(P[i]-P[j]); d=np.minimum(d,L-d); return float(np.sqrt((d*d).sum()))
def vec(i,j):
    d=P[j]-P[i]; d-=L*np.round(d/L); return d
# proposes
mut=(NN[y1]==np.arange(n))
cnt=np.array(T.query_ball_point(P[y1],d2*(1-1e-12),return_length=True))
prop=mut&(cnt==2)
inn=defaultdict(list)
for p in range(n): inn[NN[p]].append(p)
def smt3(v,a,b):
    A=vec(v,a); B=vec(v,b); C=B-A; la=np.linalg.norm(A); lb=np.linalg.norm(B); lc=np.linalg.norm(C)
    # angles
    ca=np.dot(A,B)/(la*lb); cb=np.dot(-A,C)/(la*lc); cc=np.dot(B,C)/(lb*lc)
    if ca<=-0.5: return la+lb
    if cb<=-0.5: return la+lc
    if cc<=-0.5: return lb+lc
    area=0.5*np.linalg.norm(np.cross(A,B)); return np.sqrt((la*la+lb*lb+lc*lc)/2+2*np.sqrt(3)*area)
corners={}   # key (v,a,b) a<b -> gain
for v in range(n):
    nb=set(inn[v]); nb.add(NN[v]); nb=sorted(nb)
    for i in range(len(nb)):
        for j in range(i+1,len(nb)):
            corners[(v,nb[i],nb[j])]=0.0
    if prop[v]:
        a,b=sorted((y1[v],y2[v])); corners[(v,a,b)]=0.0
F={}
for (v,a,b) in corners:
    g=dist(v,a)+dist(v,b)-smt3(v,a,b)
    if g>1e-13: F[(v,a,b)]=g
edge=defaultdict(list)
for (v,a,b),g in F.items():
    edge[(min(v,a),max(v,a))].append((v,a,b)); edge[(min(v,b),max(v,b))].append((v,a,b))
main=sum(F.values())/n
NBX=int(sys.argv[3]) if len(sys.argv)>3 else 32; clsR=[0.0,0.0,0.0]; FR=[[0.0]*3 for _ in range(4)]
acc=0.0; cls=[0.0,0.0,0.0]; clsacc=[0.0,0.0,0.0]; rows=defaultdict(float); ub=[0.0,0.0,0.0]; nrej1=0.0
for c,g in F.items():
    v,a,b=c
    if dist(v,a)>dist(v,b): a,b=b,a
    Aa=(NN[a]==v); Ab=(NN[b]==v); Oa=(NN[v]==a)
    if Aa and Ab: j=0
    elif Oa and Ab and not Aa: j=1
    else:
        assert prop[v] and y1[v]==a and y2[v]==b and not Ab, (c,Aa,Ab,Oa)
        j=2
    # scaled coordinates of the corner: b -> e1, a -> (x, rho); skip corners in the blocks that touch a' = 0
    A_=vec(v,a); B_=vec(v,b); lb2=float(np.dot(B_,B_)); xs=float(np.dot(A_,B_))/lb2; rs=np.sqrt(max(0.0,float(np.dot(A_,A_))/lb2-xs*xs))
    near0=(abs(xs)<=1.0/NBX and rs<=1.0/NBX)
    if not near0: clsR[j]+=g
    cls[j]+=g; ok=True; k=0
    for (x,y) in ((v,a),(v,b)):
        for c2 in edge[(min(x,y),max(x,y))]:
            if c2==c or F[c2]<=g: continue
            ok=False; k+=1
            q=c2[0]; p=y if q==x else x; z=[w for w in c2[1:] if w!=p][0]
            IN=(NN[z]==q); OUT=(NN[q]==z); CUT=(prop[q] and y1[q]==p and y2[q]==z)
            nm=('v' if q==v else ('a' if q==a else 'b'))+('v' if p==v else ('a' if p==a else 'b'))
            if j==2 and nm=='bv': kind='OUT'
            elif IN: kind='IN'
            elif OUT: kind='OUT'
            elif CUT: kind='CUT'
            else: kind='??'
            rows[(j,nm,kind)]+=g
            if not near0: FR[('va','av','vb','bv').index(nm)][j]+=g
            if IN and CUT: rows[(j,nm,'IN&CUT')]+=g
    ub[j]+=g*k
    if ok: acc+=g; clsacc[j]+=g
print("n %d seed %d main %.6f accepted %.6f  classes %.6f %.6f %.6f  accepted by class %.6f %.6f %.6f"%(n,seed,main,acc/n,cls[0]/n,cls[1]/n,cls[2]/n,clsacc[0]/n,clsacc[1]/n,clsacc[2]/n))
print("union-bound count by class %.6f %.6f %.6f total %.6f"%(ub[0]/n,ub[1]/n,ub[2]/n,sum(ub)/n))
for k in sorted(rows): print("  row E%d %s %-6s %.6f"%(k[0]+1,k[1],k[2],rows[k]/n))
print("restricted to corners outside the blocks at a' = 0 (NB=%d): main by class %.6f %.6f %.6f"%(NBX,clsR[0]/n,clsR[1]/n,clsR[2]/n))
for f in range(4): print("  frame %d rejection count by class %.6f %.6f %.6f"%(f,FR[f][0]/n,FR[f][1]/n,FR[f][2]/n))
