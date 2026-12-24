# float re-aggregation of E[G 1_A] for swap_cert's set A, with lower/upper/midpoint tables (diagnostic only)
import sys, itertools, numpy as np
T=np.load(sys.argv[1]); F1lo,F1up,F2lo,F2up,Pf=T['F1lo'],T['F1up'],T['F2lo'],T['F2up'],T['Pf']; m=int(T['m']); NB=6
cnt={}
for c in itertools.product(range(m),repeat=4):
    k=(abs(c[1]-c[0]),abs(c[3]-c[2]),abs(c[2]-c[0]),abs(c[3]-c[1])); cnt[k]=cnt.get(k,0)+1
K=np.array(sorted(cnt)); w=np.array([cnt[tuple(k)] for k in K],float); W2=w[:,None]*w[None,:]
idx=[(K[:,i][:,None]*m+K[:,i][None,:]) for i in range(4)]
F1m=(F1lo+F1up)/2; F2m=(F2lo+F2up)/2
def val(F1,F2,b1,b2,b3): return (F1[b1].ravel()[idx[0]]*Pf[b2]*Pf[b3]+F1[b3].ravel()[idx[1]]*Pf[b1]*Pf[b2]-F2[b1,b2].ravel()[idx[2]]*Pf[b3]-F2[b2,b3].ravel()[idx[3]]*Pf[b1])
cert=mid=ideal=0.0
for b1,b2,b3 in itertools.product(range(NB),repeat=3):
    msk=val(F1lo,F2up,b1,b2,b3)>0; vm=val(F1m,F2m,b1,b2,b3)
    cert+=(W2*msk*val(F1lo,F2up,b1,b2,b3)).sum(); mid+=(W2*msk*vm).sum(); ideal+=(W2*(vm>0)*vm).sum()
print(f"cert {cert/m**8:.7f}  mid(same A) {mid/m**8:.7f}  ideal(best A, mid tables) {ideal/m**8:.7f}")
