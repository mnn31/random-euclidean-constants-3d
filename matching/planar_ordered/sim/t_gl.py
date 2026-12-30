# t_gl.py -- FLOATS ONLY. Mv of Lemma 9A.3a of PROOF.md against the mean of sigma exp(-v omega-) over a cell by a Gauss rule
# (n points per variable, n = 3 and 4; the difference of the two is the error of the rule), so without sampling error.
#   python3 t_gl.py seed ncells h regime
import sys, math, random, json
import numpy as np
import geoord as G
import t_ord_lib as T
rnd=random.Random(int(sys.argv[1])); N=int(sys.argv[2]); h0=float(sys.argv[3]); regime=sys.argv[4]; T.rnd=rnd
VS=(0.5,2.0,6.0); cnt=dict(cells=0,checks=0,M_below_mean=0); least=1e9; err=0.0; rel=[]
def gl(c,hs,n,vs):
    x,w=np.polynomial.legendre.leggauss(n); tot=[0.0]*len(vs)
    for idx in np.ndindex(*(n,)*5):
        pt=[c[k]+hs[k]*x[idx[k]]/2 for k in range(5)]; wt=math.prod(w[i]/2 for i in idx); om=G.om(pt)
        for i,v in enumerate(vs): tot[i]+=wt*pt[0]*math.exp(-v*om)
    return tot
while cnt['cells']<N:
    x=T.rand_W(regime); hs=[h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1),0.5*h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1)]
    c=[x[k]+hs[k]*rnd.uniform(-0.5,0.5) for k in range(5)]
    if c[0]-hs[0]/2<1 or c[2]-hs[2]/2<0 or math.cos(c[1]-hs[1]/2)>=1/(2*(c[0]+hs[0]/2)) or c[1]+hs[1]/2>math.pi: continue
    enc=G.cell_encl(c,hs)
    if not enc['ok']: continue
    cnt['cells']+=1; wc=G.om(c); vs=[v/wc for v in VS]; m3=gl(c,hs,3,vs); m4=gl(c,hs,4,vs)
    for i,v in enumerate(vs):
        M,_=G.M_v(v,c,hs,wc,enc['W']); e=abs(m4[i]-m3[i]); cnt['checks']+=1; err=max(err,e/m4[i]); r=(M-m4[i])/m4[i]; rel.append(r); least=min(least,r)
        if M<m4[i]-3*e-1e-13: cnt['M_below_mean']+=1
rel.sort()
print(json.dumps(dict(regime=regime,h=h0,**cnt,least_relative_margin=least,median_relative_margin=rel[len(rel)//2],largest_relative_difference_of_the_two_rules=err)))
