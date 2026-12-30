# t_mvform.py -- FLOATS ONLY. The formula Mv of Lemma 9A.3a of PROOF.md on its extremal function.
# For v(x) = v(c) + lambda . xi - sum_j w_j |xi_j| the derivatives lie exactly in the intervals lambda_j +- w_j, and the
# mean over the box of sigma exp(-v omega) is a product of integrals in one variable. So Mv can be compared with the
# exact mean, and wrong forms of Mv must fall below it somewhere.   python3 t_mvform.py seed n
import sys, math, random, json
import numpy as np
rnd=random.Random(int(sys.argv[1])); N=int(sys.argv[2])
gx,gw=np.polynomial.legendre.leggauss(40)
def one(v,lam,w,h,sig=None):
    """(1/h) * integral over |xi| <= h/2 of [sig + xi] exp(-v (lam xi - w |xi|)) d xi"""
    t=(gx+1)*h/4; wt=gw*h/4
    a=np.exp(-v*(lam-w)*t); b=np.exp(v*(lam+w)*t)
    if sig is None: return float(((a+b)*wt).sum()/h)
    return float((((sig+t)*a+(sig-t)*b)*wt).sum()/h)
forms=['right','exponent_minus','no_exponent','no_half','lambda_plus','sigma_c_in_third','no_third','e1_without_sigma_c','m2_without_e1sq','m2_without_w_part']
viol={f:0 for f in forms}; least={f:1e9 for f in forms}; n=0; tight=[]
while n<N:
    nv=5; sc=1+rnd.uniform(0.05,3); h=[min(rnd.choice([0.3,0.1,0.03,0.01])*rnd.uniform(0.5,1),2*(sc-1))]+[rnd.choice([0.3,0.1,0.03,0.01])*rnd.uniform(0.5,1) for _ in range(nv-1)]
    lam=[rnd.uniform(-20,20)*rnd.choice([1,1,0.1,0]) for _ in range(nv)]; w=[rnd.uniform(0,10)*rnd.choice([1,0.3,0.03,0]) for _ in range(nv)]
    wc=rnd.uniform(0.2,30); v=rnd.choice([0.05,0.5,2,6,15])/wc
    e1=sum(w[j]*h[j]/4 for j in range(nv)); m2=sum(lam[j]**2*h[j]**2/12 for j in range(nv))+sum(w[j]**2*h[j]**2/48 for j in range(nv))+e1*e1
    Dl=sum((abs(lam[j])+w[j])*h[j]/2 for j in range(nv))
    if v*Dl>30: continue
    n+=1; E=math.exp(-v*wc); sp=sc+h[0]/2
    exact=E*one(v,lam[0],w[0],h[0],sc)*math.prod(one(v,lam[j],w[j],h[j]) for j in range(1,nv))
    first=sc*E; sec=v*E*(sc*e1-lam[0]*h[0]**2/12); third=sp*v*v*E*math.exp(v*Dl)*m2/2
    M=dict(right=first+sec+third, exponent_minus=first+sec+sp*v*v*E*math.exp(-v*Dl)*m2/2, no_exponent=first+sec+sp*v*v*E*m2/2, no_half=None,
           lambda_plus=first+v*E*(sc*e1+lam[0]*h[0]**2/12)+third, sigma_c_in_third=first+sec+sc*v*v*E*math.exp(v*Dl)*m2/2, no_third=first+sec,
           e1_without_sigma_c=first+v*E*(e1-lam[0]*h[0]**2/12)+third, m2_without_e1sq=first+sec+sp*v*v*E*math.exp(v*Dl)*(m2-e1*e1)/2,
           m2_without_w_part=first+sec+sp*v*v*E*math.exp(v*Dl)*(sum(lam[j]**2*h[j]**2/12 for j in range(nv)))/2)
    M['no_half']=first+sec/2+third
    for f in forms:
        r=(M[f]-exact)/exact; least[f]=min(least[f],r)
        if r<-1e-11: viol[f]+=1
    tight.append((M['right']-exact)/exact)
tight.sort()
print(json.dumps(dict(cases=n,cases_below_the_exact_mean=viol,least_relative_margin=least,median_margin_of_the_right_form=tight[len(tight)//2],tenth_smallest_margin=tight[9])))
