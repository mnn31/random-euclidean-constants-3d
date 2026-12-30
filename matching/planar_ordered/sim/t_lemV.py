# t_lemV.py -- FLOATS ONLY. Lemma 9A.1a of PROOF.md and the sizes between the sizes of Lemma 9A.1b, for random mixtures
# xbar(v) = A + sum_i c_i exp(-v w_i): nodes v_0 2^(j/n), upper bounds too high by random factors (not monotone), then
# step 1, sub-nodes by Q_j^(1-th) Q_(j+1)^th, the sum with K parts; also the form with the left value of that
# function on each part (the remark after Lemma 9A.1b); against a fine integral over the window.
#   python3 t_lemV.py seed ncases
import sys, math, random, json
import numpy as np
rnd=random.Random(int(sys.argv[1])); N=int(sys.argv[2])
def lemV(vs,x,K):
    x=np.minimum.accumulate(np.array(x)); tot=0.0
    for j in range(len(vs)-1):
        e=np.linspace(vs[j],vs[j+1],K+1)
        for u,w in zip(e[:-1],e[1:]):
            m=(u+w)/2; cm=x[j]+(x[j+1]-x[j])*(m-vs[j])/(vs[j+1]-vs[j]); tot+=(w-u)*(u*w)**0.75*math.exp(-m*cm)
    return tot
def leftV(vs,A,Qb,K):
    # the left value on each part: g(v) = Q_j^(1-th) Q_(j+1)^th from the list made nonincreasing, taken at the left end of the part
    q=np.minimum.accumulate(np.array(Qb)); tot=0.0
    for j in range(len(vs)-1):
        for k in range(K):
            u=vs[j]+(vs[j+1]-vs[j])*k/K; w=vs[j]+(vs[j+1]-vs[j])*(k+1)/K; g=q[j]**(1-k/K)*q[j+1]**(k/K); tot+=(w-u)*(u*w)**0.75*math.exp(-(u+w)/2*(A+g))
    return tot
above=0; ratios={}; cases=0; sub_wrong=0; sub_checks=0; left_above=0; left_sums=0
for _ in range(N):
    A=rnd.uniform(3,60); k=rnd.randint(1,6); c=[rnd.uniform(0.1,40) for _ in range(k)]; w=[rnd.uniform(0.2,80) for _ in range(k)]
    Q=lambda v: sum(ci*math.exp(-v*wi) for ci,wi in zip(c,w))
    n=rnd.choice([2,4]); v0=1/A; js=[j for j in range(-60,60) if 0.03/(A+sum(c))<=v0*2**(j/n)<=25/A]; vs=[v0*2**(j/n) for j in js]
    noise=rnd.choice([0.0,0.02,0.3]); Qb=[Q(v)*(1+noise*rnd.random()) for v in vs]
    lv=np.linspace(math.log(vs[0]),math.log(vs[-1]),6000); vv=np.exp(lv); exact=float(np.trapezoid(vv**2.5*np.exp(-vv*(A+np.array([Q(v) for v in vv]))),lv)); cases+=1
    for K in (4,16,64,256):
        r=leftV(vs,A,Qb,K)/exact; left_sums+=1; left_above+=int(r>1+1e-9)
        if noise==0.0: ratios.setdefault((n,'left',K),[]).append(r)
    for sub in (0,1,4):
        V=[]; X=[]
        for j in range(len(vs)-1):
            V.append(vs[j]); X.append(A+Qb[j])
            for i in range(1,sub+1):
                th=i/(sub+1); v=(1-th)*vs[j]+th*vs[j+1]; q=Qb[j]**(1-th)*Qb[j+1]**th; V.append(v); X.append(A+q); sub_checks+=1
                if q<Q(v)*(1-1e-12): sub_wrong+=1
        V.append(vs[-1]); X.append(A+Qb[-1])
        for K in (1,4,16):
            s=lemV(V,X,K); r=s/exact; above+=int(r>1+1e-9)
            if noise==0.0: ratios.setdefault((n,sub,K),[]).append(r)
print(json.dumps(dict(cases=cases,sums_above_the_integral=above,sub_node_checks=sub_checks,sub_node_bound_below_the_function=sub_wrong,
   sums_with_the_left_value=left_sums,left_value_sums_above_the_integral=left_above,
   least_and_mean_ratio_without_noise={'nodes 2^(j/%d), %s sub-nodes, K=%d'%k:[round(min(v),4),round(sum(v)/len(v),4)] for k,v in sorted(ratios.items(),key=str)})))
