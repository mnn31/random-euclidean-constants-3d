# t_svar.py -- FLOATS ONLY. The form of 9A.1 of PROOF.md with the variable s = sigma^2/2: cells in (s, phi, tau, q),
# derivative by s = derivative by sigma divided by sigma, Mv = Ec + v Ec ee + v^2 Ec exp(v spr) mm/2 (Lemma 9A.3a without the weight), against
# the plain mean over the cell (points uniform in s).   python3 t_svar.py seed ncells h regime
import sys, math, random, json
import geoord as G
import t_ord_lib as T
rnd=random.Random(int(sys.argv[1])); N=int(sys.argv[2]); h0=float(sys.argv[3]); regime=sys.argv[4]; T.rnd=rnd
VS=(0.5,2.0,6.0); cnt=dict(cells=0,points=0,mv_point_fail=0,Delta_fail=0,Mv_cells=0,Mv_fail=0); sums={v:[0.0,0.0] for v in VS}; worst=0.0
while cnt['cells']<N:
    x=T.rand_W(regime); hs=[h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1),0.5*h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1)]
    sl=max(1.0,x[0]-hs[0]/2); sh=sl+hs[0]; S0=sl*sl/2; S1=sh*sh/2; Sc=(S0+S1)/2; hS=S1-S0; sc=math.sqrt(2*Sc)         # the centre in s is not the middle in sigma
    c=[(sl+sh)/2]+[x[k]+hs[k]*rnd.uniform(-0.3,0.3) for k in range(1,5)]
    if c[2]-hs[2]/2<0 or math.cos(c[1]-hs[1]/2)>=1/(2*sh) or c[1]+hs[1]/2>math.pi: continue
    enc=G.cell_encl(c,[sh-sl]+hs[1:])
    if not enc['ok']: continue
    cnt['cells']+=1; W=list(enc['W']); W[0]=G.imul(W[0],(1/sh,1/sl)); hh=[hS]+hs[1:]; lam,ww,e1,m2,Dl=G.mv_numbers(W,hh)
    cc=[sc]+c[1:]; wc=G.om(cc); vs=[v/wc for v in VS]; f={v:0.0 for v in VS}; f2={v:0.0 for v in VS}; n=300
    for i in range(32+n):
        if i<32: S=S1 if i&1 else S0; pt=[math.sqrt(2*S)]+[c[k]+hs[k]*(0.5 if (i>>k)&1 else -0.5) for k in range(1,5)]
        else: S=rnd.uniform(S0,S1); pt=[math.sqrt(2*S)]+[c[k]+hs[k]*rnd.uniform(-0.5,0.5) for k in range(1,5)]
        w=G.om(pt); xi=[S-Sc]+[pt[k]-c[k] for k in range(1,5)]; cnt['points']+=1
        if abs(w-wc-sum(lam[k]*xi[k] for k in range(5)))>sum(ww[k]*abs(xi[k]) for k in range(5))+1e-7*(1+wc): cnt['mv_point_fail']+=1
        if abs(w-wc)>Dl+1e-9*(1+wc): cnt['Delta_fail']+=1
        if i>=32:
            for v,vv in zip(VS,vs): e=math.exp(-vv*w); f[v]+=e; f2[v]+=e*e
    for v,vv in zip(VS,vs):
        E=math.exp(-vv*wc); M=E+vv*E*e1+vv*vv*E*math.exp(min(700.0,vv*Dl))*m2/2; mean=f[v]/n; se=math.sqrt(max(f2[v]/n-mean*mean,0)/n)
        cnt['Mv_cells']+=1; sums[v][0]+=min(M,math.exp(-vv*max(0.0,wc-Dl))); sums[v][1]+=mean
        if M<mean-4*se-1e-12: cnt['Mv_fail']+=1
        if se>0: worst=max(worst,(mean-M)/se)
print(json.dumps(dict(regime=regime,h=h0,**cnt,worst_z=worst,bound_over_mean={str(v):sums[v][0]/sums[v][1] for v in VS})))
