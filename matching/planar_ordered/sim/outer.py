# outer.py -- FLOATS ONLY. Lemma 9A.5a of PROOF.md (ends of Y_0, Y_1, s_u, R_u+ on a box, the outer discs, the discs that
# the cells must cover), boxes at the edge of the domain, and the exact interval of the levels with q in Theta_tau, at random boxes.
#   python3 outer.py seed nboxes
import sys, math, random, json
import geoord as G
rnd=random.Random(int(sys.argv[1])); NB=int(sys.argv[2]); A_=G.A_; B0=G.B0
cnt=dict(boxes=0,boxes_at_the_edge=0,boxes_on_sigma_kink=0,boxes_c0_neg=0,points=0,Y_out=0,s_out=0,R_out=0,P_out=0,P_checks=0,W_points=0,W_not_covered=0,level_checks=0,level_wrong=0,
         facts_checks=0,facts_wrong=0,old_region_wrong=0)
tight=dict(Y0p=1e9,Y0m=1e9,Y1p=1e9,Y1m=1e9)
def sp(s,p): return math.sqrt(1+s*s-2*s*math.cos(p))
def Rf(c,r,s): return max(s,min(c/(1-B0),(c-A_*r)/(1-A_)))
while cnt['boxes']<NB:
    mode=rnd.random(); w=rnd.choice([0.3,0.1,0.03,0.01])
    s0=1+rnd.uniform(0,3) if mode>0.3 else (1+rnd.uniform(0,0.05) if mode>0.15 else G.ASTAR-w*rnd.random())
    s1=s0+w*rnd.uniform(0.3,1); lo=math.acos(1/(2*s1))
    p0=lo if rnd.random()<0.3 else lo+rnd.random()*(math.pi-lo); p1=min(math.pi,p0+w*rnd.uniform(0.3,1))
    if p1<=p0: continue
    t0=rnd.choice([0.0,rnd.uniform(0,0.02),rnd.uniform(0,1.5)]); t1=t0+0.5*w*rnd.uniform(0.3,1)
    cnt['boxes']+=1; cnt['boxes_at_the_edge']+=(p0==lo); cnt['boxes_on_sigma_kink']+=(s0<G.ASTAR<s1)
    eta=(p1-p0)/2; pm=(p0+p1)/2
    Y1p=1+G.Yz(s0)-s0; Y1m=1+G.Yz(s1)-s1; Y0p=1+G.Yz(s1)-sp(s0,p0); Y0m=1+G.Yz(s0)-sp(s1,p1)
    cp=[2*(Y0p+t1),2*(Y1p+t1)]; sup=[max(s1,cp[0]),max(s1,cp[1])]; sum_=[max(s0,2*(Y0m+t0)),max(s0,2*(Y1m+t0))]
    szp=max(s1,2*(G.Yz(s1)+t1)); szm=max(s0,2*(G.Yz(s0)+t0)); Rup=[Rf(cp[0],1.0,sup[0]),Rf(cp[1],1.0,sup[1])]; Rzp=Rf(2*(G.Yz(s1)+t1),s1,szp)
    cnt['boxes_c0_neg']+=cp[0]<=0
    zc=(s1*math.cos(pm),s1*math.sin(pm)); Pp=[(0,0,sup[0]),(1,0,sup[1]),(zc[0],zc[1],szp+s1*eta)]; cov=[(0,0,Rup[0]),(1,0,Rup[1]),(zc[0],zc[1],Rzp+s1*eta)]
    for i in range(40):
        x=[rnd.choice([s0,s1,rnd.uniform(s0,s1)]),rnd.choice([p0,p1,rnd.uniform(p0,p1)]),rnd.choice([t0,t1,rnd.uniform(t0,t1)])]; p=G.point(x+[9.0,9.0]); cnt['points']+=1
        e=1e-12
        if not (Y0m-e<=p['Y'][0]<=Y0p+e and Y1m-e<=p['Y'][1]<=Y1p+e): cnt['Y_out']+=1
        tight['Y0p']=min(tight['Y0p'],Y0p-p['Y'][0]); tight['Y0m']=min(tight['Y0m'],p['Y'][0]-Y0m); tight['Y1p']=min(tight['Y1p'],Y1p-p['Y'][1]); tight['Y1m']=min(tight['Y1m'],p['Y'][1]-Y1m)
        if not (sum_[0]-e<=p['su'][0]<=sup[0]+e and sum_[1]-e<=p['su'][1]<=sup[1]+e and szm-e<=p['su'][2]<=szp+e): cnt['s_out']+=1
        if p['R'][0]>Rup[0]+e or p['R'][1]>Rup[1]+e or p['R'][2]>Rzp+e: cnt['R_out']+=1
        # facts of 7A.3 and 7B.2: Y_0 <= Y_1 <= 1/2, 2 Yz >= sigma, R_u = s_u when c_u <= 0, the new region inside the old one
        cnt['facts_checks']+=1
        if not (p['Y'][0]<=p['Y'][1]+e and p['Y'][1]<=0.5+e and 2*p['Y'][2]>=x[0]-e and all(p['R'][u]==p['su'][u] for u in range(3) if p['c'][u]<=0)): cnt['facts_wrong']+=1
        po=G.point(x+[9.0,9.0],rooms=0)
        if any(p['R'][u]>po['R'][u]+e for u in range(3)): cnt['old_region_wrong']+=1
        # points of the three discs lie in the outer discs of Lemma 9A.5a (2)
        for u in range(3):
            for _ in range(4):
                th=rnd.uniform(0,2*math.pi); r=p['su'][u]*rnd.choice([1.0,rnd.random()**0.5]); y=(p['C'][u][0]+r*math.cos(th),p['C'][u][1]+r*math.sin(th)); cnt['P_checks']+=1
                if not any(math.hypot(y[0]-c[0],y[1]-c[1])<=c[2]+1e-10 for c in Pp): cnt['P_out']+=1
        # points of W lie in the discs that the cells cover; and the interval of the levels
        Rm=max(p['R'])
        for _ in range(30):
            u=rnd.randrange(3); th=rnd.uniform(0,2*math.pi); r=rnd.uniform(0.9,1.02)*p['R'][u] if rnd.random()<0.5 else Rm*1.3*rnd.random()**0.5
            q=(p['C'][u][0]+r*math.cos(th),p['C'][u][1]+r*math.sin(th)); pq=G.point(x+list(q))
            if pq['inW']:
                cnt['W_points']+=1
                if not any(math.hypot(q[0]-c[0],q[1]-c[1])<c[2]+1e-10 for c in cov): cnt['W_not_covered']+=1
            d=pq['d']; g=min(pq['g']); H=min(pq['H']); dl=pq['delta']
            tfar=g-min((1+B0)*dl,A_*dl+H)/2; tdisc=min(d[k]/2-pq['Y'][k] for k in range(3)) if all(dk>x[0] for dk in d) else -1e9
            m=min(abs(x[2]-tfar),abs(x[2]-tdisc),min(abs(dk-x[0]) for dk in d))
            if m>1e-9:
                cnt['level_checks']+=1
                if pq['inW']!=(tfar<x[2]<tdisc): cnt['level_wrong']+=1
print(json.dumps(dict(**cnt,least_margin_of_the_ends=tight)))
