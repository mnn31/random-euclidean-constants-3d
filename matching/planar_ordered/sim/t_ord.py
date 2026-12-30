# t_ord.py -- FLOATS ONLY. Random tests of the rule of section 9A of PROOF.md (9A.2 to 9A.6), with geoord.py.
#   python3 t_ord.py grad seed n regime            Lemma 9A.2a and the tables of 9A.3 against central differences
#   python3 t_ord.py encl seed ncells h regime     enclosures, Lemma 9A.3, Mv, the bounds (i), (ii) of 9A.5, the share; Ah_b of 9A.6
# regime: any | near1 | smalltau | kink | c0neg | big | edge (cells round points of the edge of W)
# optional last argument: a mutation of geoord (delta | hull | dY | psi): faults must then show
import sys, math, random, json
import geoord as G
mode=sys.argv[1]; seed=int(sys.argv[2]); N=int(sys.argv[3])
rnd=random.Random(seed); TOL=1e-9
def shape(regime):
    while True:
        if regime=='near1': s=1+rnd.uniform(0.002,0.08); ta=rnd.uniform(0,0.3)
        elif regime=='smalltau': s=1+rnd.uniform(0.01,2.5); ta=rnd.uniform(0.0005,0.03)
        elif regime=='kink': s=G.ASTAR+rnd.uniform(-0.08,0.08); ta=rnd.uniform(0,1.5)
        elif regime=='big': s=rnd.uniform(3,8); ta=rnd.uniform(0,3)
        elif regime=='c0neg': s=1+rnd.uniform(0.02,5); ta=rnd.uniform(0,0.6)
        else: s=1+rnd.uniform(0.005,3); ta=rnd.uniform(0,1.5)
        lo=math.acos(1/(2*s)); ph=lo+rnd.random()*(math.pi-lo)
        if regime=='c0neg' and G.point([s,ph,ta,5,5])['c'][0]>0: continue
        return s,ph,ta
def rand_W(regime):
    while True:
        s,ph,ta=shape('any' if regime=='edge' else regime); x=[s,ph,ta,0,0]; p=G.point(x); R=max(p['R'])
        for _ in range(80):
            x[3]=rnd.uniform(-R,R+1); x[4]=rnd.uniform(-R,R+s)
            if G.point(x)['inW']: return x
def inn(v,I,tol=TOL): return I[0]-tol*(1+abs(I[0]))<=v<=I[1]+tol*(1+abs(I[1]))
def grad_s(x,p):
    dy=G.dY(x,p); out=[]
    for u in range(3):
        if p['c'][u]>=x[0]: v=[2*dy[u][k] for k in range(3)]; v[2]+=2.0
        else: v=[1.0,0,0]
        out.append(v)
    return out
def dA(x):
    s,ph=x[0],x[1]; p=G.point(x); D=[(p['C'][u][0],p['C'][u][1],p['su'][u]) for u in range(3)]; ln=[G.LN(u,D) for u in range(3)]; gs=grad_s(x,p)
    dCz=[(math.cos(ph),math.sin(ph)),(-s*math.sin(ph),s*math.cos(ph)),(0,0)]
    return [sum(ln[u][0]*gs[u][j] for u in range(3))+ln[2][1]*dCz[j][0]+ln[2][2]*dCz[j][1] for j in range(3)]
if mode=='grad':
    regime=sys.argv[4]; worst=0.0; worstval=0.0; n=0; skipped=0; worstA=0.0
    while n<N:
        x=rand_W(regime); dv,info=G.d_om(x); worstval=max(worstval,abs(info['val']-G.om(x))); ok=True; num=[]
        for j in range(5):
            e=2e-6; xp=list(x); xm=list(x); xp[j]+=e; xm[j]-=e; x2=list(x); x2[j]+=2*e; x3=list(x); x3[j]-=2*e
            f0=G.om(x); a=(G.om(xp)-f0)/e; b=(f0-G.om(xm))/e
            if abs(a-b)>2e-4*(1+abs(a)): ok=False; break                 # on a kink (one-sided differences differ)
            num.append((G.om(xp)-G.om(xm))/(2*e))
        if not ok: skipped+=1; continue
        worst=max(worst,max(abs(num[j]-dv[j]) for j in range(5))); n+=1
        da=dA(x); numA=[]
        for j in range(3):
            e=2e-6; xp=list(x); xm=list(x); xp[j]+=e; xm[j]-=e; numA.append((G.area_A(xp)-G.area_A(xm))/(2*e))
        dA_err=max(abs(numA[j]-da[j]) for j in range(3))
        if dA_err<1e-3: worstA=max(worstA,dA_err)
    print(json.dumps(dict(mode=mode,regime=regime,points=n,on_a_kink_skipped=skipped,worst_value_two_ways=worstval,worst_derivative_difference=worst,worst_dA_difference=worstA)))
    sys.exit()
h0=float(sys.argv[4]); regime=sys.argv[5]
if len(sys.argv)>6: G.MUT=sys.argv[6]
VS=(0.5,2.0,6.0)          # sizes with v omega-(c) = these
cnt=dict(cells=0,cells_with_enclosures=0,cells_inside=0,cells_edge=0,cells_c0_neg=0,cells_on_kink_sigma=0,point_checks=0,quantity_checks=0,outside=0,mv_point_fail=0,
         Mv_cells=0,Mv_fail=0,bound_cells=0,bound_fail=0,share_cells=0,share_fail=0,Abar_boxes=0,Abar_fail=0,Delta_fail=0)
kinds={}; shs=[0.0,0.0]; sums_all={v:[0.0,0.0] for v in VS}; sums={v:[0.0,0.0] for v in VS}; sums_e=[0.0,0.0]; widths=[0.0]*5; worst_z=0.0
def fail(what,info=None):
    cnt['outside']+=1; kinds[what]=kinds.get(what,0)+1
    if cnt['outside']<=4: print('OUTSIDE',what,info,file=sys.stderr)
NS=int(sys.argv[7]) if len(sys.argv)>7 else 160
while cnt['cells']<N:
    x=rand_W(regime)
    if regime=='edge':
        y=list(x); y[3]+=rnd.uniform(-3,3); y[4]+=rnd.uniform(-3,3)
        if G.point(y)['inW']: continue
        for _ in range(40):
            m=[0.5*(u+v) for u,v in zip(x,y)]
            if G.point(m)['inW']: x=m
            else: y=m
    hs=[h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1),0.5*h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1)]
    c=[x[k]+hs[k]*rnd.uniform(-0.5,0.5) for k in range(5)]
    if regime=='kink' and rnd.random()<0.5: c[0]=G.ASTAR+hs[0]*rnd.uniform(-0.4,0.4)
    if c[0]-hs[0]/2<1 or c[2]-hs[2]/2<0 or math.cos(c[1]-hs[1]/2)>=1/(2*(c[0]+hs[0]/2)) or c[1]+hs[1]/2>math.pi: continue
    enc=G.cell_encl(c,hs); cnt['cells']+=1
    cnt['cells_c0_neg']+=enc['c'][0][0]<=0; cnt['cells_on_kink_sigma']+=(c[0]-hs[0]/2<G.ASTAR<c[0]+hs[0]/2)
    pts=[[c[k]+hs[k]*(0.5 if (m>>k)&1 else -0.5) for k in range(5)] for m in range(32)]+[[c[k]+hs[k]*rnd.uniform(-0.5,0.5) for k in range(5)] for _ in range(NS)]
    pc=G.point(c); wc=G.om(c,pc) if pc['rho']>0 else None
    if enc['ok']:
        cnt['cells_with_enclosures']+=1; lam,ww,e1,m2,Dl=G.mv_numbers(enc['W'],hs)
        for k in range(5): widths[k]+=2*ww[k]
    inW=0; fsum={v:0.0 for v in VS}; fsq={v:0.0 for v in VS}; fW={v:0.0 for v in VS}; fWsq={v:0.0 for v in VS}; nrand=0
    vs=[v/max(wc,1e-9) for v in VS] if wc is not None else []
    for i,pt in enumerate(pts):
        p=G.point(pt); cnt['point_checks']+=1; rand=i>=32
        for u in range(3):
            for nm,val,I in (('Y',p['Y'][u],enc['Y'][u]),('c',p['c'][u],enc['c'][u]),('s',p['su'][u],enc['s'][u]),('d',p['d'][u],enc['d'][u])):
                cnt['quantity_checks']+=1
                if not inn(val,I): fail(nm+str(u),(pt,val,I))
            if p['R'][u]>enc['R'][u]*(1+1e-12): fail('R'+str(u),(pt,p['R'][u],enc['R'][u]))
        if 'rho' in enc:
            cnt['quantity_checks']+=1
            if not inn(p['rho'],enc['rho']): fail('rho',(pt,p['rho'],enc['rho']))
            if not inn(p['delta'],enc['delta']): fail('delta')
        if enc['ok']:
            dv,info=G.d_om(pt); D=G.discs_om(pt,p)
            for u in range(3):
                cnt['quantity_checks']+=1
                if not inn(p['t'][u],enc['t'][u]): fail('t'+str(u),(pt,p['t'][u],enc['t'][u]))
                for k in range(5):
                    cnt['quantity_checks']+=1
                    if not inn(info['gt'][u][k],enc['dt'][u][k],1e-7): fail('dt%d_%d'%(u,k),(pt,info['gt'][u][k],enc['dt'][u][k]))
                for k,nm in enumerate(('l','nx','ny')):
                    cnt['quantity_checks']+=1
                    if not inn(info['ps'][u][k],enc['ps'][u][k],1e-8): fail('Psi_%s%d'%(nm,u),(pt,info['ps'][u][k],enc['ps'][u][k]))
            for k in range(5):
                cnt['quantity_checks']+=2
                if not inn(info['gr'][k],enc['grho'][k],1e-7): fail('grho%d'%k,(pt,info['gr'][k],enc['grho'][k]))
                if not inn(dv[k],enc['W'][k],1e-6): fail('dom%d'%k,(pt,dv[k],enc['W'][k]))
            for k,nm in enumerate(('Lq','Nqx','Nqy')):
                cnt['quantity_checks']+=1
                if not inn(info['Lq'][k],enc['Lq'][k],1e-8): fail(nm,(pt,info['Lq'][k],enc['Lq'][k]))
            w=G.om(pt,p); xi=[pt[k]-c[k] for k in range(5)]
            if abs(w-wc-sum(lam[k]*xi[k] for k in range(5)))>sum(ww[k]*abs(xi[k]) for k in range(5))+1e-7*(1+wc): cnt['mv_point_fail']+=1
            if abs(w-wc)>Dl+1e-9*(1+wc): cnt['Delta_fail']+=1
        if rand:
            nrand+=1; inW+=p['inW']
            if p['rho']>0:
                w=G.om(pt,p)
                for v,vv in zip(VS,vs):
                    f=pt[0]*math.exp(-vv*w); fsum[v]+=f; fsq[v]+=f*f
                    if p['inW']: fW[v]+=f; fWsq[v]+=f*f
    if enc.get('inside'): cnt['cells_inside']+=1
    # the cell bounds against the sampled means
    if wc is not None and 'rho' in enc:
        sh=G.share(c,hs,enc); frac=inW/nrand
        cnt['share_cells']+=1; shs[0]+=sh; shs[1]+=frac
        # the share is an upper bound of the true fraction p: a fault shows as more samples in W than p = sh allows
        bad=(sh**nrand<1e-7) if inW==nrand else (sh<1 and (frac-sh)/math.sqrt(sh*(1-sh)/nrand+1e-300)>5)
        if bad: cnt['share_fail']+=1; print('SHARE',c,hs,sh,frac,file=sys.stderr) if cnt['share_fail']<4 else None
        for v,vv in zip(VS,vs):
            wl=max(0.0,wc-Dl) if enc['ok'] else 0.0
            b1=sh*(c[0]+hs[0]/2)*math.exp(-vv*wl); best=b1
            if enc['ok']:
                M,_=G.M_v(vv,c,hs,wc,enc['W']); mean=fsum[v]/nrand; se=math.sqrt(max(fsq[v]/nrand-mean*mean,0)/nrand)
                cnt['Mv_cells']+=1; sums[v][0]+=min(M,(c[0]+hs[0]/2)*math.exp(-vv*wl)); sums[v][1]+=mean
                if M<mean-4*se-1e-12: cnt['Mv_fail']+=1; print('MV',v,c,hs,M,mean,se,file=sys.stderr) if cnt['Mv_fail']<4 else None
                if se>0: worst_z=max(worst_z,(mean-M)/se)
                b2=M-(1-sh)*(c[0]-hs[0]/2)*math.exp(-vv*(wc+Dl)); best=min(b1,b2)
            q=sh if sh<1 else frac; meanW=fW[v]/nrand; seW=math.sqrt((max(fWsq[v]/nrand-meanW*meanW,0)+q*(1-q)*(c[0]+hs[0]/2)**2)/nrand)
            cnt['bound_cells']+=1
            # error of the sampled integral: its own variance, and the chance of being in W taken from the share (a fault of the share shows in the test of the share)
            sums_all[v][0]+=best; sums_all[v][1]+=meanW
            if best<meanW-5*seW-1e-12: cnt['bound_fail']+=1; print('BOUND',v,c,hs,best,meanW,seW,sh,file=sys.stderr) if cnt['bound_fail']<4 else None
            if v==VS[0] and not enc.get('inside'): sums_e[0]+=best; sums_e[1]+=meanW
        if not enc.get('inside'): cnt['cells_edge']+=1
    # Ah_b of 9A.6 on the box of (sigma, phi, tau)
    if enc['ok']:
        lamA,wA,e1A,m2A,DlA=G.mv_numbers(enc['WA'],hs[:3]); Ac=G.area_A(c); ab=Ac+e1A+lamA[0]*hs[0]**2/(12*c[0]); sa=0.0; sw=0.0; mxA=0.0
        for _ in range(60):
            pt=[c[k]+hs[k]*rnd.uniform(-0.5,0.5) for k in range(3)]+[0,0]; a=G.area_A(pt); sa+=pt[0]*a; sw+=pt[0]
            if abs(a-Ac-sum(lamA[k]*(pt[k]-c[k]) for k in range(3)))>sum(wA[k]*abs(pt[k]-c[k]) for k in range(3))+1e-7*(1+Ac): cnt['Abar_fail']+=1
        cnt['Abar_boxes']+=1
        if ab<sa/sw-3*DlA/math.sqrt(60)-1e-9: cnt['Abar_fail']+=1
res=dict(mode=mode,regime=regime,h=h0,mutation=G.MUT,**cnt,kinds=kinds,mean_width_dom=[w/max(1,cnt['cells_with_enclosures']) for w in widths],worst_z_Mv=worst_z,
         bound_over_mean={str(v):(sums[v][0]/sums[v][1] if sums[v][1]>0 else None) for v in VS},edge_bound_over_mean_v05=(sums_e[0]/sums_e[1] if sums_e[1]>0 else None),sum_of_shares=shs[0],sum_of_sampled_fractions=shs[1],
         cell_bound_over_sampled_integral={str(v):(sums_all[v][0]/sums_all[v][1] if sums_all[v][1]>0 else None) for v in VS})
print(json.dumps(res))
