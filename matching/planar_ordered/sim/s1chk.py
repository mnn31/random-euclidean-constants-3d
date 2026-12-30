# s1chk.py -- FLOATS ONLY, no bound. Test of section 7A of the text (Lemmas S1, S2, the facts (a) to (c) and the
# layer form 1.4), written from its text. usage:
#   python3 s1chk.py pairs d n seeds [variant]      torus, every pair of n points
#       variant: f = the finer rooms of 1.6 with the prices of Lemma S5; mutations (must fail): nohalf | noraise0 | fine | fswap
#   python3 s1chk.py match d n sets [f]             free sets in the unit cube, shortest matching by networkx
import sys, json, numpy as np
mode=sys.argv[1]; d=int(sys.argv[2]); n=int(sys.argv[3]); cnt=int(sys.argv[4]); MUT=sys.argv[5] if len(sys.argv)>5 else ''; PAIR=sys.argv[6] if len(sys.argv)>6 else ''
# PAIR (the text (section 7C), Theorem P): nat = state A if charged, else the pair is used, and every other mutual pair is used;
#   R0 = the rule of section 7C.2: every cluster keeps its charge, a mutual pair is used exactly when it is in no cluster;
#   B = every mutual pair used and the bounds of state B; naive = every pair used, charges as before (must fail)
# in the mode match only the charges are used (the bound of S2 or S6); with f the charges are zeta^f
a,b0=(0.85,0.5) if d==2 else (0.75,0.32)
def duals(D):
    """prices and charges of Lemma S1 (or S5) from the matrix of distances; with PAIR the prices with pairs of the text (section 7C).
    Returns y (the prices in use), pi, B (charge b_T of the cluster of the point), cid, list of clusters, stats"""
    n=len(D); Dm=D+np.diag(np.full(n,np.inf)); r=Dm.min(axis=1); h=(Dm-a*r[None,:]).min(axis=1); y=np.minimum((a*r+h)/2,(1+b0)*r/2)
    order=np.argsort(Dm,axis=1)[:,:4]; cl={}
    for i in range(n):
        T=tuple(sorted((i,int(order[i,0]),int(order[i,1]))))
        if T in cl: continue
        e=sorted([(D[T[0],T[1]],T[0],T[1]),(D[T[0],T[2]],T[0],T[2]),(D[T[1],T[2]],T[1],T[2])]); mid=e[1][0]
        out=np.ones(n,bool); out[list(T)]=False
        if D[np.ix_(list(T),np.nonzero(out)[0])].min()>mid: cl[T]=(e,out)
    ybase=y; nn=np.argmin(Dm,axis=1); mutual=[(i,int(nn[i])) for i in range(n) if nn[nn[i]]==i and i<nn[i]]; stB=(PAIR=='B'); extra={}
    for rnd in ((0,1) if PAIR else (1,)):          # round 0 (only with pairs): the charges, which do not depend on the prices; then the used pairs and y'
        pi=y.copy(); B=np.zeros(n); cid=np.full(n,-1); st=dict(clusters=len(cl),charged=0,raised_all_in_price=0,with_b=0,least_cx_minus_half_r=np.inf,least_Ybar_minus_y=np.inf,
            least_s_minus_bound=np.inf,least_zs_minus_z=np.inf,worst_layer_form=0.0,worst_y_short=0.0,worst_S11=0.0,sum_zs=0.0,sum_z=0.0,least_Yz_minus_yz=np.inf); info=[]
        used=np.zeros(n,int)
        for k,(T,(e,out)) in enumerate(cl.items()):
            used[list(T)]+=1
            p,q_=e[0][1],e[0][2]; z=[u for u in T if u not in (p,q_)][0]; x,yy=(p,q_) if D[p,z]<D[q_,z] else (q_,p)
            rr=D[x,yy]; R=D[x,z]; Yz=min((1+b0)*R/2,R-rr/2) if stB else min((1+b0)*R/2,((1+a)*R-a*rr)/2); s=R-rr/2-Yz
            assert abs(r[x]-rr)<1e-12 and abs(r[yy]-rr)<1e-12 and abs(r[z]-R)<1e-12
            st['worst_y_short']=max(st['worst_y_short'],abs(y[x]-rr/2),abs(y[yy]-rr/2))                                          # (U2)
            st['least_s_minus_bound']=min(st['least_s_minus_bound'],s-(0 if stB else (1-a)*(R-rr)/2))
            Q=np.nonzero(out)[0]; du=D[np.ix_([x,yy,z],Q)]; ru=np.array([rr,rr,R])
            H=(du-a*ru[:,None]).min(axis=0); Yb=np.minimum((1+b0)*r[Q]/2,(a*r[Q]+H)/2)
            if stB: Yb=np.minimum(np.minimum((1+b0)*r[Q]/2,(a*r[Q]+du[2]-a*R)/2),np.minimum(du[0],du[1])-rr/2)
            c=du-Yb[None,:] if MUT=='nohalf' else np.minimum(du/2,du-Yb[None,:])
            st['least_cx_minus_half_r']=min(st['least_cx_minus_half_r'],float((np.minimum(du[:2]/2,du[:2]-Yb[None,:])).min()-rr/2))   # (a), (U5)
            s2=s+D[yy,z]-R; sx=s2 if MUT in ('fine','f','fswap') else s
            zs=max(0.0,float(np.minimum(c[2]-Yz,np.minimum(sx+c[0]-rr/2,s+c[1]-rr/2)).min())); z0=max(0.0,float(np.minimum(c[2]-Yz,np.minimum(c[0]-rr/2,c[1]-rr/2)).min()))
            Yp=np.array([rr/2-sx,rr/2-s,Yz]); lay=max(0.0,float(np.minimum((du/2-Yp[:,None]).min(axis=0),(du-Yp[:,None]).min(axis=0)-Yb).min()))
            if MUT in ('','f'): st['worst_layer_form']=max(st['worst_layer_form'],abs(lay-zs))
            st['least_zs_minus_z']=min(st['least_zs_minus_z'],zs-z0); st['sum_zs']+=zs; st['sum_z']+=z0
            if zs>0 or not PAIR:        # (U3), (U4): with pairs they are claimed for the charged clusters only (a cluster in state C has its pair used)
                st['least_Yz_minus_yz']=min(st['least_Yz_minus_yz'],Yz-y[z]); st['least_Ybar_minus_y']=min(st['least_Ybar_minus_y'],float((Yb-y[Q]).min()))
            if zs>0:
                st['charged']+=1; cid[list(T)]=k
                if MUT=='noraise0': pi[z]=y[z]; B[list(T)]=zs                    # all of the charge as a cluster charge: must fail (x or y against outside points)
                elif MUT in ('f','fswap'):                                       # Lemma S5
                    t=zs
                    if t<=s: px,py,pz,bb=rr/2,rr/2,y[z]+t,0.0
                    elif t<=s2: px,py,pz,bb=rr/2-(t-s)/2,rr/2+(t-s)/2,y[z]+(t+s)/2,(t-s)/2
                    else: px,py,pz,bb=rr/2-(s2-s)/2,rr/2+(s2-s)/2,y[z]+(s+s2)/2,t-(s+s2)/2
                    if MUT=='fswap': px,py=py,px                                 # the roles of x and y exchanged: must fail
                    assert px>=-1e-12 and bb>=0; pi[x]=px; pi[yy]=py; pi[z]=pz; B[list(T)]=bb; st['least_price_x_over_y']=min(st.get('least_price_x_over_y',np.inf),px/(rr/2))
                else: pi[z]=y[z]+min(s,zs); B[list(T)]=max(0.0,zs-s)
                st['raised_all_in_price']+=(zs<=s); st['with_b']+=(zs>s)
                st['worst_S11']=max(st['worst_S11'],abs(pi[x]+pi[yy]+pi[z]+B[z]-(y[x]+y[yy]+y[z]+zs)))
            info.append((T,x,yy,z,zs,s))
        assert used.max()<=1                                                     # Lemma 2
        if rnd==0:                                                               # the used pairs, then the prices with pairs
            notused=set() if PAIR in ('B','naive') else set(tuple(sorted((x,yy))) for (T,x,yy,z,zs,s) in info if (zs>0 or PAIR=='R0'))
            P=[p for p in mutual if p not in notused]; partner=np.full(n,-1)
            for (i,j) in P: partner[i]=j; partner[j]=i
            base=(a*r[:,None]+Dm-a*r[None,:])/2; pt=Dm-r[None,:]/2; usep=(partner[None,:]>=0)&(partner[None,:]!=np.arange(n)[:,None])
            y=np.minimum(np.where(usep,pt,base).min(axis=1),(1+b0)*r/2)
            # 5.1 of the text (section 7C): the same price from the levels c and c'
            sr=Dm/r[:,None]; xs=np.where(usep,2*sr-1-r[None,:]/r[:,None],sr-(1-a)-a*r[None,:]/r[:,None]).min(axis=1); lev=(r/2)*(1+np.clip(xs,0,b0))
            # (M3): a cluster with one point of a mutual pair holds both, and the pair is its shortest edge
            inT={u:(T,x,yy) for (T,x,yy,z,zs,s) in info for u in T}; m3=sum(1 for (i,j) in mutual for u in (i,j) if u in inT and set((i,j))!=set(inT[u][1:]))
            extra=dict(mutual_pairs=len(mutual),used_pairs=len(P),M3_fails=m3,worst_level_form=float(np.abs(lev-y).max()),least_yprime_minus_y=float((y-ybase).min()),sum_gain_of_price=float((y-ybase).sum()),
                       worst_pair_point_minus_half_r=float(max([abs(y[i]-r[i]/2) for p in mutual for i in p]+[0.0])))
    st.update(extra)
    return y,pi,B,cid,info,st
def torus(P,L):
    x=np.abs(P[:,None,:]-P[None,:,:]); x=np.minimum(x,L-x); return np.sqrt((x*x).sum(axis=2))
if mode=='pairs':
    tot=dict(pairs=0,least_slack=np.inf,fail=0,pairs_two_charged=0,least_two_charged=np.inf,pairs_raised_z=0,least_raised_z=np.inf,pairs_inside=0,least_inside=np.inf,fail_inside=0,fail_two_charged=0)
    agg=None
    for seed in range(cnt):
        rng=np.random.default_rng(7000+seed); L=n**(1.0/d); P=rng.random((n,d))*L; D=torus(P,L)
        y,pi,B,cid,info,st=duals(D)
        same=(cid[:,None]==cid[None,:])&(cid[:,None]>=0); sl=D-pi[:,None]-pi[None,:]-np.where(same,0.0,B[:,None]+B[None,:]); iu=np.triu_indices(n,1)
        s_=sl[iu]; tot['pairs']+=len(s_); tot['least_slack']=min(tot['least_slack'],float(s_.min())); tot['fail']+=int((s_<-1e-12).sum())
        two=((cid[:,None]>=0)&(cid[None,:]>=0)&~same)[iu]; tot['pairs_two_charged']+=int(two.sum()); tot['fail_two_charged']+=int((s_[two]<-1e-12).sum())
        if two.any(): tot['least_two_charged']=min(tot['least_two_charged'],float(s_[two].min()))
        rz=np.abs(pi-y)>1e-15; m=((rz[:,None]|rz[None,:])&~same)[iu]; tot['pairs_raised_z']+=int(m.sum())
        if m.any(): tot['least_raised_z']=min(tot['least_raised_z'],float(s_[m].min()))
        ins=same[iu]; tot['pairs_inside']+=int(ins.sum()); tot['fail_inside']+=int((s_[ins]<-1e-12).sum())
        if ins.any(): tot['least_inside']=min(tot['least_inside'],float(s_[ins].min()))
        if agg is None: agg=dict(st)
        else:
            for k_ in st: agg[k_]=min(agg[k_],st[k_]) if k_.startswith('least') else max(agg[k_],st[k_]) if k_.startswith('worst') else agg[k_]+st[k_]
    print(json.dumps(dict(mode=mode,d=d,n=n,sets=cnt,a=a,b0=b0,mutation=MUT,pairs_rule=PAIR,**tot,**{k_:float(v) for k_,v in agg.items()})))
else:
    import networkx as nx
    def best(D,idx):
        G=nx.Graph(); big=float(D.max())+1
        for i in range(len(idx)):
            for j in range(i+1,len(idx)): G.add_edge(i,j,weight=big-D[idx[i],idx[j]])
        M=nx.max_weight_matching(G,maxcardinality=True); return sum(D[idx[i],idx[j]] for i,j in M)
    least=np.inf; cases=0; fail=0; gain=0.0; base=0.0; rng=np.random.default_rng(9000+d)
    for t in range(cnt):
        P=rng.random((n,d)); D=np.sqrt(((P[:,None,:]-P[None,:,:])**2).sum(axis=2)); y,pi,B,cid,info,st=duals(D)
        # X = all points (one free if n is odd, three choices of the free point), and X = a part of V (the points with first coordinate below 0.7)
        for part in (0,1):
            X=np.arange(n) if part==0 else np.nonzero(P[:,0]<0.7)[0]
            frees=[None] if len(X)%2==0 else list(rng.choice(X,size=min(3,len(X)),replace=False))+[z for (T,x,yy,z,zs,s) in info if zs>0 and z in X][:2]
            for vs in frees:
                idx=[v for v in X if v!=vs]; inX=set(idx)
                if len(idx)<2: continue
                bound=y[idx].sum()+sum(zs for (T,x,yy,z,zs,s) in info if all(u in inX for u in T)); m=best(D,idx)
                cases+=1; least=min(least,m-bound); fail+=(m<bound-1e-10); gain+=sum(zs for (T,x,yy,z,zs,s) in info if all(u in inX for u in T)); base+=y[idx].sum()
    print(json.dumps(dict(mode=mode,d=d,n=n,sets=cnt,variant=MUT,pairs_rule=PAIR,cases=cases,fail=int(fail),least_matching_minus_bound=float(least),mean_charges_over_mean_prices=gain/base)))
