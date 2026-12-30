# Test of the box bounds of m113.c against sampled points (floats, own area routine: arcs of the boundary of a union).
# usage: python tbox113.py <path of m113> [seed]
# For random boxes (k = 1, 2, 3 cells and a slice) the program prints u_lo, u_hi, d_lo, d_hi, the share f, G and its bound v.
# Here points of the box are drawn from the measure s_1 .. s_k ds dt dx and checked:
#   every share (per cell, per pair, and f) against 1500 points per box; every second box lies at the edge of Omega;
#   u_lo <= u <= u_hi and d_lo <= d <= d_hi at every point (where the program set them);
#   k = 1, 3: f >= share of the points in Omega, v >= mean of [Omega] psi_k, mean of u - u_lo >= G;
#   k = 2:    f <= share of the points in Omega, v <= mean of [Omega] psi_2, mean of u <= ubar (printed in the place of G);
# the three statistical checks with 5 standard errors. Ring lines: the mean of alpha lies between ab_lo and ab_hi.
import sys, math, random, subprocess
exe=sys.argv[1]; seed=int(sys.argv[2]) if len(sys.argv)>2 else 1; random.seed(seed)
A_=17/20
def cfun(x,s): return (20*s-3-20*x)/17
def bfun(x): return 1-20*x/17
def mfun(x): return 1+20*x/3
def union_area(D):
    # D: list of (x, y, r); area of the union by Green's formula over the free arcs of every circle
    D=[d for d in D if d[2]>0]; tot=0.0
    for i,(x,y,r) in enumerate(D):
        iv=[]; dead=False
        for j,(X,Y,Rr) in enumerate(D):
            if j==i: continue
            dx=X-x; dy=Y-y; d=math.hypot(dx,dy)
            if d+r<=Rr:
                if d==0 and r==Rr and j>i: continue          # equal discs: keep the first
                dead=True; break
            if d>=r+Rr or d+Rr<=r: continue
            th=math.atan2(dy,dx); ph=math.acos(max(-1.0,min(1.0,(d*d+r*r-Rr*Rr)/(2*d*r))))
            a=th-ph; b=th+ph
            while a<-math.pi: a+=2*math.pi; b+=2*math.pi
            if b>math.pi: iv.append((a,math.pi)); iv.append((-math.pi,b-2*math.pi))
            else: iv.append((a,b))
        if dead: continue
        iv.sort(); free=[]; cur=-math.pi
        for a,b in iv:
            if a>cur: free.append((cur,a))
            cur=max(cur,b)
        if cur<math.pi: free.append((cur,math.pi))
        for a,b in free:
            tot+=0.5*(r*r*(b-a)+r*x*(math.sin(b)-math.sin(a))-r*y*(math.cos(b)-math.cos(a)))
    return tot
def psi(k,u,d):
    q=k+1.5; return (1+u/math.pi)**(-q)-(1+(u+d)/math.pi)**(-q)
def run(args):
    out=subprocess.run([exe,"boxes"]+[str(a) for a in args],capture_output=True,text=True).stdout.splitlines()
    return out
bad=0; nbox=0; npt=0; nring=0; tight=[1e9,1e9,1e9]
CASES=[("22/72","23/72",0.05,3,128,4,2),("22/72","23/72",0.02,3,256,4,0),("34/72","35/72",0.05,3,128,4,2),("9/72","10/72",0.035,3,192,4,2),("1/128","2/128",0.02,3,256,4,2),("63/128","1/2",0.07,3,96,4,2),("5/16","41/128",0.0125,3,512,4,0),("22/72","23/72",0.04,3,128,1,0),("30/72","31/72",0.04,3,160,2,2),("15/72","16/72",0.03,3,192,1,0)]
for (x0s,x1s,h,g,N,nsub,nl) in CASES:
    out=run([x0s,x1s,h,g,N,nsub,nl,seed,240]); rings={}; SL=None; nb0=nbox; bad0=bad
    for line in out:
        p=line.split()
        if p[0]=="SL": x0=float(p[1]); x1=float(p[2]); N=int(p[4]); b0d=float(p[10]); b1d=float(p[12])
        elif p[0]=="RING":
            r=int(p[1]); rings[r]=dict(s0=float(p[2]),s1=float(p[3]),full=int(p[5]),ab=(float(p[17]),float(p[18])),top=float(p[20]))
            # mean of alpha over ring x slice
            S=rings[r]; vals=[]
            for _ in range(300):
                s=math.sqrt(S['s0']**2+random.random()*(S['s1']**2-S['s0']**2)); x=x0+random.random()*(x1-x0)
                vals.append(union_area([(0,0,1),(s,0,cfun(x,s))])-math.pi)
            mean=sum(vals)/len(vals); se=(sum((v-mean)**2 for v in vals)/len(vals)/len(vals))**0.5; nring+=1
            if not (S['ab'][0]-5*se-1e-12<=mean<=S['ab'][1]+5*se+1e-12): bad+=1; print("   RING MEAN OUTSIDE",x0s,x1s,r,S['ab'],mean,se)
        elif p[0]=="BOX":
            k=int(p[1]); cells=[(int(p[2+3*i]),int(p[3+3*i]),int(p[4+3*i])) for i in range(k)]; q=p[2+3*k:]
            ulo=float(q[1]); uhi=float(q[3]); dlo=float(q[5]); dhi=float(q[7]); f=float(q[9]); G=float(q[11]); v=float(q[13]); nbox+=1
            # the shares alone, with many points (no areas): every condition and all together
            extra=q[14:]; cellsh=[(float(extra[8*i+1]),float(extra[8*i+3])) for i in range(k)]; pq=extra[8*k:]
            pairs=[(i,j) for i in range(k) for j in range(i+1,k)]; pairsh=[(float(pq[13*n+1]),float(pq[13*n+3])) for n in range(len(pairs))]
            M2=1500; ce=[0]*k; cp=[0]*len(pairs); call=0
            for _ in range(M2):
                x=x0+random.random()*(x1-x0); P=[]
                for (r,kap,hh) in cells:
                    S=rings[r]; s=math.sqrt(S['s0']**2+random.random()*(S['s1']**2-S['s0']**2)); t=(2*math.pi/N)*(kap+random.random())
                    if hh: t=-t
                    P.append((s*math.cos(t),s*math.sin(t),cfun(x,s),s))
                okc=[(math.hypot(pp[0]-1,pp[1])>=pp[2]) for pp in P]; okm=[(pp[3]<mfun(x)) for pp in P]
                okp=[(math.hypot(P[i][0]-P[j][0],P[i][1]-P[j][1])>=max(P[i][2],P[j][2])) for (i,j) in pairs]
                for i in range(k):
                    if okc[i] and okm[i]: ce[i]+=1
                for n in range(len(pairs)):
                    if okp[n]: cp[n]+=1
                if all(okc) and all(okm) and all(okp): call+=1
            def far(count,share,up):   # is the share on the wrong side of the sampled fraction by more than 5 standard errors
                fr=count/M2; se=max((fr*(1-fr)/M2)**0.5,1.0/M2)
                return (share<fr-5*se) if up else (share>fr+5*se)
            for i in range(k):
                if far(ce[i],cellsh[i][0],True): bad+=1; print("   CELL SHARE (CAN HOLD) TOO SMALL",x0s,x1s,cells[i],cellsh[i],ce[i]/M2)
                if rings[cells[i][0]]['full'] and far(ce[i],cellsh[i][1],False): bad+=1; print("   CELL SHARE (SURELY) TOO LARGE",x0s,x1s,cells[i],cellsh[i],ce[i]/M2)
            for n in range(len(pairs)):
                if far(cp[n],pairsh[n][0],True): bad+=1; print("   PAIR SHARE (CAN HOLD) TOO SMALL",x0s,x1s,line[:60],pairsh[n],cp[n]/M2)
                if far(cp[n],pairsh[n][1],False): bad+=1; print("   PAIR SHARE (SURELY) TOO LARGE",x0s,x1s,line[:60],pairsh[n],cp[n]/M2)
            if far(call,f,k!=2): bad+=1; print("   SHARE OF OMEGA ON THE WRONG SIDE",x0s,x1s,line[:60],f,call/M2)
            M=60; us=[]; ds=[]; oms=[]; vals=[]
            for _ in range(M):
                x=x0+random.random()*(x1-x0); pts=[]
                for (r,kap,hh) in cells:
                    S=rings[r]; s=math.sqrt(S['s0']**2+random.random()*(S['s1']**2-S['s0']**2)); t=(2*math.pi/N)*(kap+random.random())
                    if hh: t=-t
                    pts.append((s,t))
                discs=[(s*math.cos(t),s*math.sin(t),cfun(x,s)) for (s,t) in pts]
                U=union_area([(0,0,1)]+discs); u=U-math.pi; d=union_area([(0,0,1),(1,0,bfun(x))]+discs)-U
                om=all(1<=s<mfun(x) for (s,t) in pts) and all(math.hypot(dd[0]-1,dd[1])>=dd[2] for dd in discs) and all(math.hypot(discs[i][0]-discs[j][0],discs[i][1]-discs[j][1])>=max(discs[i][2],discs[j][2]) for i in range(k) for j in range(i+1,k))
                us.append(u); ds.append(d); oms.append(1.0 if om else 0.0); vals.append(psi(k,u,d) if om else 0.0); npt+=1
            tol=1e-9
            def stat(a):
                m=sum(a)/len(a); return m,(sum((t-m)**2 for t in a)/len(a)/len(a))**0.5
            fm,fse=stat(oms); vm,vse=stat(vals); um,use=stat(us)
            fse=max(fse,0.5/M)
            if k in (1,3):
                if min(us)<ulo-tol or max(us)>uhi+tol or min(ds)<dlo-tol or max(ds)>dhi+tol: bad+=1; print("   U OR D OUTSIDE",x0s,x1s,line[:60],min(us),max(us),min(ds),max(ds))
                if f<fm-5*fse: bad+=1; print("   SHARE TOO SMALL",x0s,x1s,line[:60],f,fm)
                if v<vm-5*vse-1e-15: bad+=1; print("   UPPER BOUND BELOW THE MEAN",x0s,x1s,line[:60],v,vm,vse)
                if f>0 and um-ulo<G-5*use-tol: bad+=1; print("   G TOO LARGE",x0s,x1s,line[:60],G,um-ulo)
                if vm>0 and v>0: tight[k-1]=min(tight[k-1],v/vm)
            else:
                if f>0:
                    if max(us)>uhi+tol or min(ds)<dlo-tol: bad+=1; print("   U OR D OUTSIDE (k = 2)",x0s,x1s,line[:60],max(us),uhi,min(ds),dlo)
                    if f<1 and (min(us)<ulo-tol or max(ds)>dhi+tol): bad+=1; print("   U_LO OR D_HI WRONG (k = 2)",x0s,x1s,line[:60])
                    if um>G+5*use+tol: bad+=1; print("   UBAR TOO SMALL",x0s,x1s,line[:60],G,um)
                if f>fm+5*fse: bad+=1; print("   SHARE TOO LARGE",x0s,x1s,line[:60],f,fm)
                if v>vm+5*vse+1e-15: bad+=1; print("   LOWER BOUND ABOVE THE MEAN",x0s,x1s,line[:60],v,vm,vse)
                if vm>0 and v>0: tight[1]=min(tight[1],vm/v)
        elif p[0]=="FAILS" and int(p[1])!=0: bad+=1; print("   FAIL FLAGS",p[1])
    print("slice (%s, %s] h %g N %d nl %d: %d boxes, wrong %d"%(x0s,x1s,h,N,nl,nbox-nb0,bad-bad0)); sys.stdout.flush()
print("ALL: %d boxes, %d points, %d rings: wrong %d; closest ratios seen: bound/mean k = 1: %.3f, mean/bound k = 2: %.3f, bound/mean k = 3: %.3f"%(nbox,npt,nring,bad,tight[0],tight[1],tight[2]))
