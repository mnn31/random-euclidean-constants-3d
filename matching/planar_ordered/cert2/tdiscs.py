# Test of discs.h (both of its methods) against areas computed by slices.
#   python tdiscs.py BINARY [seed]          (BINARY = tdiscs.c compiled)
# Second way (plain doubles, numpy): slices at right angles to the x axis. On the line x = s a disc is an interval,
# the intersection of discs is the intersection of the intervals, the union is the union of the intervals. The
# length is integrated over s on the panels between all the points where its formula can change (ends of the discs,
# points where two circles meet), with s = p + (q - p)(1 - cos t)/2 and 48 Gauss points in t, which removes the
# square roots at the ends (an adaptive rule where an end of a disc lies close to a panel). Nothing of the
# boundary-arc method of discs.h is used here.
import sys, subprocess, math, random, itertools
import numpy as np
from scipy.integrate import quad_vec
exe=sys.argv[1]; seed=int(sys.argv[2]) if len(sys.argv)>2 else 1
random.seed(seed)
GT,GW=np.polynomial.legendre.leggauss(48); GT=(GT+1)*math.pi/2; GW=GW*math.pi/2
def ref(D):
    D=[d for d in D if d[2]>0]; n=len(D)
    br=set()
    for (x,y,r) in D: br.add(x-r); br.add(x+r)
    for i in range(n):
        for j in range(i+1,n):
            (x1,y1,r1),(x2,y2,r2)=D[i],D[j]; d=math.hypot(x2-x1,y2-y1)
            if d==0 or d>r1+r2 or d<abs(r1-r2): continue
            a=(d*d+r1*r1-r2*r2)/(2*d); h=math.sqrt(max(0.0,r1*r1-a*a)); ex,ey=(x2-x1)/d,(y2-y1)/d
            br.add(x1+a*ex-h*ey); br.add(x1+a*ex+h*ey)
    br=sorted(br); res={}
    def lengths(s):
        lo=[]; hi=[]; ok=[]
        for (x,y,r) in D:
            q=r*r-(s-x)**2; h=np.sqrt(np.maximum(q,0.0)); lo.append(np.where(q>0,y-h,np.inf)); hi.append(np.where(q>0,y+h,-np.inf)); ok.append(q>0)
        out={}
        for k in range(1,n+1):
            for T in itertools.combinations(range(n),k):
                l=np.max([lo[i] for i in T],axis=0); u=np.min([hi[i] for i in T],axis=0); out[T]=np.where(np.isfinite(l)&np.isfinite(u),np.maximum(u-l,0.0),0.0)
        # union: sort intervals by lower end at every node
        L=np.array(lo); U=np.array(hi); order=np.argsort(L,axis=0); Ls=np.take_along_axis(L,order,0); Us=np.take_along_axis(U,order,0)
        tot=np.zeros_like(s); cur=np.full_like(s,-np.inf)
        for i in range(n):
            a=Ls[i]; b=Us[i]; good=np.isfinite(a)&np.isfinite(b)
            add=np.where(good,np.maximum(b-np.maximum(a,cur),0.0),0.0); tot+=add; cur=np.where(good,np.maximum(cur,b),cur)
        out['U']=tot; return out
    ends=[x-r for x,y,r in D]+[x+r for x,y,r in D]
    for p,q in zip(br[:-1],br[1:]):
        if not q>p: continue
        # an end of a disc close to the panel but not at its ends: the square root is nearly singular there and
        # the fixed rule is not enough; then an adaptive rule is used
        risky=any(e!=p and e!=q and p-0.5*(q-p)<e<q+0.5*(q-p) for e in ends)
        if not risky:
            s=p+(q-p)*(1-np.cos(GT))/2; w=GW*(q-p)/2*np.sin(GT); o=lengths(s)
            for k,v in o.items(): res[k]=res.get(k,0.0)+float(np.dot(w,v))
        else:
            keys=None
            def f(t):
                nonlocal keys
                o=lengths(np.array([p+(q-p)*(1-math.cos(t))/2])); 
                if keys is None: keys=list(o.keys())
                return np.array([o[k][0] for k in keys])*(q-p)/2*math.sin(t)
            val,err=quad_vec(f,0.0,math.pi,epsabs=1e-14,epsrel=1e-13,limit=400)
            for k,v in zip(keys,val): res[k]=res.get(k,0.0)+float(v)
    return res,D
def fmt(D): return "%d "%len(D)+" ".join("%s %s %s"%(repr(x),repr(y),repr(r)) for x,y,r in D)
PY=[(3,4,5),(4,3,5),(5,0,5),(0,5,5),(5,12,13),(12,5,13),(8,15,17),(15,8,17),(7,24,25),(24,7,25),(20,21,29)]
def rnd(): n=random.choice([2,3,4]); return [(random.uniform(-1,1),random.uniform(-1,1),random.uniform(0.1,1.5)) for _ in range(n)]
def lat(): n=random.choice([2,3,4]); return [(random.randint(-20,20)/20,random.randint(-20,20)/20,random.randint(1,30)/20) for _ in range(n)]
def lat8(): n=random.choice([2,3,4]); return [(random.randint(-8,8)/8,random.randint(-8,8)/8,random.randint(1,12)/8) for _ in range(n)]
def through():                       # circles through one point (exact in doubles): centres at Pythagorean points, radius = their distance
    n=random.choice([3,4]); sc=random.choice([1.0,0.25,0.125]); D=[]
    for _ in range(n):
        a,b,r=random.choice(PY); a*=random.choice([1,-1]); b*=random.choice([1,-1]); D.append((a*sc,b*sc,r*sc))
    return D
def special():
    D=lat8(); k=random.randint(0,3)
    if k==0: D.append(D[0])                                        # equal discs
    elif k==1: D.append((D[0][0],D[0][1],D[0][2]+random.choice([-0.125,0.125,0.5])))   # same centre
    elif k==2: D[random.randrange(len(D))]=(0.25,0.5,0.0)              # an empty disc
    else: D=[D[0],D[0],D[0]]+D[1:2]
    random.shuffle(D); return D[:4]
def near():                          # a lattice case moved by a tiny amount
    D=lat8(); e=10.0**random.uniform(-15,-8); return [(x+random.uniform(-e,e),y+random.uniform(-e,e),r+random.uniform(-e,e)) for x,y,r in D]
def touch():                         # tangent discs along a line and nested tangent discs
    r=[random.randint(1,8)/8 for _ in range(4)]; D=[(0.0,0.0,r[0]),(r[0]+r[1],0.0,r[1])]
    if random.random()<0.5: D.append((r[0]-r[2] if r[2]<r[0] else r[0]+r[2],0.0,r[2]))
    D.append((0.0,r[0]+r[3] if random.random()<0.5 else abs(r[0]-r[3]),r[3])); return D[:4]
def rnd56(): n=random.choice([5,6]); return [(random.uniform(-1,1),random.uniform(-1,1),random.uniform(0.1,1.5)) for _ in range(n)]
def lat56(): n=random.choice([5,6]); return [(random.randint(-8,8)/8,random.randint(-8,8)/8,random.randint(1,12)/8) for _ in range(n)]
FAM=[("five and six discs, random",rnd56,500),("five and six discs, lattice 1/8",lat56,500),("random",rnd,1500),("lattice 1/20",lat,1500),("lattice 1/8",lat8,1500),("circles through one point",through,400),("equal, same centre, empty",special,600),("lattice moved by 1e-15..1e-8",near,800),("tangent chains",touch,400)]
allbad=0
for name,gen,N in FAM:
    cases=[gen() for _ in range(N)]
    out=subprocess.run([exe],input="\n".join(fmt(D) for D in cases)+"\n",capture_output=True,text=True).stdout.strip().split("\n")
    assert len(out)==N,(len(out),N)
    bad=0; fail=0; nv=0; wmax=0.0; wl=[]; wl2=[]; zw=0; gmax=0.0
    for D,line in zip(cases,out):
        p=line.split(); fail+=int(p[0]); n=int(p[1]); v=[float(t) for t in p[2:2+2*(2**n-1)]]; iu=p.index('U'); U=(float(p[iu+1]),float(p[iu+2]))
        fail+=int(p[p.index('F')+1])
        sw=None
        if 'S' in p: js=p.index('S'); sw=[float(t) for t in p[js+1:js+3+2*(2**n-1)]]        # the second way: union, then the intersections
        r,Dp=ref(D); scale=max([d[2]**2 for d in D]+[1e-300]); tol=2e-11*scale+1e-13
        # masks of the program refer to the positions in D; the reference dropped the empty discs
        pos=[i for i in range(n) if D[i][2]>0]
        for m in range(1,2**n):
            idx=[i for i in range(n) if m>>i&1]; lo,hi=v[2*(m-1)],v[2*(m-1)+1]
            val=0.0 if any(D[i][2]<=0 for i in idx) else r.get(tuple(pos.index(i) for i in idx),0.0)
            nv+=1; w=(hi-lo)/scale; wl.append(w); wmax=max(wmax,w)
            if not (lo-tol<=val<=hi+tol): bad+=1; print("   OUTSIDE:",name,fmt(D),"mask",m,"enclosure",lo,hi,"slices",val)
            if sw:
                lo2,hi2=sw[2+2*(m-1)],sw[3+2*(m-1)]; nv+=1; w2=(hi2-lo2)/scale; wl2.append(w2)
                if not (lo2-tol<=val<=hi2+tol): bad+=1; print("   OUTSIDE (sweep):",name,fmt(D),"mask",m,"enclosure",lo2,hi2,"slices",val)
                if hi2<lo or lo2>hi: bad+=1; print("   THE TWO WAYS APART:",name,fmt(D),"mask",m)
        val=r.get('U',0.0); nv+=1; w=(U[1]-U[0])/scale; wl.append(w); wmax=max(wmax,w)
        if not (U[0]-tol<=val<=U[1]+tol): bad+=1; print("   OUTSIDE:",name,fmt(D),"union",U,"slices",val)
        if sw:
            nv+=1; wl2.append((sw[1]-sw[0])/scale)
            if not (sw[0]-tol<=val<=sw[1]+tol): bad+=1; print("   OUTSIDE (sweep):",name,fmt(D),"union",sw[:2],"slices",val)
        if 'G' in p:
            ig=p.index('G'); g=(float(p[ig+1]),float(p[ig+2])); lo,hi=v[4],v[5]      # the lens both ways: the intervals must meet
            if g[1]<lo or g[0]>hi: bad+=1; print("   LENS BOTH WAYS APART:",fmt(D),g,lo,hi)
    wl=np.array(wl); allbad+=bad+fail; wl2=np.array(wl2) if wl2 else np.array([0.0])
    print("%-30s %5d cases, %6d values: outside %d, fail flags %d; width/r^2: median %.1e, 99 per cent %.1e, largest %.1e; sweep: median %.1e, 99 per cent %.1e, largest %.1e"%(name,N,nv,bad,fail,np.median(wl),np.quantile(wl,0.99),wmax,np.median(wl2),np.quantile(wl2,0.99),wl2.max()))
print("ALL FAMILIES: values outside or fail flags:",allbad)
