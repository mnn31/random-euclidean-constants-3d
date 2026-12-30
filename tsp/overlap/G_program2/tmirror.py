# Mirror test of the two ends S^- and S^+ of NOTE2.md, section 2, for one box and one level.
#   python tmirror.py SRCDIR WORKDIR TABLE [seed] [cases]
# The C side is a copy of ovl2.c with ONE added statement that prints the values Slo, Shi of a chosen level (made here, in
# WORKDIR; ovl2.c itself is not changed). The Python side takes only the box, the level and the displacements delta printed
# by the program, builds the sets of NOTE2.md section 2 at the reference triangle as inequalities, measures their
# volumes on a jittered grid of points (no formula for volumes), and forms exp(-|Omega|) Q(|cells|).
# The displacements have their own test (tdisp.py).
import sys, os, subprocess, math, random, re
import numpy as np
src,work,table=sys.argv[1],sys.argv[2],sys.argv[3]; seed=int(sys.argv[4]) if len(sys.argv)>4 else 1; NC=int(sys.argv[5]) if len(sys.argv)>5 else 12
random.seed(seed); rng=np.random.default_rng(seed)
s=open(os.path.join(src,'ovl2.c')).read()
a='''            for(int t=0;t<8;t++) if(!(t&forced)) Shi[t|forced]=up_mul(E,Q[t]); }
'''
assert s.count(a)==1
b=a+'''        if(getenv("DBGN")){ if(out->nlev==atol(getenv("DBGN"))){ printf("LEVEL %d %d %d forced %d dl %.17g %.17g %.17g\\nSLO",lx,ly,lz,forced,dl[0],dl[1],dl[2]); for(int t=0;t<8;t++) printf(" %.12e",Slo[t]); printf("\\nSHI"); for(int t=0;t<8;t++) printf(" %.12e",Shi[t]); printf("\\n"); } }
'''
open(os.path.join(work,'ovl2_dbg.c'),'w').write(s.replace(a,b))
for f in ('geom.h','iv.h','ivx.h'): open(os.path.join(work,f),'w').write(open(os.path.join(src,f)).read())
exe=os.path.join(work,'ovl2_dbg')
subprocess.run(['gcc','-O2','-frounding-math','-ffp-contract=off','-fno-fast-math','-fopenmp',os.path.join(work,'ovl2_dbg.c'),'-o',exe,'-lm'],check=True)
# the table: only the radii are needed here
K=None; RHO=None
for l in open(table):
    if l.startswith('K'): K=int(l[1:])
    elif l.startswith('RHO20'): RHO=[0]+[int(t) for t in l.split()[1:]]
def shell(x1):
    for k in range(1,K+1):
        if x1<=RHO[k]: return k
    return K+1
CM=[1,2,4,3,5,6,7]
def Qtypes(q):          # q: dict C -> mean; returns the 8 values, bit v set = at least two points count for v
    st={(0,0,0):1.0}
    for C in CM:
        m=q.get(C,0.0)
        if m<=0: continue
        w=[1.0,m,math.expm1(m)-m]; nw={}
        for n,cur in st.items():
            for k in range(3):
                a=tuple(min(2,n[v]+(k if C>>v&1 else 0)) for v in range(3)); nw[a]=nw.get(a,0.0)+cur*w[k]
        st=nw
    Q=[0.0]*8
    for n,cur in st.items(): Q[(n[0]==2)|(n[1]==2)<<1|(n[2]==2)<<2]+=cur
    return Q
def volumes(p0,eps,inner,outer,beta,free,N=150):
    # points of a jittered grid; Z = lens(beta) u balls(eps); cells: |u - v| < inner_v for v in C, >= outer_v for free v not in C
    a,b,c=p0; xi=(a*a-b*b)/(2*c); eta=math.sqrt((a+b+c)*(-a+b+c)*(a-b+c)*(a+b-c))/(2*c)
    V=np.array([[xi,eta,0.0],[-c/2,0,0],[c/2,0,0]]); R=max(max(outer),max(eps),beta)+1e-9
    lo=V.min(0)-R; hi=V.max(0)+R; lo[2]=0.0                                   # symmetric in the third coordinate: half space, volume doubled
    vol={}; om=0.0; cellv=np.prod((hi-lo)/N)*2
    for iz in range(N):
        g=[(np.arange(N)+rng.random(N))/N*(hi[k]-lo[k])+lo[k] for k in range(2)]; z=lo[2]+(iz+rng.random())/N*(hi[2]-lo[2])
        X,Y=np.meshgrid(g[0],g[1],indexing='ij'); d=[np.sqrt((X-V[v,0])**2+(Y-V[v,1])**2+z*z) for v in range(3)]
        inZ=((d[1]<beta)&(d[2]<beta))|(d[0]<eps[0])|(d[1]<eps[1])|(d[2]<eps[2])
        inO=inZ.copy()
        for v in free: inO|=d[v]<outer[v]
        om+=inO.sum()
        for C in CM:
            if any((C>>v&1) and v not in free for v in range(3)): continue
            m=~inZ
            for v in free: m&= (d[v]<inner[v]) if (C>>v&1) else (d[v]>=outer[v])
            vol[C]=vol.get(C,0.0)+m.sum()
    return om*cellv,{C:v*cellv for C,v in vol.items()}
worst=0; n=0; shown=0; wlo=0; whi=0; bad=0
for case in range(NC):
    h=random.choice([0.25,0.125,0.0625])
    while True:
        c=random.uniform(6,31); b=random.uniform(max(4,c/2+0.8),c); a=random.uniform(max(2.0,c-b+1.0),b)
        q=lambda t: math.floor(t/h)*h
        e0=[q(a),q(b),q(c)]; e1=[t+h for t in e0]
        if e1[2]<e0[0]+e0[1] and e1[0]<=e0[1] and e1[1]<=e0[2]: break
    out=subprocess.run([exe,table,"BOX"]+[repr(v) for p in zip(e0,e1) for v in p],capture_output=True,text=True,env={"DBGN":"%d"%random.randint(1,260)}).stdout
    if "LEVEL" not in out: continue                       # the box has fewer levels with a non-zero difference
    L=out.split("LEVEL")[1].split("\n"); f=L[0].split(); lev=[int(t) for t in f[0:3]]; forced=int(f[4]); dl=[float(t) for t in f[6:9]]
    Slo=[float(t) for t in L[1].split()[1:]]; Shi=[float(t) for t in L[2].split()[1:]]
    p0=[0.5*(u+v) for u,v in zip(e0,e1)]; mv=[shell(e1[1]),shell(e1[2]),shell(e1[2])]; free=[v for v in range(3) if mv[v]<=K]
    assert forced==sum(1<<v for v in range(3) if mv[v]==K+1)
    r=[RHO[lev[v]-1] for v in range(3)]; dyz=max(dl[1],dl[2])
    # lower end
    eps=[r[v]+dl[v] for v in range(3)]; iota=[max(eps[v],RHO[mv[v]]-dl[v]) if v in free else eps[v] for v in range(3)]; omega=[max(eps[v],RHO[mv[v]]+dl[v]) if v in free else eps[v] for v in range(3)]
    om,cv=volumes(p0,eps,iota,omega,e1[1]+dyz,free); Q=Qtypes({C:v/8000 for C,v in cv.items()}); mine_lo=[0.0]*8; tol_lo=0.003+0.001*om/8000
    for t in range(8):
        if not (t&forced): mine_lo[t|forced]=math.exp(-om/8000)*Q[t]
    # upper end
    eps=[max(r[v]-dl[v],0) for v in range(3)]; mu=[max(eps[v],RHO[mv[v]]+dl[v]) if v in free else eps[v] for v in range(3)]; chi=[max(eps[v],RHO[mv[v]]-dl[v]) if v in free else eps[v] for v in range(3)]
    om,cv=volumes(p0,eps,mu,chi,max(e0[1]-dyz,0),free); Q=Qtypes({C:v/8000 for C,v in cv.items()}); mine_hi=[0.0]*8; tol_hi=0.003+0.001*om/8000
    for t in range(8):
        if not (t&forced): mine_hi[t|forced]=math.exp(-om/8000)*Q[t]
    big=max(max(mine_hi),1e-300)
    for t in range(8):
        for cval,pval,nm in ((Slo[t],mine_lo[t],'lower'),(Shi[t],mine_hi[t],'upper')):
            if math.isinf(cval): continue
            n+=1; dev=abs(cval-pval)/big; worst=max(worst,dev)
            if nm=='lower': wlo=max(wlo,(cval-pval)/big)          # the program's lower end should not be above the mirror
            else: whi=max(whi,(pval-cval)/big)                    # the program's upper end should not be below it
            # the grid has an error of about 0.0007 of a volume, and the value is exp(-volume): tolerance 0.003 + 0.001 * volume
            if (nm=='lower' and (cval-pval)/big>tol_lo) or (nm=='upper' and (pval-cval)/big>tol_hi): bad+=1; print("WRONG SIDE: box",e0,h,"level",lev,"type",t,nm,"program %.6e mirror %.6e"%(cval,pval))
    if shown<6:
        shown+=1; print("box side %.4f at (%.3f, %.3f, %.3f), level %s, forced %d, delta %.3f %.3f %.3f"%(h,e0[0],e0[1],e0[2],lev,forced,*dl))
        print("   lower: program "+" ".join("%.4e"%v for v in Slo)); print("          mirror  "+" ".join("%.4e"%v for v in mine_lo))
        print("   upper: program "+" ".join("%.4e"%v for v in Shi)); print("          mirror  "+" ".join("%.4e"%v for v in mine_hi))
print("values compared",n,"; on the wrong side of the mirror by more than the tolerance:",bad,"; largest difference (as a share of the largest value of the level) %.4f"%worst,"; program's lower end above the mirror by at most %.4f, upper end below it by at most %.4f (grid noise of the mirror: about 0.0007 of the volume in the exponent)"%(wlo,whi))
