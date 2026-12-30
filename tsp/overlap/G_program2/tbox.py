# pointwise test of the box rule: at random triangles p of a box, the enclosure of H(p) (mode POINT) against
#   sum_S hs[S] * prod_{k in S} d_k/h * prod_{k not in S} (1 - d_k/h),  d_k = e1_k - p_k      (line PARTS of mode BOX: hs[0..7])
# The pointwise bound is claimed at EVERY p of the box (also with a > b in a box on the diagonal); the integral uses the part a < b < c.
import subprocess, sys, math, random, re
exe,T=sys.argv[1],sys.argv[2]; random.seed(int(sys.argv[3]) if len(sys.argv)>3 else 1); NB=int(sys.argv[4]) if len(sys.argv)>4 else 40; NP=int(sys.argv[5]) if len(sys.argv)>5 else 12
bad=0; n=0; slack=[]; integ=[]
for it in range(NB):
    h=random.choice([0.25,0.125,0.0625])
    while True:
        c=random.uniform(5,26); b=random.uniform(max(3,c/2+0.6),c); a=random.uniform(max(1.0,c-b+0.7),b)
        q=lambda t: math.floor(t/h)*h
        e0=[q(a),q(b),q(c)]
        if random.random()<0.25: e0[1]=e0[0]                    # a box on the diagonal a = b
        elif random.random()<0.25: e0[2]=e0[1]
        e1=[t+h for t in e0]
        if e1[2]<e0[0]+e0[1] and math.floor(e0[0])==math.floor(e1[0]-1e-9): break
    out=subprocess.run([exe,T,"BOX"]+[repr(v) for p in zip(e0,e1) for v in p],capture_output=True,text=True).stdout
    if "status 2" not in out: continue
    hs=[float(t) for t in out.split("PARTS")[1].split()]
    blo=float(re.search(r"integral >= ([0-9.e+-]+)",out).group(1)); est=0; m=0
    for k in range(NP):
        p=[random.uniform(u,v) for u,v in zip(e0,e1)]
        if k<3: p=[v-1e-9*(k+1) for v in e1]                   # near the upper corner: only the first part is left
        if not (p[2]<p[0]+p[1]): continue
        o=subprocess.run([exe,T,"POINT"]+[repr(v/20) for v in p],capture_output=True,text=True).stdout
        mm=re.search(r"H in \[([0-9.e+-]+), ([0-9.e+-]+)\]",o); Hlo,Hhi=float(mm.group(1)),float(mm.group(2))
        dd=[(e1[k]-p[k])/h for k in range(3)]
        low=sum(hs[S]*math.prod((dd[k] if S>>k&1 else 1-dd[k]) for k in range(3)) for S in range(8))
        n+=1
        if low>Hhi: bad+=1; print("VIOLATION",e0,h,p,low,Hlo,Hhi)
        slack.append(low/Hhi)
        if k>=3: est+=0.5*(Hlo+Hhi)*p[0]*p[1]*p[2]*(1 if p[0]<p[1]<p[2] else 0); m+=1
    if m:
        sym=1.0
        if e0[0]==e0[1] and e0[1]==e0[2]: sym=1/6
        elif e0[0]==e0[1] or e0[1]==e0[2]: sym=0.5
        est=est/m*8*math.pi**2*h**3/64e6
        if est>0: integ.append(blo/est)
        if it<10: print("box side %.4f at (%.3f, %.3f, %.3f): bound %.4e, rough value of the integral %.4e (%d points)"%(h,e0[0],e0[1],e0[2],blo,est,m))
slack.sort(); integ.sort()
print("boxes",len(integ),"; points",n,"; violations",bad,"; bound/H at the points: least %.3f median %.3f largest %.4f"%(slack[0],slack[len(slack)//2],slack[-1]),"; bound/(rough integral): least %.3f median %.3f largest %.3f"%(integ[0],integ[len(integ)//2],integ[-1]))
