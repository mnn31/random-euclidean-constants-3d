# test of the displacement bound: random boxes, random triangles in the box, the placement of the program (with its g)
import subprocess, sys, math, random
exe,T=sys.argv[1],sys.argv[2]; random.seed(int(sys.argv[3]) if len(sys.argv)>3 else 1)
def place(a,b,c):
    xi=(a*a-b*b)/(2*c); her=(a+b+c)*(-a+b+c)*(a-b+c)*(a+b-c); eta=math.sqrt(her)/(2*c)
    return [(2*xi/3,2*eta/3),(-c/2-xi/3,-eta/3),(c/2-xi/3,-eta/3)]
bad=0; n=0; worst=0; tight=[0,0,0]; nb=0
for it in range(400):
    h=random.choice([0.5,0.25,0.125,0.0625,0.03125]); c=random.uniform(2,32); b=random.uniform(max(1,c/2+0.6),c); a=random.uniform(c-b+0.7,b)
    q=lambda t: math.floor(t/h)*h
    e0=[q(a),q(b),q(c)]; e1=[t+h for t in e0]
    for rot in ("1","0"):
        out=subprocess.run([exe,T,"DISP"]+[repr(v) for p in zip(e0,e1) for v in p],capture_output=True,text=True,env={"ROTATE":rot}).stdout.split()
        if out[1]!="1": continue
        dl=[float(t) for t in out[2:5]]; g=[float(t) for t in out[5:8]]; p0=[0.5*(u+v) for u,v in zip(e0,e1)]; P0=place(*p0); mx=[0,0,0]
        for k in range(300):
            p=[random.choice([u,v]) if random.random()<0.5 else random.uniform(u,v) for u,v in zip(e0,e1)]
            th=sum(gm*(pm-qm) for gm,pm,qm in zip(g,p,p0)); cs,sn=math.cos(th),math.sin(th); P=place(*p)
            for v in range(3):
                Q=(cs*P[v][0]-sn*P[v][1],sn*P[v][0]+cs*P[v][1]); d=math.hypot(Q[0]-P0[v][0],Q[1]-P0[v][1]); mx[v]=max(mx[v],d); n+=1
                # the three distances are the sides
                if d>dl[v]*(1+1e-12): bad+=1
            # the placed triangle has the right sides
            Qs=[(cs*P[v][0]-sn*P[v][1],sn*P[v][0]+cs*P[v][1]) for v in range(3)]
            for (u,v,L) in ((0,1,p[0]),(0,2,p[1]),(1,2,p[2])): worst=max(worst,abs(math.hypot(Qs[u][0]-Qs[v][0],Qs[u][1]-Qs[v][1])-L))
        if rot=="1":
            nb+=1
            for v in range(3): tight[v]+=mx[v]/dl[v]
            keep=(dl,h)
        else:
            if it<12: print("box side %.5f at (%.2f, %.2f, %.2f): bound/side with the turn %.3f %.3f %.3f ; without %.3f %.3f %.3f"%(h,e0[0],e0[1],e0[2],*[t/h for t in keep[0]],*[t/h for t in dl]))
print("boxes",nb,"; checks",n,"; displacement above the bound:",bad,"; largest error of a side of the placed triangle %.1e"%worst,"; mean of (largest seen)/(bound): %.3f %.3f %.3f"%tuple(t/nb for t in tight))
