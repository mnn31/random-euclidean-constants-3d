# boxes on a diagonal: the bound against a regular midpoint sum of POINT values over the part a < b < c of the box
import subprocess, sys, math, re
from concurrent.futures import ThreadPoolExecutor
exe,T=sys.argv[1],sys.argv[2]; N=int(sys.argv[3]) if len(sys.argv)>3 else 6
def point(p):
    o=subprocess.run([exe,T,"POINT"]+[repr(v/20) for v in p],capture_output=True,text=True).stdout
    mm=re.search(r"H in \[([0-9.e+-]+), ([0-9.e+-]+)\]",o); return float(mm.group(1)),float(mm.group(2))
for e0,h in (((7.25,7.25,8.5),0.25),((6.5,9.125,9.125),0.125),((8.25,8.25,8.25),0.25),((12.5,12.5,13.0),0.125),((10.0,14.25,14.25),0.25),((7.0,8.0,9.0),0.25)):
    e1=[t+h for t in e0]
    out=subprocess.run([exe,T,"BOX"]+[repr(v) for p in zip(e0,e1) for v in p],capture_output=True,text=True).stdout
    blo=float(re.search(r"integral >= ([0-9.e+-]+)",out).group(1))
    pts=[]; wts=[]
    for i in range(N):
        for j in range(N):
            for k in range(N):
                p=[e0[0]+(i+0.5)*h/N,e0[1]+(j+0.5)*h/N,e0[2]+(k+0.5)*h/N]
                # weight of the sub-box: the share of it with a < b < c (sub-boxes on a diagonal count 1/2 or 1/6)
                w=1.0
                ab=(e0[0]==e0[1] and i==j); bc=(e0[1]==e0[2] and j==k)
                if (e0[0]==e0[1] and i>j) or (e0[1]==e0[2] and j>k): continue
                if ab and bc: w=1/6
                elif ab or bc: w=0.5
                pts.append(p); wts.append(w)
    with ThreadPoolExecutor(4) as ex: vals=list(ex.map(point,pts))
    lo=sum(w*v[0]*p[0]*p[1]*p[2] for w,v,p in zip(wts,vals,pts))*8*math.pi**2*(h/N)**3/64e6
    hi=sum(w*v[1]*p[0]*p[1]*p[2] for w,v,p in zip(wts,vals,pts))*8*math.pi**2*(h/N)**3/64e6
    print("box side %.3f at %s: bound %.5e ; midpoint sum (%d points) between %.5e and %.5e ; bound/sum %.3f %s"%(h,e0,blo,len(pts),lo,hi,blo/(0.5*(lo+hi)),"" if blo<=hi else "  ABOVE"))
