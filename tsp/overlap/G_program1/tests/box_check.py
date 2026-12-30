# box_check.py -- test of the box bounds of O1: for boxes of side 1/M (M = 20 m) the bound must hold at every point of the box:
#     H(a, b, c) >= Hbox + Q * mu(a, b, c),   mu = min(upper end - side).
# Points: midpoints of the s^3 sub-boxes (O1 mode P with m * s).  usage: python3 box_check.py O1 TABLE m s i j k [i j k ...]
import sys, subprocess, re, os
exe,tab,m,s=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); rest=list(map(int,sys.argv[5:])); M=20*m; bad=0; worst=1e9
for q in range(0,len(rest),3):
    i,j,k=rest[q:q+3]
    out=subprocess.check_output([exe,'H',tab,str(m),str(i),str(j),str(k)]).decode()
    Hb=float(re.search(r'sum >= ([0-9.e+-]+)',out).group(1)); Q=float(re.search(r'indicator sum >= ([0-9.e+-]+)',out).group(1))
    lo=1e9; hi=0; n=0
    for x in range(s):
        for y in range(s):
            for z in range(s):
                I,J,Kk=i*s+x,j*s+y,k*s+z
                if not (I<=J<=Kk and Kk+1<=I+J): continue
                o=subprocess.check_output([exe,'P',tab,str(m*s),str(I),str(J),str(Kk)]).decode(); H=float(re.search(r'H = ([0-9.e+-]+)',o).group(1))
                mu=min(s-x-0.5,s-y-0.5,s-z-0.5)/(M*s); slack=H-(Hb+Q*mu); n+=1
                if slack<0: bad+=1
                lo=min(lo,slack); hi=max(hi,H)
    worst=min(worst,lo/hi if hi>0 else 0)
    print("box (%d,%d,%d)/%d: bound %.6g, Q %.4g, %d points, largest H %.6g, smallest slack %.3g %s"%(i,j,k,M,Hb,Q,n,hi,lo,"" if lo>=0 else "  <-- FAILS"))
print("boxes with a failing point: %d; smallest slack / largest H: %.4f"%(bad,worst))
