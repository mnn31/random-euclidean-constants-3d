# pointphi.py -- FLOATS ONLY. One point (sigma, phi, tau): |Theta_tau| (W), Q3 (here Q2) at v = 1/16 and 1/4, and the value of Sz for (iii) alone (here Phi), on a grid of q
# (values at single points).   python3 pointphi.py sigma phi tau nq
import sys, math, json
import numpy as np
import geoord as G
x=[float(v) for v in sys.argv[1:4]]; nq=int(sys.argv[4]); p=G.point(x+[50.0,50.0]); R=p['R']; C=p['C']
X0=min(C[u][0]-R[u] for u in range(3)); X1=max(C[u][0]+R[u] for u in range(3)); Y0=min(C[u][1]-R[u] for u in range(3)); Y1=max(C[u][1]+R[u] for u in range(3))
ca=(X1-X0)*(Y1-Y0)/nq**2; oms=[]
for i in range(nq):
    for k in range(nq):
        pt=x+[X0+(i+0.5)*(X1-X0)/nq,Y0+(k+0.5)*(Y1-Y0)/nq]; pp=G.point(pt)
        if pp['inW']: oms.append(G.om(pt,pp))
oms=np.array(oms); A=G.area_A(x+[0,0],p); Q=lambda v: float(np.exp(-v*oms).sum()*ca)
lv=np.linspace(math.log(1e-5/A),math.log(60/A),3000); vv=np.exp(lv); f=np.array([v**2.5*math.exp(-v*(A+Q(v))) for v in vv])
print(json.dumps(dict(point=x,nq=nq,Y=p['Y'],c=p['c'],s=p['su'],R=R,A=A,W=len(oms)*ca,Q2_at_1_16=Q(1/16),Q2_at_1_4=Q(0.25),Phi_iii=4*math.pi**2/3*float(np.trapezoid(f,lv)))))
