# plan of depths per unit cell from the float map (estimates, not bounds) and a simple model of loss and cost
import sys, heapq
mapf,d2f,budget,out=sys.argv[1],sys.argv[2],float(sys.argv[3]),sys.argv[4]
est={}
for l in open(mapf):
    if l[0]=='#': continue
    p=l.split(); est[(int(p[0]),int(p[1]),int(p[2]))]=float(p[3])
nb2={}
for l in open(d2f):
    p=l.split(); nb2[(int(p[2]),int(p[3]),int(p[4]))]=(int(p[7]),int(p[8]))          # boxes and boxes left out at depth 2
def r4(c):
    i,j,k=c; r=0.026+0.0035*max(0,k-9)
    if i+j-k<=1: r+=0.05
    elif i<=2: r+=0.02
    return r
def loss(c,d): return est[c]*min(0.95,r4(c)*2.0**(4-d))
def cost(c,d):
    # seconds on one core, from single cells measured at depths 2 to 4: a full cell has 64 * 8^(d-2) boxes at about 11 ms;
    # a cell cut by c = a + b has many small boxes, their number grows by about 4.5 per depth, about 5 ms each
    nb,nc=nb2.get(c,(64,0))
    if nc==0: return max(nb,1)*8.0**(d-2)*(0.011 if d>=4 else 0.014 if d==3 else 0.012)+0.01
    return max(nb,1)*4.5**(d-2)*0.005+0.01
depth={c:1 for c in est}; tot=sum(cost(c,1) for c in est); h=[]
for c in est:
    if est[c]>0: heapq.heappush(h,(-(loss(c,1)-loss(c,2))/cost(c,2),c))
while h:
    g,c=heapq.heappop(h); d=depth[c]+1
    if tot+cost(c,d)-cost(c,d-1)>budget: break
    tot+=cost(c,d)-cost(c,d-1); depth[c]=d
    if d<6: heapq.heappush(h,(-(loss(c,d)-loss(c,d+1))/cost(c,d+1),c))
L=sum(loss(c,depth[c]) for c in est); E=sum(est.values())
from collections import Counter
cnt=Counter(depth.values())
print("budget %.0f core-s: model cost %.0f core-s; estimate %.6f, model loss %.6f (%.2f%%), model bound %.6f; cells per depth %s"%(budget,tot,E,L,100*L/E,E-L,dict(sorted(cnt.items()))))
if out!='-':
    with open(out,'w') as f:
        f.write("# depths per unit cell (i j k depth); made by mkplan.py from the float map; any plan gives a valid bound\n")
        for c in sorted(est): f.write("%d %d %d %d\n"%(c[0],c[1],c[2],depth[c]))
