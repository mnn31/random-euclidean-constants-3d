"""Float midpoint evaluation of the one-move bound U (guide only), vectorised slices."""
import numpy as np, sys
NQ=int(sys.argv[1]); NS=int(sys.argv[2])
def lens2(a,b,d):
    a=np.asarray(a); b=np.asarray(b); out=np.zeros(np.broadcast(a,b,d).shape)
    a,b,d=np.broadcast_arrays(a,b,d)
    full=d<=np.abs(a-b); none=d>=a+b; mid=~(full|none)
    out[full]=np.pi*np.minimum(a,b)[full]**2
    A,B,D=a[mid],b[mid],d[mid]
    c1=np.clip((D*D+A*A-B*B)/(2*D*A),-1,1); c2=np.clip((D*D+B*B-A*A)/(2*D*B),-1,1)
    g=np.maximum((-D+A+B)*(D+A-B)*(D-A+B)*(D+A+B),0)
    out[mid]=A*A*np.arccos(c1)+B*B*np.arccos(c2)-0.5*np.sqrt(g); return out
def probe(x,rho):
    s=np.linspace(x-1,0,NS+1); s=(s[1:]+s[:-1])/2; w=(1-x)/NS
    a=np.sqrt(np.maximum(1-(s-x)**2,0)); b=np.sqrt(np.maximum(1-s*s,0))
    return w*np.sum(np.pi*a*a-lens2(a,b,rho))
X=(np.arange(NQ)+0.5)/NQ; cells=[]
for x in X:
    for p in X:
        if x*x+p*p<1: cells.append((x,p,2*np.pi*p/NQ/NQ, np.pi*(x-x**3/3)+probe(x,p)))
C=np.array(cells); w=4*np.pi/3; rs=np.linspace(0,2.5,2001)
vals=[np.exp(-r**3*w/2)*(np.exp(-r**3*2*np.pi/3)+r**3*np.sum(C[:,2]*np.exp(-r**3*C[:,3]))) for r in rs]
print(NQ,NS,np.trapezoid(vals,rs))
