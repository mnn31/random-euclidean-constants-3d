# Rigorous column-tour upper bound for beta_TSP(3), SOUND version (single-level acb.integral + convexity).
# f(a) = (4/a^4) int_0^a int_0^a (a-x)(a-y) h(x,y) dx dy, h(x,y) = E sqrt(x^2+y^2+Z^2), Z ~ Exp(a^2).
# h is convex (expectation of a norm), so on each triangle h <= the linear interpolant of its vertex values.
# w(x,y) (interp) is cubic: integrated exactly by the degree-3 triangle rule (vertices 1/20, edge midpoints 2/15,
# centroid 9/20). h at grid points by one acb.integral over z in [0, Z0] (analytic: r > 0 or z > 0 away from 0),
# plus tail <= e^{-lam Z0} (Z0 + 1/lam + r). h(0,0) = E Z = 1/lam exactly.
import sys, time
from flint import acb, arb, ctx
ctx.prec=64
a=arb(sys.argv[1]); N=int(sys.argv[2]); lam=a*a; Z0=arb(40)
tail=(-lam*Z0).exp()*(Z0+1/lam+2*a)
def h(x,y):
    r2=x*x+y*y
    if r2==0: return 1/lam
    v=acb.integral(lambda z,an: lam*(-lam*z).exp()*acb.sqrt(acb(r2)+z*z,analytic=an),0,acb(Z0),rel_tol=2.0**-40).real
    return v+tail
T=time.time()
X=[a*i/N for i in range(N+1)]
H={}
for i in range(N+1):
    for j in range(i,N+1):
        H[(i,j)]=h(X[i],X[j]); H[(j,i)]=H[(i,j)]
w=lambda x,y: (a-x)*(a-y)
def tri(P):   # P = [(x,y,hval)]*3 ; exact integral of w * linear interpolant
    (x1,y1,h1),(x2,y2,h2),(x3,y3,h3)=P
    area=abs(((x2-x1)*(y3-y1)-(x3-x1)*(y2-y1)))/2
    s=(w(x1,y1)*h1+w(x2,y2)*h2+w(x3,y3)*h3)/20
    for (p,q) in ((0,1),(1,2),(0,2)):
        xm=(P[p][0]+P[q][0])/2; ym=(P[p][1]+P[q][1])/2; hm=(P[p][2]+P[q][2])/2
        s+=w(xm,ym)*hm*2/15
    xc=(x1+x2+x3)/3; yc=(y1+y2+y3)/3; hc=(h1+h2+h3)/3
    s+=w(xc,yc)*hc*9/20
    return area*s
tot=arb(0)
for i in range(N):
    for j in range(N):
        A=(X[i],X[j],H[(i,j)]); B=(X[i+1],X[j],H[(i+1,j)]); Cc=(X[i+1],X[j+1],H[(i+1,j+1)]); D=(X[i],X[j+1],H[(i,j+1)])
        tot+=tri([A,B,Cc])+tri([A,Cc,D])
f=4*tot/a**4
print("a=%s N=%d  beta_TSP(3) <= %s  (%.0fs)"%(sys.argv[1],N,f.upper().str(10,radius=False),time.time()-T))
