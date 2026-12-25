# Float Monte Carlo of the integral (W) and of the shipped integral (S(q) only), with volumes from the definitions
# of the regions (chords). Not part of the certificate. Args: n seed
import numpy as np, sys
sys.argv=[sys.argv[0],'gen','1','1']+sys.argv[1:]
src=open('selftest_W.py').read(); exec(src[:src.index("if sys.argv[1]=='gen':")])
n=int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5]))
rr=(np.arange(4000)+.5)*2.5/4000
def G(c): return float((rr**6*np.exp(-c*rr**3)).sum()*2.5/4000)
sW=sW2=sS=sS2=sR=0.0; boxvol=2.0*4.0*2.0   # q2 in [0,2] x [-2,2] x [-1,1]; q uniform in R (|R| = 2 pi/3)
for it in range(n):
    while True:
        q=rng.random(3)*[1,2,2]-[0,1,1]
        if q@q<=1: break
    xq=q[0]; rq=float(np.hypot(q[1],q[2]))
    x2=rng.random()*2; y2=rng.random()*4-2; z2=rng.random()*2-1
    n2=x2*x2+y2*y2+z2*z2; u2=(x2-xq)**2+(y2-rq)**2+z2*z2
    inS=(n2>1 and u2<=1); inR=(n2<=1 and x2>xq); f=0.0; fS=0.0
    if (inS or inR) and x2<1:
        P=vol_region(xq,rq,x2,y2,z2,'P',80,80); S=vol_region(xq,rq,x2,y2,z2,'S',80,80); L=vol_region(xq,rq,x2,y2,z2,'P2',80,80)
        c=2*np.pi/3+max(V(xq),V(min(x2,1.0)))+P+S; f=G(c)-G(c+L)
        if inS: cS=2*np.pi/3+V(xq)+P+S; fS=G(cS)-G(cS+L)
    w=(2*np.pi/3)*boxvol
    sW+=w*f; sW2+=(w*f)**2; sS+=w*fS; sS2+=(w*fS)**2; sR+=w*f*inR
    if (it+1)%5000==0 or it+1==n:
        m=it+1; print("n %d  Gain_W %.5f +- %.5f  (part with q2 in R: %.5f)   shipped rule %.5f +- %.5f"%(m,sW/m,np.sqrt((sW2/m-(sW/m)**2)/m),sR/m,sS/m,np.sqrt((sS2/m-(sS/m)**2)/m)),flush=True)
