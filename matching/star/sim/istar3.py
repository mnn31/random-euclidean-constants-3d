# float check of the star integral I_star(a, b0) against the simulation (Monte Carlo in 6 + 3 dimensions)
import numpy as np, math, sys
a=float(sys.argv[1]); b0=float(sys.argv[2]); NS=int(sys.argv[3]); seed=int(sys.argv[4])
rng=np.random.default_rng(seed); K=4*math.pi/3
mmax=1+b0/(1-a)
M=4000                                    # volume points per sample
tot=0.0; tot2=0.0; cnt=0; totc=0.0; totc2=0.0
e1=np.array([1.0,0,0])
for it in range(NS):
    x=rng.random()*b0; b=1-x/a; m=1+x/(1-a)
    def c(s): return b+(s-1)/a
    # q, z uniform in the ball of radius mmax (volume K mmax^3 each)
    def pt():
        while True:
            p=(rng.random(3)*2-1)*mmax
            if p@p<=mmax*mmax: return p
    q=pt(); z=pt(); sq=math.sqrt(q@q); sz=math.sqrt(z@z); val=0.0; valc=0.0
    if 1<=sq<=sz<m and np.linalg.norm(q-e1)>=c(sq) and np.linalg.norm(z-e1)>=c(sz) and np.linalg.norm(q-z)>=c(sz):
        cq=c(sq); cz=c(sz)
        # bounding box of everything
        lo=np.minimum.reduce([-sq*np.ones(3),q-cq,z-cz,e1-b]); hi=np.maximum.reduce([sq*np.ones(3),q+cq,z+cz,e1+b])
        X=lo+(hi-lo)*rng.random((M,3)); vol=np.prod(hi-lo)
        out1=(X*X).sum(1)>1
        inU=((X*X).sum(1)<sq*sq)|(((X-q)**2).sum(1)<cq*cq)|(((X-z)**2).sum(1)<cz*cz)
        inD=(((X-e1)**2).sum(1)<b*b)&out1
        U=vol*np.mean(inU&out1)/K; VD=vol*np.mean(inD&~inU)/K
        val=(28/(9*K*K))*((1+U)**(-10/3)-(1+U+VD)**(-10/3))
        in0=(X*X).sum(1)<sq*sq; inq=((X-q)**2).sum(1)<cq*cq; inz=((X-z)**2).sum(1)<cz*cz; inE=((X-e1)**2).sum(1)<b*b
        Uc=vol*(np.mean(in0&out1)+np.mean(inq&~in0)+np.mean(inz&~in0))/K                 # two-ball formulas only (tree bound)
        VDc=max(0.0,vol*(np.mean(inD)-np.mean(inD&in0)-np.mean(inE&inq)-np.mean(inE&inz))/K)
        valc=(28/(9*K*K))*((1+Uc)**(-10/3)-(1+Uc+VDc)**(-10/3))
        VD3=max(0.0,vol*(np.mean(inE)-np.mean(inE&in0)-np.mean(inE&inq&~in0)-np.mean(inE&inz&~in0))/K)
        valc=(28/(9*K*K))*((1+U)**(-10/3)-(1+U+VD3)**(-10/3))
    w=val*b0*(K*mmax**3)**2
    tot+=w; tot2+=w*w; cnt+=1; wc=valc*b0*(K*mmax**3)**2; totc+=wc; totc2+=wc*wc
mean=tot/cnt; err=math.sqrt((tot2/cnt-mean*mean)/cnt)
ER=math.gamma(4/3)*K**(-1/3)
meanc=totc/cnt; errc=math.sqrt((totc2/cnt-meanc*meanc)/cnt)
print('   with V_lo (three-ball pieces): gain %.6f +- %.6f'%(0.5*ER*meanc,0.5*ER*errc))
print('a %.2f b0 %.2f  I_star = %.6f +- %.6f   gain in the constant (times E r / 2) = %.6f +- %.6f'%(a,b0,mean,err,0.5*ER*mean,0.5*ER*err))
