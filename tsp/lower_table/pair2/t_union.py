# test of the union volume and the triple intersection of B2 against a count that uses none of its formulas:
# U = integral over the plane of the triangle of 2 max_i sqrt((r_i^2 - |p - x_i|^2)_+), T the same with min; midpoint rule on a fine grid.
import subprocess, random, math, sys
import numpy as np
random.seed(7); M=100; n=int(sys.argv[1]) if len(sys.argv)>1 else 60; G=2400
worstU=worstT=0; out=0; cases=0; slices=0
for it in range(n):
    while True:
        p,q,r=[random.randint(5,120) for _ in range(3)]
        if p<q+r and q<p+r and r<p+q: break
    mode=it%3
    R1=max(p,q)+ (0 if mode==0 else random.randint(0,60)); R2=max(p,r)+(0 if mode==0 else random.randint(0,60)); R3=max(q,r)+(0 if mode==0 else random.randint(0,60))
    if mode==2: R1=max(p,q); 
    o=subprocess.run(['./B2','U',str(M),str(p),str(q),str(r),str(R1),str(R2),str(R3),'96'],capture_output=True,text=True).stdout
    v=[float(x.strip('[],')) for x in o.replace('[',' ').replace(']',' ').replace(',',' ').split() if x.strip('[],').replace('.','').replace('e-','').replace('-','').isdigit()]
    Tlo,Thi,Ulo,Uhi=v[0],v[1],v[2],v[3]
    x1=np.array([0.0,0.0]); x2=np.array([p/M,0.0]); cx=(q*q-r*r+p*p)/(2*p)/M; cy=math.sqrt(max((q/M)**2-cx*cx,0)); x3=np.array([cx,cy])
    rr=[R1/M,R2/M,R3/M]; C=[x1,x2,x3]
    xmin=min(C[i][0]-rr[i] for i in range(3)); xmax=max(C[i][0]+rr[i] for i in range(3)); ymin=min(C[i][1]-rr[i] for i in range(3)); ymax=max(C[i][1]+rr[i] for i in range(3))
    xs=xmin+(np.arange(G)+0.5)*(xmax-xmin)/G; ys=ymin+(np.arange(G)+0.5)*(ymax-ymin)/G; X,Y=np.meshgrid(xs,ys)
    Z=[np.sqrt(np.maximum(rr[i]**2-(X-C[i][0])**2-(Y-C[i][1])**2,0)) for i in range(3)]
    cell=(xmax-xmin)*(ymax-ymin)/G/G
    U=2*np.maximum(np.maximum(Z[0],Z[1]),Z[2]).sum()*cell; T=2*np.minimum(np.minimum(Z[0],Z[1]),Z[2]).sum()*cell
    tol=3e-4
    eU=max(Ulo-U,U-Uhi,0); eT=max(Tlo-T,T-Thi,0); worstU=max(worstU,eU); worstT=max(worstT,eT); cases+=1
    if Thi-Tlo>1e-9: slices+=1
    if eU>tol or eT>tol: out+=1; print('OUT',p,q,r,R1,R2,R3,Tlo,Thi,T,Ulo,Uhi,U)
print('cases',cases,'with slices',slices,'outside by more than 3e-4:',out,'largest distance of the grid count from the enclosure: U %.2e, T %.2e'%(worstU,worstT))
