# Float Monte Carlo of E[G 1_A] for a saved selection, and of a few table entries.
import numpy as np, sys, json
a=float(sys.argv[1]); m=int(sys.argv[2]); edges=np.array([float(e) for e in sys.argv[3].split(',')])/a**2
SEL=np.load('sel_%s_%d.npy'%(sys.argv[1],m)); tab=json.load(open('tab_%s_%d.json'%(sys.argv[1],m)))
rng=np.random.default_rng(int(sys.argv[4]) if len(sys.argv)>4 else 1)
tot=0; tot2=0; n=0
F1s={}; 
for _ in range(10):
    M=4_000_000
    g=rng.exponential(1/a**2,(M,3)); X=rng.random((M,4,2))*a
    Z=np.c_[np.zeros(M),np.cumsum(g,1)]; P=np.concatenate([X,Z[:,:,None]],2)
    nr=lambda u: np.linalg.norm(u,axis=-1)
    G=nr(P[:,1]-P[:,0])+nr(P[:,3]-P[:,2])-nr(P[:,2]-P[:,0])-nr(P[:,3]-P[:,1])
    cell=np.minimum((X/a*m).astype(int),m-1); c=cell[:,:,0]*m+cell[:,:,1]; b=np.searchsorted(edges,g)
    v=G*SEL[c[:,0],c[:,1],c[:,2],c[:,3],b[:,0],b[:,1],b[:,2]]
    tot+=v.sum(); tot2+=(v*v).sum(); n+=M
    # table entry check: F1 for offsets (di,dj), bin b: E[|p1-p0| 1{g1 in b} | cells] averaged over cell pairs with that offset
    di=np.abs(cell[:,1,0]-cell[:,0,0]); dj=np.abs(cell[:,1,1]-cell[:,0,1])
    for key in [(0,0,0),(1,0,1),(0,1,2)]:
        sel=(di==key[0])&(dj==key[1]); val=(nr(P[:,1]-P[:,0])*(b[:,0]==key[2]))[sel]
        F1s.setdefault(key,[]).append(val.mean())
mu=tot/n; se=np.sqrt(tot2/n-mu*mu)/np.sqrt(n)
print("MC E[G 1_A] = %.6f +- %.6f"%(mu,se))
for k,v in F1s.items(): print("F1",k,"MC %.6f"%np.mean(v),"bounds",tab['F1'][str(k)])
