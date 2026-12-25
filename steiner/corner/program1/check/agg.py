# Compares the simulation (sim_frames.py) with the output of the certificate programs.
# usage: agg.py rfile sim1.npz sim2.npz ...      (rfile: the block file written by rej3s; it holds main and rej per block)
# Only corners whose shape (x, rho) lies in a block that rej3s evaluated (finite entries) are counted, because the
# per-frame sums printed by rej3s cover exactly those blocks.
import numpy as np, sys
rf=sys.argv[1]; sims=sys.argv[2:]
hdr=open(rf).readline().split(); nb=int(hdr[4])
Mb={}; Rb={}
for l in open(rf):
    if l[0]=='#': continue
    t=l.split(); k=(int(t[0]),int(t[1])); Mb[k]=[float(u) for u in t[2:5]]; Rb[k]=[float(u) for u in t[5:8]]
ev=np.zeros((nb+1,nb+1),bool)
for k,r in Rb.items():
    if np.isfinite(r[0]): ev[k]=True
SB=4                                             # regions: 4 x 4 in (x, rho) in [-1/2, 1/2] x [0, 1]
main_all=[]; main_ev=[]; rej=[]; kind=[]; mreg=[]; rreg=[]
for f in sims:
    z=np.load(f); N=int(z['N']); R=z['rows']; c=R[:,0].astype(int); x=R[:,1]; rho=R[:,2]; g=R[:,3]; cnt=R[:,4:16]
    bx=np.floor(x*nb).astype(int)+nb//2; br=np.floor(rho*nb).astype(int)
    ok=(bx>=0)&(bx<=nb)&(br>=0)&(br<=nb); e=np.zeros(len(c),bool); e[ok]=ev[bx[ok],br[ok]]
    main_all.append([g[c==j].sum()/N for j in (1,2,3)]); main_ev.append([g[(c==j)&e].sum()/N for j in (1,2,3)])
    fr=cnt.reshape(-1,4,3)
    rej.append([[ (g[(c==j)&e]*fr[(c==j)&e][:,f_,:].sum(1)).sum()/N for j in (1,2,3)] for f_ in range(4)])
    kind.append([[[ (g[(c==j)&e]*fr[(c==j)&e][:,f_,k]).sum()/N for k in range(3)] for j in (1,2,3)] for f_ in range(4)])
    sx=np.clip(((x+0.5)*SB).astype(int),0,SB-1); sr=np.clip((rho*SB).astype(int),0,SB-1)
    mreg.append([[[g[(c==j)&e&(sx==i)&(sr==k)].sum()/N for j in (1,2,3)] for k in range(SB)] for i in range(SB)])
    rreg.append([[[(g*cnt.sum(1))[(c==j)&e&(sx==i)&(sr==k)].sum()/N for j in (1,2,3)] for k in range(SB)] for i in range(SB)])
def ms(a): a=np.array(a); return a.mean(0), a.std(0,ddof=1)/np.sqrt(len(a))
print("simulation: %d samples"%len(sims))
m,s=ms(main_all); print("main, all corners, E1 E2 E3:  "+"  ".join("%.7f +- %.7f"%(m[j],s[j]) for j in range(3)))
m,s=ms(main_ev); print("main, evaluated blocks:       "+"  ".join("%.7f +- %.7f"%(m[j],s[j]) for j in range(3)))
cm=np.zeros(3); cr=np.zeros(3)
for k in Mb:
    if ev[k]: cm+=Mb[k]; cr+=Rb[k]
print("certified main (lower bounds): "+"  ".join("%.7f"%v for v in cm))
print("certified rej (upper bounds):  "+"  ".join("%.7f"%v for v in cr))
m,s=ms(rej); names=["v->a","a->v","v->b","b->v"]
print("rejection term E sum_c g(c) #{c' : g(c') > g(c)} by frame and class, evaluated blocks:")
for f_ in range(4): print("  sim frame %s: "%names[f_]+"  ".join("%.7f +- %.7f"%(m[f_][j],s[f_][j]) for j in range(3)))
print("  sim all frames:  "+"  ".join("%.7f"%m[:,j].sum() for j in range(3)))
mk,sk=ms(kind)
print("same, split by the kind of the other edge (IN / OUT / CUT):")
for f_ in range(4): print("  frame %s: "%names[f_]+" | ".join("E%d %.7f %.7f %.7f"%(j+1,mk[f_][j][0],mk[f_][j][1],mk[f_][j][2]) for j in range(3)))
mm,sm=ms(mreg); rm,rs=ms(rreg); bad=0; tot=0; worst=(9,None)
cmr=np.zeros((SB,SB,3)); crr=np.zeros((SB,SB,3))
for (kx,kr) in Mb:
    if ev[kx,kr]:
        i=min(max(int(((kx-nb//2+0.5)/nb+0.5)*SB),0),SB-1); k=min(int(((kr+0.5)/nb)*SB),SB-1); cmr[i,k]+=Mb[(kx,kr)]; crr[i,k]+=Rb[(kx,kr)]
print("regions (4 x 4 in x and rho), per class: certified main <= sim main and certified rej >= sim rej ?")
for i in range(SB):
    for k in range(SB):
        for j in range(3):
            if mm[i,k,j]==0 and cmr[i,k,j]==0: continue
            tot+=1; v1=cmr[i,k,j]>mm[i,k,j]+3*sm[i,k,j]; v2=crr[i,k,j]<rm[i,k,j]-3*rs[i,k,j]; bad+=v1+v2
            print("  x-region %d rho-region %d E%d: main cert %.7f sim %.7f +- %.7f | rej cert %.7f sim %.7f +- %.7f%s"%(i,k,j+1,cmr[i,k,j],mm[i,k,j],sm[i,k,j],crr[i,k,j],rm[i,k,j],rs[i,k,j]," VIOLATION" if (v1 or v2) else ""))
print("region tests: %d, violations (beyond 3 standard errors): %d"%(tot,bad))
