import json,glob,numpy as np,math
ER=math.gamma(4/3)*(3/(4*math.pi))**(1/3); DX=0.005
runs=[json.load(open(f)) for f in sorted(glob.glob('out_*.json'))]
print('runs',len(runs),'points',sum(o['n'] for o in runs),'exact E r %.6f'%ER,'sample mean r %.6f'%(sum(o['sum_r'] for o in runs)/sum(o['n'] for o in runs)))
def stat(v): v=np.array(v); return v.mean(), v.std(ddof=1)/math.sqrt(len(v))
res={}
for a in ('0.6','0.65','0.7','0.75','0.8'):
    xmax=runs[0][a]['xmax']; nb=int(round(xmax/DX))
    print('a =',a)
    best=None
    for b0 in np.arange(0.02,xmax+1e-9,0.02):
        k=int(round(b0/DX)); kb=int(round(b0/0.02)); rows=[]
        for o in runs:
            d=o[a]; sr=o['sum_r']; f=ER/sr
            GE,GW,GN,GS=[np.array(d[q]) for q in ('GE','GW','GN','GS')]
            ex=0.5*ER+0.5*f*DX*GE[:k].sum(); fm=0.5*ER+0.5*f*DX*(GW-GN)[:k].sum(); st=fm+0.5*f*DX*GS[:k].sum(); bl=f*d['bl'][kb]
            rows.append((ex,fm,st,bl,st+bl,ex+bl,fm+bl))
        rows=np.array(rows); m=rows.mean(axis=0); e=rows.std(axis=0,ddof=1)/math.sqrt(len(rows))
        res[(a,round(b0,2))]=(m,e)
        if abs(b0*50-round(b0*50))<1e-6 and (round(b0*100)%6==2 or abs(b0-xmax)<1e-9 or abs(b0-0.26)<1e-9):
            print('  b0 %.2f exact %.5f fm %.5f star %.5f (+-%.5f) blossom %.5f (+-%.5f) | fm+bl %.5f star+bl %.5f (+-%.5f) exact+bl %.5f'%(b0,m[0],m[1],m[2],e[2],m[3],e[3],m[6],m[4],e[4],m[5]))
        if best is None or m[4]>best[1]: best=(b0,m[4],e[4],m)
    print('  BEST star+blossom: b0 %.2f  %.5f +- %.5f  (star %.5f, blossom %.5f; exact+blossom %.5f)'%(best[0],best[1],best[2],best[3][2],best[3][3],best[3][5]))
