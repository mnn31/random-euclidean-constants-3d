# sel.py counts.txt B DM NB [threshold]  -> statistics of the usage counts; with a threshold writes allow_<thr>.txt (classes used at least thr times)
import sys
f=sys.argv[1]; B=int(sys.argv[2]); DM=int(sys.argv[3]); NB=int(sys.argv[4])
rows=[tuple(map(int,l.split())) for l in open(f)]
tot=sum(r[3] for r in rows); n=len(rows)
def lold(mask,cur):
    lags=[l for l in range(DM,-1,-1) if (mask>>l)&1 and l!=cur]; return lags[0]
print('classes %d, steps %d'%(n,tot))
for thr in (1,2,5,10,100,1000):
    k=[r for r in rows if r[3]>=thr]; print('  used >= %d times: %d classes (%.1f %%), share of steps %.6f'%(thr,len(k),100*len(k)/n,sum(r[3] for r in k)/tot))
by={}
for r in rows:
    l=lold(r[0],r[1]); a=by.setdefault(l,[0,0,0]); a[0]+=1; a[1]+= r[3]>0; a[2]+=r[3]
for l in sorted(by): print('  oldest buffered lag %d: %d classes, %d used, share of steps %.5f'%(l,by[l][0],by[l][1],by[l][2]/tot))
if len(sys.argv)>5:
    thr=int(sys.argv[5]); out=sys.argv[6] if len(sys.argv)>6 else 'allow_%d.txt'%thr
    with open(out,'w') as g:
        for r in rows:
            if r[3]>=thr: g.write('%d %d %d\n'%r[:3])
    print('wrote',out)
