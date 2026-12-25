#!/usr/bin/env python3
# Re-adds a checkpoint file of corner_rej2 in exact rational arithmetic and compares it, parent block by parent
# block, with the checkpoint of the run with blocks twice as large.   resum.py COARSE_CHECKPOINT FINE_CHECKPOINT
import sys
from fractions import Fraction as Fr
par={}
for l in open(sys.argv[1]):
    f=l.split(); par[(int(f[5]),int(f[6]))]=[Fr(float.fromhex(x)) for x in f[7:16]]+[int(f[16])]
ch={}; keys=set(); hdr=set()
for l in open(sys.argv[2]):
    f=l.split(); hdr.add(tuple(f[:5])); kk=(int(f[5]),int(f[6])); assert kk not in keys; keys.add(kk)
    ch.setdefault((kk[0]>>1,kk[1]>>1),[]).append([Fr(float.fromhex(x)) for x in f[7:16]]+[int(f[16])])
print("header variants",len(hdr),sorted(hdr)[0],"; fine blocks",len(keys),"; coarse blocks",len(par),"; parents covered",len(ch),
      "; children per parent",sorted(set(len(v) for v in ch.values())))
print("coarse blocks without children:",len(set(par)-set(ch)),"; fine parents not in the coarse list:",len(set(ch)-set(par)))
tot=[sum(c[i] for cs in ch.values() for c in cs) for i in range(9)]
for nm,a in (("main",0),("rej ",3),("net ",6)):
    print(nm,"E1..E3 %.7f %.7f %.7f  sum %.9f"%(float(tot[a]),float(tot[a+1]),float(tot[a+2]),float(sum(tot[a:a+3]))))
print("boxes",sum(c[9] for cs in ch.values() for c in cs))
worse=sum(1 for k,v in par.items() if sum(sum(c[6:9]) for c in ch.get(k,[]))<sum(v[6:9]))
neg=sum(1 for cs in ch.values() for c in cs for i in (6,7,8) if c[i]<0)
print("parents whose fine net is lower than the coarse net:",worse,"; negative net entries:",neg)
extra=sum(sum(c[6:9]) for k,cs in ch.items() if k not in par for c in cs)
lost=sum(sum(v[6:9]) for k,v in par.items() if k not in ch)
print("net from fine parents outside the coarse list: %.3e ; coarse net of blocks without children: %.3e"%(float(extra),float(lost)))
print("coarse total %.9f"%float(sum(sum(v[6:9]) for v in par.values())))
