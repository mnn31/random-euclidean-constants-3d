# Combines a main-term block file (blocks 1/nb) with two rejection files: a fine one (blocks 1/nb) and a coarse
# one (blocks 1/nb2, nb2 dividing nb).  For every coarse block P and class j both
#     sum over the fine blocks A in P of max(0, main_j(A) - rej_j(A))      and      max(0, main_j(P) - rej_j(P))
# are lower bounds of the exact contribution of P (PROOF.md section 5, "Result"), so the larger one is taken.
# A fine block without a finished rejection value counts 0 in the first sum.  The fine file may be a rejection
# file of rej3s/rej3f or a checkpoint file of rej3f (lines "i bx br r0 r1 r2 boxes ." with hexadecimal numbers).
# Sums are exact (fractions); the printed numbers are rounded down.
# usage: combine2.py mainfile finefile coarsefile
import sys
from fractions import Fraction as Fr
mf,ff,cf=sys.argv[1:4]
def hdr(f): h=open(f).readline().split(); return h
hm=hdr(mf); nb=int(hm[hm.index('nb')+1]); hc=hdr(cf); nb2=int(hc[hc.index('nb')+1]); assert nb%nb2==0; q=nb//nb2
hf=hdr(ff); assert int(hf[hf.index('nb')+1])==nb
ck = hf[1].startswith('rej3f')
M={}
for line in open(mf):
    if line[0]=='#': continue
    v=line.split(); M[(int(v[0]),int(v[1]))]=[Fr(float(x)) for x in v[2:5]]
RF={}
for line in open(ff):
    if line[0]=='#': continue
    v=line.split()
    if ck:
        if len(v)!=8 or v[7]!='.': continue
        RF[(int(v[1]),int(v[2]))]=[float.fromhex(x) for x in v[3:6]]
    else: RF[(int(v[0]),int(v[1]))]=[float(x) for x in v[5:8]]
RC={}
for line in open(cf):
    if line[0]=='#': continue
    v=line.split(); RC[(int(v[0]),int(v[1]))]=[float(x) for x in v[5:8]]
fin=lambda r: r==r and r not in (float('inf'),float('-inf'))
P={}
for key,m in M.items(): P.setdefault((key[0]//q,key[1]//q),[]).append(key)
tf=[Fr(0)]*3; tc=[Fr(0)]*3; tm=[Fr(0)]*3; mt=[Fr(0)]*3; nfine=0; nwin=[0,0]
for par,kids in P.items():
    for j in range(3):
        a=Fr(0); mp=Fr(0)
        for k in kids:
            m=M[k][j]; mp+=m; r=RF.get(k)
            if r is not None and fin(r[j]):
                d=m-Fr(r[j])
                if d>0: a+=d
        r=RC.get(par); b=Fr(0)
        if r is not None and fin(r[j]) and mp-Fr(r[j])>0: b=mp-Fr(r[j])
        tf[j]+=a; tc[j]+=b; tm[j]+=max(a,b); mt[j]+=mp; nwin[0]+=(a>b); nwin[1]+=(b>a)
for k in M:
    if k in RF and any(fin(x) for x in RF[k]): nfine+=1
def dn(x): return int(x*10**7)/1e7
print("main %s (blocks 1/%d), fine rejection %s (%d blocks with values), coarse rejection %s (blocks 1/%d)"%(mf.split('/')[-1],nb,ff.split('/')[-1],nfine,cf.split('/')[-1],nb2))
print(" main            >= %.7f %.7f %.7f (sum %.7f)"%tuple([dn(x) for x in mt]+[dn(sum(mt))]))
print(" fine only     s >= %.7f   (by class %.7f %.7f %.7f)"%tuple([dn(sum(tf))]+[dn(x) for x in tf]))
print(" coarse only   s >= %.7f   (by class %.7f %.7f %.7f)"%tuple([dn(sum(tc))]+[dn(x) for x in tc]))
print(" better of two s >= %.7f   (by class %.7f %.7f %.7f); coarse blocks and classes where fine is better: %d, coarse better: %d"%tuple([dn(sum(tm))]+[dn(x) for x in tm]+nwin))
