# Combines a main-term block file (main3, any cell size, blocks 1/nb) with a rejection block file (rej3s, blocks
# 1/nb2 with nb2 dividing nb): s >= sum over blocks and classes of max(0, main - rej).
# The main-term bound of a coarse block is the sum of the bounds of its sub-blocks. The sums are exact (fractions);
# the printed number is rounded down.
# usage: combine.py mainfile rejfile
import sys
from fractions import Fraction as Fr
mf,rf=sys.argv[1],sys.argv[2]
hm=open(mf).readline().split(); hr=open(rf).readline().split()
nb=int(hm[hm.index('nb')+1]); nb2=int(hr[hr.index('nb')+1]); assert nb%nb2==0; q=nb//nb2
M={}
for line in open(mf):
    if line[0]=='#': continue
    v=line.split(); key=(int(v[0])//q,int(v[1])//q); cur=M.setdefault(key,[Fr(0)]*3)
    M[key]=[cur[j]+Fr(float(v[2+j])) for j in range(3)]
R={}
for line in open(rf):
    if line[0]=='#': continue
    v=line.split(); R[(int(v[0]),int(v[1]))]=v[5:8]
tot=Fr(0); mt=[Fr(0)]*3; net=[Fr(0)]*3; norej=0
for key,m in M.items():
    for j in range(3):
        mt[j]+=m[j]
        if key not in R: norej+=(m[j]>0); continue
        r=R[key][j]
        if r in ('inf','nan','-nan'): continue
        d=m[j]-Fr(float(r))
        if d>0: net[j]+=d
tot=sum(net)
def dn(x): return int(x*10**7)/1e7
print("main %s nb %d, rejection %s nb %d"%(mf.split('/')[-1],nb,rf.split('/')[-1],nb2))
print(" main  >= %.7f %.7f %.7f (sum %.7f)"%tuple([dn(x) for x in mt]+[dn(sum(mt))]))
print(" net   >= %.7f %.7f %.7f"%tuple(dn(x) for x in net))
print(" s >= %.7f   (class entries with main > 0 and no rejection line: %d, counted 0)"%(dn(tot),norej))
