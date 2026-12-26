# Exact re-sum of a checkpoint file of corner_rej2w.c, and a block by block comparison with a checkpoint file of
# the released second program at the same setting. Own code, exact rational arithmetic (fractions).
# usage: resum_w.py new_checkpoint [old_checkpoint]
import sys
from fractions import Fraction as Fr
def rd(fn):
    d={}; head=None
    for l in open(fn):
        w=l.split()
        if len(w)!=17: raise SystemExit("bad line in %s: %s"%(fn,l[:60]))
        h=(w[0],w[1],w[2],w[3],w[4])
        if head is None: head=h
        if h!=head: raise SystemExit("mixed settings in "+fn)
        k=(int(w[5]),int(w[6]))
        if k in d: raise SystemExit("block twice in %s: %s"%(fn,k))
        d[k]=[float.fromhex(x) for x in w[7:16]]+[int(w[16])]
    return head,d
hn,new=rd(sys.argv[1])
tot=Fr(0); cls=[Fr(0)]*3; main=Fr(0); rej=Fr(0); badnet=0; boxes=0
for k,v in new.items():
    for j in range(3):
        mn,rj,nt=Fr(v[j]),Fr(v[3+j]),Fr(v[6+j])
        if nt<0 or (nt>0 and nt>mn-rj) or mn<0 or rj<0: badnet+=1
        tot+=nt; cls[j]+=nt; main+=mn; rej+=rj
    boxes+=v[9]
print("new file: %s, tolerance %s, %d blocks, %d boxes"%(" ".join(hn[:4]),hn[4],len(new),boxes))
print("  lines whose net term is not in [0, main - rej]: %d"%badnet)
print("  exact sum of the net terms: %.10f  (E1 %.10f, E2 %.10f, E3 %.10f)"%(float(tot),float(cls[0]),float(cls[1]),float(cls[2])))
print("  exact sum of main %.10f, of the rejection bounds %.10f"%(float(main),float(rej)))
if len(sys.argv)>2:
    ho,old=rd(sys.argv[2]); com=[k for k in new if k in old]
    print("old file: %s, tolerance %s, %d blocks; common blocks %d; blocks only in new %d"%(" ".join(ho[:4]),ho[4],len(old),len(com),len(new)-len(com)))
    same=sum(1 for k in com if new[k][:3]==old[k][:3]); worse=[0,0,0]; sn=Fr(0); so=Fr(0); rn=Fr(0); ro=Fr(0); to=Fr(0)
    for k in com:
        for j in range(3):
            if new[k][3+j]>old[k][3+j]: worse[j]+=1
            sn+=Fr(new[k][6+j]); so+=Fr(old[k][6+j]); rn+=Fr(new[k][3+j]); ro+=Fr(old[k][3+j])
    for k,v in old.items():
        for j in range(3): to+=Fr(v[6+j])
    print("  main terms equal bit for bit in %d of %d common blocks"%(same,len(com)))
    print("  class terms where the new rejection bound is larger than the old one: E1 %d, E2 %d, E3 %d"%tuple(worse))
    print("  on the common blocks: net new %.10f, net old %.10f; rejection new %.10f, old %.10f (ratio %.4f)"%(float(sn),float(so),float(rn),float(ro),float(rn/ro)))
    print("  old file, all blocks: exact sum of the net terms %.10f"%float(to))
    mo=Fr(0); rall=Fr(0)
    for k,v in old.items():
        for j in range(3): mo+=Fr(v[j]); rall+=Fr(v[3+j])
    print("  mixed sum: new net terms on the common blocks, old net terms on the other blocks: %.10f"%float(to+sn-so))
    if len(com)<len(old): print("  rough range for the full new sum, NOT a bound (old main - old rejection * ratio, and old sum + old rejection * (1 - ratio); the truth lies between because of the cut at 0): %.5f to %.5f"%(float(mo-rall*rn/ro),float(to+rall*(1-rn/ro))))
