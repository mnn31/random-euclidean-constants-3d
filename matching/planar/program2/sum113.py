# Adds the lines of runs of run113.sh (and J lines) with exact rational arithmetic on the hexadecimal values.
# usage: python sum113.py <out file> [<more out files or files with J lines> ...]
# beta >= 1/4 + sum over the slices of [ W - A + max(0, max over i of (c2(i) B - c3(i) C)) ] + J_lo,
#   c2(i) = 2(2i - 1)/(i(i + 1)), c3(i) = 6/(i(i + 1)).
# If a slice and quantity occurs in several files, the better line is taken (largest W, B, J_lo; smallest A, C):
# every line is a proved bound of the same integral. All files must use the same slices.
import sys
from fractions import Fraction as F
rows={}; fails=0; J=F(0); jline=""; nl=0; used={}
for fn in sys.argv[1:]:
    for line in open(fn):
        p=line.split()
        if not p: continue
        if p[0]=="J":
            v=F(float.fromhex(p[p.index("J_lo")+2])); fails+=int(p[p.index("fails")+1])
            if v>J: J=v; jline=line.strip()
        if p[0]!="SLICE": continue
        key=(F(p[1]),F(p[2])); q=p[3]; fv=float.fromhex(p[p.index("value")+2]); fails+=int(p[p.index("fails")+1]); nl+=1
        # the program does not check its arguments: refuse lines that cannot be bounds of a slice
        if not (0<=key[0]<key[1]<=F(1,2)) or fv!=fv or fv in (float("inf"),float("-inf")) or fv<0 or int(p[p.index("nx")+1])<1 \
           or (q in "ABC" and int(p[p.index("N")+1])<2) or (q in "AC" and not fv>0):
            print("REFUSED LINE:",line.strip()); sys.exit(1)
        v=F(fv)
        r=rows.setdefault(key,{})
        if q not in r or (v>r[q][0] if q in "WB" else v<r[q][0]): r[q]=(v,fn)
keys=sorted(rows); tot=F(1,4); sW=sA=sB=sC=F(0); cover=F(0); prev=None; gaps=0; picks={}
for k in keys:
    r=rows[k]
    if not all(q in r for q in "WABC"): print("slice",k,"is not complete: left out (a slice that is left out adds nothing)"); continue
    if prev is not None and k[0]<prev: print("OVERLAPPING SLICES",k); sys.exit(1)
    if prev is not None and k[0]!=prev: gaps+=1
    prev=k[1]; cover+=k[1]-k[0]
    for q in "ABC": used[(q,r[q][1])]=used.get((q,r[q][1]),0)+1
    W,A,B,C=(r[q][0] for q in "WABC"); best=F(0); bi=0
    for i in range(2,9):
        t=F(2*(2*i-1),i*(i+1))*B-F(6,i*(i+1))*C
        if t>best: best=t; bi=i
    picks[bi]=picks.get(bi,0)+1
    tot+=W-A+best; sW+=W; sA+=A; sB+=B; sC+=C
tot+=J
def dn(x,d=10):  # decimal cut downwards
    s=10**d; return "%.*f"%(d,float(F(int(x*s) if x>=0 else -int(-x*s)-1,s)))
print("lines read: %d; slices used: %d, covering a length %s of 1/2 (gaps: %d); fail flags: %d"%(nl,sum(picks.values()),cover,gaps,fails))
print("lines taken (quantity, file): "+", ".join("%s %s: %d"%(q,f,n) for (q,f),n in sorted(used.items())))
print("sum W = %.10f   sum A = %.10f   sum B = %.10f   sum C = %.10f   J_lo = %.10f"%(float(sW),float(sA),float(sB),float(sC),float(J)))
print("against the integrals of the specification: W 0.039433, m_1 0.0151323, m_2 0.0028965, m_3 0.0003024: A/m_1 = %.4f, B/m_2 = %.4f, C/m_3 = %.3f"%(float(sA)/0.0151323,float(sB)/0.0028965,float(sC)/0.0003024))
print("chosen i per slice (0: the bracket is 0):",dict(sorted(picks.items())))
print("LOWER BOUND  beta >= %s   (exact sum of the lines: %.12f)"%(dn(tot),float(tot)))
if jline: print(jline)
