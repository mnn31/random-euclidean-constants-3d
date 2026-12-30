#!/usr/bin/env python3
# sum.py FILE [FILE ...] [J_FILE] [-v]: exact sum (fractions) of the printed doubles.
#   beta >= 1/4 + sum over the slices S of the C lines of [ W(S) - A(S) + max(0, max_i c2(i) B(S) - c3(i) C(S)) ] + J_lo,
#   where W(S), A(S), B(S) are the sums of the W, A, B lines of ONE file whose slices lie in S and tile S exactly.
#   With several files (runs on different grids) each term of each slice is taken from the file where it is best
#   (W and B largest, A and C smallest): every line is a proved bound of the same integral, so any choice is valid.
#   J_FILE is the file that holds the line "J_lo ... value=..." of the program (recognised by that line).
#   Only WHOLE lines are taken: a line that starts with the name of a term (W_lo, A_hi, B_lo, C_hi, J_lo) must have the full
#   form of the program's output, with the field time= after value= and its line end; a line that was cut (a stop or a
#   full disc while it was written), joined with the next one or changed stops the sum with an error. Other lines
#   (notes of a failed command) are not read; their number is printed.
import sys, math, os, re
from fractions import Fraction as Fr
TERMS=('W_lo','A_hi','B_lo','C_hi')
NUM=r'-?(?:[0-9]+\.[0-9]+|[0-9]+)(?:e[+-][0-9]+)?'
PART=re.compile(r'(W_lo|A_hi|B_lo|C_hi) slice [0-9]+ [0-9]+ [0-9]+(?: [A-Za-z0-9]+=[0-9.]+)* value='+NUM+r' time=[0-9]+\.[0-9]+(?: \(cells [0-9.]+, pairs [0-9.]+\))?\n\Z')
JLINE=re.compile(r'J_lo(?: [A-Za-z0-9]+=[0-9.]+)* value='+NUM+r' time=[0-9]+\.[0-9]+\n\Z')
OTHER=[0]
def whole(fn,ln,l):
    """True for a whole line of a term, False for a line of another kind; a damaged line of a term stops the sum"""
    if l.split(' ')[0].rstrip('\n') not in TERMS+('J_lo',):
        if l.strip(): OTHER[0]+=1
        return False
    if not (JLINE if l.startswith('J_lo') else PART).match(l): sys.exit('%s line %d: refused, not a whole line of the program (cut, joined or changed): %r'%(fn,ln,l[:100]))
    return True
def load(fn):
    ent={t:{} for t in TERMS}; grid={t:{} for t in TERMS}
    for ln,l in enumerate(open(fn,newline=''),1):
        if not whole(fn,ln,l): continue
        w=l.split()
        if w[0] not in ent: continue
        lo,hi=Fr(int(w[2]),int(w[4])),Fr(int(w[3]),int(w[4])); val=[x for x in w if x.startswith('value=')][0][6:]
        v=float(val)
        # The program prints with 17 digits while the rounding mode is downward, so the decimal can lie below the double and
        # be read as the double before it. For the upper bounds (A_hi, C_hi) one step up makes the value safe again;
        # for the lower bounds the value read is never above the double.
        if w[0] in ('A_hi','C_hi'): v=math.nextafter(v,math.inf)
        if (lo,hi) in ent[w[0]]: sys.exit('%s: two lines for %s on the slice %s %s %s: refused'%(fn,w[0],w[2],w[3],w[4]))
        ent[w[0]][(lo,hi)]=Fr(v)                               # a double is an exact fraction
        grid[w[0]][(lo,hi)]=' '.join(x for x in w if x.split('=')[0] in ('N','HDEN','M','MX'))
    return ent,grid
def inside(ent,term,lo,hi):
    """sum of the lines of the term inside [lo, hi]; None if they do not tile [lo, hi]"""
    its=sorted(k for k in ent[term] if lo<=k[0] and k[1]<=hi); pos=lo; s=Fr(0)
    for k in its:
        if k[0]!=pos: return None
        pos=k[1]; s+=ent[term][k]
    return s if pos==hi else None
files=[]; J=Fr(0)
for a in sys.argv[1:]:
    if a=='-v': continue
    jl=[l for l in open(a,newline='') if l.startswith('J_lo')]
    if jl:
        if len(jl)!=1: sys.exit('J file: exactly one line J_lo is needed')
        for ln,l in enumerate(open(a,newline=''),1): whole(a,ln,l)
        J=Fr(float([x for x in jl[0].split() if x.startswith('value=')][0][6:]))      # a lower bound: the value read is never above the double
    else: files.append((os.path.basename(a),)+load(a))
slices=sorted(set(k for (_,ent,_) in files for k in ent['C_hi']))
tot=Fr(1,4)+J; sums={t:Fr(0) for t in TERMS}; sBC=Fr(0); miss=0; cover=Fr(0); pos=Fr(0); gap=False; used={}
for (lo,hi) in slices:
    if lo!=pos: gap=True
    pos=hi; best={}; src={}
    for t in TERMS:
        for (name,ent,grid) in files:
            v= ent['C_hi'].get((lo,hi)) if t=='C_hi' else inside(ent,t,lo,hi)
            if v is None: continue
            if t not in best or (v>best[t] if t in ('W_lo','B_lo') else v<best[t]):
                best[t]=v; g=sorted(set(grid[t][k] for k in grid[t] if lo<=k[0] and k[1]<=hi)); src[t]=name+(' ['+'; '.join(g)+']' if g and g!=[''] else '')
    if len(best)<4: miss+=1; continue
    bc=Fr(0); bi=1
    for i in range(2,8):
        c2=Fr(2*(2*i-1),i*(i+1)); c3=Fr(6,i*(i+1)); v=c2*best['B_lo']-c3*best['C_hi']
        if v>bc: bc=v; bi=i
    tot+=best['W_lo']-best['A_hi']+bc; sBC+=bc; cover+=hi-lo
    for t in TERMS: sums[t]+=best[t]; used[(t,src[t])]=used.get((t,src[t]),0)+1
    if '-v' in sys.argv: print('(%s, %s]  W %.10f  A %.10f  B %.10f  C %.10f  i=%d  term %.10f   A: %s | B: %s | C: %s'%(lo,hi,best['W_lo'],best['A_hi'],best['B_lo'],best['C_hi'],bi,best['W_lo']-best['A_hi']+bc,src['A_hi'],src['B_lo'],src['C_hi']))
print('slices complete: %d, incomplete: %d, levels covered: %s of 1/2%s'%(len(slices)-miss,miss,cover,' (GAPS)' if gap else ''))
if OTHER[0]: print('lines of another kind (not read): %d'%OTHER[0])
for t in ('A_hi','B_lo','C_hi'):
    print('  %s taken from: '%t+', '.join('%s on %d slices'%(s,n) for ((tt,s),n) in sorted(used.items()) if tt==t))
def dn(x): return math.floor(x*10**10)/10**10          # 10 digits, on the safe side: lower bounds down, upper bounds up
def up(x): return -math.floor(-x*10**10)/10**10
print('W >= %.10f  A <= %.10f  B >= %.10f  C <= %.10f  pair and triple term >= %.10f  J >= %.10f'%(dn(sums['W_lo']),up(sums['A_hi']),dn(sums['B_lo']),up(sums['C_hi']),dn(sBC),dn(J)))
if cover==Fr(1,2) and not gap and miss==0: print('lower bound of beta: %.10f'%(math.floor(tot*10**10)/10**10))
else: print('NOT COMPLETE: partial sum %.10f is no bound'%(math.floor(tot*10**10)/10**10))
