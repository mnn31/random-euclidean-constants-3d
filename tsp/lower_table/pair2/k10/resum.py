# the final sums of B2k again from the checkpoint with exact rational numbers (the group values already hold the factor pi^2)
from fractions import Fraction as Fr
import math, sys
ck, M = sys.argv[1], int(sys.argv[2]); prog=[float.fromhex(x) for x in sys.argv[3:6]]; A=Fr(float.fromhex(sys.argv[6]))
t=[Fr(0)]*3; n=0; b=c=u=0; seen=set()
for l in open(ck):
    p=l.split()
    if len(p)==9 and p[0]=='group' and p[8]=='end':
        assert int(p[1]) not in seen; seen.add(int(p[1]))
        n+=1; b+=int(p[5]); c+=int(p[6]); u+=int(p[7])
        for q in range(3): t[q]+=Fr(float.fromhex(p[2+q]))
den=[6*M**6*1000*M, 12*M**7, 540*M**6*1000*M]; G=[t[q]/den[q] for q in range(3)]
print('groups %d (numbers 0..%d all there: %s), boxes %d, cut boxes %d, union volumes %d'%(n,max(seen),seen==set(range(n)),b,c,u))
names=['first','second','third']; P=[Fr(x) for x in prog]
for q in range(3):
    assert P[q]<=G[q]
    print('%-6s exact sum of the group values over the denominator %.16e; value of the program %.16e (not above it; relative distance %.1e)'%(names[q],float(G[q]),prog[q],float((G[q]-P[q])/G[q])))
def down(x,d=10): return '%.10f'%float(Fr(math.floor(x*10**d),10**d))
print('rounded down to ten decimals (exact arithmetic on the doubles of the two programs):')
print('G: first >= %s, second >= %s, third >= %s'%(down(P[0]),down(P[1]),down(P[2])))
print('G: first + second >= %s; first + third >= %s; all three >= %s'%(down(P[0]+P[1]),down(P[0]+P[2]),down(sum(P))))
print('A = 2 sum pi f - Pair          >= %s'%down(A))
print('A + first (main rule)          >= %s'%down(A+P[0]))
print('A + first + third (main rule, cut boxes too) >= %s'%down(A+P[0]+P[2]))
print('A + first + second             >= %s'%down(A+P[0]+P[1]))
print('A + first + second + third     >= %s'%down(A+P[0]+P[1]+P[2]))
