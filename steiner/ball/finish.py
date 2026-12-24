# Combine the parts of rej_final (exact hex doubles, each an upper bound of its partial sum S_k, all terms >= 0)
# with the certified P lower bound into certified bounds:  Rej_bound <= 2 pi K10 sum S_k,  net >= P_lower - Rej_up.
import sys, re
from flint import arb, ctx
ctx.prec = 128
S = arb(0)
for f in sys.argv[2:]:
    h = re.search(r"S_up_hex (\S+)", open(f).read()).group(1)
    S += arb(float.fromhex(h))             # exact conversion
pi = arb.pi()
K10 = 8*pi**2*(arb(10)/3).gamma()/3
Rej = (2*pi*K10*S).upper()
# P_lower is printed with 15 significant digits (rounded to nearest); subtract 1e-15 to make it safe
Plo = (arb(open(sys.argv[1]).read().split("P_lower =")[1].split()[0]) - arb("1e-15")).lower()
print("S_up (sum of parts) =", S.str(15, radius=False))
print("K10 = 8 pi^2 Gamma(10/3)/3 =", K10.str(20))
print("certified Rej_bound <=", Rej.str(10, radius=False))
print("certified P >=", Plo.str(10, radius=False))
print("certified net P - Rej_bound >=", (arb(Plo) - arb(Rej)).lower().str(10, radius=False))
