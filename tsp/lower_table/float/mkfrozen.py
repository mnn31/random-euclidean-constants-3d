# Freeze a fitted table: entries rounded to 3 decimals, written as integers in units of 1/1000, radii as integers in
# units of 1/20. Checks that the table is monotone (an entry does not decrease when one shell index goes up).
# usage: mkfrozen.py fitted.json out.txt out.json
import sys, json, hashlib
t = json.load(open(sys.argv[1])); rho = t['rho']; K = len(rho)
r20 = [round(x*20) for x in rho]; assert all(abs(a/20 - b) < 1e-12 for a, b in zip(r20, rho))
F = {tuple(c): round(v*1000) for c, v, _ in t['table']}
cl = [(a, b, c) for a in range(1, K+2) for b in range(a, K+2) for c in range(b, K+2)]; assert sorted(F) == cl
for c in cl:
    for q in range(3):
        d = list(c); d[q] += 1; d = tuple(sorted(d))
        if d[2] <= K+1: assert F[c] <= F[d], (c, d)
L = ["# table of ball counts: class (s1 s2 s3) = shells of the three nearest points, value f in units of 1/1000",
     "# shell k = (rho_{k-1}, rho_k], rho_0 = 0, shell K+1 = beyond rho_K; radii in units of 1/20",
     "K %d" % K, "RHO20 " + " ".join(map(str, r20))] + ["%d %d %d %d" % (c + (F[c],)) for c in cl]
txt = "\n".join(L) + "\n"; open(sys.argv[2], 'w').write(txt)
json.dump({'rho': [r/20 for r in r20], 'm': 3, 'fit': 'frozen', 'table': [[list(c), F[c]/1000, 0] for c in cl]}, open(sys.argv[3], 'w'), indent=0)
print("%s: K %d, %d classes, monotone, entries %d to %d (units 1/1000), sha256 %s" % (sys.argv[2], K, len(cl), min(F.values()), max(F.values()), hashlib.sha256(txt.encode()).hexdigest()))
