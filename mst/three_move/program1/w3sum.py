#!/usr/bin/env python3
"""w3sum.py: the final sum of a run of w3cert or w3cert2 from one or more progress files.

usage: python3 w3sum.py N1 file [file ...]        N1 = cells per unit length (8 for cell side 1/8, 11 for 3/32)

Checks: all files have the same first line (the parameters); every part (k0, k1, k2), 0 <= k < N1, is present;
a part that is present more than once must have the same value in all its lines, else the smallest is taken and
the part is listed; lines whose cell count is negative are placeholders (SPLIT.md) and are not read.
The sum is exact (rational arithmetic); the result 4 pi_low S (1 - 1e-12) is printed rounded DOWN to 10 decimals."""
import sys
from fractions import Fraction
PI_LO = Fraction(3.141592653589793)      # the double below pi, as in w3prim.h
def main():
    n1 = int(sys.argv[1]); files = sys.argv[2:]; head = None; val = {}; src = {}; bad = 0
    for fn in files:
        with open(fn) as f:
            h = f.readline().rstrip("\n")
            if head is None: head = h
            elif h != head: print("DIFFERENT PARAMETERS in", fn, ":", h); bad = 1
            n = 0
            for line in f:
                t = line.split()
                if len(t) != 12 or t[0] != "P": print("unreadable line in", fn, ":", line.strip()[:60]); bad = 1; continue
                k = (int(t[1]), int(t[2]), int(t[3])); s = float(t[4]); cells = int(t[5])
                if cells < 0: continue                                   # placeholder
                if not all(0 <= x < n1 for x in k) or not (s >= 0): print("bad line in", fn, ":", line.strip()[:60]); bad = 1; continue
                n += 1
                if k in val and val[k] != s:
                    print("part", k, "differs:", repr(val[k]), "(" + src[k] + ")", repr(s), "(" + fn + "); the smaller is taken")
                    if s < val[k]: val[k] = s; src[k] = fn
                elif k not in val: val[k] = s; src[k] = fn
            print(fn, ":", n, "parts")
    miss = [(a, b, c) for a in range(n1) for b in range(n1) for c in range(n1) if (a, b, c) not in val]
    print("parameters:", head); print("parts present:", len(val), "of", n1 ** 3)
    S = sum((Fraction(v) for v in val.values()), Fraction(0))
    g = 4 * PI_LO * S * (1 - Fraction(1, 10 ** 12)); fl = (g.numerator * 10 ** 10) // g.denominator
    if miss or bad:
        print("NOT COMPLETE:", len(miss), "parts missing" if miss else "", "(errors above)" if bad else ""); print("sum so far times 4 pi: 0.%010d" % fl); return 1
    print("ALL %d PARTS, each once. Certified: gain >= 0.%010d" % (n1 ** 3, fl)); return 0
sys.exit(main())
