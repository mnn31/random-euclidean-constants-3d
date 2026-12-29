#!/usr/bin/env python3
"""Exact sum of the part values of a progress file of w3cert.
Each line: part <number> <identity> <value> <domain measure> <cells> <cells with a positive bound>.
The values are hexadecimal doubles; each is a lower bound of its part of the integral. The sum is taken
exactly with fractions and printed truncated (never rounded up)."""
import sys
from fractions import Fraction
from decimal import Decimal, getcontext, ROUND_FLOOR
def main():
    f, nparts = sys.argv[1], int(sys.argv[2])
    seen, ids, tot, cells = {}, set(), Fraction(0), 0
    for line in open(f):
        w = line.split()
        if len(w) != 7 or w[0] != "part":
            continue
        n = int(w[1])
        if n in seen:
            sys.exit("part %d twice" % n)
        v = float.fromhex(w[3])
        if not (v >= 0):
            sys.exit("bad value in part %d" % n)
        seen[n] = v; ids.add(w[2]); tot += Fraction(v); cells += int(w[5])
    if sorted(seen) != list(range(nparts)):
        sys.exit("parts missing: %d of %d" % (len(seen), nparts))
    if len(ids) != 1:
        sys.exit("more than one identity: %s" % sorted(ids))
    getcontext().prec = 40
    d = (Decimal(tot.numerator) / Decimal(tot.denominator)).quantize(Decimal("1e-13"), rounding=ROUND_FLOOR)
    print("parts %d, identity %s, cells %d" % (nparts, ids.pop(), cells))
    print("exact sum of the parts, truncated: %s" % d)
main()
