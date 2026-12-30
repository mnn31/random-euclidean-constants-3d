"""Midpoint value of the blossom integral J of section 5 (own area tool), sigma < SM, tau < TM, grids n^3,
with sigma = 1 + (SM-1) v^2 and tau = TM w^2 (finer cells where the integrand is large)."""
import sys, math
from areas import *
from multiprocessing import Pool
n = int(sys.argv[1]); SM = float(sys.argv[2]); TM = float(sys.argv[3])
def part(i):
    v = (i + 0.5)/n; sg = 1 + (SM - 1)*v*v; dsg = 2*(SM - 1)*v/n; tot = 0.0
    p0 = math.acos(1/(2*sg))
    for j in range(n):
        ph = p0 + (PI - p0)*(j + 0.5)/n; dph = (PI - p0)/n
        for l in range(n):
            w = (l + 0.5)/n; tau = TM*w*w; dtau = 2*TM*w/n
            tot += blossom(sg, ph, tau)[4]*dsg*dph*dtau
    return tot
with Pool(4) as p: S = sum(p.map(part, range(n)))
print("J (sigma < %g, tau < %g, %d^3 midpoints) = %.7f" % (SM, TM, n, 3/(2*PI)*S), flush=True)
