"""Monte Carlo of the integrals m_k of Lemma 7 (own area tool), k = 1, 2, 3, over a slice (x0, x1].
x uniform on the slice (with density ~ x^k if the slice starts at 0), the points uniform by area in the ring 1 <= s < m(x).   usage: mc_int.py k x0 x1 samples seed"""
import sys, math, random
from areas import *
def run(k, x0, x1, N, seed):
    rnd = random.Random(seed); s1 = s2 = 0.0; fact = math.factorial(k); hits = 0
    for _ in range(N):
        if x0 == 0:                                  # density (k+1) x^k / x1^(k+1): more samples where the ring is large
            x = x1*(1 - rnd.random())**(1/(k + 1)); wx = x1**k/((k + 1)*x**k)
        else: x = x0 + (x1 - x0)*rnd.random(); wx = 1.0
        m = mfun(x); A = PI*(m*m - 1)
        pts = [(math.sqrt(1 + (m*m - 1)*rnd.random()), -PI + 2*PI*rnd.random()) for _ in range(k)]
        v = 0.0
        if in_omega(x, pts):
            u, d = ud(x, pts); v = wx*A**k*psi(k, u, d); hits += 1
        s1 += v; s2 += v*v
    c = 0.25*PREF[k]/fact*(x1 - x0)
    mean = s1/N; se = math.sqrt(max(0.0, s2/N - mean*mean)/N)
    return c*mean, c*se, hits/N
if __name__ == '__main__':
    from multiprocessing import Pool
    k = int(sys.argv[1]); x0 = eval(sys.argv[2]); x1 = eval(sys.argv[3]); N = int(sys.argv[4]); seed = int(sys.argv[5])
    with Pool(4) as p: R = p.starmap(run, [(k, x0, x1, N//4, seed*100 + i) for i in range(4)])
    m = sum(r[0] for r in R)/4; se = math.sqrt(sum(r[1]**2 for r in R))/4
    print("k %d slice (%s, %s] samples %d: m_k = %.9f +- %.9f   share inside Omega %.3f" % (k, sys.argv[2], sys.argv[3], N, m, se, sum(r[2] for r in R)/4), flush=True)
