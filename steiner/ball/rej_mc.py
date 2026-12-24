# Non-rigorous Monte Carlo estimate of Rej_bound (reference only).
import numpy as np, math, sys
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**7
om = 4*math.pi/3
def J(d):
    d = np.minimum(d, 2.0); return math.pi*(4+d)*(2-d)**2/12
tot = []; 
for rep in range(10):
    t = rng.random(N); u = rng.random(N)
    c = -0.5 + u*(t+1)/2
    zx = rng.random(N)*2; zy = rng.random(N)*2-1; zz = rng.random(N)   # zeta3 >= 0 half, volume 4
    y1x = t*c; y1y = t*np.sqrt(1-c*c)
    d0 = np.sqrt(zx**2+zy**2+zz**2); d2 = np.sqrt((zx-1)**2+zy**2+zz**2); d1 = np.sqrt((zx-y1x)**2+(zy-y1y)**2+zz**2)
    ins = (d2 > t) & (d2 < 1) & (d0 >= 1) & (d1 >= 1)
    sig = 1 + t - np.sqrt(1 + t*t - t*c + math.sqrt(3)*t*np.sqrt(1-c*c))
    a = 2*om - J(t)
    E2 = np.maximum(0, om - J(1.0) - J(np.sqrt(1 + t*t - 2*t*c)))
    Ez = np.maximum(0, om - J(d0) - J(d1) - J(d2))
    f = np.where(ins, t*t*sig*(t+1)/2*(a+E2+Ez)**(-10/3), 0.0) * 4.0
    tot.append(f.mean())
tot = np.array(tot)
K = 2*8*math.pi**2*math.gamma(10/3)/3
print("S est %.6e +- %.1e ; Rej_bound est %.6e +- %.1e" % (tot.mean(), tot.std()/math.sqrt(len(tot)), K*tot.mean(), K*tot.std()/math.sqrt(len(tot))))
