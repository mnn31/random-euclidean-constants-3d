# Non-rigorous Monte Carlo of S in the coordinates of rej_final.c (checks the change of variables):
#   S = int dt du [t^2 sigma (t+1)/2 (1-t^3)/3] int dq dmu db 1_{Z_1} U^(-10/3),  Rej_bound = 2 pi K10 S.
import numpy as np, math, sys
rng = np.random.default_rng(7); N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 2*10**6
om = 4*math.pi/3
J = lambda d: math.pi*(4+np.minimum(d, 2))*(2-np.minimum(d, 2))**2/12
vals = []
for rep in range(8):
    t, u, q, b = rng.random((4, N)); mu = 2*rng.random(N) - 1
    c = -0.5 + u*(t+1)/2; r = np.cbrt(t**3 + (1-t**3)*q); nu = np.sqrt(1-mu*mu); beta = math.pi*b
    z = np.stack([1 + r*mu, r*nu*np.cos(beta), r*nu*np.sin(beta)])
    y1 = np.stack([t*c, t*np.sqrt(1-c*c), 0*t])
    d0 = np.linalg.norm(z, axis=0); d1 = np.linalg.norm(z - y1, axis=0)
    ins = (d0 >= 1) & (d1 >= 1)
    sig = 1 + t - np.sqrt(1 + t*t - t*c + math.sqrt(3)*t*np.sqrt(1-c*c))
    U = 2*om - J(t) + np.maximum(0, om - J(1.0) - J(np.sqrt(1+t*t-2*t*c))) + np.maximum(0, om - J(d0) - J(d1) - J(r))
    f = np.where(ins, t*t*sig*(t+1)/2*(1-t**3)/3*U**(-10/3), 0) * 2.0   # mu-range has length 2
    vals.append(f.mean())
v = np.array(vals); K10 = 8*math.pi**2*math.gamma(10/3)/3
print("S = %.5e +- %.1e   Rej_bound = %.5e +- %.1e" % (v.mean(), v.std()/math.sqrt(8), 2*math.pi*K10*v.mean(), 2*math.pi*K10*v.std()/math.sqrt(8)))
