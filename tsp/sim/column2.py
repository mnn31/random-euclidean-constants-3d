# Float: column tour upper bound. Columns of cross-section a x a, points visited in z order inside each column;
# per point cost E sqrt(dx^2+dy^2+dz^2), dx,dy ~ U[0,a]-U[0,a], dz ~ Exp(rate a^2). (Column joins cost o(n).)
import numpy as np
out=[]
rng=np.random.default_rng(2); M=4_000_000
for a in np.linspace(0.8,2.4,17):
    dx=a*(rng.random(M)-rng.random(M)); dy=a*(rng.random(M)-rng.random(M)); dz=rng.exponential(1/a**2,M)
    out.append((np.sqrt(dx*dx+dy*dy+dz*dz).mean(),a))

for v,a in sorted(out)[:4]: print("a=%.2f cost %.5f"%(a,v))
