# Monte Carlo check of the 3D exclusion lemma layer by layer:
#   simulated E[R 1{H > (1-a+x)R}]  must be >=  formula Lambda(x) (charge3_float.layer, [.]+ form).
import sys, numpy as np
from scipy.spatial import cKDTree
sys.argv=[sys.argv[0]]; src=open('charge3_float.py').read().split("ER=gamma")[0]; exec(src)
a=0.75; L=30.0; rng=np.random.default_rng(7)
n=rng.poisson(L**3); P=rng.random((n,3))*L; kd=cKDTree(P,boxsize=L)
dd,ii=kd.query(P,k=40); r=dd[:,1]; h=np.min(dd[:,1:]-a*r[ii[:,1:]],axis=1)
print(f"n={n}; sim E p = {np.mean((a*r+h)/2):.5f}")
print(" x     sim E[R1]   formula   (sim - formula)")
worst=1
for x in [0.0,0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6,0.7]:
    sim=np.mean(r*(h>(1-a+x)*r)); f=layer(a,x,False); worst=min(worst,sim-f)
    print(f"{x:.2f}   {sim:.5f}    {f:.5f}    {sim-f:+.5f}")
print("min margin", round(worst,5), "(must be >= -MC noise ~0.0005)")
