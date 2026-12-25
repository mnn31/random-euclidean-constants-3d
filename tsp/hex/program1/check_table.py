# Float check of the table of hexcert.c, written from the definition in ../NOTE.md (not part of the proof).
# usage: python3 check_table.py table.txt AN AD G UN UD E_1 ... [N=400000] ; table.txt = lines "F len c c' code value"
# For every ordered pair of cells and a few bin words it draws N pairs of points and gaps and compares the mean
# distance with the table entry.  The entry must be >= the mean (up to the sampling error) and close to it.
import sys, numpy as np
f=sys.argv[1]; AN,AD,G,UN,UD=map(int,sys.argv[2:7]); Ed=[0]+[int(x) for x in sys.argv[7:]]; NB=len(Ed)
a=AN/AD; lam=a*a; u=UN/UD; w=np.sqrt(2*np.sqrt(3)*lam/9)/G; C=3*G*G; N=400000
e=np.array([[1,0],[-0.5,np.sqrt(3)/2],[-0.5,-np.sqrt(3)/2]])
rng=np.random.default_rng(1)
def pts(c):
    k,i,j=c//(G*G),(c%(G*G))//G,c%G
    return w*((i+rng.random(N))[:,None]*e[k]+(j+rng.random(N))[:,None]*e[(k+1)%3])
def gap(b):
    lo=Ed[b]*u; U=rng.random(N)
    if b==NB-1: return lo-np.log(1-U)/lam
    hi=Ed[b+1]*u; return lo-np.log(1-U*(1-np.exp(-lam*(hi-lo))))/lam
worst=-9; slack=0; n=0; below=0
for l in open(f):
    t=l.split(); ln,c,cq,code=int(t[1]),int(t[2]),int(t[3]),int(t[4]); v=float(t[5])
    if (c*7+cq*3+code)%5: continue                      # a fifth of the entries
    d=pts(c)-pts(cq); z=sum(gap((code//NB**k)%NB) for k in range(ln))
    x=np.sqrt((d**2).sum(1)+z*z); m=x.mean(); s=x.std()/np.sqrt(N)
    worst=max(worst,(m-v)/s); slack=max(slack,v-m); n+=1; below+=(v<m-4*s)
print("entries checked %d; entries below the sampled mean by more than 4 standard errors: %d; largest (mean - entry)/se %.2f; largest entry - mean %.5f"%(n,below,worst,slack))
