#!/usr/bin/env python3
"""Outside float check of the table of mcert.c (not part of the proof).
usage: [NS=samples] check_table.py table.txt a C u E_1 ...      (table.txt = output of TABLEONLY=1 mcert ...)
For each table line  F len d0 d1 bins.. value  it draws pairs of points and gaps from the definition in NOTE.md,
section 5, in a way that does not use the rhombi: a uniform point of a hexagonal cell is drawn by rejection from a
box, and the centres are z(m) = w sqrt(3) (m0 (cos 30, sin 30) + m1 (0, 1)).  The table must not be below the
sampled mean by more than 4 standard errors."""
import sys, numpy as np
fn=sys.argv[1]; a=float(sys.argv[2]); C=int(sys.argv[3]); u=float(sys.argv[4])
import os
rest=sys.argv[5:]; ns=int(os.environ.get("NS","200000"))
edges=[0.0]+[float(x)*u for x in rest]
lam=a*a; w=np.sqrt(2*np.sqrt(3)*lam/(9*C)); NB=len(edges)
rng=np.random.default_rng(1)
def hexpts(n):
    out=np.empty((0,2))
    while len(out)<n:
        p=rng.uniform(-1,1,size=(2*n,2))*np.array([w,w*np.sqrt(3)/2])
        x,y=np.abs(p[:,0]),np.abs(p[:,1])
        ok=(y<=np.sqrt(3)/2*w)&(np.sqrt(3)*x+y<=np.sqrt(3)*w)     # regular hexagon, vertices at angles 0, 60, ...
        out=np.vstack([out,p[ok]])
    return out[:n]
def gaps(b,n):
    lo=np.exp(-lam*edges[b]); hi=np.exp(-lam*edges[b+1]) if b+1<NB else 0.0
    return -np.log(lo-rng.uniform(size=n)*(lo-hi))/lam
worst=0; nbad=0; nent=0; big=0
for line in open(fn):
    t=line.split()
    if not t or t[0]!='F': continue
    ln=int(t[1]); d0=int(t[2]); d1=int(t[3]); bins=[int(v) for v in t[4:4+ln]]; val=float(t[4+ln])
    if (d0*7+d1*13+sum(bins)*3+ln)%5: continue                # a fifth of the entries
    zc=w*np.sqrt(3)*(d0*np.array([np.sqrt(3)/2,0.5])+d1*np.array([0.0,1.0]))
    P=hexpts(ns)+zc; Q=hexpts(ns); Z=sum(gaps(b,ns) for b in bins)
    D=np.sqrt(((P-Q)**2).sum(axis=1)+Z*Z); m=D.mean(); se=D.std()/np.sqrt(ns)
    nent+=1
    if val<m-4*se: nbad+=1; print("BELOW",line.strip(),m,se)
    big=max(big,val-m); worst=min(worst,(val-m)/se)
print("entries checked %d, below the sampled mean by more than 4 standard errors: %d, most negative (table - mean)/se: %.2f, largest table - mean: %.5f"%(nent,nbad,worst,big))
