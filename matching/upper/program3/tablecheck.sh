#!/bin/bash
# the table of the main setting on finer and coarser lattices; symmetry of the table.  ./tablecheck.sh  (needs ./mcheck)
for n in 32 64 128; do DUMPF=Fm$n.txt TABLEONLY=1 ./mcheck 19 10 3 4 5 $n 80 1600 3 56 144 >/dev/null; done
DUMPF=FmT160.txt TABLEONLY=1 ./mcheck 19 10 3 4 5 64 160 3200 3 112 288 >/dev/null
DUMPF=FmT40.txt TABLEONLY=1 ./mcheck 19 10 3 4 5 64 40 800 3 28 72 >/dev/null
python3 - <<'E'
def load(fn):
    F={}
    for l in open(fn):
        t=l.split()
        if t and t[0]=='F': F[(int(t[1]),int(t[2]),tuple(map(int,t[3:-1])))]=float(t[-1])
    return F
A,Bq,C=load('Fm32.txt'),load('Fm64.txt'),load('Fm128.txt')
print("lateral grid 1/32 -> 1/64 -> 1/128, all %d entries: smallest decrease %.3e and %.3e (must be > 0); largest %.3e and %.3e"%(len(Bq),min(A[k]-Bq[k] for k in Bq),min(Bq[k]-C[k] for k in Bq),max(A[k]-Bq[k] for k in Bq),max(Bq[k]-C[k] for k in Bq)))
print("ratio of the two decreases: between %.3f and %.3f"%(min((A[k]-Bq[k])/(Bq[k]-C[k]) for k in Bq),max((A[k]-Bq[k])/(Bq[k]-C[k]) for k in Bq)))
print("entry (d; numbers of gaps in bins 0, 1, 2): grid 1/32, 1/64, 1/128, estimated limit")
for k in [(0,0,(1,0,0)),(0,0,(0,0,1)),(1,0,(1,0,0)),(6,0,(1,0,0)),(0,0,(2,2,1))]:
    print(k,"%.9f %.9f %.9f  limit about %.9f"%(A[k],Bq[k],C[k],C[k]-(Bq[k]-C[k])/3))
D,E=load('FmT40.txt'),load('FmT160.txt')
print("height step 1/(40 lam) -> 1/(80 lam) -> 1/(160 lam): smallest decrease %.3e and %.3e (must be > 0); largest %.3e and %.3e"%(min(D[k]-Bq[k] for k in Bq),min(Bq[k]-E[k] for k in Bq),max(D[k]-Bq[k] for k in Bq),max(Bq[k]-E[k] for k in Bq)))
rot=lambda d:(-d[1],d[0]+d[1]); ref=lambda d:(d[0],-d[0]-d[1]); worst=0
for (d0,d1,w),v in Bq.items():
    for g in (rot,ref,lambda d:(-d[0],-d[1])):
        e=g((d0,d1)); worst=max(worst,abs(Bq[(e[0],e[1],w)]-v))
print("main table: largest difference between entries that are images under the isometries or under d -> -d: %.2e"%worst)
print("entries of the note, section 9 (first program):  (0,0) bin 0: 0.191728457   (0,0) bin 2: 0.797100898   (1,0) bin 0: 0.375428142   (6,0) bin 0: 2.020378246")
E
rm -f Fm32.txt Fm64.txt Fm128.txt FmT160.txt FmT40.txt
