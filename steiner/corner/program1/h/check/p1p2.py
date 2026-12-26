# The rejection bounds of the two programs, class entry by class entry (both are upper bounds of the same number).
# usage: p1p2.py rej_h.txt.gz w_blocks_nb128_checkpoint.txt
import sys,gzip
p1={}
for l in gzip.open(sys.argv[1],'rt'):
    if l.startswith('#'): continue
    w=l.split(); p1[(int(w[0])-64,int(w[1]))]=[float(x) for x in w[2:8]]
p2={}
for l in open(sys.argv[2]):
    w=l.split(); p2[(int(w[5]),int(w[6]))]=[float.fromhex(x) for x in w[7:16]]
com=[k for k in p2 if k in p1]
print("blocks: program 1 %d, program 2 %d, common %d"%(len(p1),len(p2),len(com)))
rat=[]; s1=s2=n1=n2=0.0; mainr=[]
for k in com:
    for j in range(3):
        r1=p1[k][3+j]; r2=p2[k][3+j]; m1=p1[k][j]; m2=p2[k][j]
        if m1>0 and m2>0: mainr.append(m2/m1)
        if r1!=float('inf') and r1>0 and r2>0:
            rat.append((r2/r1,r1)); s1+=r1; s2+=r2; n1+=max(0,m1-r1); n2+=max(0,m2-r2)
rat.sort(); q=lambda p: rat[int(p*(len(rat)-1))][0]
print("class entries with a rejection bound in both files: %d"%len(rat))
print("rejection of program 2 / program 1: min %.3f, 1%% %.3f, 10%% %.3f, median %.3f, 90%% %.3f, 99%% %.3f, max %.3f"%(q(0),q(.01),q(.1),q(.5),q(.9),q(.99),q(1)))
print("sums on these entries: program 1 %.7f, program 2 %.7f (ratio %.4f); net sums %.7f and %.7f"%(s1,s2,s2/s1,n1,n2))
print("share of the program 1 sum in entries with ratio below 0.8: %.4f, above 1.25: %.4f"%(sum(r for a,r in rat if a<0.8)/s1,sum(r for a,r in rat if a>1.25)/s1))
mainr.sort(); print("main term of program 2 / program 1 (cells 1/4096 against 1/2048): min %.5f, median %.5f, entries below 1: %d"%(mainr[0],mainr[len(mainr)//2],sum(1 for x in mainr if x<1)))
