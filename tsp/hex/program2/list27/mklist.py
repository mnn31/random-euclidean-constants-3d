# mklist.py B DM NB "WT" "SB"  -> list of the classes (mask cur sortedword) allowed by the simple rule; a test of the ALLOW option
import sys
B=int(sys.argv[1]); DM=int(sys.argv[2]); NB=int(sys.argv[3]); WT=list(map(int,sys.argv[4].split(','))); SB={int(q.split(':')[0]):int(q.split(':')[1]) for q in sys.argv[5].split(',')}
for mask in range(1,1<<(DM+1),2):
    lags=[l for l in range(DM+1) if (mask>>l)&1]
    if len(lags)!=B: continue
    for cur in lags:
        if DM in lags and cur!=DM: continue
        Lmax=lags[-1]; lold=max(l for l in lags if l!=cur); seen=set()
        for w in range(NB**Lmax):
            b=[(w//NB**j)%NB for j in range(Lmax)]
            if sum(WT[x] for x in b[:lold])>SB.get(lold,10**9): continue
            c=[]
            for i in range(len(lags)-1): c+=sorted(b[lags[i]:lags[i+1]])
            cw=sum(x*NB**j for j,x in enumerate(c))
            if cw not in seen: seen.add(cw); print(mask,cur,cw)
