# Counts of the class entries of a rejection file of rej3h.c and exact sums.
# usage: python3 count_entries.py mainfile rejection_file class_list   (plain text files)
import sys
from fractions import Fraction as Fr
M={}
for l in open(sys.argv[1]):
    if l[0]=='#': continue
    v=l.split(); M[(int(v[0]),int(v[1]))]=[Fr(float(x)) for x in v[2:5]]
R={}
for l in open(sys.argv[2]):
    if l[0]=='#': continue
    v=l.split(); R[(int(v[0]),int(v[1]))]=v[5:8]
S={}
for l in open(sys.argv[3]):
    v=l.split(); S[(int(v[0]),int(v[1]))]=int(v[2])
net=[Fr(0)]*3; rej=[Fr(0)]*3; nfin=0; ninf=0; ninf_skip=0; ninf_other=0; nomain_fin=0; blocks_pos=0; missing=0; mainleft=Fr(0)
for k,m in M.items():
    if sum(m)>0: blocks_pos+=1
    if k not in R:
        missing+=sum(1 for j in range(3) if m[j]>0); continue
    for j in range(3):
        r=R[k][j]
        if m[j]<=0:
            if r!='inf': nomain_fin+=1
            continue
        if r=='inf':
            ninf+=1; mainleft+=m[j]
            if k in S and not (S[k]>>j)&1: ninf_skip+=1
            else: ninf_other+=1
            continue
        nfin+=1; x=Fr(float(r)); rej[j]+=x; d=m[j]-x
        if d>0: net[j]+=d
print("blocks with main > 0:",blocks_pos," class entries with main > 0: computed",nfin,", left out (inf)",ninf,"of which in the class list",ninf_skip,"other",ninf_other,"; no line",missing)
print("exact sums: net %.10f %.10f %.10f  s = %.10f"%(float(net[0]),float(net[1]),float(net[2]),float(sum(net))))
print("rejection on computed entries %.10f %.10f %.10f sum %.10f; main of entries left out %.10f"%(float(rej[0]),float(rej[1]),float(rej[2]),float(sum(rej)),float(mainleft)))
print("lines in class list",len(S),"blocks in list with mask 0:",sum(1 for v in S.values() if v==0))
