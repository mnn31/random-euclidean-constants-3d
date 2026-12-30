# t_pair.py -- FLOATS ONLY. The covers pair by pair (9A.4 of PROOF.md, steps 1 to 3, with the radii t_u and rho_q):
# at sampled points of a cell the sure cover lies in the true cover and the true cover in the possible cover; and
# Psi- lies in Psi_u and Psi_u in Psi+ as sets of angles (Lemma 9A.4a).   python3 t_pair.py seed ncells h regime [mutation or -] [qonly]
import sys, math, random, json
import geoord as G
import t_ord_lib as T
rnd=random.Random(int(sys.argv[1])); N=int(sys.argv[2]); h0=float(sys.argv[3]); regime=sys.argv[4]; T.rnd=rnd
if len(sys.argv)>5 and sys.argv[5]!='-': G.MUT=sys.argv[5]
QONLY=len(sys.argv)>6
TP=2*math.pi
def adiff(a,b): return abs((a-b+math.pi)%TP-math.pi)
def inside(arcs,th):
    th%=TP; return any(a<=th<=b for a,b in arcs)
cnt=dict(cells=0,pair_checks=0,sure_not_in_true=0,true_not_in_possible=0,fallbacks=0,angle_checks=0,Psi_minus_not_in_Psi=0,Psi_not_in_Psi_plus=0,cells_Psi_minus_nonempty=0)
while cnt['cells']<N:
    x=T.rand_W(regime); hs=[h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1),0.5*h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1),h0*rnd.uniform(0.5,1)]
    if QONLY: hs=[hs[0]*1e-3,hs[1]*1e-3,hs[2]*1e-3,hs[3],hs[4]]          # cells that are thin but in q: the margin of the direction is then the main term
    c=[x[k]+hs[k]*rnd.uniform(-0.5,0.5) for k in range(5)]
    if c[0]-hs[0]/2<1 or c[2]-hs[2]/2<0 or math.cos(c[1]-hs[1]/2)>=1/(2*(c[0]+hs[0]/2)) or c[1]+hs[1]/2>math.pi: continue
    enc=G.cell_encl(c,hs)
    if not enc['ok']: continue
    cnt['cells']+=1; cen=enc['cen']; rad=enc['t']+[enc['rho']]
    pairs={(i,j):G.pair_cover(i,j,cen,rad) for i in range(4) for j in range(4) if i!=j}
    cnt['fallbacks']+=sum(1 for v in pairs.values() if v==(0.0,0.0,math.pi))
    PsiM=[]; PsiP=[]
    for u in range(3):
        thq,amq,apq=pairs[(u,3)]; oth=[pairs[(u,j)] for j in range(3) if j!=u]
        PsiM.append(G.comp([(thq+math.pi,math.pi-amq)]+[(th,ap) for th,am,ap in oth]) if amq>0 else [])
        PsiP.append(G.comp([(thq+math.pi,math.pi-apq)]+[(th,am) for th,am,ap in oth]))
    cnt['cells_Psi_minus_nonempty']+=any(PsiM)
    for i in range(32+60):
        pt=[c[k]+hs[k]*(0.5 if (i>>k)&1 else -0.5) for k in range(5)] if i<32 else [c[k]+hs[k]*rnd.uniform(-0.5,0.5) for k in range(5)]
        p=G.point(pt); D=G.discs_om(pt,p)
        for (a,b),(thc,am,ap) in pairs.items():
            th,hw=G.cover(a,b,D); cnt['pair_checks']+=1
            if am>0 and not (hw>=math.pi or adiff(th,thc)+am<=hw+1e-9): cnt['sure_not_in_true']+=1
            if hw>0 and not (ap>=math.pi or (hw<math.pi and adiff(th,thc)+hw<=ap+1e-9)): cnt['true_not_in_possible']+=1
        for u in range(3):
            true=G.psi_arcs(u,D)
            for a,b in PsiM[u]:
                for th in (a+1e-9,(a+b)/2,b-1e-9):
                    cnt['angle_checks']+=1
                    if b-a>3e-9 and not inside(true,th): cnt['Psi_minus_not_in_Psi']+=1
            for a,b in true:
                for th in (a+1e-9,(a+b)/2,b-1e-9):
                    cnt['angle_checks']+=1
                    if b-a>3e-9 and not inside(PsiP[u],th): cnt['Psi_not_in_Psi_plus']+=1
print(json.dumps(dict(regime=regime,h=h0,mutation=G.MUT,thin_but_in_q=QONLY,**cnt)))
