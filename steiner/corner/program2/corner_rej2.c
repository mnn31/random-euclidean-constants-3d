/* 3D dominant corner rule (page 114a): second certifying program, written from the proof note
   (sections 4 to 7) only. It bounds   s >= sum over blocks C and classes j of max(0, main_j(C)_lo - rej_j(C)).
   One rounding mode (FE_DOWNWARD, upper ends by negation; iv.h).
   Own choices (all valid bounds, see CHECK.md):
   - three-ball volumes: inclusion-exclusion, triple intersection by slices and strips (lower and upper sums);
   - boxes: dyadic in r, theta = (2 pi/3) i/2^DA, phi = pi j/2^DA; a box is split in 8 while its bound exceeds TOL.
   Build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o corner_rej2 corner_rej2.c -lm
   Run:   ./corner_rej2 NB N NF TOL [bx br]     (blocks 1/NB, fine cells 1/N for main, subcells 1/NF for the table)
   Environment: CKPT=file (checkpoints), ALLBLK=1 (also blocks with main 0, for the table by frame),
                SELFTEST=1 (float self-tests, no certificate), BUG=f (deliberate error in frame f, for the self-tests) */
#include "iv.h"
#include <omp.h>
#include <string.h>
#define DA 11
#define VERSION "corner_rej2-r2"      /* written into the log and into every checkpoint line */
#define NA (1<<DA)
static I OMEGA,K1,K2,SQ3,FAR; static I CTH[NA+1],STH[NA+1],CPH[NA+1]; static double THW,PHW;   /* angle units (upper) */
static int NSL=128,NST=512; static long AMB=0;
#pragma omp threadprivate(AMB)
static I icube(I a){ return imul(isqr(a),a); }
static I icbrt(I x){ I r; double c=cbrt(x.lo); double lo=dn_mul(c,1.0-1e-15); int g=0;
    while(up_mul(up_mul(lo,lo),lo)>x.lo && g++<100) lo=dn_mul(lo,1.0-1e-15);
    c=cbrt(x.hi); double hi=up_mul(c,1.0+1e-15); int g2=0;
    while(dn_mul(dn_mul(hi,hi),hi)<x.hi && g2++<100) hi=up_mul(hi,1.0+1e-15);
    if(g>=100||g2>=100||!(x.lo>0)) iv_fail=1; r.lo=lo; r.hi=hi; return r; }
static I ipow73(I V){ return idiv(ip(1.0), imul(isqr(V),icbrt(V))); }
static I ipow103(I V){ return idiv(ip(1.0), imul(icube(V),icbrt(V))); }
/* cos and sin of an interval angle with a^2 < 12, by the alternating Taylor series with remainder */
static void icossin(I a,I* c,I* s){ I a2=isqr(a); I tc=ip(1.0), ts=a; I sc=tc, ss=ts;
    for(int k=1;k<=24;k++){ tc=idiv(imul(tc,a2),ip((double)(2*k-1)*(2*k))); ts=idiv(imul(ts,a2),ip((double)(2*k)*(2*k+1)));
        if(k&1){ sc=isub(sc,tc); ss=isub(ss,ts); } else { sc=iadd(sc,tc); ss=iadd(ss,ts); } }
    I tc2=idiv(imul(tc,a2),ip(49.0*50)), ts2=idiv(imul(ts,a2),ip(50.0*51));        /* next terms bound the remainders */
    double ec=fmax(fabs(tc2.lo),fabs(tc2.hi)), es=fmax(fabs(ts2.lo),fabs(ts2.hi));
    sc.lo=dn_add(sc.lo,-ec); sc.hi=up_add(sc.hi,ec); ss.lo=dn_add(ss.lo,-es); ss.hi=up_add(ss.hi,es);
    if(sc.lo<-1) sc.lo=-1; if(sc.hi>1) sc.hi=1; if(ss.lo<-1) ss.lo=-1; if(ss.hi>1) ss.hi=1; *c=sc; *s=ss; }
/* J(r1, r2, D): volume of the intersection of two balls (radii exact doubles >= 0, distance an interval) */
static I Jlens(double r1,double r2,I D){
    if(!(r1>0)||!(r2>0)) return ip(0.0);
    I s=iadd(ip(r1),ip(r2)), d=isub(ip(r1),ip(r2)); double ad_lo=fmax(0,fmax(d.lo,-d.hi)), ad_hi=fmax(fabs(d.lo),fabs(d.hi));
    double rm=fmin(r1,r2); I full=imul(OMEGA,icube(ip(rm)));
    if(D.lo>=s.hi) return ip(0.0);
    if(D.hi<=ad_lo) return full;
    if(D.lo>ad_hi && D.hi<s.lo && D.lo>0){
        I a=isqr(isub(s,D)); I b=isub(iadd(isqr(D),iscale(imul(D,s),2.0)),iscale(isqr(d),3.0));
        I v=idiv(imul(IPI,imul(a,b)),iscale(D,12.0));
        if(v.lo<0) v.lo=0; if(v.hi>full.hi) v.hi=full.hi; return v; }
    AMB++; I r={0,full.hi}; return r; }
static I ballvol(double r){ if(!(r>0)) return ip(0.0); return imul(OMEGA,icube(ip(r))); }
/* triple intersection of B((0,0,0),r0), B((1,0,0),r1), B((cx,cy,0),r2): lower (up=0) or upper (up=1) bound */
static double T3b(double cx,double cy,const double* r,int up){
    const double CX[3]={0,1,cx}, CY[3]={0,0,cy}; double w=1.0/NST, T=0;
    for(int k=up?0:1;;k++){ double h=(double)k/NSL; double R2[3]; int ok=1;
        for(int i=0;i<3;i++){ R2[i]= up? up_add(up_mul(r[i],r[i]),-dn_mul(h,h)) : dn_add(dn_mul(r[i],r[i]),-up_mul(h,h)); if(!(R2[i]>0)) ok=0; }
        if(!ok) break;
        double lo=-1e9,hi=1e9; for(int i=0;i<3;i++){ double R=isqrt(ip(R2[i])).hi; lo=fmax(lo,CX[i]-R); hi=fmin(hi,up_add(CX[i],R)); }
        int j0=(int)floor(lo*NST)-1, j1=(int)ceil(hi*NST)+1; double acc=0;
        for(int j=j0;j<j1;j++){ double Y=(double)j*w, Y1=(double)(j+1)*w; double zlo=-1e9,zhi=1e9; int in=1;
            for(int i=0;i<3;i++){ double hw;
                if(!up){ double d=fmax(fmax(up_add(Y,-CX[i]),up_add(CX[i],-Y)),fmax(up_add(Y1,-CX[i]),up_add(CX[i],-Y1)));
                    double v=dn_add(R2[i],-up_mul(d,d)); if(!(v>0)){ in=0; break; } hw=isqrt(ip(v)).lo;
                    zlo=fmax(zlo,up_add(CY[i],-hw)); zhi=fmin(zhi,dn_add(CY[i],hw)); }
                else { double d=0; if(CX[i]<Y) d=dn_add(Y,-CX[i]); else if(CX[i]>Y1) d=dn_add(CX[i],-Y1);
                    double v=up_add(R2[i],-dn_mul(d,d)); if(!(v>0)){ in=0; break; } hw=isqrt(ip(v)).hi;
                    zlo=fmax(zlo,dn_add(CY[i],-hw)); zhi=fmin(zhi,up_add(CY[i],hw)); } }
            if(!in) continue; double len= up? up_add(zhi,-zlo) : dn_add(zhi,-zlo); if(len>0) acc= up? up_add(acc,len) : dn_add(acc,len); }
        T= up? up_add(T,up_mul(acc,w)) : dn_add(T,dn_mul(acc,w)); }
    return up? up_mul(up_mul(T,2.0),1.0/NSL) : dn_mul(dn_mul(T,2.0),1.0/NSL); }
/* union of the three balls above: lower (up=0) or upper (up=1) bound of the volume */
static double U3b(double cx,double cy,const double* r,int up){
    I v=iadd(iadd(ballvol(r[0]),ballvol(r[1])),ballvol(r[2]));
    I D13=isqrt(iadd(isqr(ip(cx)),isqr(ip(cy)))), D23=isqrt(iadd(isqr(isub(ip(cx),ip(1.0))),isqr(ip(cy))));
    v=isub(v,Jlens(r[0],r[1],ip(1.0))); v=isub(v,Jlens(r[0],r[2],D13)); v=isub(v,Jlens(r[1],r[2],D23));
    if(!(r[0]>0)||!(r[1]>0)||!(r[2]>0)) return up? v.hi : v.lo;
    return up? up_add(v.hi,T3b(cx,cy,r,1)) : dn_add(v.lo,T3b(cx,cy,r,0)); }
/* ---- fine cell of the main term (proof note, 6.1) ---- */
static int in_dom(I x,I rho,I t){ return t.hi<1 && rho.lo>0 && x.lo>-dn_mul(t.lo,0.5) && x.hi<=dn_mul(dn_mul(t.lo,t.lo),0.5); }
static void cell_main(int ix,int ir,int H,double* out){
    double hh=1.0/H, delta=up_mul(isqrt(ip(2.0)).hi,0.5*hh); out[0]=out[1]=out[2]=0;
    I x={(double)ix*hh,(double)(ix+1)*hh}, rho={(double)ir*hh,(double)(ir+1)*hh}; I t2=iadd(isqr(x),isqr(rho)); I t=isqrt(t2);
    if(!in_dom(x,rho,t)) return;
    I sig=isqrt(iadd(isqr(isub(ip(1.0),x)),isqr(rho)));
    I S=isqrt(iadd(iadd(isub(t2,x),ip(1.0)),imul(SQ3,rho))); I g1=isub(iadd(t,ip(1.0)),S); if(!(g1.lo>0)) return;
    double pref=dn_mul(dn_mul(dn_mul(K1.lo,rho.lo),dn_mul(hh,hh)),g1.lo);
    I th=ip(t.hi); I base=imul(OMEGA,iadd(icube(th),ip(1.0)));
    double V1hi=isub(base,Jlens(t.hi,1.0,ip(sig.hi))).hi, V2hi=isub(base,Jlens(t.hi,1.0,ip(1.0))).hi, V3hi=isub(iscale(OMEGA,2.0),Jlens(1.0,1.0,th)).hi;
    double cx=((double)ix+0.5)*hh, cy=((double)ir+0.5)*hh;
    double r2[3]={t.lo,1.0,dn_add(t.lo,-delta)}, r3[3]={1.0,1.0,dn_add(1.0,-delta)};
    double P1=ipow73(ip(V1hi)).lo, P2=0, P3=0;
    if(r2[2]>0){ double V2p=U3b(cx,cy,r2,0); if(V2p>V2hi) P2=dn_add(ipow73(ip(V2hi)).lo,-ipow73(ip(V2p)).hi); }
    { double V3p=U3b(cx,cy,r3,0); if(V3p>V3hi) P3=dn_add(ipow73(ip(V3hi)).lo,-ipow73(ip(V3p)).hi); }
    if(P1>0) out[0]=dn_mul(pref,P1); if(P2>0) out[1]=dn_mul(pref,P2); if(P3>0) out[2]=dn_mul(pref,P3); }
/* ---- block data ---- */
typedef struct { I x,rho,t2,t,sig2,sig; double cx,cy,delta,tlo,thi,ra; I tS,sigS,tS2,sigS2;
    double Ust[3],Ulo[3],XN[3],AE3; int ns; double *gamT,*preT,*gam1,*pre1; double Wtot; double main_lo[3]; } Blk;
static int cmpd(const void* a,const void* b){ double x=((const double*)a)[0], y=((const double*)b)[0]; return (x>y)-(x<y); }
static double omega_tab(const double* gam,const double* pre,int ns,double g){ int lo=0,hi=ns; while(lo<hi){ int m=(lo+hi)/2; if(gam[m]<=g) lo=m+1; else hi=m; } return pre[lo]; }
static int ge(I a,I b){ if(a.lo>=b.hi) return 1; if(a.hi<b.lo) return -1; return 0; }
/* lower bound of |A u D|, A = union of balls (rA[i] at distance dA[i] from the centre of D), Avol <= |A| */
static double plus_ball(double Avol,int nA,const double* rA,const I* dA,double rD){
    if(!(rD>0)) return Avol; I vd=ballvol(rD); double sub=0, best=Avol;
    for(int i=0;i<nA;i++){ I J=Jlens(rD,rA[i],dA[i]); sub=up_add(sub,J.hi); double two=dn_add(dn_add(vd.lo,ballvol(rA[i]).lo),-J.hi); if(two>best) best=two; }
    double v=dn_add(vd.lo,-sub); if(v>0){ v=dn_add(Avol,v); if(v>best) best=v; } return best; }
static double g_up(double r,int i0){ if(!(r>0)) return 0; I c=CTH[i0], s=STH[i0], R=ip(r);
    I pz=isqrt(iadd(isqr(isub(R,c)),isqr(s)));
    if(iadd(isub(ip(1.0),imul(R,c)),iscale(pz,0.5)).hi<=0){ double g=up_add(r,-pz.lo); return g>0?g:0; }
    if(iadd(isub(R,c),iscale(pz,0.5)).hi<=0){ double g=up_add(1.0,-pz.lo); return g>0?g:0; }
    I S=isqrt(iadd(isub(iadd(isqr(R),ip(1.0)),imul(R,c)),imul(SQ3,imul(R,s)))); double g=up_add(up_add(1.0,r),-S.lo); return g>0?g:0; }
static double pi_hi(double W,double X){ I a=ipow103(ip(W)); if(X<0) return a.hi; I b=ipow103(ip(up_add(W,X))); double v=up_add(a.hi,-b.lo); return v<a.hi? v : a.hi; }
/* role of the given points v, a, b in each frame (6.2): 0 = q (apex of c'), 1 = p (other end of the shared edge), 2 = o */
static int ROLE[4][3]={{0,1,2},{1,0,2},{0,2,1},{1,2,0}};
static double RTOL=1e-10; static int MAXR=40; static int FMASK=15,KMASK=15;   /* debug: frames and row kinds to include (all by default) */
static __thread int TESTPT=0; static __thread I TD2[3], TDZ[3]; static __thread double TP[6], TG[6];   /* TP, TG: Pi_hi and G bound per row (IN E1, E2, E3; OUT; CUT; OUT at e1) */      /* self-test hook: squared distances of zeta and distances of z** to v, a, b */
/* bound of 2 m(B) Omega Pi summed over the rows of frame f, per class */
static void box_eval(const Blk* b,int f,double r0,double r1,int i0,int i1,int j0,int j1,double* out){
    out[0]=out[1]=out[2]=0;
    I R={r0,r1}; I CT={CTH[i1].lo,CTH[i0].hi}; int iq=3*NA/4; I ST;
    if(i1<=iq){ ST.lo=STH[i0].lo; ST.hi=STH[i1].hi; } else if(i0>=iq){ ST.lo=STH[i1].lo; ST.hi=STH[i0].hi; } else { ST.lo=fmin(STH[i0].lo,STH[i1].lo); ST.hi=1; }
    if(ST.lo<0) ST.lo=0;
    I CP={CPH[j1].lo,CPH[j0].hi};
    int tf=(f<2); I L2= tf? b->t2 : ip(1.0); double Llo= tf? b->tlo : 1.0, Lhi= tf? b->thi : 1.0;
    I fq=isqr(R), fp=iadd(isqr(isub(R,CT)),isqr(ST)); I dq2=imul(L2,fq), dp2=imul(L2,fp);
    I Lou,Low,oq2;
    if(f==0){ Lou=b->x; Low=ineg(b->rho); oq2=ip(1.0); } else if(f==1){ Lou=isub(b->t2,b->x); Low=ineg(b->rho); oq2=b->sig2; }
    else if(f==2){ Lou=b->x; Low=b->rho; oq2=b->t2; } else { Lou=isub(ip(1.0),b->x); Low=b->rho; oq2=b->sig2; }
    I diff=isub(oq2,iscale(imul(R,iadd(imul(Lou,CT),imul(Low,imul(ST,CP)))),2.0)); I do2=iadd(dq2,diff);
    /* "distance of zeta to the given point >= radius": [point v,a,b][radius t or 1] -> 1 sure, -1 surely not, 0 unknown */
    int out_t[3],out_1[3];
    for(int g=0;g<3;g++){ int role=ROLE[f][g];
        if(role==2){ out_t[g]=ge(do2,b->t2); out_1[g]=ge(do2,ip(1.0)); }
        else { I fac= role==0? fq : fp; I d2= role==0? dq2 : dp2;
            if(tf){ out_t[g]=ge(fac,ip(1.0)); out_1[g]=ge(d2,ip(1.0)); } else { out_t[g]=ge(fac,b->t2); out_1[g]=ge(fac,ip(1.0)); } } }
    int cls_ok[3]; cls_ok[0]=(out_t[1]>=0 && out_1[2]>=0); cls_ok[1]=(out_t[0]>=0 && out_1[2]>=0); cls_ok[2]=(out_1[0]>=0 && out_1[1]>=0);
    int outN[3]={0,out_t[1]==1,out_1[2]==1};
    I pt=iscale(imul(R,CT),2.0); int ptest= pt.hi<=1? 1 : (pt.lo>1? -1 : 0); int otest= diff.lo>=0? 1 : (diff.hi<0? -1 : 0);
    int zfree=(ptest==1 && otest==1);
    double dcos=up_add(CT.hi,-CT.lo), dphi=up_mul(PHW,(double)(j1-j0)); double ang=up_mul(dcos,dphi);
    #define MB(a,c) up_mul(up_div(up_add(up_mul(up_mul(c,c),c),-dn_mul(dn_mul(a,a),a)),3.0),ang)
    const double *gam= tf? b->gamT : b->gam1, *pre= tf? b->preT : b->pre1;
    /* the point z** (a' = a*, r = r0, centre direction) and the radius rr */
    int ic=(i0+i1)/2, jc=(j0+j1)/2; I cs=CTH[ic], ss=STH[ic], cps=CPH[jc]; I R0=ip(r0);
    I L2s= tf? b->tS2 : ip(1.0); I fqs=isqr(R0), fps=iadd(isqr(isub(R0,cs)),isqr(ss)); I dq2s=imul(L2s,fqs), dp2s=imul(L2s,fps);
    I Lous,Lows,oq2s; I xs=ip(b->cx), rs=ip(b->cy);
    if(f==0){ Lous=xs; Lows=ineg(rs); oq2s=ip(1.0); } else if(f==1){ Lous=isub(b->tS2,xs); Lows=ineg(rs); oq2s=b->sigS2; }
    else if(f==2){ Lous=xs; Lows=rs; oq2s=b->tS2; } else { Lous=isub(ip(1.0),xs); Lows=rs; oq2s=b->sigS2; }
    I do2s=iadd(dq2s,isub(oq2s,iscale(imul(R0,iadd(imul(Lous,cs),imul(Lows,imul(ss,cps)))),2.0)));
    if(dq2s.lo<0) dq2s.lo=0; if(dp2s.lo<0) dp2s.lo=0; if(do2s.lo<0) do2s.lo=0; if(do2s.hi<0) do2s.hi=0;
    I dz[3]; { I dqs=isqrt(dq2s), dps=isqrt(dp2s), dos=isqrt(do2s); for(int g=0;g<3;g++){ int role=ROLE[f][g]; dz[g]= role==0? dqs : (role==1? dps : dos); } }
    if(TESTPT==1){ for(int g=0;g<3;g++){ int role=ROLE[f][g]; TD2[g]= role==0? dq2 : (role==1? dp2 : do2); TDZ[g]=dz[g]; } return; }
    double eps=up_add(up_mul(THW,0.5*(double)(i1-i0)), up_mul(ss.hi,up_mul(PHW,0.5*(double)(j1-j0))));
    double cz= tf? 1.0 : 0.0, cq= (f==1)? 1.0 : 0.0;
    double rr=dn_add(dn_add(dn_mul(dn_mul(Llo,r0),dn_add(1.0,-eps)),-up_mul(cz,up_mul(r0,b->delta))),-up_mul(cq,b->delta)); if(eps>=1) rr=0;
    double wball=ballvol(dn_mul(Llo,r0)).lo;
    /* ---- IN rows (every frame; classes as in the table of 6.2) ---- */
    if((KMASK&1) && ptest>=0 && otest>=0){ double G=g_up(r1,i0); double Om=omega_tab(gam,pre,b->ns,G);
        if(Om>0){ double m=MB(r0,r1);
            for(int j=0;j<3;j++){ if(!cls_ok[j]) continue; if(j==2 && f>=2) continue;
                double rA[2]; I dA[2]; int nA=2;
                if(j==0){ rA[0]=b->ra; dA[0]=dz[1]; rA[1]=1; dA[1]=dz[2]; } else if(j==1){ rA[0]=b->tlo; dA[0]=dz[0]; rA[1]=1; dA[1]=dz[2]; } else { rA[0]=1; dA[0]=dz[0]; rA[1]=dn_add(1.0,-b->delta); dA[1]=dz[1]; }
                double W=plus_ball(b->Ust[j],nA,rA,dA,rr); if(b->Ulo[j]>W) W=b->Ulo[j]; if(wball>W) W=wball;
                double P=pi_hi(W, (j>0 && outN[j])? b->XN[j] : -1.0);
                if(TESTPT==2){ TP[j]=P; TG[j]=G; }
                out[j]=up_add(out[j],up_mul(up_mul(m,Om),P)); } } }
    /* ---- OUT and not IN rows: E1 in frames 0 (r < 1) and 2 (r < t); E2 in frame 1 (r < 1) ---- */
    if((KMASK&2) && f<=2){ int j=(f==1)? 1 : 0; double lim=(f==2)? b->thi : 1.0;
        if(cls_ok[j] && r0<lim){ double rh=fmin(r1,lim); double G=g_up(rh,i0); double Om=omega_tab(gam,pre,b->ns,G);
            if(Om>0){ double m=MB(r0,rh); double W;
                if(j==0){ double rA[2]={b->ra,1.0}; I dA[2]={b->tS,ip(1.0)}; W=plus_ball(b->Ust[0],2,rA,dA,dn_mul(Llo,r0)); }
                else { double rA[2]={b->tlo,1.0}; I dA[2]={b->tS,b->sigS}; W=plus_ball(b->Ust[1],2,rA,dA,dn_add(dn_mul(Llo,r0),-b->delta)); }
                if(b->Ulo[j]>W) W=b->Ulo[j];
                double XZ=-1; if(zfree){ double lr=up_mul(Lhi,rh); XZ=up_mul(up_mul(OMEGA.hi,11.0/16.0),up_mul(up_mul(lr,lr),lr)); }
                double P=pi_hi(W,XZ); if(j==1 && outN[1]){ double P2=pi_hi(W,b->XN[1]); if(P2<P) P=P2; }
                if(TESTPT==2){ TP[3]=P; TG[3]=G; }
                out[j]=up_add(out[j],up_mul(up_mul(m,Om),P)); } } }
    /* ---- CUT and not IN rows: E1, frames 0 and 1: 1 < r <= 1/t, 2 r cos th <= 1 ---- */
    if((KMASK&4) && f<=1 && cls_ok[0] && ptest>=0){ double rl=fmax(r0,1.0), rh=fmin(r1,up_div(1.0,b->tlo));
        if(rl<rh){ double G=g_up(rh,i0); double Om=omega_tab(gam,pre,b->ns,G);
            if(Om>0){ double m=MB(rl,rh); double Rl=dn_mul(b->tlo,rl);
                double Avol=dn_add(dn_add(ballvol(Rl).lo,OMEGA.lo),-Jlens(Rl,1.0,ip(1.0)).hi);
                double rA[2]={Rl,1.0}; I dA[2]={b->tS,b->sigS}; double W=plus_ball(Avol,2,rA,dA,dn_add(Rl,-b->delta));
                if(b->Ulo[0]>W) W=b->Ulo[0];
                double XZ=-1; if(zfree){ double lr=up_mul(b->thi,rh); XZ=up_mul(up_mul(OMEGA.hi,11.0/16.0),up_mul(up_mul(lr,lr),lr)); }
                if(TESTPT==2){ TP[4]=pi_hi(W,XZ); TG[4]=G; }
                out[0]=up_add(out[0],up_mul(up_mul(m,Om),pi_hi(W,XZ))); } } }
    /* ---- OUT at e1 in E3 (frame 3): r < 1 ---- */
    if((KMASK&8) && f==3 && cls_ok[2] && r0<1.0){ double rh=fmin(r1,1.0); double G=g_up(rh,i0); double Om=omega_tab(gam,pre,b->ns,G);
        if(Om>0){ double m=MB(r0,rh); double rD=dn_add(dn_add(1.0,-up_add(rh,-r0)),-up_mul(rh,eps));
            double rA[3]={1.0,dn_add(1.0,-b->delta),1.0}; I dA[3]={dz[0],dz[1],dz[2]};
            double W=plus_ball(b->AE3,3,rA,dA,rD); if(b->Ulo[2]>W) W=b->Ulo[2];
            if(TESTPT==2){ TP[5]=pi_hi(W,-1.0); TG[5]=G; }
            out[2]=up_add(out[2],up_mul(up_mul(m,Om),pi_hi(W,-1.0))); } }
    for(int j=0;j<3;j++) out[j]=up_mul(out[j],2.0); }
/* geometry of a block (6.5); needs x, rho, t, sig, tlo, thi already set */
static void block_geom(Blk* b,int bx,int br,double hb){
    b->cx=((double)bx+0.5)*hb; b->cy=((double)br+0.5)*hb; b->delta=up_mul(isqrt(ip(2.0)).hi,0.5*hb);
    b->tS2=iadd(isqr(ip(b->cx)),isqr(ip(b->cy))); b->tS=isqrt(b->tS2); b->sigS2=iadd(isqr(isub(ip(1.0),ip(b->cx))),isqr(ip(b->cy))); b->sigS=isqrt(b->sigS2);
    b->ra=dn_add(b->tlo,-b->delta); if(b->ra<0) b->ra=0; double r1d=dn_add(1.0,-b->delta);
    b->Ust[0]=dn_add(dn_add(ballvol(b->ra).lo,OMEGA.lo),-Jlens(b->ra,1.0,b->sigS).hi);
    b->Ust[1]=dn_add(dn_add(ballvol(b->tlo).lo,OMEGA.lo),-Jlens(b->tlo,1.0,ip(1.0)).hi);
    b->Ust[2]=dn_add(dn_add(OMEGA.lo,ballvol(r1d).lo),-Jlens(1.0,r1d,b->tS).hi);
    I base=imul(OMEGA,iadd(icube(ip(b->tlo)),ip(1.0)));
    b->Ulo[0]=isub(base,Jlens(b->tlo,1.0,ip(b->sig.lo))).lo; b->Ulo[1]=isub(base,Jlens(b->tlo,1.0,ip(1.0))).lo; b->Ulo[2]=isub(iscale(OMEGA,2.0),Jlens(1.0,1.0,ip(b->tlo))).lo;
    { double rr2[3]={b->thi,1.0,up_add(b->thi,b->delta)}, rr3[3]={1.0,1.0,up_add(1.0,b->delta)}, rr4[3]={1.0,1.0,r1d};
      b->XN[0]=-1; b->XN[1]=up_add(U3b(b->cx,b->cy,rr2,1),-b->Ulo[1]); b->XN[2]=up_add(U3b(b->cx,b->cy,rr3,1),-b->Ulo[2]); b->AE3=U3b(b->cx,b->cy,rr4,0);
      /* also valid: N minus U lies in B(a*, t_hi + delta) minus (B(0, t_lo) u B(e1, 1))   (E2),
         and in B(e1, 1) minus (B(0, 1) u B(a*, 1 - delta))                                  (E3) */
      double rr5[3]={b->tlo,1.0,up_add(b->thi,b->delta)}; double x1=up_add(U3b(b->cx,b->cy,rr5,1),-b->Ulo[1]); if(x1<b->XN[1]) b->XN[1]=x1;
      double x2=up_add(U3b(b->cx,b->cy,rr4,1),-b->Ust[2]); if(x2<b->XN[2]) b->XN[2]=x2;
      if(b->XN[1]<0) b->XN[1]=0; if(b->XN[2]<0) b->XN[2]=0; }
}

/* ---- float helpers for the self-test only (not used by the certificate) ---- */
typedef struct { double c[3], r; } FBall;
static double f_uvol(const FBall* B,int nb){ int NG=110; double ylo=1e9,yhi=-1e9,zlo=1e9,zhi=-1e9;
    for(int i=0;i<nb;i++){ if(B[i].r<=0) continue; ylo=fmin(ylo,B[i].c[1]-B[i].r); yhi=fmax(yhi,B[i].c[1]+B[i].r); zlo=fmin(zlo,B[i].c[2]-B[i].r); zhi=fmax(zhi,B[i].c[2]+B[i].r); }
    double hy=(yhi-ylo)/NG, hz=(zhi-zlo)/NG, s=0;
    for(int iy=0;iy<NG;iy++){ double y=ylo+(iy+.5)*hy; for(int iz=0;iz<NG;iz++){ double z=zlo+(iz+.5)*hz; double lo[8],hi[8]; int m=0;
        for(int i=0;i<nb;i++){ double w=B[i].r*B[i].r-(y-B[i].c[1])*(y-B[i].c[1])-(z-B[i].c[2])*(z-B[i].c[2]); if(w>0){ w=sqrt(w); lo[m]=B[i].c[0]-w; hi[m]=B[i].c[0]+w; m++; } }
        if(!m) continue;
        for(int a=1;a<m;a++){ double l=lo[a],h=hi[a]; int b=a-1; while(b>=0&&lo[b]>l){ lo[b+1]=lo[b]; hi[b+1]=hi[b]; b--; } lo[b+1]=l; hi[b+1]=h; }
        double cl=lo[0],ch=hi[0]; for(int a=1;a<m;a++){ if(lo[a]>ch){ s+=ch-cl; cl=lo[a]; ch=hi[a]; } else if(hi[a]>ch) ch=hi[a]; } s+=ch-cl; } }
    return s*hy*hz; }
static double f_dist(const double* a,const double* b){ return sqrt((a[0]-b[0])*(a[0]-b[0])+(a[1]-b[1])*(a[1]-b[1])+(a[2]-b[2])*(a[2]-b[2])); }
static double f_smt3(const double* p,const double* q,const double* r){ double a=f_dist(q,r),b=f_dist(p,r),c=f_dist(p,q);
    double cp=(b*b+c*c-a*a)/(2*b*c), cq=(a*a+c*c-b*b)/(2*a*c), cr=(a*a+b*b-c*c)/(2*a*b);
    if(cp<=-0.5) return b+c; if(cq<=-0.5) return a+c; if(cr<=-0.5) return a+b;
    double s=(a+b+c)/2, ar=sqrt(fmax(0,s*(s-a)*(s-b)*(s-c))); return sqrt((a*a+b*b+c*c)/2+2*sqrt(3.0)*ar); }
static long NBOX=0;
#pragma omp threadprivate(NBOX)
static void refine(const Blk* b,int f,double r0,double r1,int i0,int i1,int j0,int j1,double* acc,int depth){
    double v[3]; box_eval(b,f,r0,r1,i0,i1,j0,j1,v); NBOX++; double s=v[0]+v[1]+v[2];
    int sr=(depth<MAXR), si=(i1-i0>=4), sj=(j1-j0>=4);
    if(s<=RTOL || !(sr||si||sj)){ for(int j=0;j<3;j++) acc[j]=up_add(acc[j],v[j]); return; }
    double rm=0.5*(r0+r1); int im=(i0+i1)/2, jm=(j0+j1)/2;
    for(int a=0;a<(sr?2:1);a++) for(int c=0;c<(si?2:1);c++) for(int e=0;e<(sj?2:1);e++)
        refine(b,f, sr?(a?rm:r0):r0, sr?(a?r1:rm):r1, si?(c?im:i0):i0, si?(c?i1:im):i1, sj?(e?jm:j0):j0, sj?(e?j1:jm):j1, acc, depth+1); }
int main(int argc,char** argv){
    int NB=atoi(argv[1]), N=atoi(argv[2]), NF=atoi(argv[3]); RTOL=atof(argv[4]); int only=(argc>6), obx=only?atoi(argv[5]):0, obr=only?atoi(argv[6]):0;
    if(getenv("FMASK")) FMASK=atoi(getenv("FMASK")); if(getenv("KMASK")) KMASK=atoi(getenv("KMASK"));
    iv_init(); OMEGA=idiv(iscale(IPI,4.0),ip(3.0)); SQ3=isqrt(ip(3.0));
    I G43={0.8929795115692491,0.8929795115692493}; I G73=idiv(iscale(G43,4.0),ip(3.0)), G103=idiv(iscale(G73,7.0),ip(3.0));
    K1=idiv(imul(iscale(isqr(IPI),8.0),G73),ip(3.0)); K2=idiv(imul(iscale(isqr(IPI),8.0),G103),ip(3.0));
    { I p=ipow103(OMEGA); I s7=ip(5764801.0); FAR=idiv(imul(iscale(IPI,4.0),p),s7); }      /* 4 pi omega^(-10/3) 7^(-8) */
    I TU=idiv(iscale(IPI,2.0),ip(3.0)); THW=up_mul(TU.hi,1.0/NA); PHW=up_mul(IPI.hi,1.0/NA);
    for(int i=0;i<=NA;i++){ I a=iscale(TU,(double)i/NA); icossin(a,&CTH[i],&STH[i]); if(STH[i].lo<0) STH[i].lo=0; a=iscale(IPI,(double)i/NA); I s; icossin(a,&CPH[i],&s); }
    CTH[0]=ip(1.0); STH[0]=ip(0.0); CPH[0]=ip(1.0); CPH[NA]=ip(-1.0);
    if(getenv("BUG")){ int f=atoi(getenv("BUG")); int tmp=ROLE[f][0]; ROLE[f][0]=ROLE[f][1]; ROLE[f][1]=tmp; printf("DELIBERATE ERROR: roles of v and a swapped in frame %d\n",f); }
    int selfbad=0;
    if(getenv("SELFTEST")){ /* compare the frame formulas of 6.2 with explicit coordinates (float, tolerance 1e-9) */
        long bad=0, n=0; unsigned short st[3]={1,2,3}; fesetround(FE_TONEAREST);
        for(int it=0;it<200000;it++){ double x=erand48(st)-0.5, rho=erand48(st); double t=sqrt(x*x+rho*rho); if(!(t<1&&t>0.05)) continue;
            int f=it%4; double r=3*erand48(st); int i=(int)(erand48(st)*(NA+1)), j=(int)(erand48(st)*(NA+1)); if(i>NA) i=NA; if(j>NA) j=NA;
            double th=(2*M_PI/3)*i/NA, ph=M_PI*j/NA;
            double q[3]={0,0,0}, e[3], f1[3], L;
            if(f<2){ L=t; f1[0]=-rho/t; f1[1]=x/t; f1[2]=0; double sg=(f==0)?1:-1; e[0]=sg*x/t; e[1]=sg*rho/t; e[2]=0; if(f==1){ q[0]=x; q[1]=rho; } }
            else { L=1; f1[0]=0; f1[1]=1; f1[2]=0; e[0]=(f==2)?1:-1; e[1]=0; e[2]=0; if(f==3) q[0]=1; }
            double z[3]; for(int k=0;k<3;k++) z[k]=q[k]+L*r*(cos(th)*e[k]+sin(th)*cos(ph)*f1[k]+sin(th)*sin(ph)*(k==2));
            double G[3][3]={{0,0,0},{x,rho,0},{1,0,0}}; double d2[3]; for(int g=0;g<3;g++){ d2[g]=0; for(int k=0;k<3;k++) d2[g]+=(z[k]-G[g][k])*(z[k]-G[g][k]); }
            fesetround(FE_DOWNWARD);
            Blk b; memset(&b,0,sizeof b); b.x=ip(x); b.rho=ip(rho); b.t2=iadd(isqr(b.x),isqr(b.rho)); b.t=isqrt(b.t2); b.sig2=iadd(isqr(isub(ip(1.0),b.x)),isqr(b.rho)); b.sig=isqrt(b.sig2);
            b.tlo=b.t.lo; b.thi=b.t.hi; b.cx=x; b.cy=rho; b.delta=0; b.tS2=b.t2; b.tS=b.t; b.sigS2=b.sig2; b.sigS=b.sig;
            double o[3]; TESTPT=1; box_eval(&b,f,r,r,i,i,j,j,o); TESTPT=0; fesetround(FE_TONEAREST);
            for(int g=0;g<3;g++){ n++; if(!(TD2[g].lo-1e-9<=d2[g] && d2[g]<=TD2[g].hi+1e-9)) bad++; double d=sqrt(d2[g]); if(!(TDZ[g].lo-1e-7<=d && d<=TDZ[g].hi+1e-7)) bad++; } }
        printf("SELFTEST frames: %ld distance checks, %ld bad\n",n,bad); selfbad=(bad!=0); fesetround(FE_DOWNWARD); }
    if(getenv("SELFTEST")){ /* pointwise test of the row bounds: for a random block, a random small box and a random point of both,
           every row whose conditions hold at the point must be kept, with Pi_hi >= Pi and G bound >= G (float, exact volumes) */
        long bad=0, n=0, nrow=0; unsigned short st[3]={5,6,7}; int NBt=NB; double hb=1.0/NBt; double worst=1e9;
        static double g1[1]={-1.0}, p1[2]={0,1.0};
        int nit=getenv("SELFN")? atoi(getenv("SELFN")) : 40000;
        for(int it=0;it<nit;it++){ fesetround(FE_DOWNWARD);
            int bx=(int)(erand48(st)*NBt)-NBt/2, br=(int)(erand48(st)*NBt); Blk b; memset(&b,0,sizeof b);
            b.x=(I){(double)bx*hb,(double)(bx+1)*hb}; b.rho=(I){(double)br*hb,(double)(br+1)*hb};
            b.t2=iadd(isqr(b.x),isqr(b.rho)); b.t=isqrt(b.t2); b.sig2=iadd(isqr(isub(ip(1.0),b.x)),isqr(b.rho)); b.sig=isqrt(b.sig2); b.tlo=b.t.lo; b.thi=b.t.hi;
            if(!(b.tlo>0.05) || b.thi>=1) continue; block_geom(&b,bx,br,hb); b.ns=1; b.gamT=g1; b.gam1=g1; b.preT=p1; b.pre1=p1;
            int f=it%4; int kr=(int)(erand48(st)*160); double r0=kr/64.0, r1=(kr+1)/64.0; int ws=16; int i0=ws*(int)(erand48(st)*(NA/ws)), j0=ws*(int)(erand48(st)*(NA/ws));
            double o[3]; for(int k=0;k<6;k++){ TP[k]=-1; TG[k]=-1; } TESTPT=2; box_eval(&b,f,r0,r1,i0,i0+ws,j0,j0+ws,o); TESTPT=0; fesetround(FE_TONEAREST);
            double x=(bx+erand48(st))*hb, rho=(br+erand48(st))*hb, t=sqrt(x*x+rho*rho), r=r0+erand48(st)*(r1-r0);
            double th=(2*M_PI/3)*(i0+ws*erand48(st))/NA, ph=M_PI*(j0+ws*erand48(st))/NA;
            double G3[3][3]={{0,0,0},{x,rho,0},{1,0,0}}; int qi,pi_,oi; double e[3]={0,0,0}, f1[3]={0,0,0}, L;
            if(f<2){ L=t; f1[0]=-rho/t; f1[1]=x/t; double sg=(f==0)?1:-1; e[0]=sg*x/t; e[1]=sg*rho/t; qi=(f==0)?0:1; pi_=(f==0)?1:0; oi=2; }
            else { L=1; f1[1]=1; e[0]=(f==2)?1:-1; qi=(f==2)?0:2; pi_=(f==2)?2:0; oi=1; }
            double z[3]; for(int k=0;k<3;k++) z[k]=G3[qi][k]+L*r*(cos(th)*e[k]+sin(th)*cos(ph)*f1[k]+sin(th)*sin(ph)*(k==2));
            double dv=f_dist(z,G3[0]), da=f_dist(z,G3[1]), db=f_dist(z,G3[2]); double dq=L*r, dp=f_dist(z,G3[pi_]), dd=f_dist(z,G3[oi]);
            double Gf=(L+dq-f_smt3(G3[qi],G3[pi_],z))/L; if(Gf<0) Gf=0;
            FBall U[3][3]={ {{{x,rho,0},t},{{1,0,0},1},{{0,0,0},0}}, {{{0,0,0},t},{{1,0,0},1},{{x,rho,0},t}}, {{{0,0,0},1},{{x,rho,0},1},{{1,0,0},1}} };
            int cls[3]={ da>=t&&db>=1, dv>=t&&db>=1, dv>=1&&da>=1 }; int outN[3]={0, da>=t, db>=1}; const double om=4*M_PI/3, K=10.0/3;
            for(int row=0;row<6;row++){ int j; FBall B[5]; int nb=2; int applies=0, zf=0; double XZ=-1;
                if(row<3){ j=row; if(j==2&&f>=2) continue; applies=cls[j] && dp>=dq && dd>=dq; B[2]=(FBall){{z[0],z[1],z[2]},dq}; nb=3; }
                else if(row==3){ if(f==3) continue; j=(f==1)?1:0; applies=cls[j] && dq<t && (f!=1 || 1); B[2]=(FBall){{G3[qi][0],G3[qi][1],0},dq}; nb=3; zf=(dp>=dq&&dd>=dq); }
                else if(row==4){ if(f>1) continue; j=0; applies=cls[0] && dq>t && dq<=1 && dp>=dq; B[2]=(FBall){{0,0,0},dq}; B[3]=(FBall){{x,rho,0},dq}; nb=4; zf=(dd>=dq); }
                else { if(f!=3) continue; j=2; applies=cls[2] && dq<1; B[2]=(FBall){{1,0,0},1}; B[3]=(FBall){{z[0],z[1],z[2]},1}; nb=4; }
                if(!applies) continue; nrow++; B[0]=U[j][0]; B[1]=U[j][1];
                double W=f_uvol(B,nb); double P=pow(W,-K);
                if(j>0 && outN[j] && row!=5){ double XN=f_uvol(U[j],3)-f_uvol(U[j],2); double v=pow(W,-K)-pow(W+XN,-K); if(v<P) P=v; }
                if(zf){ XZ=11.0/16*om*dq*dq*dq; double v=pow(W,-K)-pow(W+XZ,-K); if(v<P) P=v; }
                n++; if(TP[row]<0){ bad++; if(bad<6) printf("  row %d frame %d wrongly excluded (block %d %d)\n",row,f,bx,br); continue; }
                double ratio=TP[row]/P; if(ratio<worst) worst=ratio;
                if(ratio<0.96){ bad++; if(bad<6) printf("  row %d frame %d: Pi_hi %.4e < Pi %.4e (block %d %d)\n",row,f,TP[row],P,bx,br); }
                if(TG[row]<Gf-1e-9){ bad++; if(bad<6) printf("  row %d frame %d: G bound %.6f < G %.6f\n",row,f,TG[row],Gf); } } }
        printf("SELFTEST rows: %ld row checks at random points, %ld bad, smallest Pi_hi/Pi = %.4f\n",n,bad,worst); printf(bad||selfbad? "SELFTEST FAILED\n" : "SELFTEST PASSED\n"); return (bad||selfbad); }
    double totF[4][3]={{0}}; int allblk=getenv("ALLBLK")!=NULL;
    double tot=0, totmain[3]={0,0,0}, totrej[3]={0,0,0}, totnet[3]={0,0,0}; long nblk=0, nbox=0, amb=0, fails=0;
    int RN=N/NB, RF=NF/NB;
    /* checkpoint file (optional, env CKPT): one line per finished block; a later run with the same arguments skips those
       blocks and adds their stored values (printed as hexadecimal floats, so they are read back exactly) */
    const char* ckn=getenv("CKPT"); char* done=calloc(NB*NB,1); double (*cknet)[9]=calloc(NB*NB,sizeof(double)*9); FILE* ckf=NULL;
    if(ckn){ FILE* f=fopen(ckn,"r"); if(f){ char ver[32]; int a,c2,d,e; double tl; int bx,br; double v[9]; long nbx;
            while(fscanf(f,"%31s %d %d %d %lg %d %d %lg %lg %lg %lg %lg %lg %lg %lg %lg %ld",ver,&a,&c2,&d,&tl,&bx,&br,&v[0],&v[1],&v[2],&v[3],&v[4],&v[5],&v[6],&v[7],&v[8],&nbx)==17){
                if(strcmp(ver,VERSION)||a!=NB||c2!=N||d!=NF||tl!=RTOL){ fprintf(stderr,"checkpoint file is from another program version or setting\n"); return 1; }
                e=(bx+NB/2)*NB+br; done[e]=1; for(int k=0;k<9;k++) cknet[e][k]=v[k]; nblk++; nbox+=nbx; }
            if(!feof(f)){ fprintf(stderr,"checkpoint file has a line this program cannot read (other version?)\n"); return 1; }
            fclose(f); }
        ckf=fopen(ckn,"a"); if(!ckf){ fprintf(stderr,"cannot open checkpoint file\n"); return 1; } }
    for(int e=0;e<NB*NB;e++) if(done[e]){ for(int j=0;j<3;j++){ totmain[j]=dn_add(totmain[j],cknet[e][j]); totrej[j]+=cknet[e][3+j]; totnet[j]=dn_add(totnet[j],cknet[e][6+j]); tot=dn_add(tot,cknet[e][6+j]); } }
    #pragma omp parallel reduction(+:nblk,nbox,amb,fails)
    { iv_init(); Blk b; b.gamT=malloc(sizeof(double)*RF*RF); b.preT=malloc(sizeof(double)*(RF*RF+1)); b.gam1=malloc(sizeof(double)*RF*RF); b.pre1=malloc(sizeof(double)*(RF*RF+1));
      double (*tmp)[2]=malloc(sizeof(double)*2*RF*RF);
      #pragma omp for schedule(dynamic,1)
      for(int c=0;c<NB*NB;c++){ int bx=c/NB-NB/2, br=c%NB; if(only && (bx!=obx||br!=obr)) continue; if(done[c]) continue; iv_fail=0; NBOX=0; AMB=0;
        double hb=1.0/NB; b.x=(I){(double)bx*hb,(double)(bx+1)*hb}; b.rho=(I){(double)br*hb,(double)(br+1)*hb};
        b.t2=iadd(isqr(b.x),isqr(b.rho)); b.t=isqrt(b.t2); b.sig2=iadd(isqr(isub(ip(1.0),b.x)),isqr(b.rho)); b.sig=isqrt(b.sig2);
        b.tlo=b.t.lo; b.thi=b.t.hi; if(!(b.tlo>0)) continue;                       /* M3: no finite R_M */
        /* main term of the block */
        double mn[3]={0,0,0}; for(int ix=bx*RN;ix<(bx+1)*RN;ix++) for(int ir=br*RN;ir<(br+1)*RN;ir++){ double o[3]; cell_main(ix,ir,N,o); for(int j=0;j<3;j++) mn[j]=dn_add(mn[j],o[j]); }
        if(!allblk && !(mn[0]+mn[1]+mn[2]>0)) continue;
        /* subcell tables (6.4) */
        int ns=0; double hf=1.0/NF; b.Wtot=0; double (*tT)[2]=tmp; static __thread double (*t1)[2]=NULL; if(!t1) t1=malloc(sizeof(double)*2*RF*RF);
        for(int ix=bx*RF;ix<(bx+1)*RF;ix++) for(int ir=br*RF;ir<(br+1)*RF;ir++){
            I x={(double)ix*hf,(double)(ix+1)*hf}, rho={(double)ir*hf,(double)(ir+1)*hf}; I t2=iadd(isqr(x),isqr(rho)); I t=isqrt(t2);
            if(t.lo>=1 || rho.hi<=0 || x.hi<=-up_mul(t.hi,0.5) || x.lo>up_mul(up_mul(t.hi,t.hi),0.5)) continue;   /* misses Dom for sure */
            I S=isqrt(iadd(iadd(isub(t2,x),ip(1.0)),imul(SQ3,rho))); I g1=isub(iadd(t,ip(1.0)),S); if(!(g1.hi>0)) continue;
            double glo= g1.lo>0? g1.lo : 0; double w1=up_mul(up_mul(up_mul(hf,hf),rho.hi),g1.hi); double wT=up_mul(w1,up_mul(up_mul(t.hi,t.hi),t.hi));
            tT[ns][0]= glo>0? dn_div(glo,t.hi) : 0; tT[ns][1]=wT; t1[ns][0]=glo; t1[ns][1]=w1; ns++; b.Wtot=up_add(b.Wtot,w1); }
        if(!ns) continue;
        qsort(tT,ns,sizeof(double)*2,cmpd); qsort(t1,ns,sizeof(double)*2,cmpd); b.ns=ns; b.preT[0]=0; b.pre1[0]=0;
        for(int k=0;k<ns;k++){ b.gamT[k]=tT[k][0]; b.preT[k+1]=up_add(b.preT[k],tT[k][1]); b.gam1[k]=t1[k][0]; b.pre1[k+1]=up_add(b.pre1[k],t1[k][1]); }
        block_geom(&b,bx,br,hb);
        /* rejection: frames and boxes */
        double rej[3]={0,0,0}, rejf[4][3]={{0}};
        for(int f=0;f<4;f++){ if(!((FMASK>>f)&1)) continue; double RM= (f<2)? up_div(7.0,b.tlo) : 7.0; double r0=0, r1=1;
            while(r0<RM){ refine(&b,f,r0,r1,0,NA,0,NA,rejf[f],0); r0=r1; r1*=2; }
            for(int j=0;j<3;j++) rej[j]=up_add(rej[j],rejf[f][j]); }
        double far=up_mul(b.Wtot,FAR.hi); static const double NIN[3]={4,4,2};
        double net[3]; int bad=iv_fail;
        for(int j=0;j<3;j++){ rej[j]=up_mul(K2.hi,up_add(rej[j],up_mul(NIN[j],far))); net[j]=dn_add(mn[j],-rej[j]); if(net[j]<0||bad) net[j]=0; }
        nblk++; nbox+=NBOX; amb+=AMB; fails+=bad;
        #pragma omp critical
        { if(ckf){ fprintf(ckf,"%s %d %d %d %a %d %d %a %a %a %a %a %a %a %a %a %ld\n",VERSION,NB,N,NF,RTOL,bx,br,mn[0],mn[1],mn[2],rej[0],rej[1],rej[2],net[0],net[1],net[2],NBOX); fflush(ckf); }
          for(int f=0;f<4;f++) for(int j=0;j<3;j++) totF[f][j]+=K2.hi*rejf[f][j];
          for(int j=0;j<3;j++){ totmain[j]=dn_add(totmain[j],mn[j]); totrej[j]+=rej[j]; totnet[j]=dn_add(totnet[j],net[j]); tot=dn_add(tot,net[j]); }
          if(only) printf("block %d %d: main %.3e %.3e %.3e  rej %.3e %.3e %.3e  boxes %ld  XN %.4f %.4f\n",bx,br,mn[0],mn[1],mn[2],rej[0],rej[1],rej[2],NBOX,b.XN[1],b.XN[2]); } } }
    int dbg=(FMASK!=15||KMASK!=15||getenv("BUG")!=NULL||only);
    printf("%s  NB=%d N=%d NF=%d TOL=%g DA=%d  blocks %ld boxes %ld ambiguous J %ld iv_fail blocks %ld\n",VERSION,NB,N,NF,RTOL,DA,nblk,nbox,amb,fails);
    printf("options: FMASK=%d KMASK=%d BUG=%s ALLBLK=%d single block=%d checkpoint file=%s\n",FMASK,KMASK,getenv("BUG")?getenv("BUG"):"none",allblk,only,ckn?"yes":"no");
    printf("main (blocks used) %.7f = %.7f + %.7f + %.7f\n",totmain[0]+totmain[1]+totmain[2],totmain[0],totmain[1],totmain[2]);
    printf("rej  (float sum)   %.7f = %.7f + %.7f + %.7f\n",totrej[0]+totrej[1]+totrej[2],totrej[0],totrej[1],totrej[2]);
    if(!ckn){ printf("rejection bound by frame and class, far term not included (float sums of certified upper bounds):\n");
        for(int f=0;f<4;f++) printf("  frame %d: E1 %.7f  E2 %.7f  E3 %.7f\n",f,totF[f][0],totF[f][1],totF[f][2]); }
    if(dbg) printf("NOT A CERTIFICATE (debug options set or a single block): partial value %.7f  (E1 %.7f, E2 %.7f, E3 %.7f)\n",tot,totnet[0],totnet[1],totnet[2]);
    else printf("CERTIFIED s >= %.7f  (E1 %.7f, E2 %.7f, E3 %.7f)\n",tot,totnet[0],totnet[1],totnet[2]);
    return 0; }
