/* c113a.c: program 1 for ../SPEC.md (113a, third order correction, a = 17/20, b0 = 1/2). Interval arithmetic, rounding mode downward.
   One call bounds one term on one level slice [X0/XDEN, X1/XDEN] (XDEN a power of two):
     c113a w   X0 X1 XDEN N                      W_j   (lower bound), N sub-slices
     c113a up1 X0 X1 XDEN N HDEN GROW            A_j   (upper bound), N sub-slices, each with its own cells
     c113a lo2 X0 X1 XDEN HDEN GROW M MX         B_j   (lower bound)
     c113a up3 X0 X1 XDEN HDEN GROW M MX         C_j   (upper bound)
     c113a j   N SMAX TMAX                       J_lo  (lower bound of the blossom term)
     c113a pt                                    the test points of section 9
   Mirror symmetry: B(0,1) and D are symmetric in the x axis, so the integral over a box equals the integral over the mirrored box.
   The cells come in mirror couples (numbers 2p and 2p+1, exact mirror images), and only one box of each couple of boxes is computed.
   Cells: rings s0 -> s0 + h (1 + GROW (s0 - 1)), h = 1/HDEN, cut into nt equal sectors; M x M sub-cells and MX sub-slices for the mean lens areas.
   compile: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o c113a c113a.c -lm */
#include "geo.h"
#include <omp.h>
#ifndef MF
#define MF 8
#endif
typedef struct { double x,y,dl,cl,ch,wlo,whi; } Sub;
typedef struct { DiscI d; int has; I al; double wlo,whi; } SDisc;
typedef struct { double s0,s1; I w; DiscI in,out; int has_in; I aI,aO,U2in,U2out; double abar_lo,abar_hi,gainA,cx,cy,del,clo,chi;
    int possible,sure,fposfull,surefull,touch_in,touch_out; double fpos,fsure,dh1,dl1; long nt,j; } Cell;
typedef struct { int feas,full,sfull,disj_in,disj_out,both_in,both_out; double f,fs,lbar,dh2,dl2; I lamI,lamO,U3in,U3out; } Pair;
typedef struct { signed char feas,full,disj_in,disj_out,both_in,both_out; float f; double lamI_hi,lamO_lo,loss,dh2,dl2; } PT;

static long X0,X1,XDEN; static double x0,x1; static int MODE,M=1,MX=4,MS=16,MSX=8;   /* MODE: 1 up1, 2 lo2, 3 up3 */
static DiscI Dhi,Dlo; static double Dmax_hi,Dmin_lo,Dmin_hi;
static Cell* C; static Sub* SB; static SDisc* SD; static int nc; static double up1_sum; static long up1_boxes;
static int ispow2(long n){ return n>0 && (n&(n-1))==0; }
static double xsub(long q,long n){ return ((double)(X0*n+(X1-X0)*q))/((double)(XDEN*n)); }     /* exact: the denominator is a power of two */
static inline double dmax(double a,double b){ return a>b?a:b; }
static inline double dmin(double a,double b){ return a<b?a:b; }
static inline I clamp0(I a){ if(a.lo<0) a.lo=0; if(a.hi<0) a.hi=0; return a; }
/* area of B((s,0), c(x,s)) minus B(0,1) */
static I alpha(double x,double s){ I c=cfun(x,s); if(c.hi<=0) return ip(0.0); I r={0,0};
    DiscI d[2]={B0disc,{s,0.0,{c.hi,c.hi}}}; r.hi=isub(UA(d,2),IPI).hi; if(c.lo>0){ d[1].r.lo=d[1].r.hi=c.lo; r.lo=isub(UA(d,2),IPI).lo; } return clamp0(r); }
/* squared distance of two double points */
static inline I d2(double ax,double ay,double bx,double by){ return iadd(isqr(isub(ip(ax),ip(bx))),isqr(isub(ip(ay),ip(by)))); }
/* bound of the distance from z(sm, tm) to the points of the sector [sl, sr] x [tm - eta, tm + eta] */
static double radius(double sl,double sr,double sm,double eta){ double h=dmax(up_add(sr,-sm),up_add(sm,-sl)); double q=up_add(up_mul(h,h),up_mul(up_mul(sr,sm),up_mul(eta,eta))); return nextafter(sqrt(q),INFINITY); }

/* upper bound of the mean of [Omega] psi_k on a box: chord (Lemma 9) and edge shares (Lemma 11) */
static inline double box_up(int k,double ul,double uh,double dh,double G,int full,double fr,double dl){
    double p0=psi_up(k,ul,dh); if(uh<ul) uh=ul;
    double sig=0; if(uh>ul && G>0){ double num=psi_dn(k,ul,dh)-psi_up(k,uh,dh); if(num>0) sig=num/up_add(uh,-ul); }
    double chord= sig>0? -((-p0)+sig*G): p0;                  /* p0 - sig G, rounded up */
    if(full) return chord;
    double B1=up_mul(fr,p0), B2=-((-chord)+(1-fr)*psi_dn(k,uh,dl)); return B1<B2? B1: B2; }
typedef struct { double s0,s1; long nt; int first; double abar_lo,abar_hi; } Ring;
static void build_cells(double h0,double GROW){
    double lim= MODE==2? mfun(x0).lo : mfun(x1).hi; Ring* R=malloc(sizeof(Ring)*100000); int nr=0; long tot=0;
    for(double s0=1.0;s0<lim;){ double ds=h0*(1+GROW*(s0-1)), s1=s0+ds; if(lim-s1<0.5*h0*(1+GROW*(s1-1))) s1=lim; if(!(s1>s0)){ fprintf(stderr,"ring\n"); exit(1); }
        long nt=2*(long)ceil(3.1416*(s0+s1)/2/(s1-s0)); if(nt<8) nt=8;      /* an even number of sectors */ R[nr].s0=s0; R[nr].s1=s1; R[nr].nt=nt; R[nr].first=(int)tot; tot+=nt; nr++; s0=s1; }
    /* means of the single area over the ring and the level slice */
    #pragma omp parallel for schedule(dynamic,1)
    for(int r=0;r<nr;r++){ iv_init(); double s0=R[r].s0,s1=R[r].s1, lo=0,hi=0; I den=isub(isqr(ip(s1)),isqr(ip(s0)));
        for(int q=0;q<MS;q++){ double sl= q==0? s0: s0+(s1-s0)*q/MS, sr= q==MS-1? s1: s0+(s1-s0)*(q+1)/MS; if(!(sl<sr)){ fprintf(stderr,"sub ring\n"); exit(1); }
            I wq=idiv(idiv(isub(isqr(ip(sr)),isqr(ip(sl))),den),ip((double)MSX));
            for(int qx=0;qx<MSX;qx++){ lo=lo+wq.lo*alpha(xsub(qx+1,MSX),sl).lo; hi=up_add(hi,up_mul(wq.hi,alpha(xsub(qx,MSX),sr).hi)); } }
        R[r].abar_lo=lo; R[r].abar_hi=hi; }
    /* MODE 1 keeps no cells: the bound of each cell (and of its mirror cell) is added at once, ring by ring */
    Cell* T= MODE==1? NULL: malloc(sizeof(Cell)*tot); Sub* TS= MODE==1? NULL: malloc(sizeof(Sub)*(size_t)tot*MF*MF);
    if(MODE!=1 && (!T || !TS)){ fprintf(stderr,"memory\n"); exit(1); }
    up1_sum=0; up1_boxes=0;
    #pragma omp parallel for schedule(dynamic,1)
    for(int r=0;r<nr;r++){ iv_init(); double s0=R[r].s0,s1=R[r].s1,sm=(s0+s1)/2; long nt=R[r].nt; I den=isub(isqr(ip(s1)),isqr(ip(s0)));
        I eta=idiv(IPI,ip((double)nt)), etas=idiv(IPI,ip((double)(nt*MF))); I w=imul(den,eta);
        double sb[MF+1]; for(int p=0;p<=MF;p++) sb[p]= p==0? s0: p==MF? s1: s0+(s1-s0)*p/MF; double ringsum=0; long ringboxes=0;
        for(long j=0;j<nt/2;j++){ Cell c; memset(&c,0,sizeof c); c.s0=s0; c.s1=s1; c.w=w; c.nt=nt; c.j=j; I th=angle(2*j+1-nt,nt);
            Pt pi_=polar(s0,th), po=polar(s1,th), pc=polar(sm,th);
            double rin=isub(isub(cfun(x1,s0),iscale(eta,s0)),ip(pi_.eps)).lo, rout=iadd(iadd(cfun(x0,s1),iscale(eta,s1)),ip(po.eps)).hi;
            c.has_in= rin>0; c.in.x=pi_.x; c.in.y=pi_.y; c.in.r.lo=c.in.r.hi= c.has_in? rin: 0; c.out.x=po.x; c.out.y=po.y; c.out.r.lo=c.out.r.hi=rout;
            c.cx=pc.x; c.cy=pc.y; c.del=up_add(radius(s0,s1,sm,eta.hi),pc.eps); c.clo=cfun(x1,s0).lo; c.chi=cfun(x0,s1).hi;
            I de=isqrt(d2(c.cx,c.cy,1.0,0.0)); c.possible= !(up_add(de.hi,c.del)<c.clo); c.sure= (de.lo-c.del>=c.chi);
            Sub buf[2*MF*MF]; Sub* sbp= MODE==1? buf: TS+(size_t)(R[r].first+2*j)*MF*MF; Sub* sbm=sbp+MF*MF;
            if(c.possible){
                DiscI d[3]; d[0]=B0disc; d[1]=c.in; c.U2in= c.has_in? UA(d,2): IPI; c.aI=clamp0(isub(c.U2in,IPI)); d[1]=c.out; c.U2out=UA(d,2); c.aO=clamp0(isub(c.U2out,IPI));
                c.abar_lo=dmax(R[r].abar_lo,c.aI.lo); c.abar_hi=dmin(R[r].abar_hi,c.aO.hi); c.gainA=c.abar_lo-c.aI.hi;
                c.touch_in= c.has_in && !(isqrt(d2(c.in.x,c.in.y,1.0,0.0)).lo>=up_add(c.in.r.hi,Dhi.r.hi));
                c.touch_out= !(isqrt(d2(c.out.x,c.out.y,1.0,0.0)).lo>=up_add(c.out.r.hi,Dlo.r.hi));
                c.dh1=Dmax_hi; if(c.touch_in){ d[1]=c.in; d[2]=Dhi; double v=up_add(UA(d,3).hi,-c.U2in.lo); if(v<c.dh1) c.dh1=v; if(c.dh1<0) c.dh1=0; }
                c.dl1=Dmin_lo; if(c.touch_out){ d[1]=c.out; d[2]=Dlo; double v=UA(d,3).lo-c.U2out.hi; if(v<c.dl1) c.dl1=v; if(c.dl1<0) c.dl1=0; }
                if(c.sure && MODE==1){ c.fpos=1; c.fposfull=1; c.fsure=1; c.surefull=1; }
                else { double fp=0,fs=0; int allp=1,alls=1;
                    for(int p=0;p<MF;p++){ double sl=sb[p],sr=sb[p+1],smm=(sl+sr)/2; I ws=idiv(idiv(isub(isqr(ip(sr)),isqr(ip(sl))),den),ip((double)MF));
                        double cl=cfun(x1,sl).lo, ch=cfun(x0,sr).hi, rr=radius(sl,sr,smm,etas.hi);
                        for(int q=0;q<MF;q++){ Pt ps=polar(smm,angle((2*j*MF+2*q+1)-nt*MF,nt*MF)); Sub z; z.x=ps.x; z.y=ps.y; z.dl=up_add(rr,ps.eps); z.cl=cl; z.ch=ch; z.wlo=ws.lo; z.whi=ws.hi;
                            I dd=isqrt(d2(z.x,z.y,1.0,0.0)); if(!(up_add(dd.hi,z.dl)<cl)) fp=up_add(fp,ws.hi); else allp=0; if(dd.lo-z.dl>=ch) fs=fs+ws.lo; else alls=0; sbp[p*MF+q]=z; z.y=-z.y; sbm[p*MF+q]=z; } }
                    c.fpos= allp? 1: dmin(1,fp); c.fposfull=allp; c.fsure= alls? 1: dmin(1,fs); c.surefull=alls; if(fp==0 && !allp) c.possible=0; } }
            if(MODE==1){ if(c.possible){ double B=box_up(1,c.aI.lo,c.aO.hi,c.dh1,c.gainA,c.fposfull,c.fpos,c.dl1); ringsum=up_add(ringsum,up_mul(up_mul(c.w.hi,2.0),B)); ringboxes+=2; } continue; }
            T[R[r].first+2*j]=c;
            /* the mirror cell (t -> -t): the same numbers, all points reflected in the x axis (D and B(0,1) are symmetric) */
            c.j=nt-1-j; c.in.y=-c.in.y; c.out.y=-c.out.y; c.cy=-c.cy; T[R[r].first+2*j+1]=c; }
        if(MODE==1){
            #pragma omp critical
            { up1_sum=up_add(up1_sum,ringsum); up1_boxes+=ringboxes; } } }
    if(MODE==1){ free(R); nc=0; C=NULL; return; }
    C=malloc(sizeof(Cell)*tot); SB=malloc(sizeof(Sub)*(size_t)tot*MF*MF); nc=0; if(!C || !SB){ fprintf(stderr,"memory\n"); exit(1); }
    for(long t=0;t<tot;t++) if(T[t].possible){ C[nc]=T[t]; if(SB) memcpy(SB+(size_t)nc*MF*MF,TS+(size_t)t*MF*MF,sizeof(Sub)*MF*MF); nc++; }
    free(T); free(TS); free(R); if(nc&1){ fprintf(stderr,"odd number of cells\n"); exit(1); }
    for(int i=0;i<nc;i+=2) if(!(C[i].s0==C[i+1].s0 && C[i].nt==C[i+1].nt && C[i].j+C[i+1].j==C[i].nt-1 && C[i].in.y==-C[i+1].in.y)){ fprintf(stderr,"mirror cells are not adjacent\n"); exit(1); }
    if(MODE==3) for(int i=0;i<nc;i++) if(!(up_mul(2.0,C[i].del)<C[i].clo)){ fprintf(stderr,"a cell is too large for the rule of distinct cells\n"); exit(1); }
    if(MODE>=2){ SD=malloc(sizeof(SDisc)*(size_t)nc*MX*M*M); if(!SD){ fprintf(stderr,"memory\n"); exit(1); }
        #pragma omp parallel for schedule(dynamic,16)
        for(int i=0;i<nc;i+=2){ iv_init(); double s0=C[i].s0,s1=C[i].s1; long nt=C[i].nt,j=C[i].j; I den=isub(isqr(ip(s1)),isqr(ip(s0))); I etam=idiv(IPI,ip((double)(nt*M)));
            for(int qx=0;qx<MX;qx++) for(int p=0;p<M;p++){ double sl= p==0? s0: s0+(s1-s0)*p/M, sr= p==M-1? s1: s0+(s1-s0)*(p+1)/M; I ws=idiv(idiv(isub(isqr(ip(sr)),isqr(ip(sl))),den),ip((double)M));
                for(int q=0;q<M;q++){ SDisc z; memset(&z,0,sizeof z); I th=angle((2*j*M+2*q+1)-nt*M,nt*M); z.wlo=ws.lo; z.whi=ws.hi;
                    if(MODE==3){ Pt P=polar(sr,th); double r=iadd(iadd(cfun(xsub(qx,MX),sr),iscale(etam,sr)),ip(P.eps)).hi; z.d.x=P.x; z.d.y=P.y; z.d.r.lo=z.d.r.hi=r; z.has=1; }
                    else { Pt P=polar(sl,th); double r=isub(isub(cfun(xsub(qx+1,MX),sl),iscale(etam,sl)),ip(P.eps)).lo; z.d.x=P.x; z.d.y=P.y; z.has= r>0; z.d.r.lo=z.d.r.hi= z.has? r: 0; }
                    if(z.has){ DiscI d[2]={B0disc,z.d}; z.al=clamp0(isub(UA(d,2),IPI)); } else z.al=ip(0.0);
                    SD[((size_t)i*MX+qx)*M*M+p*M+q]=z; z.d.y=-z.d.y; SD[((size_t)(i+1)*MX+qx)*M*M+p*M+q]=z; } } } } }

static inline int sure_disjoint(const DiscI* a,const DiscI* b){ double rs=up_add(a->r.hi,b->r.hi); return d2(a->x,a->y,b->x,b->y).lo>=up_mul(rs,rs); }
static void pair(int i,int j,Pair* P){ const Cell* a=C+i; const Cell* b=C+j; memset(P,0,sizeof *P);
    I dq=d2(a->cx,a->cy,b->cx,b->cy); I dist=isqrt(dq); double mc=dmax(a->clo,b->clo), mh=dmax(a->chi,b->chi);
    if(up_add(up_add(dist.hi,a->del),b->del)<mc){ P->feas=-1; return; }
    if(dist.lo-a->del-b->del>=mh){ P->full=1; P->f=1; P->sfull=1; P->fs=1; }
    else { const Sub* sa=SB+(size_t)i*MF*MF; const Sub* sc=SB+(size_t)j*MF*MF; double fp=0,fs=0; int allp=1,alls=1,any=0;
        for(int e=0;e<MF*MF;e++) for(int f=0;f<MF*MF;f++){ I q=d2(sa[e].x,sa[e].y,sc[f].x,sc[f].y); double sm=up_add(sa[e].dl,sc[f].dl);
            double T=dmax(sa[e].cl,sc[f].cl)-sm;                 /* cannot hold if dist + dl + dl < max c */
            if(T>0 && q.hi<T*T) allp=0; else { fp=up_add(fp,up_mul(sa[e].whi,sc[f].whi)); any=1; }
            double S=up_add(dmax(sa[e].ch,sc[f].ch),sm);        /* surely holds if dist - dl - dl >= max c */
            if(q.lo>=up_mul(S,S)) fs=fs+sa[e].wlo*sc[f].wlo; else alls=0; }
        if(!any){ P->feas=-1; return; }
        P->full=allp; P->f= allp? 1: dmin(1,fp); P->sfull=alls; P->fs= alls? 1: dmin(1,fs); }
    DiscI d[4]; d[0]=B0disc;
    P->disj_in= !a->has_in || !b->has_in || sure_disjoint(&a->in,&b->in);
    if(P->disj_in){ P->lamI=ip(0.0); P->U3in=iadd(IPI,iadd(a->aI,b->aI)); } else { d[1]=a->in; d[2]=b->in; P->U3in=UA(d,3); P->lamI=clamp0(isub(iadd(a->aI,b->aI),isub(P->U3in,IPI))); }
    P->disj_out= sure_disjoint(&a->out,&b->out);
    if(P->disj_out){ P->lamO=ip(0.0); P->U3out=iadd(IPI,iadd(a->aO,b->aO)); } else { d[1]=a->out; d[2]=b->out; P->U3out=UA(d,3); P->lamO=clamp0(isub(iadd(a->aO,b->aO),isub(P->U3out,IPI))); }
    P->both_in= a->touch_in && b->touch_in; P->both_out= a->touch_out && b->touch_out;
    if(P->both_in){ d[1]=a->in; d[2]=b->in; d[3]=Dhi; double v=up_add(UA(d,4).hi,-P->U3in.lo); v=dmin(v,dmin(a->dh1,b->dh1)); P->dh2= v>0? v: 0; }
    if(P->both_out){ d[1]=a->out; d[2]=b->out; d[3]=Dlo; double v=UA(d,4).lo-P->U3out.hi; v=dmin(v,dmin(a->dl1,b->dl1)); P->dl2= v>0? v: 0; }
    /* mean lens area (minus B(0,1)) over the two cells and the slice */
    double L=0; const SDisc* A=SD+(size_t)i*MX*M*M; const SDisc* B=SD+(size_t)j*MX*M*M;
    for(int qx=0;qx<MX;qx++) for(int e=0;e<M*M;e++){ const SDisc* u=A+qx*M*M+e; if(!u->has) continue;
        for(int f=0;f<M*M;f++){ const SDisc* v=B+qx*M*M+f; if(!v->has) continue; if(sure_disjoint(&u->d,&v->d)) continue;
            d[1]=u->d; d[2]=v->d; I U=UA(d,3);
            if(MODE==3){ double lam=up_add(up_add(u->al.hi,v->al.hi),-(U.lo-IPI.hi)); lam=dmin(lam,dmin(u->al.hi,v->al.hi)); if(lam>0) L=up_add(L,up_mul(up_mul(u->whi,v->whi),lam)); }
            else { double lam=u->al.lo+v->al.lo-up_add(U.hi,-IPI.lo); if(lam>0) L=L+u->wlo*v->wlo*lam; } } }
    P->lbar= MODE==3? up_div(L,(double)MX): L/MX; }

static double pref_hi(int k){ I p= k==1? idiv(ip(3.0),iscale(IPI,2.0)): k==2? idiv(ip(15.0),iscale(isqr(IPI),4.0)): idiv(ip(105.0),iscale(imul(IPI,isqr(IPI)),8.0)); return p.hi; }
static double pref_lo(int k){ I p= k==1? idiv(ip(3.0),iscale(IPI,2.0)): k==2? idiv(ip(15.0),iscale(isqr(IPI),4.0)): idiv(ip(105.0),iscale(imul(IPI,isqr(IPI)),8.0)); return p.lo; }
static void set_slice(void){ x0=xsub(0,1); x1=xsub(1,1); I b_0=bfun(x0), b_1=bfun(x1); Dhi.x=1; Dhi.y=0; Dhi.r.lo=Dhi.r.hi=b_0.hi; Dlo.x=1; Dlo.y=0; Dlo.r.lo=Dlo.r.hi= b_1.lo>0? b_1.lo: 0;
    DiscI d[2]; d[0]=B0disc; d[1]=Dhi; Dmax_hi=isub(UA(d,2),IPI).hi; Dmin_lo=0; Dmin_hi=0; if(Dlo.r.lo>0){ d[1]=Dlo; I A=isub(UA(d,2),IPI); Dmin_lo= A.lo>0? A.lo: 0; Dmin_hi= A.hi>0? A.hi: 0; } }

/* lower bound of the mean of [Omega] psi_2 on the box of the cells i, j (Lemmas 10 and 11); P = pair(i, j) */
static double pair_box(int i,int j,const Pair* Pp){ const Cell* a=C+i; const Cell* b=C+j; Pair P=*Pp;
              double uh= up_add(P.U3out.hi,-IPI.lo);
              int nto=a->touch_out+b->touch_out; double dl= nto==0? Dmin_lo: nto==2? P.dl2: a->touch_out? a->dl1: b->dl1; if(!(dl>0)) return 0;
              double ub=up_add(up_add(a->abar_hi,b->abar_hi),-P.lbar); if(ub>uh) ub=uh; double Jv=psi_dn(2,ub,dl), val;
              if(P.sfull && a->surefull && b->surefull) val=Jv;
              else { double f=P.fs+a->fsure+b->fsure-2; if(f<0) f=0; double v1=f*psi_dn(2,uh,dl);
                  double ul=P.U3in.lo-IPI.hi; if(ul<0) ul=0; int nti=a->touch_in+b->touch_in; double dh= nti==0? Dmax_hi: nti==2? P.dh2: a->touch_in? a->dh1: b->dh1;
                  double v2=Jv-up_mul(up_add(1.0,-f),psi_up(2,ul,dh)); val= v1>v2? v1: v2; if(val<0) val=0; }
              return val; }
/* upper bound of the mean of [Omega] psi_3 on the box of the cells i < j < k (Lemmas 9 and 11), from the table of the pairs */
static double triple_box(int i,int j,int k,const PT* tab,long* nun){ const Cell* a=C+i; const Cell* b=C+j; const Cell* c=C+k;
    const PT* pij=tab+(size_t)i*nc+j; const PT* pik=tab+(size_t)i*nc+k; const PT* pjk=tab+(size_t)j*nc+k; long lu=0;
                  double ul,uh; DiscI d[5];
                  if(pij->disj_in||pik->disj_in||pjk->disj_in){ ul=a->aI.lo+b->aI.lo+c->aI.lo-up_add(up_add(pij->lamI_hi,pik->lamI_hi),pjk->lamI_hi); if(ul<0) ul=0; }
                  else { d[0]=B0disc; d[1]=a->in; d[2]=b->in; d[3]=c->in; ul=UA(d,4).lo-IPI.hi; if(ul<0) ul=0; lu++; }
                  if(pij->disj_out||pik->disj_out||pjk->disj_out){ uh=up_add(up_add(up_add(a->aO.hi,b->aO.hi),c->aO.hi),-(pij->lamO_lo+pik->lamO_lo+pjk->lamO_lo)); }
                  else { d[0]=B0disc; d[1]=a->out; d[2]=b->out; d[3]=c->out; uh=up_add(UA(d,4).hi,-IPI.lo); lu++; }
                  int nti=a->touch_in+b->touch_in+c->touch_in; double dh;
                  if(nti==0) dh=Dmax_hi; else if(nti==1) dh= a->touch_in? a->dh1: b->touch_in? b->dh1: c->dh1;
                  else if(nti==2) dh= !c->touch_in? pij->dh2: !b->touch_in? pik->dh2: pjk->dh2; else dh=dmin(pij->dh2,dmin(pik->dh2,pjk->dh2));
                  double G=a->gainA+b->gainA+c->gainA-up_add(up_add(pij->loss,pik->loss),pjk->loss);
                  int full= a->fposfull && b->fposfull && c->fposfull && pij->full && pik->full && pjk->full; double fr=1, dl=0;
                  if(!full){ fr=dmin(dmin(a->fpos,b->fpos),c->fpos); fr=dmin(fr,dmin((double)pij->f,dmin((double)pik->f,(double)pjk->f)));
                      int nto=a->touch_out+b->touch_out+c->touch_out;
                      if(nto==0) dl=Dmin_lo; else if(nto==1) dl= a->touch_out? a->dl1: b->touch_out? b->dl1: c->dl1;
                      else if(nto==2) dl= !c->touch_out? pij->dl2: !b->touch_out? pik->dl2: pjk->dl2;
                      else { /* three outer discs touch D: |D minus all| >= |D minus two| - |D inside the third| */
                          double v1=pij->dl2-up_add(Dmin_hi,-c->dl1), v2=pik->dl2-up_add(Dmin_hi,-b->dl1), v3=pjk->dl2-up_add(Dmin_hi,-a->dl1); dl=dmax(0.0,dmax(v1,dmax(v2,v3))); } }
                  *nun+=lu; return box_up(3,ul,uh,dh,G,full,fr,dl); }
#ifdef SELFTEST
#include "selftest.h"
#endif
int main(int argc,char** argv){ iv_init(); iatan_init(); double t0=omp_get_wtime(); if(argc<2) return 1;
    if(!strcmp(argv[1],"pt")){
        struct { double x; int k; double s[3],t[3]; } T[5]={{0.3125,1,{1.2},{0.9}},{0.3125,2,{1.2,1.5},{0.9,-1.4}},{0.3125,3,{1.2,1.5,1.1},{0.9,-1.4,2.6}},{0.45,3,{1.05,1.3,1.6},{1.1,-1.9,3.0}},{0.1,2,{1.1,1.3},{2.0,-2.0}}};
        for(int t=0;t<5;t++){ DiscI d[5],e[5]; int n=T[t].k; I b=bfun(T[t].x);
            for(int i=0;i<n;i++){ Pt P=polar(T[t].s[i],ip(T[t].t[i])); I c=cfun(T[t].x,T[t].s[i]); d[i].x=e[i].x=P.x; d[i].y=e[i].y=P.y; d[i].r.lo=d[i].r.hi=c.lo-P.eps; e[i].r.lo=e[i].r.hi=up_add(c.hi,P.eps); }
            d[n]=e[n]=B0disc; d[n+1].x=e[n+1].x=1; d[n+1].y=e[n+1].y=0; d[n+1].r.lo=d[n+1].r.hi=b.lo; e[n+1].r.lo=e[n+1].r.hi=b.hi;
            double ulo=isub(UA(d,n+1),IPI).lo, uhi=isub(UA(e,n+1),IPI).hi, vlo=isub(UA(d,n+2),IPI).lo, vhi=isub(UA(e,n+2),IPI).hi;
            printf("x=%.4f k=%d: u in [%.12f, %.12f], u + d in [%.12f, %.12f], psi in [%.10e, %.10e]\n",T[t].x,n,ulo,uhi,vlo,vhi,Fk(n,uhi).lo-Fk(n,vlo).hi,-((-Fk(n,ulo).hi)+Fk(n,vhi).lo)); }
        return 0; }
    if(!strcmp(argv[1],"j")){ int n=atoi(argv[2]); double SMAX=atof(argv[3]), TMAX=atof(argv[4]); double tot=0; long nbx=0, retr=0;
        double* sg=malloc(sizeof(double)*(n+1)); double* ta=malloc(sizeof(double)*(n+1)); for(int i=0;i<=n;i++){ sg[i]=1+(SMAX-1)*((double)i/n)*((double)i/n); ta[i]=TMAX*((double)i/n)*((double)i/n); } sg[0]=1; ta[0]=0;
        #pragma omp parallel
        { iv_init(); double loc=0; long lb=0;
          #pragma omp for schedule(dynamic,1) nowait
          for(int i=0;i<n;i++){ double s_0=sg[i], s_1=sg[i+1], sm=(s_0+s_1)/2; double half=isub(ip(1.0),ip(0.0)).lo/(2*s_1); half=nextafter(half,0);      /* a lower bound of 1/(2 sigma1) */
            for(int j=0;j<n;j++){ I pa=angle(n+2*j,3*(long)n), pm=angle(n+2*j+1,3*(long)n); I sn,cs; isincos(pa,&sn,&cs); if(!(cs.hi<=half)) continue;       /* the whole cell must lie in the domain */
                I dphi=idiv(iscale(IPI,2.0),ip(3.0*n)); Pt P=polar(sm,pm); double del=up_add(radius(s_0,s_1,sm,iscale(dphi,0.5).hi),P.eps);
                for(int l=0;l<n;l++){ double t_1=ta[l+1], dt_=ta[l+1]-ta[l]; if(!(dt_>0)) continue;
                    /* rho_x and rho_z at the upper ends (they do not fall in sigma and tau) */
                    I S=ip(s_1), Tt=ip(t_1); I Yz=ihull(ip(0.0),ip(0.0)); I y1=isub(idiv(iscale(S,37.0),ip(40.0)),idiv(ip(17.0),ip(40.0))), y2=idiv(iscale(S,3.0),ip(4.0)); Yz.lo=dmin(y1.lo,y2.lo); Yz.hi=dmin(y1.hi,y2.hi);
                    I a1=iadd(ip(1.0),iscale(Tt,2.0)), a2=iadd(ip(2.0),iscale(Tt,4.0)), a3=iadd(ip(1.0),idiv(iscale(Tt,40.0),ip(3.0))); double rx=dmax(s_1,dmax(a1.hi,dmin(a2.hi,a3.hi)));
                    I w=iscale(iadd(Yz,Tt),2.0), b2=iscale(w,2.0), b3=idiv(isub(iscale(w,20.0),iscale(S,17.0)),ip(3.0)); double rz=dmax(s_1,dmax(w.hi,dmin(b2.hi,b3.hi)));
                    DiscI d[3]={{0.0,0.0,{rx,rx}},{1.0,0.0,{rx,rx}},{P.x,P.y,{up_add(rz,del),up_add(rz,del)}}}; double V=UA(d,3).hi;
                    I t=idiv(ip(V),IPI); I f=idiv(ip(1.0),imul(isqr(t),isqrt(t)));
                    loc=loc+s_0*(s_1-s_0)*dphi.lo*dt_*f.lo; lb++; } } }
          #pragma omp critical
          { tot=tot+loc; nbx+=lb; retr+=ua_retry; } }
        double J=tot*idiv(ip(3.0),iscale(IPI,2.0)).lo;
        printf("J_lo N=%d SMAX=%g TMAX=%g boxes=%ld retries=%ld value=%.17g time=%.1f\n",n,SMAX,TMAX,nbx,retr,J,omp_get_wtime()-t0); return 0; }
    if(argc<6) return 1; X0=atol(argv[2]); X1=atol(argv[3]); XDEN=atol(argv[4]); if(!ispow2(XDEN) || !(0<=X0 && X0<X1 && 2*X1<=XDEN)){ fprintf(stderr,"slice\n"); return 1; }
    if(!strcmp(argv[1],"w")){ long n=atol(argv[5]); if(!ispow2(n)) return 1; double tot=0;
        for(long q=0;q<n;q++){ double xr=xsub(q+1,n), xl=xsub(q,n); I b=bfun(xr); double Dl=0; if(b.lo>0){ DiscI d[2]={B0disc,{1.0,0.0,{b.lo,b.lo}}}; Dl=isub(UA(d,2),IPI).lo; if(Dl<0) Dl=0; }
            double wv=(1-Fk(0,Dl).hi)/4; if(wv>0) tot=tot+(xr-xl)*wv; }
        printf("W_lo slice %ld %ld %ld N=%ld value=%.17g time=%.1f\n",X0,X1,XDEN,n,tot,omp_get_wtime()-t0); return 0; }
    if(!strcmp(argv[1],"up1")){ MODE=1; long n=atol(argv[5]); double h0=1.0/atof(argv[6]), GROW=atof(argv[7]); if(!ispow2(n)) return 1; MS=4; MSX=4; double tot=0; long nbx=0,retr=0; long X0s=X0,X1s=X1,XDs=XDEN;
        for(long q=0;q<n;q++){ X0=X0s*n+(X1s-X0s)*q; X1=X0+(X1s-X0s); XDEN=XDs*n; set_slice(); build_cells(h0,GROW);
            tot=up_add(tot,up_mul(up1_sum,up_add(x1,-x0))); nbx+=up1_boxes; }
        #pragma omp parallel
        {
          #pragma omp critical
          { retr+=ua_retry; } }
        tot=up_mul(up_mul(tot,pref_hi(1)),0.25);
        printf("A_hi slice %ld %ld %ld N=%ld HDEN=%s GROW=%s boxes=%ld retries=%ld value=%.17g time=%.1f\n",X0s,X1s,XDs,n,argv[6],argv[7],nbx,retr,tot,omp_get_wtime()-t0); return 0; }
    if(argc<9) return 1; MODE= !strcmp(argv[1],"lo2")? 2: !strcmp(argv[1],"up3")? 3: 0; if(!MODE) return 1;
    double h0=1.0/atof(argv[5]), GROW=atof(argv[6]); M=atoi(argv[7]); MX=atoi(argv[8]); if(!ispow2(MX) || M<1) return 1;
    set_slice(); build_cells(h0,GROW); double tcell=omp_get_wtime()-t0; double tot=0; long nbx=0,retr=0,nun=0;
    if(MODE==2){
#ifdef SELFTEST
        if(getenv("CHK")){ selftest2(atoi(getenv("CHK"))); return 0; }
#endif
        #pragma omp parallel
        { iv_init(); double loc=0; long lb=0; Pair P;
          #pragma omp for schedule(dynamic,4) nowait
          for(int i=0;i<nc;i+=2) for(int j=i+1;j<nc;j++){ pair(i,j,&P); if(P.feas<0) continue; const Cell* a=C+i; const Cell* b=C+j;       /* one pair of each mirror couple of pairs */
              double val=pair_box(i,j,&P);
              loc=loc+a->w.lo*b->w.lo*val*(j==i+1? 1.0: 2.0); lb++; }                /* the pair of a cell with its own mirror cell is its own mirror image */
          #pragma omp critical
          { tot=tot+loc; nbx+=lb; retr+=ua_retry; } }
        tot=tot*(x1-x0)*pref_lo(2)*0.25;
        printf("B_lo slice %ld %ld %ld HDEN=%s GROW=%s M=%d MX=%d cells=%d boxes=%ld retries=%ld value=%.17g time=%.1f\n",X0,X1,XDEN,argv[5],argv[6],M,MX,nc,nbx,retr,tot,omp_get_wtime()-t0); return 0; }
    /* MODE 3: table of the pairs, then the triples */
    PT* tab=malloc(sizeof(PT)*(size_t)nc*nc); if(!tab){ fprintf(stderr,"memory\n"); return 1; }
    #pragma omp parallel
    { iv_init(); Pair P;
      #pragma omp for schedule(dynamic,4) nowait
      for(int i=0;i<nc;i+=2) for(int j=i+1;j<nc;j++){ pair(i,j,&P); PT* t=tab+(size_t)i*nc+j; PT* tm= j==i+1? NULL: tab+(size_t)(i+1)*nc+(j^1);   /* tm: the mirror pair, with the same numbers */
          t->feas=(signed char)P.feas; if(P.feas<0){ if(tm) *tm=*t; continue; }
          t->full=(signed char)P.full; t->f=(float)P.f; if((double)t->f<P.f) t->f=nextafterf(t->f,2.0f); t->disj_in=(signed char)P.disj_in; t->disj_out=(signed char)P.disj_out; t->both_in=(signed char)P.both_in; t->both_out=(signed char)P.both_out;
          t->lamI_hi=P.lamI.hi; t->lamO_lo=P.lamO.lo; double loss=up_add(P.lbar,-P.lamI.lo); t->loss= loss>0? loss: 0; t->dh2=P.dh2; t->dl2=P.dl2; if(tm) *tm=*t; }
      #pragma omp critical
      { retr+=ua_retry; ua_retry=0; } }
    double tpair=omp_get_wtime()-t0;
#ifdef SELFTEST
    if(getenv("CHK")){ selftest3(tab,atoi(getenv("CHK"))); return 0; }
#endif
    #pragma omp parallel
    { iv_init(); double loc=0; long lb=0,lu=0; int* lst=malloc(sizeof(int)*nc);
      #pragma omp for schedule(dynamic,2) nowait
      for(int i=0;i<nc;i+=2){ int nl=0; for(int j=i+1;j<nc;j++) if(tab[(size_t)i*nc+j].feas>=0) lst[nl++]=j; const Cell* a=C+i; double rowsum=0;
          /* one triple of each mirror couple of triples: the lowest cell has an even number; if the second cell is its mirror cell, the third has an even number */
          for(int e=0;e<nl;e++){ int j=lst[e]; const Cell* b=C+j; double wij=up_mul(a->w.hi,b->w.hi);
              for(int f=e+1;f<nl;f++){ int k=lst[f]; if(j==i+1 && (k&1)) continue; const PT* pjk=tab+(size_t)j*nc+k; if(pjk->feas<0) continue; const Cell* c=C+k;
                  double B=triple_box(i,j,k,tab,&lu); rowsum=up_add(rowsum,up_mul(up_mul(wij,c->w.hi),B)); lb++; } }
          loc=up_add(loc,rowsum); }
      #pragma omp critical
      { tot=up_add(tot,loc); nbx+=lb; nun+=lu; retr+=ua_retry; }
      free(lst); }
    tot=up_mul(up_mul(up_mul(up_mul(tot,2.0),up_add(x1,-x0)),pref_hi(3)),0.25);
    printf("C_hi slice %ld %ld %ld HDEN=%s GROW=%s M=%d MX=%d cells=%d boxes=%ld unions=%ld retries=%ld value=%.17g time=%.1f (cells %.1f, pairs %.1f)\n",X0,X1,XDEN,argv[5],argv[6],M,MX,nc,nbx,nun,retr,tot,omp_get_wtime()-t0,tcell,tpair-tcell);
    return 0; }
