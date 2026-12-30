/* 113a lower (minimum matching in the plane): second program for the five integrals of SPEC.md (version 1).
   Written from the specification alone. State file, not peer reviewed.

   What is certified: numbers W, A, B, C for a slice [x0, x1] of the level x, and J_lo, with
       W <= integral of w,  A >= integral of m_1,  0 <= B <= integral of m_2,  C >= integral of m_3,  J_lo <= J
   (sections 4 to 6 of the specification). All arithmetic that enters a bound is done with directed rounding
   (iv.h: the FPU rounds down, upper ends by negation); areas of discs come from discs.h.

   Cells. The plane is cut into rings [s0, s1] and each ring into N equal sectors (the same N in every ring), so
   that everything that depends on two cells only through their rings and the difference of their directions
   is tabulated once per slice: table index (ring a, ring b, dj), dj = 0 .. N/2.
   The mirror t -> -t keeps D, e1 and Omega; cells are numbered so that the mirror is "number xor 1".

   Compile: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math m113.c -o m113 -lm
   NOTE.md says what each bound is and why it is valid. */
#include "discs.h"
#include <string.h>
#include <stdint.h>
#include <omp.h>
#include <time.h>

static const Disc B0={0.0,0.0,1.0};
static int count_mode=0;                                /* test only: every box that counts gets the value 1 (sums of weights) */
static long nfail=0;                                   /* area evaluations that set the fail flag (trivial bounds were used) */

/* ---------- exact parameters:  b(x) = 1 - 20x/17,  c(x, s) = (20 s - 3 - 20 x)/17,  m(x) = 1 + 20x/3 ---------- */
static inline I i_b(double x){ return isub(ip(1.0),idiv(iscale(ip(x),20.0),ip(17.0))); }
static inline I i_c(double x,double s){ return idiv(isub(isub(iscale(ip(s),20.0),ip(3.0)),iscale(ip(x),20.0)),ip(17.0)); }
static inline I i_m(double x){ return iadd(ip(1.0),idiv(iscale(ip(x),20.0),ip(3.0))); }

/* ---------- powers: t^(-(n + 1/2)) for a number t > 0, n = 1 .. 4 ---------- */
static inline double pw_lo(double t,int n){ double p=t; for(int i=1;i<n;i++) p=up_mul(p,t); return dn_div(1.0,up_mul(p,nextafter(sqrt(t),INFINITY))); }
static inline double pw_hi(double t,int n){ double p=t; for(int i=1;i<n;i++) p=dn_mul(p,t); return up_div(1.0,dn_mul(p,sqrt(t))); }
/* psi_k(u, d) = F_k(u/pi) - F_k((u + d)/pi), F_k(y) = (1 + y)^(-(k + 3/2)), at numbers u, d >= 0: upper and lower bound */
static inline double psi_up(int k,double u,double d){
    double t1=dn_add(1.0,dn_div(u,IPI.hi)), t2=up_add(1.0,up_div(up_add(u,d),IPI.lo));
    double v=up_add(pw_hi(t1,k+1),-pw_lo(t2,k+1)); return v>0? v:0.0; }
static inline double psi_lo(int k,double u,double d){
    double t1=up_add(1.0,up_div(u,IPI.lo)), t2=dn_add(1.0,dn_div(dn_add(u,d),IPI.hi));
    double v=dn_add(pw_lo(t1,k+1),-pw_hi(t2,k+1)); return v>0? v:0.0; }
static const double PREF_NUM[4]={0,3.0,15.0,105.0}, PREF_DEN[4]={0,2.0,4.0,8.0};       /* pref_k = num/(den pi^k) */
static I i_pref4(int k){ I p=IPI; for(int i=1;i<k;i++) p=imul(p,IPI); return idiv(ip(PREF_NUM[k]),iscale(p,4.0*PREF_DEN[k])); }   /* pref_k / 4 */

/* ---------- areas (enclosures) for discs given by numbers ---------- */
static inline I clamp0(I a){ if(a.lo<0) a.lo=0; if(a.hi<0) a.hi=0; return a; }
static I chk(I v,double triv_hi){ if(iv_fail){ iv_fail=0;
        #pragma omp atomic
        nfail++;
        v.lo=0; v.hi=triv_hi; } return v; }
/* |X minus B0| */
static I alpha_enc(const Disc* X){ if(!(X->r>0)) return ip(0.0); iv_fail=0; I a=disc_area(X->r); I v=clamp0(isub(a,lens2(X,&B0))); return chk(v,a.hi); }
/* |X n Y minus B0| */
static I lam_enc(const Disc* X,const Disc* Y){ if(!(X->r>0) || !(Y->r>0)) return ip(0.0); iv_fail=0;
    I l=lens2(X,Y); if(iv_fail==0 && l.hi<=0) return ip(0.0);
    Disc T[3]={*X,*Y,B0}; I t=inter_fast(T,3); I v=clamp0(isub(l,t)); if(v.hi>l.hi) v.hi=l.hi;
    double m=disc_area(X->r<Y->r? X->r:Y->r).hi; return chk(v,m); }
/* a disc B(z(s, angle), r) whose centre is known as an interval: the middle point and eps with |centre - middle| <= eps */
static void mkdisc(double s,I cs,I sn,double r,Disc* X,double* eps){ I cx=iscale(cs,s), cy=iscale(sn,s);
    X->x=0.5*(cx.lo+cx.hi); X->y=0.5*(cy.lo+cy.hi); X->r=r;
    double wx=fmax(up_add(cx.hi,-X->x),up_add(X->x,-cx.lo)), wy=fmax(up_add(cy.hi,-X->y),up_add(X->y,-cy.lo));
    *eps=nextafter(sqrt(up_add(up_mul(wx,wx),up_mul(wy,wy))),INFINITY); }
/* f(X) = |X n S| for a fixed set S and a disc X of radius r whose centre is off by at most eps: |f(true) - f(middle)| <= pi eps (2 r + eps) */
static inline I pad(I v,double r,double eps){ if(!(r>0)) return v; double p=up_mul(up_mul(IPI.hi,eps),up_add(up_mul(2.0,r),eps));
    v.lo=dn_add(v.lo,-p); if(v.lo<0) v.lo=0; v.hi=up_add(v.hi,p); return v; }

/* ---------- one slice [x0, x1] with its rings and tables ---------- */
typedef struct { double s0,s1,sm; int full; double rI,rO,cmin,cmax,ab_lo,ab_hi,top,rho; I aI,aO,w,sq; } Ring;
typedef struct {
    double x0,x1,eta; int N,H,R,Rfull,nsub,nxs; double b0d,b1d; I D0,D1,dx;
    Ring* ring;
    double *dI_lo,*dO_hi,*eU,*eS;                      /* per cell (ring, kappa), kappa < H = N/2 */
    long* pbase; int npair;                            /* pair tables: index pbase[a*R+b] + dj, a <= b */
    double *lI_lo,*lI_hi,*lO_lo,*lO_hi,*lb_lo,*lb_hi; float *pU,*pS;   /* lb: mean of lambda over the two cells and the slice */
    int nl;                                            /* sub-cells per side for the mean of lambda (0: the lenses of the cells themselves) */
    I *tc,*ts; int ntrig;                              /* cos and sin of k pi/(N nsub), k = 0 .. 2 N nsub */
} Slice;
static inline void trig(const Slice* S,long k,I* c,I* s){ long M=2L*S->N*S->nsub; k%=M; if(k<0) k+=M; *c=S->tc[k]; *s=S->ts[k]; }

/* ring ends: from 1 upwards, width h (1 + g (s - 1)), ends on the grid 2^-20; one end at m(x0) (from below), the last at m(x1) (from above) */
static int make_rings(double x0,double x1,double h,double g,double** out,int* nfull){
    const double Q=1048576.0; double mlo=floor(i_m(x0).lo*Q)/Q, mhi=ceil(i_m(x1).hi*Q)/Q; if(mlo<1) mlo=1;
    int cap=64, n=0; double* e=malloc(cap*sizeof(double)); e[n++]=1.0; double s=1.0; *nfull=0;
    for(int part=0;part<2;part++){ double lim= part==0? mlo:mhi;
        while(s<lim){ double w=h*(1.0+g*(s-1.0)); double t=floor((s+w)*Q+0.5)/Q; if(t<=s) t=s+1.0/Q; if(lim-t<0.35*w) t=lim;
            if(n==cap){ cap*=2; e=realloc(e,cap*sizeof(double)); } e[n++]=t; s=t; }
        if(part==0) *nfull=n-1; }
    *out=e; return n-1; }

static void free_slice(Slice* S){ free(S->ring); free(S->dI_lo); free(S->dO_hi); free(S->eU); free(S->eS); free(S->pbase);
    free(S->lI_lo); free(S->lI_hi); free(S->lO_lo); free(S->lO_hi); free(S->lb_lo); free(S->lb_hi); free(S->pU); free(S->pS); free(S->tc); free(S->ts); }

/* share of the sub-boxes of (cell x slice) on which |z - e1| >= c(x, s) can hold (up) or surely holds (lo) */
static void cell_share(const Slice* S,int r,int kap,double* canU,double* sureL){
    const Ring* g=&S->ring[r]; int ns=S->nsub, nx=S->nxs; I c,s; trig(S,(long)(2*kap+1)*ns,&c,&s);
    { I zx=isub(iscale(c,g->sm),ip(1.0)), zy=iscale(s,g->sm); I d=isqrt(iadd(isqr(zx),isqr(zy)));
      if(dn_add(d.lo,-g->rho)>=g->cmax){ *canU=1; *sureL=1; return; }
      if(up_add(d.hi,g->rho)<g->cmin){ *canU=0; *sureL=0; return; } }
    I can=ip(0.0), sure=ip(0.0), tot=ip(0.0); double es=up_div(S->eta,(double)ns);
    for(int p=0;p<ns;p++){ double a0= p==0? g->s0 : g->s0+(g->s1-g->s0)*p/ns, a1= p==ns-1? g->s1 : g->s0+(g->s1-g->s0)*(p+1)/ns, am=0.5*(a0+a1);
        double rho=up_add(fmax(up_add(a1,-am),up_add(am,-a0)),up_mul(a1,es)); I wr=isub(isqr(ip(a1)),isqr(ip(a0)));
        for(int xq=0;xq<nx;xq++){ double y0= xq==0? S->x0 : S->x0+(S->x1-S->x0)*xq/nx, y1= xq==nx-1? S->x1 : S->x0+(S->x1-S->x0)*(xq+1)/nx;
            I w=imul(wr,isub(ip(y1),ip(y0))); double cmn=i_c(y1,a0).lo, cmx=i_c(y0,a1).hi;
            for(int q=0;q<ns;q++){ trig(S,(long)2*(kap*ns+q)+1,&c,&s); I zx=isub(iscale(c,am),ip(1.0)), zy=iscale(s,am); I d=isqrt(iadd(isqr(zx),isqr(zy)));
                tot=iadd(tot,w);
                if(!(up_add(d.hi,rho)<cmn)) can=iadd(can,w);
                if(dn_add(d.lo,-rho)>=cmx) sure=iadd(sure,w); } } }
    double u=up_div(can.hi,tot.lo), l=dn_div(sure.lo,tot.hi); *canU= u>1? 1:u; *sureL= l<0? 0:l; }

/* share of the sub-boxes of (cell a x cell b x slice) on which |z_a - z_b| >= max(c_a, c_b) can hold (up) or surely holds (lo);
   cell a has the direction 0, cell b the direction 2 pi dj / N */
static void pair_share(const Slice* S,int ra,int rb,int dj,double* canU,double* sureL){
    const Ring *A=&S->ring[ra], *Bq=&S->ring[rb]; int ns=S->nsub, nx=S->nxs; I c,s; trig(S,(long)2*dj*ns,&c,&s);
    { I zx=isub(iscale(c,Bq->sm),ip(A->sm)), zy=iscale(s,Bq->sm); I d=isqrt(iadd(isqr(zx),isqr(zy))); double rr=up_add(A->rho,Bq->rho);
      if(dn_add(d.lo,-rr)>=fmax(A->cmax,Bq->cmax)){ *canU=1; *sureL=1; return; }
      if(up_add(d.hi,rr)<fmax(A->cmin,Bq->cmin)){ *canU=0; *sureL=0; return; } }
    double es=up_div(S->eta,(double)ns); I can=ip(0.0), sure=ip(0.0), tot=ip(0.0);
    double a0[16],a1[16],am[16],arho[16],b0[16],b1[16],bm[16],brho[16]; I aw[16],bw[16];
    for(int p=0;p<ns;p++){
        a0[p]= p==0? A->s0 : A->s0+(A->s1-A->s0)*p/ns; a1[p]= p==ns-1? A->s1 : A->s0+(A->s1-A->s0)*(p+1)/ns; am[p]=0.5*(a0[p]+a1[p]);
        arho[p]=up_add(fmax(up_add(a1[p],-am[p]),up_add(am[p],-a0[p])),up_mul(a1[p],es)); aw[p]=isub(isqr(ip(a1[p])),isqr(ip(a0[p])));
        b0[p]= p==0? Bq->s0 : Bq->s0+(Bq->s1-Bq->s0)*p/ns; b1[p]= p==ns-1? Bq->s1 : Bq->s0+(Bq->s1-Bq->s0)*(p+1)/ns; bm[p]=0.5*(b0[p]+b1[p]);
        brho[p]=up_add(fmax(up_add(b1[p],-bm[p]),up_add(bm[p],-b0[p])),up_mul(b1[p],es)); bw[p]=isub(isqr(ip(b1[p])),isqr(ip(b0[p]))); }
    I ac[16],as[16],bc[16],bs[16];
    for(int q=0;q<ns;q++){ trig(S,(long)(2*q+1-ns),&ac[q],&as[q]); trig(S,(long)2*dj*ns+(2*q+1-ns),&bc[q],&bs[q]); }
    for(int xq=0;xq<nx;xq++){ double y0= xq==0? S->x0 : S->x0+(S->x1-S->x0)*xq/nx, y1= xq==nx-1? S->x1 : S->x0+(S->x1-S->x0)*(xq+1)/nx; I wx=isub(ip(y1),ip(y0));
        for(int pa=0;pa<ns;pa++){ double camn=i_c(y1,a0[pa]).lo, camx=i_c(y0,a1[pa]).hi;
            for(int pb=0;pb<ns;pb++){ double cmn=fmax(camn,i_c(y1,b0[pb]).lo), cmx=fmax(camx,i_c(y0,b1[pb]).hi); double rr=up_add(arho[pa],brho[pb]);
                I w=imul(imul(aw[pa],bw[pb]),wx);
                double thr_s=up_add(cmx,rr); thr_s=up_mul(thr_s,thr_s); double tc_=dn_add(cmn,-rr); double thr_c= tc_>0? dn_mul(tc_,tc_) : -1.0;
                for(int qa=0;qa<ns;qa++){ I ax=iscale(ac[qa],am[pa]), ay=iscale(as[qa],am[pa]);
                    for(int qb=0;qb<ns;qb++){ I ex=isub(iscale(bc[qb],bm[pb]),ax), ey=isub(iscale(bs[qb],bm[pb]),ay); I d2=iadd(isqr(ex),isqr(ey));
                        tot=iadd(tot,w);
                        if(!(d2.hi<thr_c)) can=iadd(can,w);
                        if(d2.lo>=thr_s) sure=iadd(sure,w); } } } } }
    double u=up_div(can.hi,tot.lo), l=dn_div(sure.lo,tot.hi); *canU= u>1? 1:u; *sureL= l<0? 0:l; }

/* mean of lambda_ab = |B(z_a, c_a) n B(z_b, c_b) minus B0| over cell a x cell b x slice (measure s_a s_b ds dt dx), from nl x nl
   sub-cells of each cell and 2 sub-slices: on a sub-box lambda lies between the value for the inner discs of the two sub-cells
   and the value for their outer discs (it grows with both discs). */
static void pair_mean(const Slice* S,int ra,int rb,int dj,double* mlo,double* mhi){
    const Ring *A=&S->ring[ra], *Bq=&S->ring[rb]; int nl=S->nl, ns=S->nsub, nx=2; int f=ns/nl;      /* nl divides nsub: the trig table is used */
    double es=up_div(S->eta,(double)nl); I lo=ip(0.0), hi=ip(0.0), tot=ip(0.0);
    for(int xq=0;xq<nx;xq++){ double y0= xq==0? S->x0 : S->x0+(S->x1-S->x0)*xq/nx, y1= xq==nx-1? S->x1 : S->x0+(S->x1-S->x0)*(xq+1)/nx; I wx=isub(ip(y1),ip(y0));
        for(int pa=0;pa<nl;pa++){ double a0= pa==0? A->s0 : A->s0+(A->s1-A->s0)*pa/nl, a1= pa==nl-1? A->s1 : A->s0+(A->s1-A->s0)*(pa+1)/nl;
            double arI=dn_add(i_c(y1,a0).lo,-up_mul(a0,es)), arO=up_add(i_c(y0,a1).hi,up_mul(a1,es)); if(arI<0) arI=0; I wa=isub(isqr(ip(a1)),isqr(ip(a0)));
            for(int pb=0;pb<nl;pb++){ double b0= pb==0? Bq->s0 : Bq->s0+(Bq->s1-Bq->s0)*pb/nl, b1= pb==nl-1? Bq->s1 : Bq->s0+(Bq->s1-Bq->s0)*(pb+1)/nl;
                double brI=dn_add(i_c(y1,b0).lo,-up_mul(b0,es)), brO=up_add(i_c(y0,b1).hi,up_mul(b1,es)); if(brI<0) brI=0; I w=imul(imul(wa,isub(isqr(ip(b1)),isqr(ip(b0)))),wx);
                for(int qa=0;qa<nl;qa++){ I ca,sa; trig(S,(long)(2*qa+1-nl)*f,&ca,&sa);
                    for(int qb=0;qb<nl;qb++){ I cb,sb; trig(S,(long)2*dj*ns+(long)(2*qb+1-nl)*f,&cb,&sb); Disc X,Y; double e1,e2;
                        tot=iadd(tot,w);
                        mkdisc(a0,ca,sa,arI,&X,&e1); mkdisc(b0,cb,sb,brI,&Y,&e2); if(arI>e1 && brI>e2){ X.r=dn_add(arI,-e1); Y.r=dn_add(brI,-e2); lo=iadd(lo,imul(w,ip(lam_enc(&X,&Y).lo))); }
                        mkdisc(a1,ca,sa,arO,&X,&e1); mkdisc(b1,cb,sb,brO,&Y,&e2); X.r=up_add(arO,e1); Y.r=up_add(brO,e2); hi=iadd(hi,imul(w,ip(lam_enc(&X,&Y).hi))); } } } } }
    *mlo=dn_div(lo.lo,tot.hi); *mhi=up_div(hi.hi,tot.lo); }

/* need: 1 = rings and cells (k = 1), 2 = also the pair tables; nl: see Slice */
static void build_slice(Slice* S,double x0,double x1,double h,double g,int N,int nsub,int nxs,int need,int nl){
    memset(S,0,sizeof(*S)); S->nl=nl; if(nl && nsub%nl){ fprintf(stderr,"nl must divide nsub\n"); exit(1); } S->x0=x0; S->x1=x1; S->N=N; S->H=N/2; S->nsub=nsub; S->nxs=nxs; S->dx=isub(ip(x1),ip(x0));
    if(N%2 || nsub>16 || nsub<1){ fprintf(stderr,"bad N or nsub\n"); exit(1); }
    S->eta=up_div(IPI.hi,(double)N);
    S->b0d=i_b(x0).hi; S->b1d=i_b(x1).lo;
    { Disc E0={1.0,0.0,S->b0d}, E1={1.0,0.0,S->b1d}; S->D0=alpha_enc(&E0); S->D1=alpha_enc(&E1); }
    long M=2L*N*nsub; S->ntrig=(int)M; S->tc=malloc(M*sizeof(I)); S->ts=malloc(M*sizeof(I));
    #pragma omp parallel
    { iv_init();
      #pragma omp for
      for(long k=0;k<M;k++){ if(k<=M/2){ I a=idiv(imul(IPI,ip((double)k)),ip((double)N*nsub)); dcossin(a,&S->tc[k],&S->ts[k]); } }
      #pragma omp for
      for(long k=M/2+1;k<M;k++){ S->tc[k]=S->tc[M-k]; S->ts[k]=ineg(S->ts[M-k]); } }
    if(iv_fail){ fprintf(stderr,"trig table failed\n"); exit(1); }
    double* e; int nfull; int R=make_rings(x0,x1,h,g,&e,&nfull); S->R=R; S->Rfull=nfull; S->ring=calloc(R>0? R:1,sizeof(Ring));
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic,1)
      for(int r=0;r<R;r++){ Ring* q=&S->ring[r]; q->s0=e[r]; q->s1=e[r+1]; q->sm=0.5*(q->s0+q->s1); q->full= r<nfull;
        q->cmin=i_c(x1,q->s0).lo; q->cmax=i_c(x0,q->s1).hi;
        q->rI=dn_add(q->cmin,-up_mul(q->s0,S->eta)); if(q->rI<0) q->rI=0; q->rO=up_add(q->cmax,up_mul(q->s1,S->eta));
        q->rho=up_add(fmax(up_add(q->s1,-q->sm),up_add(q->sm,-q->s0)),up_mul(q->s1,S->eta));
        q->sq=isub(isqr(ip(q->s1)),isqr(ip(q->s0))); q->w=idiv(imul(q->sq,IPI),ip((double)N));
        Disc X={q->s0,0.0,q->rI}, Y={q->s1,0.0,q->rO}; q->aI=alpha_enc(&X); q->aO=alpha_enc(&Y);
        /* mean of alpha over ring x slice with the weight s: nA sub-rings, nA sub-slices */
        const int nA=8; I lo=ip(0.0), hi=ip(0.0), cnt=ip(0.0), tot=ip(0.0);
        for(int p=0;p<nA;p++){ double a0= p==0? q->s0 : q->s0+(q->s1-q->s0)*p/nA, a1= p==nA-1? q->s1 : q->s0+(q->s1-q->s0)*(p+1)/nA; I wr=isub(isqr(ip(a1)),isqr(ip(a0)));
            for(int xq=0;xq<nA;xq++){ double y0= xq==0? x0 : x0+(x1-x0)*xq/nA, y1= xq==nA-1? x1 : x0+(x1-x0)*(xq+1)/nA; I w=imul(wr,isub(ip(y1),ip(y0)));
                double cl=i_c(y1,a0).lo, ch=i_c(y0,a1).hi; if(cl<0) cl=0;
                Disc L={a0,0.0,cl}, U={a1,0.0,ch}; I al=alpha_enc(&L), au=alpha_enc(&U);
                lo=iadd(lo,imul(w,ip(al.lo))); hi=iadd(hi,imul(w,ip(au.hi))); tot=iadd(tot,w);
                if(a0<i_m(y1).hi) cnt=iadd(cnt,w); } }
        q->ab_lo=dn_div(lo.lo,tot.hi); q->ab_hi=up_div(hi.hi,tot.lo);
        if(q->ab_lo<q->aI.lo) q->ab_lo=q->aI.lo; if(q->ab_hi>q->aO.hi) q->ab_hi=q->aO.hi;
        if(q->full) q->top=1.0; else { double t=up_div(cnt.hi,tot.lo); q->top= t>1? 1:t; } } }
    free(e);
    int H=S->H; long nc=(long)R*H; if(nc<1) nc=1;
    S->dI_lo=malloc(nc*sizeof(double)); S->dO_hi=malloc(nc*sizeof(double)); S->eU=malloc(nc*sizeof(double)); S->eS=malloc(nc*sizeof(double));
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic,16)
      for(long i=0;i<(long)R*H;i++){ int r=(int)(i/H), kap=(int)(i%H); const Ring* q=&S->ring[r]; I c,s; trig(S,(long)(2*kap+1)*nsub,&c,&s);
        Disc X,E0={1.0,0.0,S->b0d},E1={1.0,0.0,S->b1d}; double eps;
        mkdisc(q->s0,c,s,q->rI,&X,&eps); { I v=pad(lam_enc(&E0,&X),q->rI,eps); S->dI_lo[i]=v.lo; }
        mkdisc(q->s1,c,s,q->rO,&X,&eps); { I v=pad(lam_enc(&E1,&X),q->rO,eps); S->dO_hi[i]= v.hi<S->D1.hi? v.hi:S->D1.hi; }
        double cu,sl; cell_share(S,r,kap,&cu,&sl); S->eU[i]= cu<q->top? cu:q->top; S->eS[i]= q->full? sl:0.0; } }
    if(need<2) return;
    S->pbase=malloc((long)R*R*sizeof(long)); long np=0;
    for(int a=0;a<R;a++) for(int b=0;b<R;b++){ if(b>=a){ S->pbase[(long)a*R+b]=np; np+=H+1; } else S->pbase[(long)a*R+b]=-1; }
    S->npair=(int)np; if(np<1) np=1;
    S->lI_lo=malloc(np*sizeof(double)); S->lI_hi=malloc(np*sizeof(double)); S->lO_lo=malloc(np*sizeof(double)); S->lO_hi=malloc(np*sizeof(double));
    S->pU=malloc(np*sizeof(float)); S->pS=malloc(np*sizeof(float)); S->lb_lo=malloc(np*sizeof(double)); S->lb_hi=malloc(np*sizeof(double));
    #pragma omp parallel
    { iv_init();
      #pragma omp for schedule(dynamic,64)
      for(long i=0;i<(long)R*R*(H+1);i++){ int a=(int)(i/((long)R*(H+1))), b=(int)((i/(H+1))%R), dj=(int)(i%(H+1)); if(b<a) continue;
        long t=S->pbase[(long)a*R+b]+dj; const Ring *A=&S->ring[a], *Bq=&S->ring[b]; I c,s; trig(S,(long)2*dj*nsub,&c,&s); double eps; Disc X,Y;
        X.x=A->s0; X.y=0; X.r=A->rI; mkdisc(Bq->s0,c,s,Bq->rI,&Y,&eps); { I v=pad(lam_enc(&X,&Y),Bq->rI,eps); S->lI_lo[t]=v.lo; S->lI_hi[t]=v.hi; }
        X.x=A->s1; X.y=0; X.r=A->rO; mkdisc(Bq->s1,c,s,Bq->rO,&Y,&eps); { I v=pad(lam_enc(&X,&Y),Bq->rO,eps); S->lO_lo[t]=v.lo; S->lO_hi[t]=v.hi; }
        double cu,sl; pair_share(S,a,b,dj,&cu,&sl);
        float fu=(float)cu; if((double)fu<cu) fu=nextafterf(fu,2.0f); if(fu>1.0f) fu=1.0f;
        float fl=(float)sl; if((double)fl>sl) fl=nextafterf(fl,-1.0f); if(fl<0.0f) fl=0.0f;
        S->pU[t]=fu; S->pS[t]=fl;
        S->lb_lo[t]=S->lI_lo[t]; S->lb_hi[t]=S->lO_hi[t];
        if(nl>0 && S->lO_hi[t]>0 && fu>0){ double ml,mh; pair_mean(S,a,b,dj,&ml,&mh); if(ml>S->lb_lo[t]) S->lb_lo[t]=ml; if(mh<S->lb_hi[t]) S->lb_hi[t]=mh; } } }
}


/* cells: number = 2 (r H + kappa) + h; h = 0: direction (2 kappa + 1) pi/N; h = 1: the mirror cell, direction -(2 kappa + 1) pi/N.
   dj = the number of sectors between the directions of two cells (0 .. N/2) */
static inline int dj_of(int N,int ka,int ha,int kb,int hb){ int d= ha==hb? (ka>kb? ka-kb:kb-ka) : ka+kb+1; return d<=N-d? d:N-d; }

/* ---------- the bounds of single boxes (Lemmas 9, 10, 11) ---------- */
typedef struct { double ulo,uhi,dlo,dhi,f,G,v; } Box;
/* Lemma 11 (upper) with Lemma 9: mean of [Omega] psi_k <= min( f P, B2 - (1 - f) psi_k(uhi, dlo) ),  B2 = P - sigma max(0, G),
   P = psi_k(ulo, dhi), sigma = (P - psi_k(uhi, dhi))/(uhi - ulo) from below, G <= mean of (u - ulo). */
static inline double upper_box(int k,double ulo,double uhi,double dlo,double dhi,double f,double G){
    double P=psi_up(k,ulo,dhi), B2=P;
    if(G>0 && uhi>ulo){ double num=dn_add(psi_lo(k,ulo,dhi),-psi_up(k,uhi,dhi)); if(num>0){ double sg=dn_div(num,up_add(uhi,-ulo)); B2=up_add(P,-dn_mul(sg,G)); } }
    double v;
    if(f>=1) v=B2; else { double v1=up_mul(f,P), v2=up_add(B2,-dn_mul(dn_add(1.0,-f),psi_lo(k,uhi,dlo))); v= v1<v2? v1:v2; }
    return v>0? v:0.0; }
/* k = 1, cell (r, kap) */
static inline double box1(const Slice* S,int r,int kap,Box* o){ const Ring* q=&S->ring[r]; long i=(long)r*S->H+kap; Box b;
    b.f=S->eU[i]; b.ulo=q->aI.lo; b.uhi=q->aO.hi; b.G=dn_add(q->ab_lo,-b.ulo);
    b.dhi=up_add(S->D0.hi,-S->dI_lo[i]); if(b.dhi<0) b.dhi=0; b.dlo=dn_add(S->D1.lo,-S->dO_hi[i]); if(b.dlo<0) b.dlo=0;
    b.v= b.f>0? upper_box(1,b.ulo,b.uhi,b.dlo,b.dhi,b.f,b.G) : 0.0; if(o) *o=b; return b.v; }
/* k = 2 (lower bound, Lemmas 10 and 11), cells (ra, ka, ha) and (rb, kb, hb), ra <= rb */
static inline double box2(const Slice* S,int ra,int ka,int ha,int rb,int kb,int hb,Box* o){ const Ring *A=&S->ring[ra], *Bq=&S->ring[rb]; int H=S->H;
    long ia=(long)ra*H+ka, ib=(long)rb*H+kb, t=S->pbase[(long)ra*S->R+rb]+dj_of(S->N,ka,ha,kb,hb); Box b; b.v=0; b.ulo=b.uhi=b.dlo=b.dhi=b.G=0;
    b.f=dn_add(dn_add(dn_add(S->eS[ia],S->eS[ib]),(double)S->pS[t]),-2.0); if(b.f<0) b.f=0;
    if(!A->full || !Bq->full) b.f=0;
    if(b.f>0){
        b.dlo=dn_add(dn_add(S->D1.lo,-S->dO_hi[ia]),-S->dO_hi[ib]); if(b.dlo<0) b.dlo=0;
        b.uhi=up_add(up_add(A->aO.hi,Bq->aO.hi),-S->lO_lo[t]);
        double ub=up_add(up_add(A->ab_hi,Bq->ab_hi),-S->lb_lo[t]); if(ub>b.uhi) ub=b.uhi; b.G=ub;
        double v=psi_lo(2,ub,b.dlo);
        if(b.f<1){ b.ulo=dn_add(dn_add(A->aI.lo,Bq->aI.lo),-S->lI_hi[t]); double am=fmax(A->aI.lo,Bq->aI.lo); if(b.ulo<am) b.ulo=am;
            double dI= S->dI_lo[ia]>S->dI_lo[ib]? S->dI_lo[ia]:S->dI_lo[ib]; b.dhi=up_add(S->D0.hi,-dI); if(b.dhi<0) b.dhi=0;
            double v2=dn_add(v,-up_mul(up_add(1.0,-b.f),psi_up(2,b.ulo,b.dhi))), v1=dn_mul(b.f,psi_lo(2,b.uhi,b.dlo)); v= v1>v2? v1:v2; }
        b.v= v>0? v:0.0; if(count_mode) b.v=1.0; }
    if(o) *o=b; return b.v; }
/* k = 3 (upper bound), cells a = (ra, ka, ha), b, c with ra <= rb <= rc */
static inline double box3(const Slice* S,int ra,int ka,int ha,int rb,int kb,int hb,int rc,int kc,int hc,Box* o){ const Ring *A=&S->ring[ra], *Bq=&S->ring[rb], *Cq=&S->ring[rc]; int H=S->H, N=S->N;
    long ia=(long)ra*H+ka, ib=(long)rb*H+kb, ic=(long)rc*H+kc;
    long tab=S->pbase[(long)ra*S->R+rb]+dj_of(N,ka,ha,kb,hb), tac=S->pbase[(long)ra*S->R+rc]+dj_of(N,ka,ha,kc,hc), tbc=S->pbase[(long)rb*S->R+rc]+dj_of(N,kb,hb,kc,hc); Box b;
    b.f=S->eU[ia]; if(S->eU[ib]<b.f) b.f=S->eU[ib]; if(S->eU[ic]<b.f) b.f=S->eU[ic];
    if(S->pU[tab]<b.f) b.f=S->pU[tab]; if(S->pU[tac]<b.f) b.f=S->pU[tac]; if(S->pU[tbc]<b.f) b.f=S->pU[tbc];
    /* u from below: the three inner areas minus the three lenses (the triple overlap is left out); never below the union of two */
    double sI=dn_add(dn_add(A->aI.lo,Bq->aI.lo),Cq->aI.lo);
    b.ulo=dn_add(sI,-up_add(up_add(S->lI_hi[tab],S->lI_hi[tac]),S->lI_hi[tbc]));
    double u1=dn_add(dn_add(A->aI.lo,Bq->aI.lo),-S->lI_hi[tab]), u2=dn_add(dn_add(A->aI.lo,Cq->aI.lo),-S->lI_hi[tac]), u3=dn_add(dn_add(Bq->aI.lo,Cq->aI.lo),-S->lI_hi[tbc]);
    if(b.ulo<u1) b.ulo=u1; if(b.ulo<u2) b.ulo=u2; if(b.ulo<u3) b.ulo=u3;
    /* u from above: outer areas minus the lenses plus the triple overlap, which is at most the smallest lens */
    double lmin=S->lO_hi[tab]; if(S->lO_hi[tac]<lmin) lmin=S->lO_hi[tac]; if(S->lO_hi[tbc]<lmin) lmin=S->lO_hi[tbc];
    b.uhi=up_add(up_add(up_add(up_add(A->aO.hi,Bq->aO.hi),Cq->aO.hi),-dn_add(dn_add(S->lO_lo[tab],S->lO_lo[tac]),S->lO_lo[tbc])),lmin);
    /* mean of u >= sum of the means of alpha - sum of the means of lambda (the triple overlap is >= 0) */
    b.G=dn_add(dn_add(dn_add(dn_add(A->ab_lo,Bq->ab_lo),Cq->ab_lo),-up_add(up_add(S->lb_hi[tab],S->lb_hi[tac]),S->lb_hi[tbc])),-b.ulo);
    double dI=S->dI_lo[ia]; if(S->dI_lo[ib]>dI) dI=S->dI_lo[ib]; if(S->dI_lo[ic]>dI) dI=S->dI_lo[ic];
    b.dhi=up_add(S->D0.hi,-dI); if(b.dhi<0) b.dhi=0;
    b.dlo=dn_add(S->D1.lo,-up_add(up_add(S->dO_hi[ia],S->dO_hi[ib]),S->dO_hi[ic])); if(b.dlo<0) b.dlo=0;
    b.v= b.f>0? upper_box(3,b.ulo,b.uhi,b.dlo,b.dhi,b.f,b.G) : 0.0; if(count_mode) b.v= b.f>0? 1.0:0.0; if(o) *o=b; return b.v; }

/* ---------- A: upper bound of the integral of m_1 over the slice ---------- */
static double do_A(const Slice* S,long* nbox){ int R=S->R, H=S->H; double acc=0; long nb=0;
    #pragma omp parallel
    { iv_init(); double a=0; long n=0;
      #pragma omp for schedule(dynamic,1) nowait
      for(int r=0;r<R;r++){ double ra=0;
        for(int k=0;k<H;k++){ if(S->eU[(long)r*H+k]<=0) continue; n++; ra=up_add(ra,box1(S,r,k,NULL)); }
        a=up_add(a,up_mul(ra,S->ring[r].w.hi)); }
      #pragma omp critical
      { acc=up_add(acc,a); nb+=n; } }
    *nbox=2*nb; I pf=i_pref4(1); return up_mul(up_mul(up_mul(acc,2.0),S->dx.hi),pf.hi); }

/* ---------- B: lower bound of the integral of m_2 over the slice (rings below m(x0) only) ----------
   unordered pairs of different cells {a, b}: a in the upper half and b after a in the numbering; factor 2 for the mirror
   pair, except when b is the mirror cell of a */
static double do_B(const Slice* S,long* nbox){ int R=S->Rfull, H=S->H, N=S->N; double acc=0; long nb=0;
    #pragma omp parallel
    { iv_init(); double accT=0; long n=0;
      #pragma omp for schedule(dynamic,8) nowait
      for(long ia=0;ia<(long)R*H;ia++){ int ra=(int)(ia/H), ka=(int)(ia%H); const Ring* A=&S->ring[ra]; double eSa=S->eS[ia]; if(eSa<=0) continue; double sa=0;
        for(int rb=ra;rb<R;rb++){ const Ring* Bq=&S->ring[rb]; long base=S->pbase[(long)ra*S->R+rb]; double sr=0;
            for(int hb=0;hb<2;hb++){ int kstart= rb>ra? 0 : (hb==0? ka+1 : ka);
                for(int kb=kstart;kb<H;kb++){ long ib=(long)rb*H+kb; if(S->eS[ib]<=0) continue;
                    if(S->pS[base+dj_of(N,ka,0,kb,hb)]<=0) continue;
                    double v=box2(S,ra,ka,0,rb,kb,hb,NULL); if(v<=0) continue;
                    n++; int mult= (rb==ra && hb==1 && kb==ka)? 1:2; sr=dn_add(sr,mult==2? dn_mul(2.0,v):v); } }
            sa=dn_add(sa,dn_mul(sr,Bq->w.lo)); }
        accT=dn_add(accT,dn_mul(sa,A->w.lo)); }
      #pragma omp critical
      { acc=dn_add(acc,accT); nb+=n; } }
    *nbox=nb; I pf=i_pref4(2); return dn_mul(dn_mul(acc,S->dx.lo),pf.lo); }

/* ---------- C: upper bound of the integral of m_3 over the slice ----------
   unordered triples of different cells, numbers a < b < c, a in the upper half (even number), factor 2 for the mirror triple;
   if b is the mirror cell of a, only c in the upper half (the triple with the mirror cell of c is its mirror image) */
static double do_C(const Slice* S,long* nbox){ int R=S->R, H=S->H, N=S->N;
    /* no two bad points in one cell: the pair (cell, cell) must be surely outside Omega */
    for(int r=0;r<R;r++) if(S->pU[S->pbase[(long)r*S->R+r]]>0){ fprintf(stderr,"C: ring %d: a cell may hold two bad points; take finer cells\n",r); exit(1); }
    long nidx=0; int* cr=malloc(((long)R*H+1)*sizeof(int)); int* ck=malloc(((long)R*H+1)*sizeof(int));
    for(long i=0;i<(long)R*H;i++) if(S->eU[i]>0){ cr[nidx]=(int)(i/H); ck[nidx]=(int)(i%H); nidx++; }
    long nact=2*nidx, W=(nact+63)/64; if(nact==0){ free(cr); free(ck); *nbox=0; return 0.0; }
    uint64_t* adj=calloc(nact*W,sizeof(uint64_t));
    #pragma omp parallel for schedule(dynamic,16)
    for(long a=0;a<nact;a++){ int ra=cr[a>>1], ka=ck[a>>1], ha=(int)(a&1);
        for(long b=a+1;b<nact;b++){ int rb=cr[b>>1], kb=ck[b>>1], hb=(int)(b&1); long t=S->pbase[(long)ra*S->R+rb]+dj_of(N,ka,ha,kb,hb);
            if(S->pU[t]>0) adj[a*W+(b>>6)]|=1ULL<<(b&63); } }
    double acc=0; long nb=0;
    #pragma omp parallel
    { iv_init(); double accT=0; long n=0;
      #pragma omp for schedule(dynamic,4) nowait
      for(long a=0;a<nact;a+=2){ int ra=cr[a>>1], ka=ck[a>>1]; const Ring* A=&S->ring[ra]; double sa=0;
        for(long b=a+1;b<nact;b++){ if(!(adj[a*W+(b>>6)]>>(b&63)&1)) continue;
            int rb=cr[b>>1], kb=ck[b>>1], hb=(int)(b&1); const Ring* Bq=&S->ring[rb]; int mp= (b==a+1); double sb=0;
            for(long c=b+1;c<nact;c++){ uint64_t wd=adj[a*W+(c>>6)]&adj[b*W+(c>>6)];
                if(!(wd>>(c&63)&1)){ if(wd>>(c&63)==0) c|=63; continue; }
                if(mp && (c&1)) continue;
                int rc=cr[c>>1], kc=ck[c>>1], hc=(int)(c&1);
                double v=box3(S,ra,ka,0,rb,kb,hb,rc,kc,hc,NULL); n++; sb=up_add(sb,up_mul(v,S->ring[rc].w.hi)); }
            sa=up_add(sa,up_mul(sb,up_mul(A->w.hi,Bq->w.hi))); }
        accT=up_add(accT,sa); }
      #pragma omp critical
      { acc=up_add(acc,accT); nb+=n; } }
    free(adj); free(cr); free(ck); *nbox=nb; I pf=i_pref4(3); return up_mul(up_mul(up_mul(acc,2.0),S->dx.hi),pf.hi); }

/* ---------- W: lower bound of the integral of w over [x0, x1], n sub-slices, |D(b)| at the upper end ---------- */
static double do_W(double x0,double x1,int n){ double acc=0;
    for(int q=0;q<n;q++){ double y0= q==0? x0 : x0+(x1-x0)*q/n, y1= q==n-1? x1 : x0+(x1-x0)*(q+1)/n; if(!(y1>y0)) continue;
        Disc E={1.0,0.0,i_b(y1).lo}; double D=alpha_enc(&E).lo; double t=dn_add(1.0,dn_div(D,IPI.hi)); double w=dn_mul(0.25,dn_add(1.0,-pw_hi(t,1)));
        if(w>0) acc=dn_add(acc,dn_mul(w,dn_add(y1,-y0))); }
    return acc; }

/* ---------- J_lo ---------- */
static inline I i_min(I a,I b){ return imin2(a,b); }
static inline I i_max(I a,I b){ return imax2(a,b); }
static void blossom_radii(double sg,double tau,I* Yz,I* rx,I* rz){ I s=ip(sg), t=ip(tau);
    *Yz=i_min(isub(idiv(iscale(s,37.0),ip(40.0)),idiv(ip(17.0),ip(40.0))),idiv(iscale(s,3.0),ip(4.0)));
    *rx=i_max(i_max(s,iadd(ip(1.0),iscale(t,2.0))),i_min(iadd(ip(2.0),iscale(t,4.0)),iadd(ip(1.0),idiv(iscale(t,40.0),ip(3.0)))));
    I w=iscale(iadd(*Yz,t),2.0); *rz=i_max(i_max(s,w),i_min(iscale(w,2.0),idiv(isub(iscale(w,20.0),iscale(s,17.0)),ip(3.0)))); }
/* cells: sigma from 1 to smax with width hs (1 + gs (sigma - 1)); tau from 0 to tmax with width ht (1 + gt tau), finer below 3/28;
   phi: nphi equal cells of [acos(1/(2 sigma_1)), pi] */
static double do_J(double hs,double gs,double smax,double ht,double gt,double tmax,int nphi,long* ncell){
    int ns=0,nt=0,cap=1<<16; double* se=malloc(cap*sizeof(double)); double* te=malloc(cap*sizeof(double)); const double Q=1048576.0;
    { double s=1.0; se[ns++]=s; while(s<smax && ns<cap-1){ double t=floor((s+hs*(1.0+gs*(s-1.0)))*Q+0.5)/Q; if(t<=s) t=s+1.0/Q; se[ns++]=t; s=t; } }
    { double s=0.0; te[nt++]=s; while(s<tmax && nt<cap-1){ double t=floor((s+ht*(1.0+gt*s))*Q+0.5)/Q; if(t<=s) t=s+1.0/Q; te[nt++]=t; s=t; } }
    double acc=0; long nc=0;
    #pragma omp parallel
    { iv_init(); double accT=0; long n=0;
      #pragma omp for schedule(dynamic,1) nowait
      for(int i=0;i<ns-1;i++){ double s0=se[i], s1=se[i+1]; double p0=dacos_pt(dn_div(1.0,up_mul(2.0,s1))).hi;     /* acos falls: the argument from below gives an upper bound */
        double p1=IPI.lo; if(!(p1>p0)) continue; double ssum=0;
        for(int jp=0;jp<nphi;jp++){ double f0= jp==0? p0 : p0+(p1-p0)*jp/nphi, f1= jp==nphi-1? p1 : p0+(p1-p0)*(jp+1)/nphi, fm=0.5*(f0+f1);
            double eta=fmax(up_add(f1,-fm),up_add(fm,-f0)); I c,s; dcossin(ip(fm),&c,&s); double wphi=dn_add(f1,-f0); if(!(wphi>0)) continue; double psum=0;
            for(int k=0;k<nt-1;k++){ double t0=te[k], t1=te[k+1]; I Yz,rx,rz; blossom_radii(s1,t1,&Yz,&rx,&rz);
                Disc D[3]; double eps; D[0].x=0; D[0].y=0; D[0].r=rx.hi; D[1].x=1; D[1].y=0; D[1].r=rx.hi;
                mkdisc(s1,c,s,0.0,&D[2],&eps); D[2].r=up_add(up_add(rz.hi,up_mul(s1,eta)),eps);
                iv_fail=0; I V=union_fast(D,3); if(iv_fail){ iv_fail=0;
                    #pragma omp atomic
                    nfail++;
                    continue; }
                double y=up_div(V.hi,IPI.lo); double g=pw_lo(y,2); psum=dn_add(psum,dn_mul(g,dn_add(t1,-t0))); n++; }
            ssum=dn_add(ssum,dn_mul(psum,wphi)); }
        accT=dn_add(accT,dn_mul(dn_mul(ssum,s0),dn_add(s1,-s0))); }
      #pragma omp critical
      { acc=dn_add(acc,accT); nc+=n; } }
    free(se); free(te); *ncell=nc; I pf=idiv(ip(3.0),iscale(IPI,2.0)); return dn_mul(acc,pf.lo); }

/* ---------- self check: the points of section 9 ---------- */
static void point_check(double x,int k,const double* st){ Disc Dm[5],Dp[5]; I b=i_b(x); int n=0;
    Dm[n]=B0; Dp[n]=B0; n++;
    for(int i=0;i<k;i++){ I c=i_c(x,st[2*i]); I cc,ss; dcossin(ip(st[2*i+1]),&cc,&ss); double eps; Disc X; mkdisc(st[2*i],cc,ss,0.0,&X,&eps);
        Dm[n]=X; Dm[n].r=dn_add(c.lo,-eps); Dp[n]=X; Dp[n].r=up_add(c.hi,eps); n++; }
    iv_fail=0; I U1=union_fast(Dm,n), U2=union_fast(Dp,n); I u={dn_add(U1.lo,-IPI.hi),up_add(U2.hi,-IPI.lo)};
    /* u + d = |B(e1, b) u B0 u discs| - pi */
    Dm[n].x=1; Dm[n].y=0; Dm[n].r=b.lo; Dp[n]=Dm[n]; Dp[n].r=b.hi; I T1=union_fast(Dm,n+1), T2=union_fast(Dp,n+1); I ud={dn_add(T1.lo,-IPI.hi),up_add(T2.hi,-IPI.lo)};
    double t1l=dn_add(1.0,dn_div(u.lo,IPI.hi)), t1h=up_add(1.0,up_div(u.hi,IPI.lo)), t2l=dn_add(1.0,dn_div(ud.lo,IPI.hi)), t2h=up_add(1.0,up_div(ud.hi,IPI.lo));
    double plo=dn_add(pw_lo(t1h,k+1),-pw_hi(t2l,k+1)), phi=up_add(pw_hi(t1l,k+1),-pw_lo(t2h,k+1));
    int in=1; for(int i=0;i<k;i++){ if(!(st[2*i]>=1 && st[2*i]<i_m(x).lo)) in=0; }
    fesetround(FE_TONEAREST);
    printf("x = %.6g, k = %d:",x,k); for(int i=0;i<k;i++) printf(" (%.4g, %.4g) c = %.10f",st[2*i],st[2*i+1],i_c(x,st[2*i]).lo);
    printf("\n   b = %.10f  u in [%.10f, %.10f]  u + d in [%.10f, %.10f]  psi_%d in [%.10e, %.10e]  fail %d  s < m(x): %s\n",b.lo,u.lo,u.hi,ud.lo,ud.hi,k,plo,phi,iv_fail,in? "yes":"no"); iv_init(); }
static void blossom_check(double sg,double ph,double tau){ I Yz,rx,rz; blossom_radii(sg,tau,&Yz,&rx,&rz); I c,s; dcossin(ip(ph),&c,&s);
    Disc Dm[3],Dp[3]; double eps; Dm[0].x=0; Dm[0].y=0; Dm[0].r=rx.lo; Dm[1].x=1; Dm[1].y=0; Dm[1].r=rx.lo; mkdisc(sg,c,s,0.0,&Dm[2],&eps); Dm[2].r=dn_add(rz.lo,-eps);
    memcpy(Dp,Dm,sizeof(Dm)); Dp[0].r=rx.hi; Dp[1].r=rx.hi; Dp[2].r=up_add(rz.hi,eps);
    iv_fail=0; I V1=union_fast(Dm,3), V2=union_fast(Dp,3); double glo=dn_mul(sg,pw_lo(up_div(V2.hi,IPI.lo),2)), ghi=up_mul(sg,pw_hi(dn_div(V1.lo,IPI.hi),2));
    int dom=(c.hi<dn_div(1.0,up_mul(2.0,sg))); fesetround(FE_TONEAREST);
    printf("blossom (%.4g, %.4g, %.4g): Yz %.10f  rho_x %.10f  rho_z %.10f  V3 in [%.10f, %.10f]  integrand in [%.10e, %.10e]  fail %d  in the domain: %s\n",
        sg,ph,tau,Yz.lo,rx.lo,rz.lo,V1.lo,V2.hi,glo,ghi,iv_fail,dom? "yes":"no"); iv_init(); }

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
/* a number given as p/q or as a decimal: the nearest double */
static double rd(const char* s){ const char* p=strchr(s,'/'); if(p) return atof(s)/atof(p+1); return atof(s); }

int main(int argc,char** argv){ iv_init();
    if(argc>=2 && !strcmp(argv[1],"points")){ /* the decimals are printed with rounding to nearest, the arithmetic rounds down */
        { double p[]={1.2,0.9}; point_check(0.3125,1,p); }
        { double p[]={1.2,0.9,1.5,-1.4}; point_check(0.3125,2,p); }
        { double p[]={1.2,0.9,1.5,-1.4,1.1,2.6}; point_check(0.3125,3,p); }
        { double p[]={1.05,1.1,1.3,-1.9,1.6,3.0}; point_check(0.45,3,p); }
        { double p[]={1.1,2.0,1.3,-2.0}; point_check(0.1,2,p); }
        blossom_check(1.2,2.0,0.1); blossom_check(2.0,1.5,0.5); blossom_check(1.05,3.0,0.02);
        return 0; }
    if(argc>=9 && !strcmp(argv[1],"J")){ long nc; double t=now(); double J=do_J(atof(argv[2]),atof(argv[3]),atof(argv[4]),atof(argv[5]),atof(argv[6]),atof(argv[7]),atoi(argv[8]),&nc);
        printf("J hs %s gs %s smax %s ht %s gt %s tmax %s nphi %s cells %ld fails %ld  J_lo %.10f %a  (%.1f s)\n",argv[2],argv[3],argv[4],argv[5],argv[6],argv[7],argv[8],nc,nfail,J,J,now()-t); return 0; }
    /* slice x0 x1 what h g N nsub nx : what = W, A, B or C; nx sub-slices of [x0, x1], each with its own rings */
    if(argc>=10 && !strcmp(argv[1],"slice")){ double x0=rd(argv[2]), x1=rd(argv[3]); char what=argv[4][0]; double h=atof(argv[5]), g=atof(argv[6]); int N=atoi(argv[7]), nsub=atoi(argv[8]), nx=atoi(argv[9]); int nl= argc>=11? atoi(argv[10]):0;
        double t=now(), tb=0; long nbox=0; int Rmax=0; double val=0;
        if(what=='W'){ val=do_W(x0,x1,nx); }
        else for(int q=0;q<nx;q++){ double y0= q==0? x0 : x0+(x1-x0)*q/nx, y1= q==nx-1? x1 : x0+(x1-x0)*(q+1)/nx; Slice S; long nb=0; double t1=now();
            build_slice(&S,y0,y1,h,g,N,nsub,2,what=='A'? 1:2,nl); tb+=now()-t1; if(S.R>Rmax) Rmax=S.R;
            double v= what=='A'? do_A(&S,&nb) : what=='B'? do_B(&S,&nb) : do_C(&S,&nb);
            val= what=='B'? dn_add(val,v) : up_add(val,v); nbox+=nb; free_slice(&S); }
        printf("SLICE %s %s %c h %s g %s N %d nsub %d nx %d nl %d rings %d boxes %ld fails %ld value %.12e %a  (%.1f s, tables %.1f s)\n",argv[2],argv[3],what,argv[5],argv[6],N,nsub,nx,nl,Rmax,nbox,nfail,val,val,now()-t,tb);
        return 0; }
    /* boxes x0 x1 h g N nsub nl seed count : random boxes with everything the bounds use, for the test against sampled points */
    if(argc>=11 && !strcmp(argv[1],"boxes")){ double x0=rd(argv[2]), x1=rd(argv[3]); Slice S; build_slice(&S,x0,x1,atof(argv[4]),atof(argv[5]),atoi(argv[6]),atoi(argv[7]),2,2,atoi(argv[8]));
        unsigned sd=(unsigned)atoi(argv[9]); int cnt=atoi(argv[10]); int H=S.H;
        printf("SL %.17g %.17g N %d R %d Rfull %d b0d %.17g b1d %.17g D0 %.17g %.17g D1 %.17g %.17g\n",x0,x1,S.N,S.R,S.Rfull,S.b0d,S.b1d,S.D0.lo,S.D0.hi,S.D1.lo,S.D1.hi);
        for(int r=0;r<S.R;r++){ Ring* q=&S.ring[r]; printf("RING %d %.17g %.17g full %d rI %.17g rO %.17g aI %.17g %.17g aO %.17g %.17g ab %.17g %.17g top %.17g w %.17g %.17g\n",r,q->s0,q->s1,q->full,q->rI,q->rO,q->aI.lo,q->aI.hi,q->aO.lo,q->aO.hi,q->ab_lo,q->ab_hi,q->top,q->w.lo,q->w.hi); }
        #define RND(n) ((int)((sd=sd*1103515245u+12345u)>>8)%(n))
        for(int it=0;it<cnt && S.R>0;it++){ int k=1+it%3; int r[3],kk[3],hh[3];
            for(int tries=0;tries<10000;tries++){ for(int i=0;i<k;i++){ r[i]=RND(S.R); kk[i]=RND(H); hh[i]=RND(2); }
                /* sort by the number, the first in the upper half, all different; mostly boxes that count */
                long id[3]; for(int i=0;i<k;i++) id[i]=2*((long)r[i]*H+kk[i])+hh[i];
                for(int i=0;i<k;i++) for(int j=i+1;j<k;j++) if(id[j]<id[i]){ long t=id[i]; id[i]=id[j]; id[j]=t; }
                int ok=1; for(int i=0;i+1<k;i++) if(id[i]==id[i+1]) ok=0; if(!ok) continue;
                id[0]&=~1L; if(k>1 && id[1]==id[0]) continue;
                for(int i=0;i<k;i++){ r[i]=(int)((id[i]>>1)/H); kk[i]=(int)((id[i]>>1)%H); hh[i]=(int)(id[i]&1); }
                Box b; if(k==1) box1(&S,r[0],kk[0],&b); else if(k==2) box2(&S,r[0],kk[0],0,r[1],kk[1],hh[1],&b); else box3(&S,r[0],kk[0],0,r[1],kk[1],hh[1],r[2],kk[2],hh[2],&b);
                if(it%2==0){ if(b.f<=0 && tries%50) continue; }
                else if(tries<5000){ /* every second box: one at the edge of Omega, chosen from the geometry alone (floats; only a choice) */
                    int edge=0;
                    for(int i=0;i<k;i++){ Ring* q=&S.ring[r[i]]; double th=(2*kk[i]+1)*3.14159265358979/S.N; double d=hypot(q->sm*cos(th)-1.0,q->sm*sin(th));
                        if(d>=q->cmin-q->rho && d<=q->cmax+q->rho) edge++; }
                    for(int i=0;i<k;i++) for(int j=i+1;j<k;j++){ Ring *q1=&S.ring[r[i]], *q2=&S.ring[r[j]]; double th=2*3.14159265358979*dj_of(S.N,kk[i],hh[i],kk[j],hh[j])/S.N;
                        double d=sqrt(q1->sm*q1->sm+q2->sm*q2->sm-2*q1->sm*q2->sm*cos(th)), rr=q1->rho+q2->rho;
                        if(d>=fmax(q1->cmin,q2->cmin)-rr && d<=fmax(q1->cmax,q2->cmax)+rr) edge++; }
                    if(edge<1) continue; }
                printf("BOX %d",k); for(int i=0;i<k;i++) printf(" %d %d %d",r[i],kk[i],hh[i]);
                printf(" ulo %.17g uhi %.17g dlo %.17g dhi %.17g f %.17g G %.17g v %.17g",b.ulo,b.uhi,b.dlo,b.dhi,b.f,b.G,b.v);
                for(int i=0;i<k;i++){ long ci=(long)r[i]*H+kk[i]; printf(" eU %.17g eS %.17g dI %.17g dO %.17g",S.eU[ci],S.eS[ci],S.dI_lo[ci],S.dO_hi[ci]); }
                for(int i=0;i<k;i++) for(int j=i+1;j<k;j++){ long t=S.pbase[(long)r[i]*S.R+r[j]]+dj_of(S.N,kk[i],hh[i],kk[j],hh[j]);
                    printf(" pU %.9g pS %.9g lI %.17g %.17g lO %.17g %.17g lb %.17g %.17g",(double)S.pU[t],(double)S.pS[t],S.lI_lo[t],S.lI_hi[t],S.lO_lo[t],S.lO_hi[t],S.lb_lo[t],S.lb_hi[t]); }
                printf("\n"); break; } }
        printf("FAILS %ld\n",nfail); return 0; }
    /* count x0 x1 h g N nsub : test of the loops. With the value 1 for every box that counts, the sums of B and C must be the
       sums of the products of the weights over all unordered pairs and triples of different cells, found here by plain loops
       over all cells of both halves (no mirror rule, no bit sets); and the cells must cover the rings and the circle. */
    if(argc>=8 && !strcmp(argv[1],"count")){ double x0=rd(argv[2]), x1=rd(argv[3]); Slice S; build_slice(&S,x0,x1,atof(argv[4]),atof(argv[5]),atoi(argv[6]),atoi(argv[7]),2,2,0);
        int H=S.H, R=S.R; long nc=2L*R*H; count_mode=1; long nb; I pf2=i_pref4(2), pf3=i_pref4(3);
        double cb=do_B(&S,&nb)/(S.dx.lo*pf2.lo), cc=do_C(&S,&nb)/(2.0*S.dx.hi*pf3.hi); double bb=0, bc=0, tw=0;
        for(int r=0;r<R;r++) tw+=S.ring[r].w.hi*S.N;
        #pragma omp parallel for schedule(dynamic,4) reduction(+:bb,bc)
        for(long a=0;a<nc;a++){ int ra=(int)((a>>1)/H), ka=(int)((a>>1)%H), ha=(int)(a&1);
            for(long b=a+1;b<nc;b++){ int rb=(int)((b>>1)/H), kb=(int)((b>>1)%H), hb=(int)(b&1);
                if(box2(&S,ra,ka,ha,rb,kb,hb,NULL)>0) bb+=S.ring[ra].w.lo*S.ring[rb].w.lo;
                for(long c=b+1;c<nc;c++){ int rc=(int)((c>>1)/H), kc=(int)((c>>1)%H), hc=(int)(c&1);
                    if(box3(&S,ra,ka,ha,rb,kb,hb,rc,kc,hc,NULL)>0) bc+=S.ring[ra].w.hi*S.ring[rb].w.hi*S.ring[rc].w.hi; } } }
        printf("COUNT %s %s h %s N %d rings %d cells %ld:  B loop %.12e plain %.12e ratio %.12f;  C loop %.12e plain %.12e ratio %.12f;  cells %.12f against pi (s_R^2 - 1) %.12f\n",
            argv[2],argv[3],argv[4],S.N,R,nc,cb,bb,cb/bb,2*cc,bc,2*cc/bc,tw,3.14159265358979323846*(S.ring[R-1].s1*S.ring[R-1].s1-1.0)); return 0; }
    fprintf(stderr,"usage: m113 points | J hs gs smax ht gt tmax nphi | slice x0 x1 W|A|B|C h g N nsub nx [nl] | boxes x0 x1 h g N nsub nl seed count\n"); return 1; }
