/* Certified bounds for the 3D Euclidean MST constant (see NOTE.md). Interval arithmetic, directed rounding.
   usage: d3cert lower NRBITS NU         (r-cells of width 2^-NRBITS on [0, 5/2], NU u-cells)
          d3cert upper NRBITS NQ NS ABITS (r-cells 2^-NRBITS on [0,5/2]; NQ x NQ cells (x,rho) in [0,1]^2;
                                          NS slices for probe volumes; A-bins of width 2^-ABITS)
   Build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o d3cert d3cert.c -lm */
#include "ivexp.h"
#include <string.h>
#include <omp.h>
#include <assert.h>
static int anyfail=0;   /* OR of the per-thread failure flags */
static I third(void){ return idiv(ip(1.0),ip(3.0)); }
/* omega = 4 pi / 3 */
static I omega(void){ return idiv(iscale(IPI,4.0),ip(3.0)); }

/* ---------------- lower bound ----------------
   kappa(r) >= max( (8 e^{-5 pi r^3/12} - 3)/5 , e^{-omega r^3} + 2 pi r^3 int_0^1 u^2 e^{-r^3 V(u)} du ),
   V(u) = pi (8/3 - (4+u)(2-u)^2/12) increasing on [0,1].  beta >= int_0^{5/2} kappa. */
static void lower(int nb,int NU){
    long NR=(long)(2.5*ldexp(1.0,nb)); double h=ldexp(1.0,-nb);
    /* V(u_k) upper bounds at the right ends u_k = k/NU, and (u_k^3 - u_{k-1}^3)/3 lower bounds */
    I *Vh=malloc(sizeof(I)*(NU+1)); I *wu=malloc(sizeof(I)*(NU+1));
    for(int k=1;k<=NU;k++){ I u=idiv(ip(k),ip(NU)), u0=idiv(ip(k-1),ip(NU));
        I br=isub(idiv(ip(8.0),ip(3.0)), idiv(imul(iadd(ip(4.0),u),isqr(isub(ip(2.0),u))),ip(12.0)));
        Vh[k]=imul(IPI,br); wu[k]=imul(isub(imul(u,isqr(u)),imul(u0,isqr(u0))),third()); }
    long n1=0,n2=0; int NT=omp_get_max_threads(); double *part=calloc(NT,sizeof(double));
    #pragma omp parallel reduction(+:n1,n2)
    { iv_init(); double tot_lo=0;
    #pragma omp for schedule(dynamic,64)
    for(long i=0;i<NR;i++){
        I r0=iscale(ip((double)i),h), r1=iscale(ip((double)(i+1)),h);     /* exact */
        I t0=imul(r0,isqr(r0)), t1=imul(r1,isqr(r1));
        I a1=idiv(imul(iscale(IPI,5.0),t1),ip(12.0));
        I f1=idiv(isub(iscale(iexpneg(a1),8.0),ip(3.0)),ip(5.0));
        I f2=iexpneg(imul(omega(),t1));
        I s=ip(0.0);
        for(int k=1;k<=NU;k++){ I e=iexpneg(imul(ip(t1.hi),Vh[k])); s=iadd(s,imul(e,wu[k])); }
        f2=iadd(f2, imul(imul(iscale(IPI,2.0),t0), s));
        double m=fmax(f1.lo,f2.lo); if(m<0) m=0; if(f1.lo>=f2.lo) n1++; else n2++;
        tot_lo+= dn_mul(m,h);    /* each thread sums lower bounds rounded down */
    }
    part[omp_get_thread_num()]=tot_lo;
    #pragma omp critical
    anyfail|=iv_fail; }
    double tot_lo=0; for(int i=0;i<NT;i++) tot_lo=dn_add(tot_lo,part[i]);
    printf("lower: NR=%ld (h=2^-%d) NU=%d  cells using lune bound %ld, cluster bound %ld\n",NR,nb,NU,n1,n2);
    printf("  CERTIFIED beta_MST(3) >= %.10f   (iv_fail=%d)\n",tot_lo,anyfail|iv_fail);
}

/* ---------------- upper bound ----------------
   kappa(r) <= e^{-t omega/2} [ e^{-t 2pi/3} + t int_R e^{-t V(x)} e^{-t |P(q)|} dq ],  t = r^3,
   V(x) = pi (x - x^3/3), |P(q)| = |B(q,1) n {x<0} \ H|, H = B(0,1) n {x<0}.
   beta <= int_0^{5/2} kappa + tail, tail <= (2 pi/(3 R^2)) e^{-c R^3} (R^3/c + 1/c^2), c = 5 pi/12, R = 5/2. */
/* lower bound for the area of disc(a) minus disc(b), centres at distance d (all exact doubles >= 0) */
static double darea_lo(double a,double b,double d){
    int saved=iv_fail; iv_fail=0;          /* local failure flag for the lens formula */
    double res;
    I A=ip(a),B=ip(b),D=ip(d); I pa2=imul(IPI,isqr(A));
    double lens_hi;
    I s=iadd(A,B);
    if(d>=s.hi) lens_hi=0;
    else { I dif=isub(B,A);
      if(d<=dif.lo) lens_hi=imul(IPI,isqr(A)).hi;                       /* disc a inside disc b */
      else { I dif2=isub(A,B);
        if(d<=dif2.lo) lens_hi=imul(IPI,isqr(B)).hi;                     /* disc b inside disc a */
        else if(d<=fmax(dif.hi,dif2.hi) || d<=0) lens_hi=imul(IPI,isqr(ip(fmin(a,b)))).hi;   /* undecided */
        else {
          I d2=isqr(D),a2=isqr(A),b2=isqr(B);
          I c1=idiv(isub(iadd(d2,a2),b2),imul(iscale(D,2.0),A)), c2=idiv(isub(iadd(d2,b2),a2),imul(iscale(D,2.0),B));
          I g=imul(imul(iadd(ineg(D),s),isub(iadd(D,A),B)),imul(iadd(isub(D,A),B),iadd(D,s)));
          if(g.lo<0) g.lo=0;
          I L=isub(iadd(imul(a2,iacos(c1)),imul(b2,iacos(c2))), iscale(isqrt(g),0.5));
          double cap=imul(IPI,isqr(ip(fmin(a,b)))).hi;
          lens_hi=fmin(L.hi,cap);
          if(iv_fail){ lens_hi=cap; }       /* undecided branch: fall back to the cap (conservative) */
        } } }
    res=pa2.lo-lens_hi; iv_fail=saved; return res>0? res:0;
}
/* lower bound of |P(q)| for q = (x, rho): integral over s in [x-1, 0] of area(disc a(s) \ disc b(s)),
   a(s) = sqrt(1-(s-x)^2) increasing in s, b(s) = sqrt(1-s^2) increasing in s (s <= 0). */
static double probe_lo(double x,double rho,int NS){
    double s0=up_add(x,-1.0);  /* >= x-1 : integrate over a subset */
    if(s0>=0) return 0;
    double tot=0, w=dn_div(-s0,(double)NS);
    for(int i=0;i<NS;i++){
        double sa=dn_add(s0, dn_mul((double)i,w)), sb=(i==NS-1)? 0.0 : dn_add(s0, dn_mul((double)(i+1),w));
        if(sb<=sa) continue;
        double width=dn_add(sb,-sa);
        I da=isub(ip(sa),ip(x)); I aa=isqrt(isub(ip(1.0),isqr(da)));      /* a(sa), lower end used */
        I bb=isqrt(isub(ip(1.0),isqr(ip(sb))));                           /* b(sb), upper end used */
        double ar=darea_lo(aa.lo<0?0:aa.lo, bb.hi, rho);
        tot+=dn_mul(width,ar);
    }
    return tot;
}
static int NSUB=16;
static void upper(int nb,int NQ,int NS,int abits){
    assert(NQ>0 && (NQ&(NQ-1))==0 && NQ<=65536);   /* cell coordinates i/NQ must be exact doubles */
    long NR=(long)(2.5*ldexp(1.0,nb)); double h=ldexp(1.0,-nb), dq=1.0/NQ, da=ldexp(1.0,-abits);
    int NB=(int)(8.0/da)+2; double *bin=calloc(NB,sizeof(double));   /* volume (upper) per A-bin */
    long ncell=0;
    #pragma omp parallel reduction(+:ncell)
    { iv_init(); double *loc=calloc(NB,sizeof(double));
    #pragma omp for schedule(dynamic,4)
    for(int ix=0;ix<NQ;ix++) for(int ip_=0;ip_<NQ;ip_++){
        double x0=ix*dq, x1=(ix+1)*dq, p0=ip_*dq, p1=(ip_+1)*dq;        /* exact (NQ power of 2) */
        if(dn_add(dn_mul(x0,x0),dn_mul(p0,p0))>=1.0) continue;          /* cell outside the closed unit ball */
        ncell++;
        double xc=(x0+x1)/2, pc=(p0+p1)/2, delta=up_mul(dq,0.7071067811865476+1e-15); /* half-diagonal >= sqrt2 dq/2 */
        /* two valid lower bounds for |P| on the cell: Lipschitz (constant pi) from the centre, and monotonicity
           (|P| is nonincreasing in x and nondecreasing in rho) at the corner (x1, rho0) */
        double P=probe_lo(xc,pc,NS);
        double PL=up_mul(IPI.hi,delta); double Pq=dn_add(P,-PL); if(Pq<0) Pq=0;
        double Pc=probe_lo(x1,p0,NS); if(Pc>Pq) Pq=Pc;
        /* split the x-range of the cell into NSUB sub-cells for V(x) (|P| bound is valid on the whole cell) */
        for(int sb=0;sb<NSUB;sb++){
          double xs0=x0+sb*(dq/NSUB);                                   /* exact: dq/NSUB power of two */
          if(dn_add(dn_mul(xs0,xs0),dn_mul(p0,p0))>=1.0) continue;
          I XS=ip(xs0); I VS=imul(IPI,isub(XS,imul(imul(XS,isqr(XS)),third())));   /* pi (x - x^3/3) */
          double A=dn_add(VS.lo,Pq);
          /* volume inside R: <= pi (min(p1^2, 1-xs0^2) - p0^2) dq/NSUB */
          I top=isqr(ip(p1)); I cap=isub(ip(1.0),isqr(XS)); double tp= top.hi<cap.hi? top.hi : cap.hi;
          double vol=imul(imul(IPI,isub(ip(tp),isqr(ip(p0)))),ip(dq/NSUB)).hi;
          if(vol<=0) continue;
          int k=(int)floor(A/da); if(k>=NB) k=NB-1;
          loc[k]=up_add(loc[k],vol);
        }
    }
    #pragma omp critical
    { for(int k=0;k<NB;k++) bin[k]=up_add(bin[k],loc[k]); anyfail|=iv_fail; }
    free(loc); }
    int NT=omp_get_max_threads(); double *part=calloc(NT,sizeof(double));
    #pragma omp parallel
    { iv_init(); double tot_hi=0;
    #pragma omp for schedule(dynamic,256)
    for(long i=0;i<NR;i++){
        I r0=iscale(ip((double)i),h), r1=iscale(ip((double)(i+1)),h);
        double t0=imul(r0,isqr(r0)).lo, t1=imul(r1,isqr(r1)).hi;
        /* sum_k bin[k] e^{-t0 k da}: e^{-t0 k da} = q^k, q = upper(e^{-t0 da}) */
        double q=iexpneg(ip(dn_mul(t0,da))).hi, pw=1.0, S=0;
        for(int k=0;k<NB;k++){ if(bin[k]>0) S=up_add(S,up_mul(bin[k],pw)); pw=up_mul(pw,q); }
        I tw=imul(ip(t0),imul(IPI,idiv(ip(2.0),ip(3.0))));            /* t0 * 2pi/3 */
        double e1=iexpneg(tw).hi;                                     /* e^{-t0 omega/2} = e^{-t0 2pi/3} too */
        double W=up_add(e1, up_mul(t1,S));
        double F=up_mul(e1,W);
        tot_hi=up_add(tot_hi, up_mul(F,h));
    }
    part[omp_get_thread_num()]=tot_hi;
    #pragma omp critical
    anyfail|=iv_fail; }
    double tot_hi=0; for(int i=0;i<NT;i++) tot_hi=up_add(tot_hi,part[i]);
    /* tail beyond R = 5/2 */
    I R=ip(2.5), R3=imul(R,isqr(R)), c=idiv(iscale(IPI,5.0),ip(12.0));
    I tail=imul(idiv(iscale(IPI,2.0),imul(ip(3.0),isqr(R))), imul(iexpneg(imul(c,R3)), iadd(idiv(R3,c),idiv(ip(1.0),isqr(c)))));
    printf("upper: NR=%ld (h=2^-%d) NQ=%d (cells used %ld) NS=%d A-bin 2^-%d\n",NR,nb,NQ,ncell,NS,abits);
    printf("  integral part <= %.10f, tail <= %.3e\n",tot_hi,tail.hi);
    printf("  CERTIFIED beta_MST(3) <= %.10f   (iv_fail=%d)\n",up_add(tot_hi,tail.hi),anyfail|iv_fail);
}
int main(int argc,char**argv){
    iv_init();
    if(argc>=4 && !strcmp(argv[1],"lower")) lower(atoi(argv[2]),atoi(argv[3]));
    else if(argc>=6 && !strcmp(argv[1],"upper")) upper(atoi(argv[2]),atoi(argv[3]),atoi(argv[4]),atoi(argv[5]));
    else { fprintf(stderr,"usage: see header\n"); return 1; }
    return 0;
}
