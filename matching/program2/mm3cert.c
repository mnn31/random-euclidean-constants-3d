/* Independent certificate for the 3D matching lower bound of the charge-at-the-other-endpoint method
   (formula (2) and Proposition 2 of the NOTE), written from the NOTE text only.
     beta >= E R/2 + (1/2) int_0^a Lambda(x) dx,
     Lambda(x) = [ g1(0) - g1(B) - 4 pi int_1^m s^2 J (g4(A) - g4(A+B)) ds ]_+ ,
     g_k(v) = K Gamma(k/3+1) (K+v)^{-(k+3)/3},  K = 4 pi/3.
   Cell bounds by monotonicity (CHECK.md section 3); interval arithmetic with directed rounding (iv.h).
   usage: mm3cert LOG2NX NS      (a = 3/4; NX = 2^LOG2NX x-cells; NS s-cells per x-cell)
   Build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o mm3cert mm3cert.c -lm */
#include "iv.h"
#include <omp.h>
static I KK, G43, G73;
static int anyfail=0;
static I icbrt_pt(double x){ /* x > 0 */
    fesetround(FE_TONEAREST); double c=cbrt(x); fesetround(FE_DOWNWARD);
    I r={c,c};
    for(int k=0;k<64;k++){ r.lo=nextafter(r.lo,0); r.hi=nextafter(r.hi,INFINITY);
        I l3=imul(ip(r.lo),isqr(ip(r.lo))), h3=imul(ip(r.hi),isqr(ip(r.hi)));
        if(l3.hi<=x && h3.lo>=x) return r; }
    iv_fail=1; r.lo=0; r.hi=INFINITY; return r; }
static I icbrt(I x){ I r={icbrt_pt(x.lo).lo, icbrt_pt(x.hi).hi}; return r; }
/* g_k(v) for k = 1 (power -4/3) or k = 4 (power -7/3); v >= 0 interval */
static I g(int k,I v){ I w=iadd(KK,v); I c=icbrt(w);
    I p = (k==1)? imul(w,c) : imul(isqr(w),c);
    return imul(imul(KK,(k==1)?G43:G73), idiv(ip(1.0),p)); }
/* lens volume V(1, R2; d), partial overlap |1-R2| <= d <= 1+R2, d > 0 */
static I lens(I R2,I d){ I s=iadd(ip(1.0),R2);
    I t1=isqr(isub(s,d));
    I t2=isub(iadd(isqr(d),imul(iscale(d,2.0),s)), iscale(isqr(isub(ip(1.0),R2)),3.0));
    return idiv(imul(IPI,imul(t1,t2)), iscale(d,12.0)); }
/* |B(d e1, R2) \ B(0,1)| = K R2^3 - V(1,R2;d) */
static I outside(I R2,I d){ I v=isub(imul(KK,imul(R2,isqr(R2))), lens(R2,d)); if(v.lo<0) v.lo=0; return v; }
int main(int argc,char**argv){
    iv_init();
    int lx=atoi(argv[1]); long NX=1L<<lx; int NS=atoi(argv[2]);
    const double a=0.75;
    KK=idiv(iscale(IPI,4.0),ip(3.0));
    G43.lo=0.8929795115692491; G43.hi=0.8929795115692493;     /* Gamma(4/3), checked in arb */
    G73=imul(idiv(ip(4.0),ip(3.0)),G43);
    I g10=g(1,ip(0.0));                                        /* E R */
    int NT=omp_get_max_threads(); double *part=calloc(NT,sizeof(double)); long nbad=0;
    #pragma omp parallel reduction(+:nbad)
    { iv_init(); double loc=0;
    #pragma omp for schedule(dynamic,8)
    for(long i=0;i<NX;i++){
        double x0=a*(double)i/NX, x1=a*(double)(i+1)/NX;      /* exact: NX power of 2 */
        I A_=ip(a);
        I b0=isub(ip(1.0),idiv(ip(x0),A_)), b1=isub(ip(1.0),idiv(ip(x1),A_));   /* b decreasing in x */
        if(b1.lo<0) b1.lo=0;
        I Bhi=outside(ip(b0.hi),ip(1.0)), Blo=outside(ip(b1.lo),ip(1.0));       /* B increasing in b */
        I first=isub(g10, g(1,ip(Blo.lo)));                   /* g1(0)-g1(B) increasing in B: lower at B_lo */
        I m1=iadd(ip(1.0), idiv(ip(x1),isub(ip(1.0),A_)));   /* m increasing in x: range [1, m(x1)] */
        double mhi=m1.hi, S=0;                                 /* S: upper bound of int s^2 J (g4(A)-g4(A+B)) */
        double prev=1.0;
        for(int j=0;j<NS;j++){
            double s0=prev, s1=(j==NS-1)? mhi : dn_add(1.0, dn_mul(dn_add(mhi,-1.0),(double)(j+1)/NS));
            if(s1<=s0){ continue; }
            prev=s1;
            I S0=ip(s0);
            /* c = b + (s-1)/a; over the box c >= c_lo = b(x1) + (s0-1)/a */
            I clo=iadd(ip(b1.lo), idiv(isub(S0,ip(1.0)),A_)); double cl=clo.lo<0?0:clo.lo;
            /* need the partial-overlap range at (s0, c_lo): s0 - 1 <= c_lo <= s0 (true for s0 <= m(x1)) */
            double Alo;
            if(cl>s0 || cl < s0-1.0){ Alo=0; nbad++; }        /* fallback: A >= 0 */
            else { I Av=outside(ip(cl),S0); Alo=Av.lo<0?0:Av.lo; }
            /* g4(A)-g4(A+B): decreasing in A, increasing in B */
            I dif=isub(g(4,ip(Alo)), g(4,iadd(ip(Alo),ip(Bhi.hi))));
            double dh=dif.hi; if(dh<0) dh=0;
            /* J = (1+U)/2 <= 1, U = s/2 + (1-c^2)/(2s) */
            I one_m_c2=isub(ip(1.0),isqr(ip(cl)));
            double q = (one_m_c2.hi>=0)? idiv(ip(one_m_c2.hi),iscale(S0,2.0)).hi : idiv(ip(one_m_c2.hi),iscale(ip(s1),2.0)).hi;
            double U=up_add(up_mul(s1,0.5),q); double J=up_mul(up_add(1.0,U),0.5); if(J>1) J=1; if(J<0) J=0;
            double w=up_add(s1,-s0);
            S=up_add(S, up_mul(up_mul(up_mul(s1,s1),J), up_mul(dh,w)));
        }
        I lam=isub(first, imul(iscale(IPI,4.0),ip(S)));
        double L=lam.lo>0? lam.lo:0;
        loc=dn_add(loc, dn_mul(L, dn_add(x1,-x0)));
    }
    part[omp_get_thread_num()]=loc;
    #pragma omp critical
    anyfail|=iv_fail; }
    double tot=0; for(int i=0;i<NT;i++) tot=dn_add(tot,part[i]);
    I res=iadd(iscale(g10,0.5), ip(dn_mul(tot,0.5)));
    printf("a = 3/4, NX = 2^%d, NS = %d, fallback boxes %ld\n",lx,NS,nbad);
    printf("E R/2 in [%.15f, %.15f]\n",iscale(g10,0.5).lo,iscale(g10,0.5).hi);
    printf("int_0^a Lambda >= %.12f\n",tot);
    printf("CERTIFIED beta_MM(3) >= %.10f   (iv_fail=%d)\n",res.lo,anyfail|iv_fail);
    return 0; }
