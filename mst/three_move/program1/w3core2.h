/* w3core2.h: w3core.h with three changes (the file w3core.h is the program of the run at cell side 1/8 and is kept as it was):
   (1) the states of the atoms are handed down from a box to its parts (same results, less work);
   (2) share bounds of several atoms are computed only when needed (same results);
   (3) cut leaves: bound with first moments, leaf_cut (larger results).
   certified lower bound of the gain of the third search move (W3_LEMMA.md), and of the second move
   (rule W) with the same machinery as a test. Facts and proofs: W3_CERT.md. Double precision, round to nearest,
   no contraction, explicit margins; the guard below is run at the start.

   Coordinates p = (x_q, rho_q, x2, y2, z2, x3, y3, z3); cells are cubes of side HC on the lattice k HC.
   Lattice index i stands for the coordinate i HC/2: cell corners are even, cell centres odd.

   Gain_3 = 4 pi Int_Dom rho_q [G(A3) - G(A3 + L3)] dp,   G(c) = Int_0^{5/2} r^9 exp(-c r^3) dr,
   A3 = |C0 u C1 u C2|,  C0 = B(0) n {p1 < m1},  C1 = B(q) n {p1 < m2},  C2 = B(q2) n {p1 < x3},
        m2 = max(x2, x3), m1 = max(x_q, m2),
   L3 = cap(x3) - |B(q3) n {p1 < 0} n (B(0) u B(q) u B(q2))|,
   and the program uses, on every leaf of every cell,
   A3 <= E - (two of a1, a2, a3),   E = |C0| + |C1| + |C2|,
        a1 = |B(0) n B(q) n {p1 <= x_j}| (j = 2 or 3),  a2 = |B(0) n B(q2) n {p1 <= x3}|,  a3 = |B(q) n B(q2) n {p1 <= x3}|,
   L3 >= cap(x3) - u1 - u2 - u3 + t1 + t2,
        u1 = |B(0) n B(q3)^-|, u2 = |B(q) n B(q3)^-|, u3 = |B(q2) n B(q3)^-|,
        t1 = |B(0) n B(q) n B(q3)^-|, t2 = |B(0) n B(q2) n B(q3)^-|        (X^- = X n {p1 <= 0}). */
#ifndef W3CORE_H
#define W3CORE_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <float.h>
#include <fenv.h>
#include <math.h>
#include <omp.h>
#include "w3prim.h"

static int MOVES=3,ND=8;
static double HC,UH;                 /* cell side, half of it */
static int N1;                       /* cells per unit length: ceil(1/HC) */
static int V2M=300,V3S=64,V3Y=64;    /* panels of the two-ball table, slices and chords of the triple tables */
static int DEPTH=8;                  /* splits of a mixed box */
static double THR=0;                 /* half-cells whose largest possible density is below THR are skipped */
static int USE_TV=1;                 /* use the triple of the void */

/* ---------------------------------------------------------------- guard */
static int guard(void){
    int bad=0;
    if(fegetround()!=FE_TONEAREST){ printf("guard: rounding mode is not to nearest\n"); bad=1; }
#ifdef FLT_EVAL_METHOD
    if(FLT_EVAL_METHOD!=0){ printf("guard: FLT_EVAL_METHOD is not 0\n"); bad=1; }
#endif
    { volatile double a=1+ldexp(1,-27),b=1-ldexp(1,-27),c=a*b; volatile double d=c-1; if(d!=0){ printf("guard: products are contracted\n"); bad=1; } }
    { volatile double x=2; double s=sqrt(x); if(s!=1.4142135623730951){ printf("guard: sqrt\n"); bad=1; } }
    { volatile double x=2; if(fabs(cbrt(x)-1.2599210498948732)>3e-16||fabs(pow(x,-10.0/3)-0.09921256574801247)>1e-16||fabs(acos(0.5)-1.0471975511965979)>3e-16||fabs(sin(x)-0.9092974268256817)>2e-16){ printf("guard: libm\n"); bad=1; } }
    if(fabs(tgamma(7.0/3)-1.190639348758998)>1e-13||fabs(tgamma(10.0/3)-2.778158480437664)>1e-13||fabs(tgamma(13.0/3)-9.260528268125547)>1e-12||fabs(tgamma(16.0/3)-40.12895582854404)>1e-11){ printf("guard: gamma constants\n"); bad=1; }
    if(sizeof(float)!=4||sizeof(double)!=8){ printf("guard: sizes\n"); bad=1; }
    return bad;
}

/* ---------------------------------------------------------------- G
   G(c) = gamma(e, cT)/(3 c^e), G' = -gamma(e+1, cT)/(3 c^(e+1)), G'' = gamma(e+2, cT)/(3 c^(e+2)), T = 125/8,
   e = MOVES + 1/3. For c >= 2: Gamma(a) - tau_a <= gamma(a, cT) <= Gamma(a). */
static double GE,GM0_LO,GM0_UP,GM1,GM2_UP;
static void g_init(void){
    const double g73=1.190639348758998,g103=2.778158480437664,g133=9.260528268125547,g163=40.12895582854404;
    if(MOVES==2){ GE=7.0/3; GM0_LO=g73*(1-1e-14)-3e-12; GM0_UP=g73*(1+1e-14); GM1=g103; GM2_UP=g133*(1+1e-14); }
    else        { GE=10.0/3; GM0_LO=g103*(1-1e-14)-1e-10; GM0_UP=g103*(1+1e-14); GM1=g133; GM2_UP=g163*(1+1e-14); }
}
static inline double G_lo(double c){ return GM0_LO/3*pow(c,-GE)*(1-1e-13); }
static inline double G_up(double c){ return GM0_UP/3*pow(c,-GE)*(1+1e-13); }
static inline double Gp(double c){ return -GM1/3*pow(c,-(GE+1)); }                 /* nominal; error below 1e-10 for c >= 2 */
static inline double Gpp_up(double c){ return GM2_UP/3*pow(c,-(GE+2))*(1+1e-13); }

/* ---------------------------------------------------------------- tables (lazy, shared by the threads)
   JH[ia][ib][n4][is] : bounds of phi = V^(1/3), V = |B((ia UH, 0, 0)) n B((ib UH, d, 0)) n {p1 <= is UH}|, d^2 = n4 UH^2.
   T5[xq][rho][b]     : lower bound of phi, V = |B(0) n B((x_q, rho_q, 0)) n B(b) n {p1 <= 0}|, corners only.
   T6[a][b]           : lower bound of phi, V = |B(0) n B(a) n B(b) n {p1 <= 0}|, corners only.
   An entry is a pure function of its indices, so the order in which threads fill the tables does not matter. */
static uint64_t*JHT; static long JA,JN4,JS;
static uint32_t*T5T,*T6T; static long T5D[5],T6D[6];
static uint64_t*TVT; static long TVD[6];
static long cnt_jh,cnt_t5,cnt_t6,cnt_tv;
static inline float f_down(double x){ float f=(float)x; if((double)f>x) f=nextafterf(f,-1e30f); return f; }
static inline float f_up(double x){ float f=(float)x; if((double)f<x) f=nextafterf(f,1e30f); return f; }
static void tables_init(void){
    JA=2*N1+3; JN4=(long)ceil(4/(UH*UH))+1; JS=2*N1+2;
    JHT=(uint64_t*)calloc((size_t)JA*JA*JN4*JS,8);
    T5D[0]=N1+1; T5D[1]=N1+1; T5D[2]=N1+1; T5D[3]=5*N1+1; T5D[4]=3*N1+1;
    T5T=(uint32_t*)calloc((size_t)T5D[0]*T5D[1]*T5D[2]*T5D[3]*T5D[4],4);
    T6D[0]=N1+1; T6D[1]=3*N1+1; T6D[2]=N1+1; T6D[3]=N1+1; T6D[4]=5*N1+1; T6D[5]=3*N1+1;
    T6T=MOVES==3?(uint32_t*)calloc((size_t)T6D[0]*T6D[1]*T6D[2]*T6D[3]*T6D[4]*T6D[5],4):0;
    TVD[0]=N1+2; TVD[1]=N1+2; TVD[2]=N1+2; TVD[3]=3*N1+4; TVD[4]=N1+3; TVD[5]=N1+2;
    TVT=MOVES==3?(uint64_t*)calloc((size_t)TVD[0]*TVD[1]*TVD[2]*TVD[3]*TVD[4]*TVD[5],8):0;
    if(!JHT||!T5T||(MOVES==3&&(!T6T||!TVT))){ printf("no memory for the tables\n"); exit(2); }
}
static void jh_compute(int ia,int ib,long n4,int is,double*lo,double*up){
    double vl,vu; v2_bounds(ia*UH,1.0,ib*UH,1.0,UH*sqrt((double)n4),-10.0,is*UH,V2M,&vl,&vu);
    *lo=vl>0?cbrt(vl)*(1-4e-16):0; *up=cbrt(vu)*(1+4e-16)+1e-30;
}
static inline void jh_get(int ia,int ib,long n4,int is,double*lo,double*up){
    if(n4>=JN4-1){ *lo=0; *up=0; return; }                                   /* d >= 2: the balls do not meet */
    if(ia<-1||ib<-1||ia>2*N1+1||ib>2*N1+1||is<0||is>2*N1+1){ jh_compute(ia,ib,n4,is,lo,up); return; }
    size_t idx=(((size_t)(ia+1)*JA+(ib+1))*JN4+n4)*JS+is; uint64_t w=__atomic_load_n(&JHT[idx],__ATOMIC_RELAXED);
    if(!w){ double l,u; jh_compute(ia,ib,n4,is,&l,&u); float fl=f_down(l),fu=f_up(u); uint32_t a,b; memcpy(&a,&fl,4); memcpy(&b,&fu,4); w=((uint64_t)a<<32)|b;
        __atomic_store_n(&JHT[idx],w,__ATOMIC_RELAXED);
        #pragma omp atomic
        cnt_jh++; }
    uint32_t a=(uint32_t)(w>>32),b=(uint32_t)w; float fl,fu; memcpy(&fl,&a,4); memcpy(&fu,&b,4); *lo=fl; *up=fu;
}
static double t_compute(const double*a,const double*b){
    double c[3][3]={{0,0,0},{a[0],a[1],a[2]},{b[0],b[1],b[2]}}; const double q[3]={1,1,1};
    double v=v3_lower(c,q,-10.0,0.0,V3S,V3Y); return v>0?cbrt(v)*(1-4e-16):0;
}
static inline double tab_get(uint32_t*T,size_t idx,const double*a,const double*b,long*cnt){
    uint32_t w=__atomic_load_n(&T[idx],__ATOMIC_RELAXED); float f;
    if(!w){ double v=t_compute(a,b); f=v>0?f_down(v):-1.0f; if(f==0) f=-1.0f; memcpy(&w,&f,4); __atomic_store_n(&T[idx],w,__ATOMIC_RELAXED);
        #pragma omp atomic
        (*cnt)++; }
    memcpy(&f,&w,4); return f>0?(double)f:0;
}
/* all arguments are even lattice indices */
static inline double t5_get(int xq,int rho,int bx,int by,int bz){
    int i0=xq/2,i1=rho/2,i2=bx/2,i3=by/2+2*N1,i4=bz/2+N1;
    if(i0<0||i0>=T5D[0]||i1<0||i1>=T5D[1]||i2<0||i2>=T5D[2]||i3<0||i3>=T5D[3]||i4<0||i4>=T5D[4]) return 0;
    double a[3]={xq*UH,rho*UH,0},b[3]={bx*UH,by*UH,bz*UH};
    return tab_get(T5T,((((size_t)i0*T5D[1]+i1)*T5D[2]+i2)*T5D[3]+i3)*T5D[4]+i4,a,b,&cnt_t5);
}
static inline double t6_get(int ax,int ay,int az,int bx,int by,int bz){
    int i0=ax/2,i1=ay/2+N1,i2=az/2,i3=bx/2,i4=by/2+2*N1,i5=bz/2+N1;
    if(i0<0||i0>=T6D[0]||i1<0||i1>=T6D[1]||i2<0||i2>=T6D[2]||i3<0||i3>=T6D[3]||i4<0||i4>=T6D[4]||i5<0||i5>=T6D[5]) return 0;
    double a[3]={ax*UH,ay*UH,az*UH},b[3]={bx*UH,by*UH,bz*UH};
    return tab_get(T6T,(((((size_t)i0*T6D[1]+i1)*T6D[2]+i2)*T6D[3]+i3)*T6D[4]+i4)*T6D[5]+i5,a,b,&cnt_t6);
}

/* TV: bounds of phi, V = |B(0) n B(q) n B(q2) n {p1 <= x3}|, at odd lattice indices (x_q, rho_q, x2, y2, z2, x3) */
static void tv_compute(const int*ix,double*lo,double*up){
    double c[3][3]={{0,0,0},{ix[0]*UH,ix[1]*UH,0},{ix[2]*UH,ix[3]*UH,ix[4]*UH}}; const double q[3]={1,1,1}; double vl,vu;
    v3_bounds(c,q,-10.0,ix[5]*UH,V3S,V3Y,&vl,&vu); *lo=vl>0?cbrt(vl)*(1-4e-16):0; *up=cbrt(vu)*(1+4e-16)+1e-30;
}
static inline void tv_get(const int*ix,double*lo,double*up){
    long i[6]={(ix[0]+1)/2,(ix[1]+1)/2,(ix[2]+1)/2,(ix[3]+2*N1+3)/2,(ix[4]+1)/2,(ix[5]+1)/2}; int ok=1;
    for(int j=0;j<6;j++) if(!(ix[j]&1)||i[j]<0||i[j]>=TVD[j]||ix[j]<-2*N1-3) ok=0;
    if(!ok){ tv_compute(ix,lo,up); return; }
    size_t idx=0; for(int j=0;j<6;j++) idx=idx*TVD[j]+i[j];
    uint64_t w=__atomic_load_n(&TVT[idx],__ATOMIC_RELAXED);
    if(!w){ double l,u; tv_compute(ix,&l,&u); float fl=f_down(l),fu=f_up(u); uint32_t a,b; memcpy(&a,&fl,4); memcpy(&b,&fu,4); w=((uint64_t)a<<32)|b;
        __atomic_store_n(&TVT[idx],w,__ATOMIC_RELAXED);
        #pragma omp atomic
        cnt_tv++; }
    uint32_t a=(uint32_t)(w>>32),b=(uint32_t)w; float fl,fu; memcpy(&fl,&a,4); memcpy(&fu,&b,4); *lo=fl; *up=fu;
}
/* ---------------------------------------------------------------- terms */
enum { TA1,TA2,TA3,TU1,TU2,TU3,TT1,TT2,TTV,NTERM };
/* Lin, mode 1: phi >= tau + m.(p - ref) on a box with centre ref (lower bound from the corners of the box).
   Sec, mode 1: phi <= up0 + sum_i s_i Delta_i wherever V > 0 in the cell, Delta = p - centre of the cell,
                s_i = sp_i for Delta_i > 0 and sm_i for Delta_i < 0 (Lemma S (U) with the two one-sided slopes);
        mode 2: V <= vc on the cell.   mode 0: no bound. */
typedef struct { int mode; double tau,m[8]; } Lin;
typedef struct { int mode; double up0,sp[8],sm[8],vc; } Sec;
typedef struct { int k[8]; double pc[8]; Lin a1[8],a2[16],a3[64],t[2]; Sec u[3],tv; int a1var,av[3][6],anv[3]; } Cell;
static inline long sq(long x){ return x*x; }
static void term_get(int id,const int*ix,int a1var,double*lo,double*up){
    *up=0;
    switch(id){
    case TA1: jh_get(0,ix[0],sq(ix[1]),ix[a1var],lo,up); break;
    case TA2: jh_get(0,ix[2],sq(ix[3])+sq(ix[4]),ix[5],lo,up); break;
    case TA3: jh_get(ix[0],ix[2],sq(ix[3]-ix[1])+sq(ix[4]),ix[5],lo,up); break;
    case TU1: if(MOVES==3) jh_get(0,ix[5],sq(ix[6])+sq(ix[7]),0,lo,up); else jh_get(0,ix[2],sq(ix[3])+sq(ix[4]),0,lo,up); break;
    case TU2: if(MOVES==3) jh_get(ix[0],ix[5],sq(ix[6]-ix[1])+sq(ix[7]),0,lo,up); else jh_get(ix[0],ix[2],sq(ix[3]-ix[1])+sq(ix[4]),0,lo,up); break;
    case TU3: jh_get(ix[2],ix[5],sq(ix[6]-ix[3])+sq(ix[7]-ix[4]),0,lo,up); break;
    case TT1: *lo=MOVES==3?t5_get(ix[0],ix[1],ix[5],ix[6],ix[7]):t5_get(ix[0],ix[1],ix[2],ix[3],ix[4]); break;
    case TT2: *lo=t6_get(ix[2],ix[3],ix[4],ix[5],ix[6],ix[7]); break;
    case TTV: tv_get(ix,lo,up); break;
    }
}
static int term_vars(int id,int a1var,int*v){
    switch(id){
    case TA1: v[0]=0; v[1]=1; v[2]=a1var; return 3;
    case TA2: v[0]=2; v[1]=3; v[2]=4; v[3]=5; return 4;
    case TA3: for(int i=0;i<6;i++) v[i]=i; return 6;
    case TU1: if(MOVES==3){ v[0]=5; v[1]=6; v[2]=7; } else { v[0]=2; v[1]=3; v[2]=4; } return 3;
    case TU2: v[0]=0; v[1]=1; if(MOVES==3){ v[2]=5; v[3]=6; v[4]=7; } else { v[2]=2; v[3]=3; v[4]=4; } return 5;
    case TU3: for(int i=0;i<6;i++) v[i]=i+2; return 6;
    case TT1: v[0]=0; v[1]=1; if(MOVES==3){ v[2]=5; v[3]=6; v[4]=7; } else { v[2]=2; v[3]=3; v[4]=4; } return 5;
    case TT2: for(int i=0;i<6;i++) v[i]=i+2; return 6;
    case TTV: for(int i=0;i<6;i++) v[i]=i; return 6;
    }
    return 0;
}
/* Lemma K: a linear function that is below a concave phi at all corners of a box is below phi on the box.
   The slopes are the mean differences of the corner values, the constant is the smallest remainder. */
static void corner_fit(int nv,const int*v,const double*val,double side,Lin*o){
    int nc=1<<nv; double m[8],eta=side/2; o->mode=0; o->tau=0; for(int i=0;i<8;i++) o->m[i]=0;
    for(int mk=0;mk<nc;mk++) if(!(val[mk]>0)) return;
    for(int j=0;j<nv;j++){ double s=0; for(int mk=0;mk<nc;mk++) s+=(mk>>j&1)?val[mk]:-val[mk]; m[j]=s/(nc/2)/side; }
    double tau=1e300; for(int mk=0;mk<nc;mk++){ double r=val[mk]; for(int j=0;j<nv;j++) r-=m[j]*((mk>>j&1)?eta:-eta); if(r<tau) tau=r; }
    tau-=1e-12; if(!(tau>0)) return;
    o->mode=1; o->tau=tau; for(int j=0;j<nv;j++) o->m[v[j]]=m[j];
}
/* lower bound on the whole cell from its corners (the triples) */
static void fit_lower(int id,const Cell*c,Lin*o){
    int v[8],nv=term_vars(id,c->a1var,v),nc=1<<nv,ix[8]; double val[64];
    for(int i=0;i<8;i++) ix[i]=2*c->k[i]+1;
    for(int mk=0;mk<nc;mk++){ for(int j=0;j<nv;j++) ix[v[j]]=2*c->k[v[j]]+((mk>>j&1)?2:0); double up; term_get(id,ix,c->a1var,&val[mk],&up); if(!(val[mk]>0)){ o->mode=0; return; } }
    corner_fit(nv,v,val,HC,o);
}
/* lower bounds on the 2^nv half-cells of the variables of the term (the pairs of the void); arr[sub], bit j of sub
   = upper half in the variable v[j]; reference point = centre of the half-cell */
static void fit_lower_half(int id,const Cell*c,Lin*arr){
    int v[8],nv=term_vars(id,c->a1var,v),n3=1,ix[8]; double val3[729],val[64];
    for(int j=0;j<nv;j++) n3*=3;
    for(int i=0;i<8;i++) ix[i]=2*c->k[i]+1;
    for(int t=0;t<n3;t++){ int r=t; for(int j=0;j<nv;j++){ ix[v[j]]=2*c->k[v[j]]+r%3; r/=3; } double up; term_get(id,ix,c->a1var,&val3[t],&up); }
    for(int sub=0;sub<(1<<nv);sub++){
        for(int mk=0;mk<(1<<nv);mk++){ int t=0,p=1; for(int j=0;j<nv;j++){ t+=p*((sub>>j&1)+(mk>>j&1)); p*=3; } val[mk]=val3[t]; }
        corner_fit(nv,v,val,UH,&arr[sub]); }
}
/* Lemma S (U) with nodes at the centre and at centre -+ step half-units in every variable of the term */
static void fit_sec(int id,const Cell*c,int step,Sec*o){
    int v[8],nv=term_vars(id,c->a1var,v),ix[8]; double lo,up0,H=step*UH;
    o->mode=0; o->vc=0; for(int i=0;i<8;i++){ o->sp[i]=0; o->sm[i]=0; }
    for(int i=0;i<8;i++) ix[i]=2*c->k[i]+1;
    term_get(id,ix,c->a1var,&lo,&up0); up0+=1e-12; o->up0=up0;
    for(int j=0;j<nv;j++){ double lm,lp,u; ix[v[j]]-=step; term_get(id,ix,c->a1var,&lm,&u); ix[v[j]]+=2*step; term_get(id,ix,c->a1var,&lp,&u); ix[v[j]]-=step;
        if(!(lm>0)||!(lp>0)) return;
        o->sp[v[j]]=(up0-lm)/H; o->sm[v[j]]=(lp-up0)/H; }
    o->mode=1;
}
/* constant upper bound of a pair of L on the cell. V = Jg(x_a, x_b, d) = |B((x_a,0,0)) n B((x_b,d,0)) n {p1 <= 0}| does not
   increase when x_a >= 0, x_b >= 0 or d grows (W3_CERT.md, monotonicity), so the smallest values on the cell give a bound. */
static inline double min_abs(double a,double b){ return (a<=0&&b>=0)?0:(fabs(a)<fabs(b)?fabs(a):fabs(b)); }
static void fit_const(int id,const Cell*c,Sec*o){
    double lo[8],hi[8],xa,xb,dy,dz,vl,vu; for(int i=0;i<8;i++){ lo[i]=c->k[i]*HC; hi[i]=(c->k[i]+1)*HC; }
    int b=MOVES==3?5:2;                                                   /* the last point of the move */
    if(id==TU1){ xa=0; xb=lo[b]; dy=min_abs(lo[b+1],hi[b+1]); dz=min_abs(lo[b+2],hi[b+2]); }
    else if(id==TU2){ xa=lo[0]; xb=lo[b]; dy=min_abs(lo[b+1]-hi[1],hi[b+1]-lo[1]); dz=min_abs(lo[b+2],hi[b+2]); }
    else { xa=lo[2]; xb=lo[5]; dy=min_abs(lo[6]-hi[3],hi[6]-lo[3]); dz=min_abs(lo[7]-hi[4],hi[7]-lo[4]); }
    double d=hypot(dy,dz)*(1-1e-15)-1e-15; if(d<0) d=0;
    if(xa<0||xb<0){ o->mode=2; o->vc=4.2; return; }
    v2_bounds(xa,1.0,xb,1.0,d,-10.0,0.0,48,&vl,&vu); o->mode=2; o->vc=vu;
}
/* the part of the bounds that depends only on the cell of (x_q, rho_q, x2, y2, z2, x3): the pairs and the triple of the void */
static void cell_setup_A(Cell*c){
    for(int i=0;i<8;i++) c->pc[i]=(2*c->k[i]+1)*UH;
    c->a1var=MOVES==3&&c->k[5]>c->k[2]?5:2;
    for(int t=0;t<3;t++) c->anv[t]=term_vars(TA1+t,c->a1var,c->av[t]);
    c->tv.mode=0; fit_lower_half(TA1,c,c->a1);
    if(MOVES==3){ fit_lower_half(TA2,c,c->a2); fit_lower_half(TA3,c,c->a3); if(USE_TV) fit_sec(TTV,c,2,&c->tv); }
}
/* the part that depends on the whole cell: the pairs and triples of L */
static void cell_setup_L(Cell*c){
    for(int i=0;i<8;i++) c->pc[i]=(2*c->k[i]+1)*UH;
    c->t[0].mode=c->t[1].mode=0; for(int t=0;t<3;t++) c->u[t].mode=0;
    fit_lower(TT1,c,&c->t[0]); if(MOVES==3) fit_lower(TT2,c,&c->t[1]);
    int nu=MOVES==3?3:2; for(int t=0;t<nu;t++){ fit_sec(TU1+t,c,1,&c->u[t]); if(c->u[t].mode!=1) fit_const(TU1+t,c,&c->u[t]); }
}
static void cell_setup(Cell*c){ cell_setup_A(c); cell_setup_L(c); }

/* ---------------------------------------------------------------- the closed-form part E and the leaf bounds */
static inline double capf(double x){ return W3PI*(1-x)*(1-x)*(2+x)/3; }       /* convex on x >= 0 */
static inline double capd(double x){ return W3PI*(x*x-1); }
static inline double Vf(double x){ return W3PI*(x-x*x*x/3); }                  /* increasing and concave on [0, 1] */
static inline double slabf(double xq,double s){ return W3PI*(s-((s-xq)*(s-xq)*(s-xq)+xq*xq*xq)/3); }
/* upper linear bound of slab(x, s) on a box: tangent at the centre plus the bound of the second-order terms */
static inline void slab_up(double cx,double ex,double lx,double hx,double cs,double es,double ls,double hs,double*val,double*gx,double*gs){
    double d1=fabs(ls-hx),d2=fabs(hs-lx),dm=d1>d2?d1:d2,pm=hx-ls>0?hx-ls:0;
    *val=slabf(cx,cs)+PI_UP*(2*dm*ex*es+pm*es*es); *gx=W3PI*((cs-cx)*(cs-cx)-cx*cx); *gs=W3PI*(1-(cs-cx)*(cs-cx));
}
static inline double max2(double a,double b){ return a>b?a:b; }
static void e_part(const double*lo,const double*hi,double*E0,double*g){
    double c0=0.5*(lo[0]+hi[0]),e0=0.5*(hi[0]-lo[0]),c2=0.5*(lo[2]+hi[2]),e2=0.5*(hi[2]-lo[2]),E=2*PI_UP/3,val,gx,gs;
    for(int i=0;i<8;i++) g[i]=0;
    E+=capf(c0)+PI_UP*hi[0]*e0*e0; g[0]+=capd(c0);
    if(MOVES==2){
        slab_up(c0,e0,lo[0],hi[0],c2,e2,lo[2],hi[2],&val,&gx,&gs); E+=val; g[0]+=gx; g[2]+=gs;
        if(lo[0]>=hi[2]){ E+=Vf(c0); g[0]+=W3PI*(1-c0*c0); } else if(lo[2]>=hi[0]){ E+=Vf(c2); g[2]+=W3PI*(1-c2*c2); } else E+=Vf(max2(hi[0],hi[2]));
        *E0=E; return; }
    double c5=0.5*(lo[5]+hi[5]),e5=0.5*(hi[5]-lo[5]);
    E+=capf(c2)+PI_UP*hi[2]*e2*e2; g[2]+=capd(c2);
    slab_up(c2,e2,lo[2],hi[2],c5,e5,lo[5],hi[5],&val,&gx,&gs); E+=val; g[2]+=gx; g[5]+=gs;
    if(lo[5]>=hi[2]){ slab_up(c0,e0,lo[0],hi[0],c5,e5,lo[5],hi[5],&val,&gx,&gs); E+=val; g[0]+=gx; g[5]+=gs; }
    else if(lo[2]>=hi[5]){ slab_up(c0,e0,lo[0],hi[0],c2,e2,lo[2],hi[2],&val,&gx,&gs); E+=val; g[0]+=gx; g[2]+=gs; }
    else { double M2=max2(hi[2],hi[5]); E+=slabf(c0,M2); g[0]+=W3PI*((M2-c0)*(M2-c0)-c0*c0); }
    if(lo[0]>=max2(hi[2],hi[5])){ E+=Vf(c0); g[0]+=W3PI*(1-c0*c0); }
    else if(lo[2]>=max2(hi[0],hi[5])){ E+=Vf(c2); g[2]+=W3PI*(1-c2*c2); }
    else if(lo[5]>=max2(hi[0],hi[2])){ E+=Vf(c5); g[5]+=W3PI*(1-c5*c5); }
    else E+=Vf(max2(hi[0],max2(hi[2],hi[5])));
    *E0=E;
}
typedef struct { double C,a[8],Lam,b[8]; } LB;
/* value and slope of the upper bound of V on a box from a Sec bound; D = centre of the box - centre of the cell,
   e = half-widths; the box lies in one orthant of the cell (sg) */
static inline double sec_val(const Sec*l,const double*D,const double*e,const int*sg,double*slope){
    for(int i=0;i<8;i++) slope[i]=0;
    if(l->mode==2) return l->vc;
    double tp=l->up0,r=0,s[8]; for(int i=0;i<ND;i++){ s[i]=sg[i]?l->sp[i]:l->sm[i]; tp+=s[i]*D[i]; r+=fabs(s[i])*e[i]; }
    if(tp>=0){ for(int i=0;i<ND;i++) slope[i]=3*tp*tp*s[i]; return (tp*tp*tp+3*tp*r*r+r*r*r)*(1+1e-14); }
    double u=tp+r; return u>0?u*u*u*(1+1e-14):0;
}
/* on a box [lo, hi] inside one half-cell of the cell: c <= C + a.(p - centre of the box), L >= Lam + b.(p - centre of the box) */
static void leaf_bounds(const Cell*c,const double*lo,const double*hi,LB*o){
    double D[8],Dh[8],e[8],E0,g[8],sl[8]; int sg[8];
    for(int i=0;i<8;i++){ double m=0.5*(lo[i]+hi[i]); sg[i]=m>c->pc[i]; D[i]=m-c->pc[i]; Dh[i]=D[i]-(sg[i]?0.5*UH:-0.5*UH); e[i]=0.5*(hi[i]-lo[i]); }
    e_part(lo,hi,&E0,g);
    double av[3]={0,0,0},as[3][8]; int na=MOVES==3?3:1;
    for(int t=0;t<na;t++){ int sub=0; for(int j=0;j<c->anv[t];j++) sub|=sg[c->av[t][j]]<<j;
        const Lin*l=t==0?&c->a1[sub]:(t==1?&c->a2[sub]:&c->a3[sub]); for(int i=0;i<8;i++) as[t][i]=0; if(l->mode!=1) continue;
        double tp=l->tau; for(int i=0;i<ND;i++) tp+=l->m[i]*Dh[i]; if(tp<=0) continue; av[t]=tp*tp*tp*(1-1e-14); for(int i=0;i<ND;i++) as[t][i]=3*tp*tp*l->m[i]; }
    int drop=-1; if(na==3){ drop=0; if(av[1]<av[drop]) drop=1; if(av[2]<av[drop]) drop=2; }
    if(na==3&&c->tv.mode==1){ double v=sec_val(&c->tv,D,e,sg,sl); if(v<av[drop]){        /* all three pairs, plus the triple of the void */
            o->C=E0+1e-11+v-av[0]-av[1]-av[2]; for(int i=0;i<8;i++) o->a[i]=g[i]+sl[i]-as[0][i]-as[1][i]-as[2][i]; drop=-2; } }
    if(drop!=-2){ o->C=E0+1e-11; for(int i=0;i<8;i++) o->a[i]=g[i];
        for(int t=0;t<na;t++) if(t!=drop){ o->C-=av[t]; for(int i=0;i<ND;i++) o->a[i]-=as[t][i]; } }
    int xi=MOVES==3?5:2; double xc=0.5*(lo[xi]+hi[xi]);
    o->Lam=capf(xc)-1e-11; for(int i=0;i<8;i++) o->b[i]=0; o->b[xi]=capd(xc);
    int nu=MOVES==3?3:2,nt=MOVES==3?2:1;
    for(int t=0;t<nu;t++){ o->Lam-=sec_val(&c->u[t],D,e,sg,sl); for(int i=0;i<ND;i++) o->b[i]-=sl[i]; }
    for(int t=0;t<nt;t++){ const Lin*l=&c->t[t]; if(l->mode!=1) continue;
        double tp=l->tau; for(int i=0;i<ND;i++) tp+=l->m[i]*D[i]; if(tp<=0) continue; o->Lam+=tp*tp*tp*(1-1e-14); for(int i=0;i<ND;i++) o->b[i]+=3*tp*tp*l->m[i]; }
}
/* Lemma R on a box inside Dom: lower bound of Int_Box rho f */
static double leaf_R(const LB*o,const double*lo,const double*hi){
    double S1=0,S2=0,vol=1; for(int i=0;i<ND;i++){ double e=0.5*(hi[i]-lo[i]),s=o->a[i]+o->b[i]; vol*=2*e; S1+=fabs(s)*e; S2+=s*s*e*e/3; }
    double marg=o->C+o->Lam-S1; if(!(o->Lam>0)||o->C<2||!(marg>2)) return 0;
    double rc=0.5*(lo[1]+hi[1]),e1=0.5*(hi[1]-lo[1]),g1=Gp(o->C),g2=Gp(o->C+o->Lam);
    double br=rc*(G_lo(o->C)-G_up(o->C+o->Lam)-0.5*Gpp_up(marg)*S2*(1+1e-14))+((g1-g2)*o->a[1]-g2*o->b[1])*e1*e1/3-1e-9*(fabs(o->a[1])+fabs(o->b[1]))*e1*e1/3;
    return br>0?vol*br*(1-1e-13):0;
}
/* lower bound of f on the whole box */
static double leaf_fmin(const LB*o,const double*lo,const double*hi){
    double Cm=o->C,Lm=o->Lam; for(int i=0;i<ND;i++){ double e=0.5*(hi[i]-lo[i]); Cm+=fabs(o->a[i])*e; Lm-=fabs(o->b[i])*e; }
    if(!(Lm>0)||Cm<2) return 0; double v=G_lo(Cm)-G_up(Cm+Lm); return v>0?v:0;
}
/* Lemma F on a box of which a part S lies in Dom, |S| >= share |box| (W3_CERT2.md):
   lower bound of Int_S rho f. The larger of the bound with f_min and of the bound with the first moments. */
static double leaf_cut(const LB*o,const double*lo,const double*hi,double share){
    double vol=1,S1=0; for(int i=0;i<ND;i++){ double e=0.5*(hi[i]-lo[i]); vol*=2*e; S1+=fabs(o->a[i]+o->b[i])*e; }
    if(share>1) share=1;
    double v0=leaf_fmin(o,lo,hi)*share,v1=0,marg=o->C+o->Lam-S1;
    if(o->Lam>0&&o->C>=2&&marg>2){
        double g1=Gp(o->C),g2=Gp(o->C+o->Lam),Sg=0;
        for(int i=0;i<ND;i++){ double e=0.5*(hi[i]-lo[i]); Sg+=(fabs((g1-g2)*o->a[i]-g2*o->b[i])+1e-9*(fabs(o->a[i])+fabs(o->b[i])))*e; }
        Sg*=1+1e-13;
        double B=G_lo(o->C)-G_up(o->C+o->Lam)-0.5*Gpp_up(marg)*S1*S1*(1+1e-13);
        if(B-Sg*(1-2*share)>=0) v1=share*(B-Sg*(1-share)); }
    double v=v0>v1?v0:v1; return v>0?v*lo[1]*vol*(1-1e-13):0;
}
/* the largest value that the linear bounds allow for rho f on the box (to skip cells; not a bound of anything) */
static double leaf_pot(const LB*o,const double*lo,const double*hi){
    double Cm=o->C,Lm=o->Lam; for(int i=0;i<ND;i++){ double e=0.5*(hi[i]-lo[i]); Cm-=fabs(o->a[i])*e; Lm+=fabs(o->b[i])*e; }
    if(!(Lm>0)) return 0; if(Cm<2) Cm=2; return hi[1]*(G_up(Cm)-G_lo(Cm+Lm));
}

/* ---------------------------------------------------------------- the domain
   atoms: 0 Cq: x_q^2 + rho_q^2 <= 1;  1 S20: |q2| <= 1;  2 S2q: |q2 - q| <= 1;  3 O2q: x2 > x_q;
          4 S30: |q3| <= 1;  5 S3q: |q3 - q| <= 1;  6 S32: |q3 - q2| <= 1;  7 O3q: x3 > x_q;  8 O32: x3 > x2.
   Dom (with the cuts x2 <= 1, x3 <= 1, z2 >= 0 made by the boxes): Cq and ((S20 and O2q) or (not S20 and S2q)),
   and for the third move: (S30 or S3q or S32) and (S30 -> O3q and O32) and (S3q -> O32). */
static const unsigned AMASK[9]={0x03,0x1c,0x1f,0x05,0xe0,0xe3,0xfc,0x21,0x24};
static const int SPH[6][2][3]={ {{0,1,-1},{-1,-1,-1}}, {{2,3,4},{-1,-1,-1}}, {{2,3,4},{0,1,-1}}, {{5,6,7},{-1,-1,-1}}, {{5,6,7},{0,1,-1}}, {{5,6,7},{2,3,4}} };
static const int ATOM_SPH[9]={0,1,2,-1,3,4,5,-1,-1};
static const int ATOM_ORD[9][2]={{0,0},{0,0},{0,0},{2,0},{0,0},{0,0},{0,0},{5,0},{5,2}};
static inline int member(unsigned a){ int Cq=a&1,S20=a>>1&1,S2q=a>>2&1,O2q=a>>3&1,S30=a>>4&1,S3q=a>>5&1,S32=a>>6&1,O3q=a>>7&1,O32=a>>8&1;
    if(!Cq) return 0; if(!((S20&&O2q)||(!S20&&S2q))) return 0; if(MOVES==2) return 1;
    if(!(S30||S3q||S32)) return 0; if(S30&&!(O3q&&O32)) return 0; if(S3q&&!O32) return 0; return 1; }
static inline void sqr_rng(double a,double b,double*lo,double*hi){ double x=a*a,y=b*b; *hi=x>y?x:y; *lo=(a<=0&&b>=0)?0:(x<y?x:y); }
/* range of the squared distance of sphere s over the box; 1 certainly <= 1, 0 certainly > 1, 2 undecided */
static inline int sph_tri(int s,const double*lo,const double*hi){ double L=0,H=0;
    for(int k=0;k<3;k++){ int u=SPH[s][0][k],v=SPH[s][1][k]; double ul=u>=0?lo[u]:0,uh=u>=0?hi[u]:0,vl=v>=0?lo[v]:0,vh=v>=0?hi[v]:0,a,b; sqr_rng(ul-vh,uh-vl,&a,&b); L+=a; H+=b; }
    return H<=1-1e-12?1:(L>=1+1e-12?0:2); }
static inline int ord_tri(double alo,double ahi,double blo,double bhi){ return alo>=bhi?1:(ahi<=blo?0:2); }   /* a > b (up to a null set) */
/* The answer depends only on the states (yes, no, undecided) of the nine atoms, so it is tabulated once: for a state,
   try all values of the undecided atoms; res = 1 if all give membership, -1 if none, else 0 or (if exactly one
   undecided atom ever changes the outcome) 2; eff = the undecided atoms that change the outcome for some values. */
static signed char CLS_R[19683]; static unsigned short CLS_E[19683]; static signed char CLS_A[19683],CLS_V[19683];
static void cls_init(void){
    for(int code=0;code<19683;code++){ int t[9],c=code,und[9],nu=0; unsigned base=0; for(int i=0;i<9;i++){ t[i]=c%3; c/=3; if(t[i]==2) und[nu++]=i; else if(t[i]) base|=1u<<i; }
        int any1=0,any0=0; unsigned eff=0;
        for(unsigned m=0;m<(1u<<nu);m++){ unsigned a=base; for(int j=0;j<nu;j++) if(m>>j&1) a|=1u<<und[j]; int r=member(a); if(r) any1=1; else any0=1;
            for(int j=0;j<nu;j++) if(!(m>>j&1)){ if(member(a|(1u<<und[j]))!=r) eff|=1u<<und[j]; } }
        CLS_E[code]=(unsigned short)eff; CLS_A[code]=-1; CLS_V[code]=0;
        if(!any0){ CLS_R[code]=1; continue; } if(!any1){ CLS_R[code]=-1; continue; }
        int ne=0,ea=-1; for(int i=0;i<9;i++) if(eff>>i&1){ ne++; ea=i; }
        if(ne==1){ CLS_R[code]=2; CLS_A[code]=(signed char)ea; CLS_V[code]=member(base|(1u<<ea))?1:0; } else CLS_R[code]=0; }
}
/* 1 inside, -1 outside, 0 mixed, 2 single: exactly one undecided atom matters (*atom; *val the value it must have);
   rel: mask of the coordinates of the undecided atoms that matter; eff: these atoms; base: the atoms decided as yes */
/* par: the states of the atoms on a box that contains this one (or 0); an atom decided there is decided here.
   out: the states on this box. */
static int classify4(const double*lo,const double*hi,unsigned*rel,int*atom,int*val,unsigned*effp,unsigned*basep,const signed char*par,signed char*out){
    int na=MOVES==3?9:4,code=0,p=1; unsigned base=0;
    for(int i=0;i<9;i++){ int t=1;
        if(i<na){ if(par&&par[i]!=2) t=par[i]; else t=ATOM_SPH[i]>=0?sph_tri(ATOM_SPH[i],lo,hi):ord_tri(lo[ATOM_ORD[i][0]],hi[ATOM_ORD[i][0]],lo[ATOM_ORD[i][1]],hi[ATOM_ORD[i][1]]); }
        out[i]=(signed char)t; code+=p*t; p*=3; if(t==1) base|=1u<<i; }
    unsigned eff=CLS_E[code]; *effp=eff; *basep=base; *rel=0; for(int i=0;i<9;i++) if(eff>>i&1) *rel|=AMASK[i];
    *atom=CLS_A[code]; *val=CLS_V[code]; return CLS_R[code];
}
static int classify3(const double*lo,const double*hi,unsigned*rel,int*atom,int*val,unsigned*effp,unsigned*basep){ signed char o[9]; return classify4(lo,hi,rel,atom,val,effp,basep,0,o); }
static int classify2(const double*lo,const double*hi,unsigned*rel,int*atom,int*val){ unsigned e,b; return classify3(lo,hi,rel,atom,val,&e,&b); }
/* Lemma M1: lower bound of the share of the box where the squared distance of sphere s is <= 1 */
static double frac_in(int s,const double*lo,const double*hi){
    int kb=-1; double best=-1;
    for(int k=0;k<3;k++){ int u=SPH[s][0][k],v=SPH[s][1][k]; if(u<0) continue; double d=fabs(0.5*(lo[u]+hi[u])-(v>=0?0.5*(lo[v]+hi[v]):0)); if(d>best){ best=d; kb=k; } }
    int t=SPH[s][0][kb],ot[6],no=0;
    for(int k=0;k<3;k++) for(int w=0;w<2;w++){ int c=SPH[s][w][k]; if(c>=0&&c!=t) ot[no++]=c; }
    if(!(hi[t]>lo[t])) return 0;
    double sum=0,x[8]; for(int i=0;i<8;i++) x[i]=0;
    for(int mk=0;mk<(1<<no);mk++){ for(int j=0;j<no;j++) x[ot[j]]=(mk>>j&1)?hi[ot[j]]:lo[ot[j]];
        double R=0; for(int k=0;k<3;k++) if(k!=kb){ int u=SPH[s][0][k],v=SPH[s][1][k]; double d=(u>=0?x[u]:0)-(v>=0?x[v]:0); R+=d*d; }
        int vv=SPH[s][1][kb]; double w=vv>=0?x[vv]:0,z2=1-R-1e-12; if(!(z2>0)) return 0; double z=sqrt(z2)*(1-1e-15);
        double a=w+z<hi[t]?w+z:hi[t],b=w-z>lo[t]?w-z:lo[t],len=a-b-1e-13; if(!(len>0)) return 0; sum+=len; }
    double f=sum/(1<<no)/(hi[t]-lo[t])*(1-1e-13); return f>1?1:f;
}
/* Lemma M2: lower bound of the share of the box where sum_i kap_i p_i > nn (a half-space) */
static double frac_half(const double*kap,double nn,const double*lo,const double*hi){
    int t=-1,ot[8],no=0; double best=0; for(int i=0;i<8;i++){ double v=fabs(kap[i])*(hi[i]-lo[i]); if(v>best){ best=v; t=i; } }
    if(t<0) return 0; for(int i=0;i<8;i++) if(i!=t&&kap[i]!=0) ot[no++]=i;
    double sum=0;
    for(int mk=0;mk<(1<<no);mk++){ double rest=0; for(int j=0;j<no;j++) rest+=kap[ot[j]]*((mk>>j&1)?hi[ot[j]]:lo[ot[j]]);
        double T=(nn-rest)/kap[t],v; if(kap[t]>0) v=hi[t]-(T>lo[t]?T:lo[t]); else v=(T<hi[t]?T:hi[t])-lo[t]; sum+=v-1e-12; }
    double f=sum/(1<<no)/(hi[t]-lo[t])*(1-1e-13); return f>1?1:(f>0?f:0);
}
/* lower bound of the share of the box where the squared distance of sphere s is > 1 */
static double frac_out(int s,const double*lo,const double*hi){
    double kap[8],n2=0; for(int i=0;i<8;i++) kap[i]=0;
    for(int k=0;k<3;k++){ int u=SPH[s][0][k],v=SPH[s][1][k]; double n=(u>=0?0.5*(lo[u]+hi[u]):0)-(v>=0?0.5*(lo[v]+hi[v]):0); n2+=n*n; if(u>=0) kap[u]+=n; if(v>=0) kap[v]-=n; }
    if(n2<1e-6) return 0; return frac_half(kap,sqrt(n2)*(1+1e-15)+1e-14,lo,hi);
}
/* share of the rectangle where x_a > x_b (exact up to rounding, rounded down) */
static double frac_ord(double la,double ua,double lb,double ub){
    if(!(ua>la)||!(ub>lb)) return 0; double I=0,x1,x2;
    x2=ub<la?ub:la; if(x2>lb) I+=(x2-lb)*(ua-la);
    x1=lb>la?lb:la; x2=ub<ua?ub:ua; if(x2>x1) I+=0.5*((ua-x1)*(ua-x1)-(ua-x2)*(ua-x2));
    double f=I/((ua-la)*(ub-lb))*(1-1e-12)-1e-13; return f>1?1:(f>0?f:0);
}
static double frac_single(int atom,int val,const double*lo,const double*hi){
    if(ATOM_SPH[atom]>=0) return val?frac_in(ATOM_SPH[atom],lo,hi):frac_out(ATOM_SPH[atom],lo,hi);
    int a=ATOM_ORD[atom][0],b=ATOM_ORD[atom][1]; return val?frac_ord(lo[a],hi[a],lo[b],hi[b]):frac_ord(lo[b],hi[b],lo[a],hi[a]);
}

/* Lemma M3: a box cut by several surfaces. Membership depends only on the atoms in eff (the others are decided,
   or do not matter). For every choice of values of these atoms that gives membership, the share of the box where
   all of them have these values is at least sum_j f_j - (J - 1) (f_j = lower bound of the share where atom j has
   its value); different choices are disjoint sets, so the bounds add up. */
static double frac_multi(unsigned eff,unsigned base,const double*lo,const double*hi){
    int at[9],J=0; double f[9][2]; for(int i=0;i<9;i++) if(eff>>i&1) at[J++]=i;
    if(J>4) return 0;
    for(int j=0;j<J;j++) f[j][0]=f[j][1]=-1;                                   /* not yet computed */
    double tot=0; base&=~eff;
    for(unsigned m=0;m<(1u<<J);m++){ unsigned a=base; for(int j=0;j<J;j++) if(m>>j&1) a|=1u<<at[j]; if(!member(a)) continue;
        double s=-(J-1); for(int j=0;j<J;j++){ int v=m>>j&1; if(f[j][v]<0) f[j][v]=frac_single(at[j],v,lo,hi); s+=f[j][v]; } if(s>0) tot+=s; }
    tot=tot*(1-1e-13); return tot>1?1:tot;
}
/* ---------------------------------------------------------------- a cell */
typedef struct { long cells,kept,nin,nsingle,ndrop; double sin,ssingle; double bins[6]; } Stats;
static int RBINS=0,MULTI=1,CUTM=1;
static inline double box_vol(const double*lo,const double*hi){ double vol=1; for(int i=0;i<ND;i++) vol*=hi[i]-lo[i]; return vol; }
static const double RB[7]={0,0.5,0.7,0.9,1.1,1.3,2.5};
static void rbins_add(const LB*o,double w,Stats*st){            /* float diagnostic: the centre value by range of r */
    for(int b=0;b<6;b++){ int n=24; double h=(RB[b+1]-RB[b])/n,s=0; for(int i=0;i<n;i++){ double r=RB[b]+(i+0.5)*h,t=r*r*r; s+=pow(r,3*MOVES)*exp(-o->C*t)*(1-exp(-o->Lam*t))*h; } st->bins[b]+=w*s; } }
static double proc(const Cell*c,double*lo,double*hi,int depth,Stats*st,const signed char*par){
    unsigned rel,eff,base; signed char as[9]; int atom=-1,val=0,r=classify4(lo,hi,&rel,&atom,&val,&eff,&base,par,as);
    if(r<0) return 0;
    if(r==1){ LB o; leaf_bounds(c,lo,hi,&o); double v=leaf_R(&o,lo,hi); st->nin++; st->sin+=v;
        if(RBINS&&v>0&&o.Lam>0){ double vol=1; for(int i=0;i<ND;i++) vol*=hi[i]-lo[i]; rbins_add(&o,vol*0.5*(lo[1]+hi[1]),st); }
        return v; }
    if(depth>=DEPTH){
        double f=r==2?frac_single(atom,val,lo,hi):(MULTI?frac_multi(eff,base,lo,hi):0); if(!(f>0)){ st->ndrop++; return 0; }
        LB o; leaf_bounds(c,lo,hi,&o); double v=CUTM?leaf_cut(&o,lo,hi,f):leaf_fmin(&o,lo,hi)*lo[1]*f*box_vol(lo,hi)*(1-1e-13); st->nsingle++; st->ssingle+=v; return v; }
    int ax=-1; double bw=0; for(int k=0;k<ND;k++) if(rel>>k&1){ double w=hi[k]-lo[k]; if(w>bw*(1+1e-9)){ bw=w; ax=k; } }
    if(ax<0){ st->ndrop++; return 0; }
    double mid=0.5*(lo[ax]+hi[ax]),keep=hi[ax],v; hi[ax]=mid; v=proc(c,lo,hi,depth+1,st,as); hi[ax]=keep; keep=lo[ax]; lo[ax]=mid; v+=proc(c,lo,hi,depth+1,st,as); lo[ax]=keep; return v;
}
/* the box of a cell, cut to x_q <= 1, x2 <= 1, x3 <= 1; returns 0 if nothing is left */
static int cell_box(const int*k,double*lo,double*hi){
    for(int i=0;i<8;i++){ lo[i]=k[i]*HC; hi[i]=(k[i]+1)*HC; }
    if(hi[0]>1) hi[0]=1; if(hi[2]>1) hi[2]=1; if(hi[5]>1) hi[5]=1;
    if(MOVES==2) for(int i=5;i<8;i++){ lo[i]=0; hi[i]=0; }
    return hi[0]>lo[0]&&hi[2]>lo[2]&&(MOVES==2||hi[5]>lo[5]);
}
/* c holds the A part of the last cell; *akey tells whether it is the one of this cell */
static double do_cell(const int*k,Stats*st,Cell*c,int*akey){
    double lo[8],hi[8],l2[8],h2[8],s=0; unsigned rel,ef,bs; int at,vl; signed char ac[9],ah[9];
    if(!cell_box(k,lo,hi)) return 0; if(classify4(lo,hi,&rel,&at,&vl,&ef,&bs,0,ac)<0) return 0;
    st->cells++; for(int i=0;i<8;i++) c->k[i]=k[i];
    if(!*akey){ cell_setup_A(c); *akey=1; }
    cell_setup_L(c);
    for(int sg=0;sg<(1<<ND);sg++){ int ok=1;                                   /* the half-cells */
        for(int i=0;i<8;i++){ l2[i]=lo[i]; h2[i]=hi[i]; }
        for(int i=0;i<ND;i++){ if(sg>>i&1) l2[i]=c->pc[i]; else if(h2[i]>c->pc[i]) h2[i]=c->pc[i]; if(!(h2[i]>l2[i])) ok=0; }
        if(!ok) continue; if(classify4(l2,h2,&rel,&at,&vl,&ef,&bs,ac,ah)<0) continue;
        { LB o; leaf_bounds(c,l2,h2,&o); if(!(leaf_pot(&o,l2,h2)>THR)) continue; }
        st->kept++; s+=proc(c,l2,h2,0,st,ah); }
    return s;
}
/* one part: all cells with given k0, k1, k2 */
static double do_part(int k0,int k1,int k2,Stats*st){
    int k[8]={k0,k1,k2,0,0,0,0,0},akey=0; double s=0,lo[8],hi[8]; Cell*c=(Cell*)malloc(sizeof(Cell));
    if(!cell_box(k,lo,hi)||sph_tri(0,lo,hi)==0){ free(c); return 0; }
    for(k[3]=-N1-1;k[3]<=2*N1;k[3]++) for(k[4]=0;k[4]<=N1;k[4]++){
        cell_box(k,lo,hi); if(sph_tri(1,lo,hi)==0&&sph_tri(2,lo,hi)==0) continue;
        if(MOVES==2){ s+=do_cell(k,st,c,&akey); continue; }
        for(k[5]=0;k[5]<N1;k[5]++){ akey=0;
            for(k[6]=-2*N1-1;k[6]<=3*N1;k[6]++) for(k[7]=-N1-1;k[7]<=2*N1;k[7]++){
                cell_box(k,lo,hi); if(sph_tri(3,lo,hi)==0&&sph_tri(4,lo,hi)==0&&sph_tri(5,lo,hi)==0) continue;
                s+=do_cell(k,st,c,&akey); } } }
    free(c); return s;
}
static void setup(double h,int moves){
    MOVES=moves; ND=moves==3?8:5; HC=h; UH=h/2; N1=(int)ceil(1/h-1e-9); g_init(); tables_init(); cls_init();
}
#endif
