/* O1.c -- program 1 for SPEC.md (version 2): lower bound of
       G = 8 pi^2 * integral over {a < b < c < a + b} of a b c H(a, b, c),
   H = E[ 1{empty set has no outer point} gt ], triangles that may overlap, one empty set per triangle.
   Family M (default): the empty set is the lens B(y,b) n B(z,b).   Family E (environment FAM=E): it is B(y,a) u B(z,a).
   usage: O1 TABLE m CKPT [N]          boxes of side 1/M, M = 20 m; N slices for the common part of three balls (default 48)
          O1 H TABLE m i j k [N]       test: the bounds in the box (i, j, k)
          O1 P TABLE m i j k [N]       FLOAT ONLY: H at the midpoint of the box (i, j, k)
          O1 F TABLE m [N]             FLOAT ONLY, not a bound: midpoint rule for G
          O1 S TABLE m n [N]           NOT A BOUND: every n-th box, bound and midpoint value, for the loss and the time
   environment: FAM=E; NOSECOND=1 leaves out the second part; DAMAGE=1 forgets the lens, DAMAGE=2 leaves out the products of
   cells, DAMAGE=3 takes the type-2 class for type 1 at x (all three wrong on purpose, for tests only).
   Geometry (balls, lenses, common part of three balls by slices, union of three balls) is copied unchanged from N1b.c.

   Lengths are whole numbers in units 1/M.  Box (i, j, k): (a, b, c) in (i/M, (i+1)/M] x (j/M, (j+1)/M] x (k/M, (k+1)/M],
   1 <= i <= j <= k, k + 1 <= i + j: then every point of the box is a triangle, as are the corners L = (i, j, k) and
   H = (i+1, j+1, k+1).  The domain is a < b < c: of a box with i = j < k or i < j = k half lies in it, of a box with i = j = k one
   sixth, and by the symmetry of the weight a b c and of mu the integrals over the part are that share of the integrals over
   the box.  Boxes cut by c = a + b and boxes with i = 0 are left out (H >= 0).
   Vertex x (bit 1): sides a, b.  Vertex y (bit 2): sides a, c.  Vertex z (bit 4): sides b, c.
   M is a multiple of 20 and the radii are multiples of 1/20: the shells sa, sb, sc of the sides are the same on the whole box,
   and "rho_e < side" holds on the whole box or nowhere in it (rho_e M <= lower end, or rho_e M >= upper end).
   Type radius of v: rho_(m_v), m_x = sb, m_y = m_z = sc (SPEC.md section 3); if m_v = K + 1 the corner v never has type 1.

   Volumes.  U3(r1, r2, r3) = volume of the union of the balls about x, y, z.  Slots of a radius: e = 0..K for rho_e (rho_0 = 0);
   at y and z also SB = the lens radius b (family M) or the radius a (family E).
   Family M: W(r) = volume of lens u balls.  If r_y >= b or r_z >= b then W = U3(r).  Else, with beta the lens radius,
       W = U3(r_x, beta, r_z) + U3(r_x, r_y, beta) - U3(r_x, beta, beta)          (|(A n B) u U| = |A u U| + |B u U| - |A u B u U|).
   Enclosure on a box.  U3 with fixed radii grows when the three sides grow (both are triangles), and grows with every radius.
   W grows with beta (the set grows).  So for a triangle of the box, beta = b, j/M < b <= (j+1)/M:
       W >= W(beta = j/M)     >= U3a(L; beta = j/M)     + U3b(L; beta = j/M)     - U3c(H; beta = j/M),
       W <= W(beta = (j+1)/M) <= U3a(H; beta = (j+1)/M) + U3b(H; beta = (j+1)/M) - U3c(L; beta = (j+1)/M),
   and W <= U3a, U3b.  The corner L carries beta = j/M in U3a, U3b and the corner H carries (j+1)/M; U3c is taken at the
   opposite corner with the beta of the other one.  H of the box (i, j, k) is L of the box (i+1, j+1, k+1): shared.
   Family E: W(r) = U3(r_x, max(r_y, a), max(r_z, a)), one term, a at the corner.

   Sum (pi-form of SPEC.md section 4).  For a level vector l the radii are rho_(l_v - 1).  For a set T of vertices w_T = W with
   r_v replaced by max(r_v, rho_(m_v)) for v in T.
       sum_tau d_tau S_tau = sum_T D_T E_T,      E_T = exp(-w_0) P(N_v <= 1 for v in T) = exp(-w_T) poly_T,
       D_T = sum over S inside T of (-1)^(|T|-|S|) d_S   (d_S: third difference of gt of the type with tau_v = 1 exactly for v in S).
   E_T = 0 if T has a corner with m_v = K + 1.  B = set of v with l_v - 1 < m_v <= K; for the other v with m_v <= K the ball
   already reaches rho_(m_v), N_v = 0 and E_T = E_(T n B).  So the D_T are added up to De_S, S inside B, and
       H(level part) = sum over S inside B of De_S E_S,
       poly_0 = 1,  poly_v = 1 + (w_v - w_0),  poly_uv = 1 + (w_uv - w_0) + (w_uv - w_u)(w_uv - w_v),
       poly_xyz = 1 + (w_xyz - w_0) + q_x q_y + q_x q_z + q_y q_z + q_x q_yz + q_y q_xz + q_z q_xy + q_x q_y q_z   (cells, see POLY3).
   Terms with De > 0 take the lower end of E_S, terms with De < 0 the upper end.
   First part: gt with the upper ends of the sides.  Second part: gt >= gt(upper ends) + mu 1{gt(upper ends) > 0},
   mu = min over the three sides of (upper end - side), whose mean over a box is 1/(4M); the same sum for the indicator.
   A checkpoint line is written for every finished group (all boxes with the same j - i); a run can be stopped and started
   again.  Every checkpoint line carries a check sum of its own text that depends on the head line. */
#include "ivl.h"
#include "tab.h"
_Static_assert(NCMAX >= (KMAX+1)*(KMAX+2)*(KMAX+3)/6, "NCMAX is too small for KMAX");
#ifndef SRCSUM
#define SRCSUM "none"        /* the run script passes the first 16 hex digits of the sha256 of O1.c ivl.h tab.h */
#endif
#include <omp.h>
static long M; static int NSL=48; static double WN[1025];
static iv iv_l(long n){ return iv_int(n); }
static iv ballv(long R){ return iv_div(iv_mul(iv_scale(IV_PI,4.0),iv_l(R*R*R)),iv_l(3)); }                 /* in units 1/M^3 */
static iv lensv(long Ra,long Rb,long s){ long df= Ra>Rb? Ra-Rb:Rb-Ra;
    if(s>=Ra+Rb) return iv_pt(0.0); if(s<=df) return ballv(Ra<Rb?Ra:Rb);
    long t=Ra+Rb-s, q=s*s+2*s*(Ra+Rb)-3*df*df;                 /* pi t^2 q / (12 s) */
    if(q<=0){ fprintf(stderr,"lensv: q <= 0\n"); exit(3); }
    return iv_div(iv_mul(IV_PI,iv_mul(iv_l(t*t),iv_l(q))),iv_l(12*s)); }
/* area of the intersection of two discs with squared radii al, be and distance h > 0 of the centres (h2 = h^2) */
static iv area2(iv al,iv be,iv h,iv h2){ if(al.hi<=0 || be.hi<=0) return iv_pt(0.0);
    double cap=up_mul(IV_PI.hi, al.hi<be.hi? al.hi:be.hi);
    if(al.lo<=0 || be.lo<=0) return iv_mk(0.0,cap);
    iv x=iv_sqrt(al), y=iv_sqrt(be), t=iv_add(h2,iv_sub(al,be)), t2=iv_add(h2,iv_sub(be,al));
    iv c1=iv_div(t,iv_scale(iv_mul(h,x),2.0)), c2=iv_div(t2,iv_scale(iv_mul(h,y),2.0));
    iv rad=iv_sub(iv_scale(iv_mul(h2,al),4.0),iv_sqr(t)); if(rad.lo<0) rad.lo=0; if(rad.hi<0) rad.hi=0;
    iv A=iv_sub(iv_add(iv_mul(al,iv_acos(c1)),iv_mul(be,iv_acos(c2))),iv_scale(iv_sqrt(rad),0.5));
    if(A.lo<0) A.lo=0; if(A.hi>cap) A.hi=cap; if(A.hi<A.lo) A.hi=A.lo; return A; }
static double sq3(double a,double b){ return up_add(up_add(up_mul(a,a),up_mul(a,b)),up_mul(b,b)); }        /* a^2 + ab + b^2 from above, a, b >= 0 */
/* intersection of three balls by slices, units 1/M^3; sides p = |x1x2|, q = |x1x3|, r = |x2x3|, a triangle that is not flat */
static iv triple(long p,long q,long r,long R1,long R2,long R3){
    long num=4*p*p*q*q-(q*q-r*r+p*p)*(q*q-r*r+p*p); if(num<=0){ fprintf(stderr,"triple: flat triangle\n"); exit(3); }
    iv s3=iv_div(iv_l(q*q-r*r+p*p),iv_l(2*p)), h2=iv_div(iv_l(num),iv_l(4*p*p)), h=iv_sqrt(h2);
    double lo=-(double)R1; if((double)(p-R2)>lo) lo=(double)(p-R2); { double v=dn_add(s3.lo,-(double)R3); if(v>lo) lo=v; }
    double hi=(double)R1; if((double)(p+R2)<hi) hi=(double)(p+R2); { double v=up_add(s3.hi,(double)R3); if(v<hi) hi=v; }
    if(!(hi>lo)) return iv_pt(0.0);
    int N=NSL; double s[1026], ql[1026], qh[1026];
    for(int k=0;k<=N;k++){ s[k]= k==0? lo : k==N? hi : lo+(hi-lo)*WN[k]; if(k>0 && !(s[k]>=s[k-1])) s[k]=s[k-1];
        iv S=iv_pt(s[k]), a1=iv_sub(iv_l(R1*R1),iv_sqr(S)), a2=iv_sub(iv_l(R2*R2),iv_sqr(iv_sub(S,iv_l(p)))), be=iv_sub(iv_l(R3*R3),iv_sqr(iv_sub(S,s3)));
        iv al=iv_mk(a1.lo<a2.lo? a1.lo:a2.lo, a1.hi<a2.hi? a1.hi:a2.hi);
        iv A=area2(al,be,h,h2), Q=iv_sqrt(A); ql[k]=Q.lo; qh[k]=Q.hi; }
    double Tlo=0, Thi=0;
    for(int k=0;k<N;k++){ double dl=dn_add(s[k+1],-s[k]), du=up_add(s[k+1],-s[k]); if(!(du>0)) continue;
        if(ql[k]>0 && ql[k+1]>0){ double a=ql[k], b=ql[k+1]; double v=dn_add(dn_add(dn_mul(a,a),dn_mul(a,b)),dn_mul(b,b)); Tlo=dn_add(Tlo,dn_div(dn_mul(dl,v),3.0)); }
        int haveL= k>=1 && ql[k-1]>0 && ql[k]>0 && s[k]>s[k-1], haveR= k+2<=N && ql[k+1]>0 && ql[k+2]>0 && s[k+2]>s[k+1];
        double best=-1;
        double SL=0, SR=0, Lend=0, Rend=0;
        if(haveL){ SL=up_div(up_add(qh[k],-ql[k-1]),dn_add(s[k],-s[k-1])); if(SL<0) SL=-dn_div(dn_add(ql[k-1],-qh[k]),up_add(s[k],-s[k-1]));   /* slope from above */
            Lend=up_add(qh[k],up_mul(SL, SL>=0? du:dl)); if(Lend<0) Lend=0; double v=up_div(up_mul(du,sq3(qh[k],Lend)),3.0); best=v; }
        if(haveR){ SR=up_div(up_add(qh[k+1],-ql[k+2]),dn_add(s[k+2],-s[k+1])); if(SR<0) SR=-dn_div(dn_add(ql[k+2],-qh[k+1]),up_add(s[k+2],-s[k+1]));
            Rend=up_add(qh[k+1],up_mul(SR, SR>=0? du:dl)); if(Rend<0) Rend=0; double v=up_div(up_mul(du,sq3(qh[k+1],Rend)),3.0); if(best<0 || v<best) best=v; }
        if(haveL && haveR && SL+SR>0){ double c=(qh[k+1]-qh[k]+SR*s[k+1]+SL*s[k])/(SL+SR);
            if(c>s[k] && c<s[k+1]){ double l1u=up_add(c,-s[k]), l1d=dn_add(c,-s[k]), l2u=up_add(s[k+1],-c), l2d=dn_add(s[k+1],-c);
                double Lc=up_add(qh[k],up_mul(SL, SL>=0? l1u:l1d)); if(Lc<0) Lc=0; double Rc=up_add(qh[k+1],up_mul(SR, SR>=0? l2u:l2d)); if(Rc<0) Rc=0;
                double v=up_add(up_div(up_mul(l1u,sq3(qh[k],Lc)),3.0),up_div(up_mul(l2u,sq3(qh[k+1],Rc)),3.0)); if(v<best) best=v; } }
        if(best<0){ /* no chord to continue: the largest slice area over the slice */
            iv S=iv_mk(s[k],s[k+1]); iv u1=iv_sqr(S), u2=iv_sqr(iv_sub(S,iv_l(p))), u3=iv_sqr(iv_sub(S,s3));
            double a1=up_add((double)(R1*R1),-u1.lo), a2=up_add((double)(R2*R2),-u2.lo), b=up_add((double)(R3*R3),-u3.lo); double al= a1<a2? a1:a2;
            iv A=area2(iv_pt(al),iv_pt(b),h,h2); best=up_mul(du,A.hi); }
        Thi=up_add(Thi,best); }
    if(Thi<Tlo){ fprintf(stderr,"triple: bounds crossed\n"); exit(3); }
    return iv_mk(Tlo,Thi); }
/* union of the three balls, in units 1 (divided by M^3) */
static iv unionv(long p,long q,long r,long R1,long R2,long R3){
    iv T; int done=0; long d[3][3]={{0,p,q},{p,0,r},{q,r,0}}, R[3]={R1,R2,R3};
    for(int i=0;i<3 && !done;i++) for(int j=0;j<3 && !done;j++) if(i!=j && d[i][j]+R[j]<=R[i]){ int k=3-i-j; T=lensv(R[j],R[k],d[j][k]); done=1; }   /* ball j lies in ball i */
    if(!done) T=triple(p,q,r,R1,R2,R3);
    iv U=iv_add(iv_add(ballv(R1),ballv(R2)),ballv(R3)); U=iv_sub(U,iv_add(iv_add(lensv(R1,R2,p),lensv(R1,R3,q)),lensv(R2,R3,r))); U=iv_add(U,T);
    if(U.lo<0) U.lo=0;
    iv M3=iv_l(M*M*M); return iv_div(U,M3); }
static unsigned long long HSEED=1469598103934665603ULL;   /* set from the head line before any line is read or written */
static unsigned long long linesum(const char* t,size_t n){ unsigned long long h=HSEED; for(size_t q=0;q<n;q++){ h^=(unsigned char)t[q]; h*=1099511628211ULL; } return h; }
static int sigup(long up,long m){ for(int k=1;k<=K;k++) if(up<=(long)RHO20[k]*m) return k; return K+1; }
#define SB (K+1)
#define NS (KMAX+2)
typedef struct { iv U[NS][NS][NS]; char have[NS][NS][NS]; iv UC[2][NS]; char haveC[2][NS]; } ctab;
static void ctab_clear(ctab* c){ memset(c->have,0,sizeof c->have); memset(c->haveC,0,sizeof c->haveC); }
static long SCALE=1;      /* 1 for the bound; 2 in the float modes (corner = midpoint of a box, units 1/(2M)) */
static int FAM=0, DAMAGE=0, NOSECOND=0;
/* union volume at the corner (I, J, Kc) for the slots (e1, e2, e3) */
static iv corner(ctab* c,long I,long J,long Kc,int e1,int e2,int e3,long m,long* nev){
    if(c->have[e1][e2][e3]) return c->U[e1][e2][e3];
    long R1=(long)RHO20[e1]*m*SCALE;
    long R2= e2==SB? (FAM? I:J) : (long)RHO20[e2]*m*SCALE;
    long R3= e3==SB? (FAM? I:J) : (long)RHO20[e3]*m*SCALE;
    iv U=unionv(I,J,Kc,R1,R2,R3); c->U[e1][e2][e3]=U; c->have[e1][e2][e3]=1; (*nev)++; return U; }
/* U3(rho_e1, Jo, Jo) at the corner (I, J, Kc): the lens radius Jo is the one of the OTHER corner of the box */
static iv cornerC(ctab* c,int w,long I,long J,long Kc,long Jo,int e1,long m,long* nev){
    if(c->haveC[w][e1]) return c->UC[w][e1];
    iv U=unionv(I,J,Kc,(long)RHO20[e1]*m*SCALE,Jo,Jo); c->UC[w][e1]=U; c->haveC[w][e1]=1; (*nev)++; return U; }
typedef struct { long i,j,k,m; ctab *lo,*up; long nev; int mid, mv[3]; double wl[NS][NS][NS], wh[NS][NS][NS], el[NS][NS][NS], eh[NS][NS][NS]; char wk[NS][NS][NS]; } bctx;
/* enclosure on the box of W and of exp(-W) for the radii rho_e1, rho_e2, rho_e3 (mid: the float value at the midpoint) */
static void Wbox(bctx* b,int e1,int e2,int e3){ if(b->wk[e1][e2][e3]) return;
    long i=b->i, j=b->j, k=b->k, m=b->m; double l,h;
    long sd= FAM? i:j;                                                      /* lower end of the side that the empty set uses */
    int v2= (long)RHO20[e2]*m<=sd, v3= (long)RHO20[e3]*m<=sd;               /* radius below that side on the whole box */
    if(b->mid){ long I=2*i+1, J=2*j+1, Kc=2*k+1; iv u;
        if(FAM){ u=corner(b->lo,I,J,Kc,e1,v2? SB:e2,v3? SB:e3,m,&b->nev); l=h=0.5*(u.lo+u.hi); }
        else if(v2 && v3 && DAMAGE!=1){ iv a=corner(b->lo,I,J,Kc,e1,SB,e3,m,&b->nev), bb=corner(b->lo,I,J,Kc,e1,e2,SB,m,&b->nev), c=corner(b->lo,I,J,Kc,e1,SB,SB,m,&b->nev);
            l=h=0.5*(a.lo+a.hi)+0.5*(bb.lo+bb.hi)-0.5*(c.lo+c.hi); if(l<0) l=h=0; }
        else { u=corner(b->lo,I,J,Kc,e1,e2,e3,m,&b->nev); l=h=0.5*(u.lo+u.hi); } }
    else if(FAM){ int f2= v2? SB:e2, f3= v3? SB:e3;
        l=corner(b->lo,i,j,k,e1,f2,f3,m,&b->nev).lo; h=corner(b->up,i+1,j+1,k+1,e1,f2,f3,m,&b->nev).hi; }
    else if(v2 && v3 && DAMAGE!=1){
        iv aL=corner(b->lo,i,j,k,e1,SB,e3,m,&b->nev), bL=corner(b->lo,i,j,k,e1,e2,SB,m,&b->nev), cH=cornerC(b->up,0,i+1,j+1,k+1,j,e1,m,&b->nev);
        iv aH=corner(b->up,i+1,j+1,k+1,e1,SB,e3,m,&b->nev), bH=corner(b->up,i+1,j+1,k+1,e1,e2,SB,m,&b->nev), cL=cornerC(b->lo,1,i,j,k,j+1,e1,m,&b->nev);
        l=dn_add(dn_add(aL.lo,bL.lo),-cH.hi); h=up_add(up_add(aH.hi,bH.hi),-cL.lo);
        if(aH.hi<h) h=aH.hi; if(bH.hi<h) h=bH.hi; }
    else { l=corner(b->lo,i,j,k,e1,e2,e3,m,&b->nev).lo; h=corner(b->up,i+1,j+1,k+1,e1,e2,e3,m,&b->nev).hi; }
    if(l<0) l=0; if(!(h>=l)){ fprintf(stderr,"Wbox: bounds crossed (%ld,%ld,%ld) slots %d %d %d: %.17g %.17g\n",i,j,k,e1,e2,e3,l,h); exit(3); }
    b->wl[e1][e2][e3]=l; b->wh[e1][e2][e3]=h; b->el[e1][e2][e3]=iv_exp_pt(-h).lo; b->eh[e1][e2][e3]=iv_exp_pt(-l).hi; b->wk[e1][e2][e3]=1; }
typedef long garr[KMAX+3][KMAX+3][KMAX+3];
/* g[S] = gt of the type with tau_v = 1 exactly for the v in S (bits 1, 2, 4 = x, y, z), sides (A, B, C)/Mg, units 1/(1000 Mg);
   q[S] = 1{g[S] > 0}.  g = 0 if some t_v = 0.  Returns 1 if some value is positive. */
static int fill_g(garr* g,garr* q,int sa,int sb,int sc,long A,long B,long C,long Mg){ int top=K+1, any=0; long f1[2][KMAX+3], f2[2][KMAX+3], f3[2][KMAX+3];
    for(int t=1;t<=top;t++){ f1[1][t]=FT1000[cls(sa,sb,t)]; f1[0][t]=FT1000[cls(t<sa? t:sa,t,t)]; if(DAMAGE==3) f1[1][t]=f1[0][t];
                             f2[1][t]=FT1000[cls(sa,sc,t)]; f2[0][t]=FT1000[cls(t<sa? t:sa,t,t)];
                             f3[1][t]=FT1000[cls(sb,sc,t)]; f3[0][t]=FT1000[cls(t<sb? t:sb,t,t)]; }
    for(int S=0;S<8;S++){ int bx=S&1, by=(S>>1)&1, bz=(S>>2)&1;
        for(int t1=0;t1<=top;t1++) for(int t2=0;t2<=top;t2++) for(int t3=0;t3<=top;t3++){ long v=0;
            if(t1 && t2 && t3){ long a1=f1[bx][t1], a2=f2[by][t2], a3=f3[bz][t3];
                long xa=(a1+a2)*Mg-1000*A, xb=(a1+a3)*Mg-1000*B, xc=(a2+a3)*Mg-1000*C; v=xa; if(xb<v) v=xb; if(xc<v) v=xc; if(v<0) v=0; }
            g[S][t1][t2][t3]=v; q[S][t1][t2][t3]= v>0; if(v>0) any=1; } }
    return any; }
/* in place: G_T = sum over S inside T of (-1)^(|T|-|S|) g_S */
static void moebius(garr* g){ int top=K+1;
    for(int bit=1;bit<8;bit<<=1) for(int T=0;T<8;T++) if(T&bit)
        for(int t1=0;t1<=top;t1++) for(int t2=0;t2<=top;t2++) for(int t3=0;t3<=top;t3++) g[T][t1][t2][t3]-=g[T^bit][t1][t2][t3]; }
#define DIFF(g,u1,u2,u3) (g[u1][u2][u3]-g[u1-1][u2][u3]-g[u1][u2-1][u3]-g[u1][u2][u3-1]+g[u1-1][u2-1][u3]+g[u1-1][u2][u3-1]+g[u1][u2-1][u3-1]-g[u1-1][u2-1][u3-1])
static inline double pos(double v){ return v>0? v:0; }
/* pl, ph: lower and upper end of poly_xyz - 1 from the enclosures wl[S], wh[S] of the eight w_S (S = bits of x, y, z).
   cells: q_x = w7 - w6, q_y = w7 - w5, q_z = w7 - w3, q_xy = w5 + w6 - w4 - w7, q_xz = w3 + w6 - w2 - w7, q_yz = w3 + w5 - w1 - w7 */
#define POLY3 { double qxl=pos(dn_add(wl[7],-wh[6])), qxh=pos(up_add(wh[7],-wl[6])), qyl=pos(dn_add(wl[7],-wh[5])), qyh=pos(up_add(wh[7],-wl[5])), qzl=pos(dn_add(wl[7],-wh[3])), qzh=pos(up_add(wh[7],-wl[3])); \
    double qxyl=pos(dn_add(dn_add(wl[5],wl[6]),-up_add(wh[4],wh[7]))), qxyh=pos(up_add(up_add(wh[5],wh[6]),-dn_add(wl[4],wl[7]))); \
    double qxzl=pos(dn_add(dn_add(wl[3],wl[6]),-up_add(wh[2],wh[7]))), qxzh=pos(up_add(up_add(wh[3],wh[6]),-dn_add(wl[2],wl[7]))); \
    double qyzl=pos(dn_add(dn_add(wl[3],wl[5]),-up_add(wh[1],wh[7]))), qyzh=pos(up_add(up_add(wh[3],wh[5]),-dn_add(wl[1],wl[7]))); \
    pl=pos(dn_add(wl[7],-wh[0])); ph=pos(up_add(wh[7],-wl[0])); \
    if(DAMAGE!=2){ \
        pl=dn_add(pl,dn_add(dn_add(dn_mul(qxl,qyl),dn_mul(qxl,qzl)),dn_mul(qyl,qzl))); \
        pl=dn_add(pl,dn_add(dn_add(dn_mul(qxl,qyzl),dn_mul(qyl,qxzl)),dn_mul(qzl,qxyl))); pl=dn_add(pl,dn_mul(dn_mul(qxl,qyl),qzl)); \
        ph=up_add(ph,up_add(up_add(up_mul(qxh,qyh),up_mul(qxh,qzh)),up_mul(qyh,qzh))); \
        ph=up_add(ph,up_add(up_add(up_mul(qxh,qyzh),up_mul(qyh,qxzh)),up_mul(qzh,qxyh))); ph=up_add(ph,up_mul(up_mul(qxh,qyh),qzh)); } }
/* The level sums of the box.  acc[0], acc[1]: positive and negative terms of the first sum (units 1/(1000 M));
   acc[2], acc[3]: the same for the indicator sum. */
static void levelsum(bctx* b,garr* G,garr* Q,double* acc){ int top=K+1; for(int q=0;q<4;q++) acc[q]=0;
    int Z=0; for(int v=0;v<3;v++) if(b->mv[v]>K) Z|=1<<v;
    for(int u1=1;u1<=top;u1++) for(int u2=1;u2<=top;u2++) for(int u3=1;u3<=top;u3++){
        long D[8], DQ[8]; int any=0; for(int T=0;T<8;T++){ D[T]=DIFF(G[T],u1,u2,u3); DQ[T]=DIFF(Q[T],u1,u2,u3); if(D[T]||DQ[T]) any=1; }
        if(!any) continue;
        int e[3]={u1-1,u2-1,u3-1}, B=0; for(int v=0;v<3;v++) if(e[v]<b->mv[v] && b->mv[v]<=K) B|=1<<v;
        long De[8]={0,0,0,0,0,0,0,0}, DeQ[8]={0,0,0,0,0,0,0,0}; for(int T=0;T<8;T++) if(!(T&Z)){ De[T&B]+=D[T]; DeQ[T&B]+=DQ[T]; }
        int need=0; for(int S=0;S<8;S++) if(De[S]||DeQ[S]) need=1; if(!need) continue;
        double wl[8],wh[8],el[8],eh[8];
        for(int S=0;S<8;S++) if((S&B)==S){ int s1= (S&1)? b->mv[0]:e[0], s2= (S&2)? b->mv[1]:e[1], s3= (S&4)? b->mv[2]:e[2]; Wbox(b,s1,s2,s3);
            wl[S]=b->wl[s1][s2][s3]; wh[S]=b->wh[s1][s2][s3]; el[S]=b->el[s1][s2][s3]; eh[S]=b->eh[s1][s2][s3]; }
        for(int S=0;S<8;S++){ if(!(De[S]||DeQ[S])) continue;
            double lo,hi; int n=__builtin_popcount(S);
            if(n==0){ lo=el[0]; hi=eh[0]; }
            else if(n==1){ /* exp(-w_v)(1 + w_v - w_0) falls in w_v and in w_0 on w_v >= w_0 */
                lo=dn_mul(el[S],dn_add(1.0,pos(dn_add(wh[S],-wh[0]))));
                hi= wl[S]>=wl[0]? up_mul(eh[S],up_add(1.0,up_add(wl[S],-wl[0]))) : eh[0]; }      /* at w_v = max(lower ends), w_0 = its lower end */
            else if(n==2){ int u=S&(-S), v=S^u;
                double pl=dn_add(1.0,dn_add(pos(dn_add(wl[S],-wh[0])), DAMAGE==2? 0.0 : dn_mul(pos(dn_add(wl[S],-wh[u])),pos(dn_add(wl[S],-wh[v])))));
                double ph=up_add(1.0,up_add(pos(up_add(wh[S],-wl[0])), DAMAGE==2? 0.0 : up_mul(pos(up_add(wh[S],-wl[u])),pos(up_add(wh[S],-wl[v])))));
                lo=dn_mul(el[S],pl); hi=up_mul(eh[S],ph); }
            else { double pl,ph; POLY3
                lo=dn_mul(el[7],dn_add(1.0,pl)); hi=up_mul(eh[7],up_add(1.0,ph)); }
            if(De[S]>0) acc[0]=dn_add(acc[0],dn_mul((double)De[S],lo)); else if(De[S]<0) acc[1]=up_add(acc[1],up_mul((double)(-De[S]),hi));
            if(DeQ[S]>0) acc[2]=dn_add(acc[2],dn_mul((double)DeQ[S],lo)); else if(DeQ[S]<0) acc[3]=up_add(acc[3],up_mul((double)(-DeQ[S]),hi)); } } }
/* The box (i, j, k).  On the box: H(a, b, c) >= H/(1000 M) + Q * mu.  Returns 0 if gt = 0 everywhere on the box. */
static int boxH(bctx* b,double* H,double* Q,double* acc){ long i=b->i, j=b->j, k=b->k, m=b->m;
    int sa=sigup(i+1,m), sb=sigup(j+1,m), sc=sigup(k+1,m); *H=*Q=0;
    static __thread garr G[8], Qg[8];
    if(!fill_g(G,Qg,sa,sb,sc,i+1,j+1,k+1,M)) return 0;
    moebius(G); moebius(Qg); if(NOSECOND) memset(Qg,0,sizeof Qg);
    b->mv[0]=sb; b->mv[1]=sc; b->mv[2]=sc; memset(b->wk,0,sizeof b->wk); b->mid=0; levelsum(b,G,Qg,acc);
    *H=pos(dn_add(acc[0],-acc[1])); *Q=pos(dn_add(acc[2],-acc[3])); return 1; }
/* FLOAT ONLY: H at the midpoint of the box, in units 1/(1000 * 2M)  (M is doubled and SCALE = 2 by the caller; b->lo is used) */
static double midH(bctx* b){ long i=b->i, j=b->j, k=b->k, m=b->m;
    int sa=sigup(i+1,m), sb=sigup(j+1,m), sc=sigup(k+1,m);
    static __thread garr G[8], Qg[8]; double acc[4];
    if(!fill_g(G,Qg,sa,sb,sc,2*i+1,2*j+1,2*k+1,M)) return 0;
    moebius(G); memset(Qg,0,sizeof Qg); b->mv[0]=sb; b->mv[1]=sc; b->mv[2]=sc; ctab_clear(b->lo); memset(b->wk,0,sizeof b->wk); b->mid=1; levelsum(b,G,Qg,acc); return acc[0]-acc[1]; }
static int insample(long i,long j,long k,long n){ unsigned long long h=(unsigned long long)i*73856093ULL ^ (unsigned long long)j*19349663ULL ^ (unsigned long long)k*83492791ULL; h^=h>>13; h*=0x9E3779B97F4A7C15ULL; h^=h>>29; return (long)(h%(unsigned long long)n)==0; }
int main(int argc,char** argv){ fesetround(FE_UPWARD); if(!iv_check()){ printf("NO BOUND: rounding\n"); return 1; }
    if(getenv("DAMAGE")) DAMAGE=atoi(getenv("DAMAGE")); if(getenv("NOSECOND")) NOSECOND=1; if(getenv("FAM") && !strcmp(getenv("FAM"),"E")) FAM=1;
    int pmode= argc>=7 && !strcmp(argv[1],"P"), smode= argc>=5 && !strcmp(argv[1],"S");
    int hmode= argc>=7 && (!strcmp(argv[1],"H") || pmode), fmode= argc>=4 && !strcmp(argv[1],"F"); if(hmode||fmode||smode){ argv++; argc--; }
    if(argc<4 && !hmode && !fmode){ fprintf(stderr,"usage: O1 TABLE m CKPT [N]\n"); return 2; }
    read_table(argv[1]); long m=atol(argv[2]); if(m<1) return 2; M=20*m;
    if(hmode){ if(argc>6) NSL=atoi(argv[6]); } else if(fmode){ if(argc>3) NSL=atoi(argv[3]); } else if(argc>4) NSL=atoi(argv[4]);
    if(NSL<4 || NSL>1024) return 2; for(int k=0;k<=NSL;k++) WN[k]=0.5*(1-cos(M_PI*k/NSL));
    if(M>1000){ fprintf(stderr,"M too large for the exact whole numbers of this program\n"); return 2; }
    if(DAMAGE) printf("DAMAGED COPY %d: NOT A BOUND\n",DAMAGE);
    long kmax=(2L*FMAX1000*M)/1000+1; long NG=kmax+1;
    if(hmode){ long i=atol(argv[3]), j=atol(argv[4]), k=atol(argv[5]); if(!(1<=i && i<=j && j<=k && k+1<=i+j)){ printf("box not allowed\n"); return 2; }
        static ctab lo, up; static bctx b; b.i=i; b.j=j; b.k=k; b.m=m; b.lo=&lo; b.up=&up; b.nev=0; ctab_clear(&lo); ctab_clear(&up);
        if(pmode){ SCALE=2; M=2*M; double h=midH(&b);
            printf("point (%ld,%ld,%ld)/%ld family %s: H = %.10g\n",2*i+1,2*j+1,2*k+1,M,FAM?"E":"M",h/(1000.0*M)); return 0; }
        double H,Q,acc[4]; boxH(&b,&H,&Q,acc);
        printf("box (%ld,%ld,%ld)/%ld family %s: sum >= %.12g  (positive terms %.12g, negative terms %.12g, %ld union volumes); indicator sum >= %.9g (%.9g, %.9g); with the second part: H >= %.12g on average\n",i,j,k,M,FAM?"E":"M",H/(1000.0*M),acc[0]/(1000.0*M),acc[1]/(1000.0*M),b.nev,Q,acc[2],acc[3],H/(1000.0*M)+Q/(4.0*M)); return 0; }
    if(fmode){ /* midpoint rule over all boxes i <= j <= k, k + 1 <= i + j, with the share of the box that lies in a < b < c */
        double sr=0; SCALE=2; long Msave=M; M=2*Msave;
        #pragma omp parallel for schedule(dynamic,1) reduction(+:sr)
        for(long i=1;i<=kmax;i++){ ctab* c=malloc(sizeof(ctab)); bctx* b=malloc(sizeof(bctx)); b->lo=c; b->up=c; b->m=m; b->nev=0;
            for(long j=i;j<=kmax;j++) for(long k=j;k<=kmax && k+1<=i+j;k++){ b->i=i; b->j=j; b->k=k; double h=midH(b);
                double sh= (i==j && j==k)? 1.0/6 : (i==j || j==k)? 0.5 : 1.0; double w=sh*(2*i+1.0)*(2*j+1.0)*(2*k+1.0)/8.0; sr+=w*h; }
            free(c); free(b); }
        double Md=(double)Msave, den=pow(Md,6)*1000.0*2*Md; double c8=8*M_PI*M_PI;
        printf("FLOAT, midpoint rule, family %s, boxes of side 1/%ld, %d slices: G = %.7f\n",FAM?"E":"M",Msave,NSL,c8*sr/den); return 0; }
    if(smode){ /* NOT A BOUND: every n-th box (by a fixed hash): the box bound and the midpoint value */
        long n=atol(argv[3]); if(n<1) return 2; if(argc>4) NSL=atoi(argv[4]); for(int k=0;k<=NSL;k++) WN[k]=0.5*(1-cos(M_PI*k/NSL));
        double s1=0, s2=0, sm=0; long nb=0, nu=0; double t0=omp_get_wtime();
        #pragma omp parallel for schedule(dynamic,1) reduction(+:s1,s2,nb,nu)
        for(long i=1;i<=kmax;i++){ ctab* A=malloc(sizeof(ctab)); ctab* Bt=malloc(sizeof(ctab)); bctx* b=malloc(sizeof(bctx)); b->m=m; b->nev=0; b->lo=A; b->up=Bt; fesetround(FE_UPWARD);
            for(long j=i;j<=kmax;j++) for(long k=j;k<=kmax && k+1<=i+j;k++){ if(!insample(i,j,k,n)) continue; ctab_clear(A); ctab_clear(Bt);
                double H,Q,acc[4]; b->i=i; b->j=j; b->k=k; if(!boxH(b,&H,&Q,acc)) continue; nb++;
                double mult= (i==j && j==k)? 1 : (i==j || j==k)? 3 : 6;
                s1+=mult*(2*i+1.0)*(2*j+1.0)*(2*k+1.0)*H; s2+=mult*(double)i*j*k*Q; }
            nu+=b->nev; free(A); free(Bt); free(b); }
        double t1=omp_get_wtime(); double Md=(double)M; double g1=M_PI*M_PI*s1/(6*pow(Md,6)*1000*Md), g2=M_PI*M_PI*s2/(3*pow(Md,7));
        SCALE=2; long Msave=M; M=2*Msave;
        #pragma omp parallel for schedule(dynamic,1) reduction(+:sm)
        for(long i=1;i<=kmax;i++){ ctab* c=malloc(sizeof(ctab)); bctx* b=malloc(sizeof(bctx)); b->lo=c; b->up=c; b->m=m; b->nev=0;
            for(long j=i;j<=kmax;j++) for(long k=j;k<=kmax && k+1<=i+j;k++){ if(!insample(i,j,k,n)) continue; b->i=i; b->j=j; b->k=k; double h=midH(b);
                double sh= (i==j && j==k)? 1.0/6 : (i==j || j==k)? 0.5 : 1.0; sm+=sh*(2*i+1.0)*(2*j+1.0)*(2*k+1.0)/8.0*h; }
            free(c); free(b); }
        double gm=8*M_PI*M_PI*sm/(pow((double)Msave,6)*1000.0*2*Msave);
        printf("SAMPLE (NOT A BOUND), family %s, side 1/%ld, every %ld-th box, %ld boxes used, %d threads: first part %.7f, second part %.7f, sum %.7f; midpoint float %.7f; ratio %.4f\n",FAM?"E":"M",Msave,n,nb,omp_get_max_threads(),n*g1,n*g2,n*(g1+g2),n*gm,(g1+g2)/gm);
        printf("SAMPLE: %.1f s for the box bounds, %ld union volumes (%.0f per box, no sharing of corners); for all boxes about %.1f hours with this number of threads if corners are shared (half)\n",t1-t0,nu,(double)nu/(nb? nb:1),(t1-t0)*n/3600.0/2); return 0; }
    double* v[2]; for(int q=0;q<2;q++) v[q]=calloc(NG,sizeof(double)); long* nbx=calloc(NG,sizeof(long)); long* nvx=calloc(NG,sizeof(long)); char* done=calloc(NG,1);
    /* checkpoint: a head line and one line per finished group (a group is all boxes with the same j - i) */
    char head[240]; if(!strcmp(SRCSUM,"none")){ printf("NO BOUND: build with the sum of the sources (run script)\n"); return 1; } unsigned long long th=1469598103934665603ULL; for(int k=0;k<=K;k++){ th^=(unsigned long long)RHO20[k]; th*=1099511628211ULL; } for(int c=0;c<NCL;c++){ th^=(unsigned long long)FT1000[c]; th*=1099511628211ULL; }
    snprintf(head,240,"O1-2 src=" SRCSUM " fam=%s K=%d M=%ld N=%d groups=%ld second=%d damage=%d table=%016llx",FAM?"E":"M",K,M,NSL,NG,!NOSECOND,DAMAGE,th); long nread=0; { unsigned long long h=1469598103934665603ULL; for(const char* q=head;*q;q++){ h^=(unsigned char)*q; h*=1099511628211ULL; } HSEED=h; }
    FILE* ft=fopen(argv[3],"r");
    if(ft){ char line[500]; if(fgets(line,500,ft)){ line[strcspn(line,"\n")]=0; if(strcmp(line,head)){ printf("checkpoint %s belongs to another run (%s): stop\n",argv[3],line); return 1; }
            long g,bb,u; double x[2]; while(fgets(line,500,ft)){ size_t L=strlen(line); if(L==0 || line[L-1]!='\n') continue;
                unsigned long long cs; char* ps=strstr(line," sum ");
                if(!ps || sscanf(line,"group %ld %la %la %ld %ld sum %llx end",&g,&x[0],&x[1],&bb,&u,&cs)!=6 || !strstr(line," end") || g<0 || g>=NG) continue;
                if(cs!=linesum(line,(size_t)(ps-line))) continue;                                       /* a damaged line is not used */
                int ok=1; for(int q=0;q<2;q++) if(!(x[q]>=0) || !isfinite(x[q])) ok=0; if(!ok) continue;
                if(done[g]){ printf("NO BOUND: checkpoint %s has group %ld twice\n",argv[3],g); return 1; } done[g]=1; nread++; for(int q=0;q<2;q++) v[q][g]=x[q]; nbx[g]=bb; nvx[g]=u; } }
        fclose(ft); }
    if(!nread){ ft=fopen(argv[3],"w"); if(!ft){ printf("cannot write the checkpoint\n"); return 1; } fprintf(ft,"%s\n",head); fclose(ft); }
    else { ft=fopen(argv[3],"a"); if(!ft){ printf("cannot write the checkpoint\n"); return 1; } fputc('\n',ft); fclose(ft); }   /* a broken last line stays alone */
    printf("checkpoint %s: %ld of %ld groups read\n",argv[3],nread,NG); fflush(stdout);
    int badr=0; double PI2=dn_mul(IV_PI.lo,IV_PI.lo);
    #pragma omp parallel
    { fesetround(FE_UPWARD); ctab* A=malloc(sizeof(ctab)); ctab* Bt=malloc(sizeof(ctab)); bctx* b=malloc(sizeof(bctx)); b->m=m;
      #pragma omp for schedule(dynamic,1)
      for(long dj=0;dj<NG;dj++){ if(done[dj]) continue; double t[2]={0,0}; long mb=0; b->nev=0;
        for(long dk=dj;dk<=kmax;dk++){ ctab_clear(A); ctab_clear(Bt);
          for(long i=1;i+dk<=kmax;i++){ long j=i+dj, k=i+dk; if(k+1>i+j) continue;
            double H,Q,acc[4]; b->i=i; b->j=j; b->k=k; b->lo=A; b->up=Bt; int used=boxH(b,&H,&Q,acc);
            { ctab* tt=A; A=Bt; Bt=tt; ctab_clear(Bt); }
            if(!used) continue; mb++;
            int mult= (i==j && j==k)? 1 : (i==j || j==k)? 3 : 6;                       /* six times the share of the box in a < b < c */
            double w=dn_mul((double)((2*i+1)*(2*j+1)*(2*k+1)*mult),PI2), w2=dn_mul((double)(i*j*k*mult),PI2);
            t[0]=dn_add(t[0],dn_mul(w,H)); t[1]=dn_add(t[1],dn_mul(w2,Q)); } }
        int okr=iv_check();
        #pragma omp critical
        { if(!okr) badr++; else { for(int q=0;q<2;q++) v[q][dj]=t[q]; nbx[dj]=mb; nvx[dj]=b->nev; done[dj]=1;
            char ln[400]; int nl=snprintf(ln,400,"group %ld %a %a %ld %ld",dj,t[0],t[1],mb,b->nev);
            FILE* fa=fopen(argv[3],"a"); if(fa){ fprintf(fa,"%s sum %016llx end\n",ln,linesum(ln,(size_t)nl)); fclose(fa); } } } }
      free(A); free(Bt); free(b); }
    if(badr || !iv_check()){ printf("NO BOUND: rounding\n"); return 1; }
    double tot[2]={0,0}; long nbox=0,nevt=0;
    for(long g=0;g<NG;g++){ if(!done[g]){ printf("NO BOUND: a group is missing\n"); return 1; } for(int q=0;q<2;q++) tot[q]=dn_add(tot[q],v[q][g]); nbox+=nbx[g]; nevt+=nvx[g]; }
    double M6=up_mul((double)(M*M*M),(double)(M*M*M));
    /* first part:  8 pi^2 (mult/6) (2i+1)(2j+1)(2k+1)/(8 M^6) H/(1000 M) = pi^2 mult (2i+1)(2j+1)(2k+1) H / (6 M^6 1000 M)
       second part: 8 pi^2 (mult/6) (i j k / M^3) (1/M^3) Q / (4 M)        = pi^2 mult i j k Q / (3 M^7)                      */
    double den1=up_mul(up_mul(up_mul(6.0,M6),1000.0),(double)M), den2=up_mul(up_mul(3.0,M6),(double)M);
    double G[2]; G[0]=dn_div(tot[0],den1); G[1]=dn_div(tot[1],den2);
    double Gt=dn_add(G[0],G[1]);
    if(!(Gt>=0) || !isfinite(Gt)){ printf("NO BOUND\n"); return 1; }
    printf("table %s: K=%d, %d classes, F=%d/1000, monotone; family %s\n",argv[1],K,NCL,FMAX1000,FAM?"E":"M");
    printf("boxes of side 1/%ld with i <= j <= k inside the region and gt > 0 somewhere: %ld; union volumes: %ld; slices %d\n",M,nbox,nevt,NSL);
    /* safe decimals: (floor(G 10^10) - 1)/10^10; the library may round the print up by one unit, which the -1 covers */
    #define SD(x) ((floor(dn_mul((x),1e10))-1.0>0? floor(dn_mul((x),1e10))-1.0 : 0.0)/1e10)
    printf("first part   >= %.10f  (%a)\n",SD(G[0]),G[0]);
    printf("second part  >= %.10f  (%a)\n",SD(G[1]),G[1]);
    printf("O1: G >= %.10f  (%a)\n",SD(Gt),Gt);
    if(DAMAGE) printf("DAMAGED COPY %d: NOT A BOUND\n",DAMAGE);
    return 0; }
