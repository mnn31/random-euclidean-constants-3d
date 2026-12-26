/* B2k.c -- B2.c with (1) a checkpoint, (2) a fixed order of the additions (the result does not depend on the threads),
   (3) a third part: the boxes k = i + j, which the line c = a + b cuts, with the exact weight of their part c <= a + b.
   usage: B2k TABLE m CKPT [N]       B2k H TABLE m i j k [N]  (test: one box, also a cut one)
   The rule for the boxes that lie inside the region of the triangles is the rule of B2.c, unchanged (first and second part).
   B2.c -- lower bound of G(f) (program B of the note on the lower bound for the 3D tour constant; second writer).
   usage: B2 TABLE m [N]          boxes of side 1/(20 m); N slices for the intersection of three balls (default 48)
          B2 U M p q r r1 r2 r3 [N]    test: enclosure of the union volume, sides p, q, r (x1x2, x1x3, x2x3) and radii in units 1/M
          B2 H TABLE m i j k [N]       test: the bound of H in the box (i, j, k)
   All lengths are whole numbers in units of 1/M, M = 20 m.  A box is (i/M, (i+1)/M] x (j/M, (j+1)/M] x (k/M, (k+1)/M], 1 <= i <= j <= k,
   k + 1 <= i + j (then every point of the box is a triangle); boxes with i = 0 and boxes cut by c = a + b are left out (H >= 0).
   Vertex 1 has the sides a, b; vertex 2 the sides a, c; vertex 3 the sides b, c.  Longer side: R_1 = max(a, b) in (j/M, (j+1)/M],
   R_2 = R_3 in (k/M, (k+1)/M].
   Corner (I, J, K) with slots (e1, e2, e3): the triangle with sides (I, J, K)/M and radii r_v = R_v of the corner (J, K, K) if e_v = 0
   and rho_{e_v} otherwise.  The upper corner of the box (i, j, k) is the lower corner of the box (i+1, j+1, k+1), so one enclosure of
   the union volume serves both.
   Union volume: balls and lenses in closed form; the intersection of three balls is the lens of the two others if one ball lies in
   another, and otherwise the integral of the slice areas A(s) at right angles to x1x2, with A^(1/2) concave (Brunn-Minkowski):
   from below the squares of the chords, from above the squares of the continued chords of the neighbour slices. */
#include "ivl.h"
#include "tab.h"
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
static iv unionv(long p,long q,long r,long R1,long R2,long R3,iv* Tout){
    if(R1<p || R1<q || R2<p || R2<r || R3<q || R3<r){ fprintf(stderr,"unionv: a radius below a side\n"); exit(3); }
    iv T; int done=0; long d[3][3]={{0,p,q},{p,0,r},{q,r,0}}, R[3]={R1,R2,R3};
    for(int i=0;i<3 && !done;i++) for(int j=0;j<3 && !done;j++) if(i!=j && d[i][j]+R[j]<=R[i]){ int k=3-i-j; T=lensv(R[j],R[k],d[j][k]); done=1; }   /* ball j lies in ball i */
    if(!done) T=triple(p,q,r,R1,R2,R3);
    if(Tout) *Tout=T;
    iv U=iv_add(iv_add(ballv(R1),ballv(R2)),ballv(R3)); U=iv_sub(U,iv_add(iv_add(lensv(R1,R2,p),lensv(R1,R3,q)),lensv(R2,R3,r))); U=iv_add(U,T);
    iv M3=iv_l(M*M*M); if(Tout) *Tout=iv_div(T,M3); return iv_div(U,M3); }
static int sigup(long up,long m){ for(int k=1;k<=K;k++) if(up<=(long)RHO20[k]*m) return k; return K+1; }
typedef struct { iv U[KMAX+1][KMAX+1][KMAX+1]; double elo[KMAX+1][KMAX+1][KMAX+1], ehi[KMAX+1][KMAX+1][KMAX+1]; char have[KMAX+1][KMAX+1][KMAX+1]; } ctab;   /* elo <= exp(-U) <= ehi */
static void corner(ctab* c,long I,long J,long Kk,int e1,int e2,int e3,long m,long* nev){
    if(c->have[e1][e2][e3]) return;
    long R1= e1? (long)RHO20[e1]*m : J, R2= e2? (long)RHO20[e2]*m : Kk, R3= e3? (long)RHO20[e3]*m : Kk;
    iv U=unionv(I,J,Kk,R1,R2,R3,NULL); c->U[e1][e2][e3]=U; c->elo[e1][e2][e3]=iv_exp_pt(-U.hi).lo; c->ehi[e1][e2][e3]=iv_exp_pt(-U.lo).hi; c->have[e1][e2][e3]=1; (*nev)++; }
/* sum over u of d(u) S(u) from below, d the third backward difference of the array g (zero outside m <= t <= K+1):
   terms with d > 0 take the lower bound of exp(-U) at the upper corner, terms with d < 0 the upper bound at the lower corner */
typedef long garr[KMAX+3][KMAX+3][KMAX+3];
static double survsum(garr g,int m1,int m2,int m3,long i,long j,long k,long lk,long m,ctab* lo,ctab* up,long* nev,double* pos,double* neg){ int top=K+1; double P=0, Ng=0;
    for(int u1=m1;u1<=top;u1++) for(int u2=m2;u2<=top;u2++) for(int u3=m3;u3<=top;u3++){
        long d=g[u1][u2][u3]-g[u1-1][u2][u3]-g[u1][u2-1][u3]-g[u1][u2][u3-1]+g[u1-1][u2-1][u3]+g[u1-1][u2][u3-1]+g[u1][u2-1][u3-1]-g[u1-1][u2-1][u3-1];
        if(d==0) continue; int e1= u1==m1? 0:u1-1, e2= u2==m2? 0:u2-1, e3= u3==m3? 0:u3-1;
        if(d>0){ corner(up,i+1,j+1,k+1,e1,e2,e3,m,nev); P=dn_add(P,dn_mul((double)d,up->elo[e1][e2][e3])); }
        else   { corner(lo,i,j,lk,e1,e2,e3,m,nev);      Ng=up_add(Ng,up_mul((double)(-d),lo->ehi[e1][e2][e3])); } }
    if(pos) *pos=P; if(neg) *neg=Ng; double H=dn_add(P,-Ng); return H>0? H:0.0; }
/* the box (i, j, k).  Returns H0 with H >= H0/(1000 M) in the box (0 and used = 0 if g_lo = 0), and for every non-empty set E of edges
   (bit 0: side a, bit 1: side b, bit 2: side c) a number Q[E] with
       H(a, b, c) >= H0/(1000 M) + sum_E Q[E] min over e in E of (upper end of e - e)        for all (a, b, c) of the box:
   for a class vector t with g_lo(t) > 0 let E_t be the set of the edges whose value f + f' - upper end is less than 1/M above the
   smallest of the three; then g(t) >= g_lo(t) + min over E_t of (upper end - side), and Q[E] is a lower bound of
   P(closed, g_lo(t) > 0, E_t = E), by the same survival form with the function 1{g_lo(t) > 0, E_t = E} in the place of g. */
static int EXTRA=1;
/* lk: third side of the lower corner (i, j, lk); lk = k for a box inside the region, lk = k - 1 for a cut box (then no second part) */
static double boxH(long i,long j,long k,long lk,long m,ctab* lo,ctab* up,long* nev,double* pos,double* neg,int* used,double* Q){
    int sa=sigup(i+1,m), sb=sigup(j+1,m), sc=sigup(k+1,m), m1=sb, m2=sc, m3=sc, top=K+1; *used=0; for(int E=0;E<8;E++) Q[E]=0;
    static __thread garr g, ind; static __thread unsigned char msk[KMAX+3][KMAX+3][KMAX+3];
    { long f1=FT1000[cls(sa,sb,top)], f2=FT1000[cls(sa,sc,top)], f3=FT1000[cls(sb,sc,top)];
      long v=(f1+f2)*M-1000*(i+1), w=(f1+f3)*M-1000*(j+1), x=(f2+f3)*M-1000*(k+1); if(w<v) v=w; if(x<v) v=x; if(v<=0) return 0.0; }
    int seen[8]={0,0,0,0,0,0,0,0};
    for(int t1=0;t1<=top;t1++) for(int t2=0;t2<=top;t2++) for(int t3=0;t3<=top;t3++){ long v=0; int mk=0;
        if(t1>=m1 && t2>=m2 && t3>=m3){ long f1=FT1000[cls(sa,sb,t1)], f2=FT1000[cls(sa,sc,t2)], f3=FT1000[cls(sb,sc,t3)];
            long xa=(f1+f2)*M-1000*(i+1), xb=(f1+f3)*M-1000*(j+1), xc=(f2+f3)*M-1000*(k+1); v=xa; if(xb<v) v=xb; if(xc<v) v=xc;
            if(v>0){ mk=(xa-v<1000? 1:0)|(xb-v<1000? 2:0)|(xc-v<1000? 4:0); seen[mk]=1; } else v=0; }
        g[t1][t2][t3]=v; msk[t1][t2][t3]=(unsigned char)mk; }
    *used=1; double H=survsum(g,m1,m2,m3,i,j,k,lk,m,lo,up,nev,pos,neg);
    if(EXTRA && lk==k) for(int E=1;E<8;E++){ if(!seen[E]) continue;
        for(int t1=0;t1<=top;t1++) for(int t2=0;t2<=top;t2++) for(int t3=0;t3<=top;t3++) ind[t1][t2][t3]= msk[t1][t2][t3]==E;
        Q[E]=survsum(ind,m1,m2,m3,i,j,k,lk,m,lo,up,nev,NULL,NULL); }
    return H; }

/* A cut box: 1 <= i <= j, k = i + j.  Its points with c <= a + b are triangles; all of them have sides at most (i+1, j+1, k+1)/M, a triangle
   that is not flat, and at least (i, j, k-1)/M, also a triangle that is not flat (k - 1 >= j because i >= 1), and longer sides R_1 > j/M,
   R_2, R_3 > k/M > (k-1)/M.  So the bound of H of the note holds on that part with U^hi at the corner (i+1, j+1, k+1) and U^lo at the
   corner (i, j, k-1) (with the radii of that corner, which are not larger).  The weight of the part: with a = (i+x)/M, b = (j+y)/M,
   c = (k+z)/M the part is z <= x + y, and the integral of x^p y^q z^r over it is 1/((p+1)(q+1)(r+1)) - p! q!/((p+q+2)! (p+q+r+3)), so
       integral of a b c = [600 ijk + 330 (jk + ik) + 270 ij + 174 k + 156 (i + j) + 85] / (720 M^6).
   Boxes with k = i + j + 1 (one sixth of them are triangles, the upper corner is flat) and with i = 0 are left out. */
int main(int argc,char** argv){ fesetround(FE_UPWARD); if(!iv_check()){ printf("NO BOUND: rounding\n"); return 1; }
    int hmode= argc>=7 && !strcmp(argv[1],"H"); if(hmode){ argv++; argc--; }
    if(argc<4 && !hmode){ fprintf(stderr,"usage: B2k TABLE m CKPT [N]\n"); return 2; }
    read_table(argv[1]); long m=atol(argv[2]); if(m<1) return 2; M=20*m; if(getenv("NOEXTRA")) EXTRA=0;
    if(hmode){ if(argc>6) NSL=atoi(argv[6]); } else if(argc>4) NSL=atoi(argv[4]);
    if(NSL<4 || NSL>1024) return 2; for(int k=0;k<=NSL;k++) WN[k]=0.5*(1-cos(M_PI*k/NSL));
    if(M>2000){ fprintf(stderr,"M too large for the exact whole numbers of this program\n"); return 2; }
    if(hmode){ long i=atol(argv[3]), j=atol(argv[4]), k=atol(argv[5]); if(!(1<=i && i<=j && j<=k && k<=i+j)){ printf("box not allowed\n"); return 2; }
        static ctab lo, up; long nev=0; double P=0,Ng=0,Q[8]; int used; double H=boxH(i,j,k, k==i+j? k-1:k, m,&lo,&up,&nev,&P,&Ng,&used,Q);
        printf("box (%ld,%ld,%ld)/%ld%s: H >= %.12g  (positive terms %.12g, negative terms %.12g, %ld union volumes)\n",i,j,k,M,k==i+j?" (cut)":"",H/(1000.0*M),P/(1000.0*M),Ng/(1000.0*M),nev);
        printf("probabilities Q[E], E = a, b, ab, c, ac, bc, abc: %.9g %.9g %.9g %.9g %.9g %.9g %.9g\n",Q[1],Q[2],Q[3],Q[4],Q[5],Q[6],Q[7]); return 0; }
    long kmax=(2L*FMAX1000*M)/1000+1; long NG=kmax+1;
    double* v1=calloc(NG,sizeof(double)); double* v2=calloc(NG,sizeof(double)); double* v3=calloc(NG,sizeof(double)); long* nbx=calloc(NG,sizeof(long)); long* ncx=calloc(NG,sizeof(long)); long* nvx=calloc(NG,sizeof(long)); char* done=calloc(NG,1);
    /* checkpoint: a head line and one line per finished group (a group is all boxes with the same j - i) */
    char head[200]; unsigned long long th=1469598103934665603ULL; for(int k=0;k<=K;k++){ th^=(unsigned long long)RHO20[k]; th*=1099511628211ULL; } for(int c=0;c<NCL;c++){ th^=(unsigned long long)FT1000[c]; th*=1099511628211ULL; }
    snprintf(head,200,"B2k-1 K=%d M=%ld N=%d extra=%d groups=%ld table=%016llx",K,M,NSL,EXTRA,NG,th); long nread=0;
    FILE* ft=fopen(argv[3],"r");
    if(ft){ char line[400]; if(fgets(line,400,ft)){ line[strcspn(line,"\n")]=0; if(strcmp(line,head)){ printf("checkpoint %s belongs to another run (%s): stop\n",argv[3],line); return 1; }
            long g,b,c,u; double x1,x2,x3; while(fgets(line,400,ft)){ if(line[strlen(line)-1]!='\n') continue; if(sscanf(line,"group %ld %la %la %la %ld %ld %ld end",&g,&x1,&x2,&x3,&b,&c,&u)!=7 || !strstr(line," end") || g<0 || g>=NG) continue;
                if(!(x1>=0) || !(x2>=0) || !(x3>=0) || !isfinite(x1) || !isfinite(x2) || !isfinite(x3)) continue;
                if(!done[g]){ done[g]=1; nread++; } v1[g]=x1; v2[g]=x2; v3[g]=x3; nbx[g]=b; ncx[g]=c; nvx[g]=u; } }
        fclose(ft); }
    if(!nread){ ft=fopen(argv[3],"w"); if(!ft){ printf("cannot write the checkpoint\n"); return 1; } fprintf(ft,"%s\n",head); fclose(ft); }
    else { ft=fopen(argv[3],"a"); if(!ft){ printf("cannot write the checkpoint\n"); return 1; } fputc('\n',ft); fclose(ft); }   /* a broken last line stays alone */
    printf("checkpoint %s: %ld of %ld groups read\n",argv[3],nread,NG); fflush(stdout);
    int badr=0; double PI2=dn_mul(IV_PI.lo,IV_PI.lo);
    #pragma omp parallel
    { fesetround(FE_UPWARD); ctab* A=malloc(sizeof(ctab)); ctab* B=malloc(sizeof(ctab)); ctab* C=malloc(sizeof(ctab));
      #pragma omp for schedule(dynamic,1)
      for(long dj=0;dj<NG;dj++){ if(done[dj]) continue; double t1=0,t2=0,t3=0; long mb=0,mc=0,mev=0;
        for(long dk=dj;dk<=kmax;dk++){ memset(A->have,0,sizeof A->have); memset(B->have,0,sizeof B->have);
          for(long i=1;i+dk<=kmax;i++){ long j=i+dj, k=i+dk; if(k>i+j) continue;
            double P=0,Ng=0,Q[8]; int used; int mult= (i==j && j==k)? 1 : (i==j || j==k)? 3 : 6;
            if(k==i+j){ memset(C->have,0,sizeof C->have); double H=boxH(i,j,k,k-1,m,C,B,&mev,&P,&Ng,&used,Q);
                { ctab* t=A; A=B; B=t; memset(B->have,0,sizeof B->have); }
                if(!used) continue; mc++;
                long Nw=600*i*j*k+330*(j*k+i*k)+270*i*j+174*k+156*(i+j)+85;
                t3=dn_add(t3,dn_mul(dn_mul((double)(Nw*mult),PI2),H)); continue; }
            double H=boxH(i,j,k,k,m,A,B,&mev,&P,&Ng,&used,Q);
            { ctab* t=A; A=B; B=t; memset(B->have,0,sizeof B->have); }
            if(!used) continue; mb++;
            double w=dn_mul((double)((2*i+1)*(2*j+1)*(2*k+1)*mult),PI2); t1=dn_add(t1,dn_mul(w,H));
            double q1=dn_add(dn_add(Q[1],Q[2]),Q[4]), q2=dn_add(dn_add(Q[3],Q[5]),Q[6]), q3=Q[7];
            double qs=dn_add(dn_add(dn_mul(8.0,q1),dn_mul(5.3333333333333330,q2)),dn_mul(4.0,q3));
            double w2=dn_mul((double)(i*j*k*mult),PI2); t2=dn_add(t2,dn_mul(w2,qs)); } }
        int okr=iv_check();
        #pragma omp critical
        { if(!okr) badr++; else { v1[dj]=t1; v2[dj]=t2; v3[dj]=t3; nbx[dj]=mb; ncx[dj]=mc; nvx[dj]=mev; done[dj]=1;
            FILE* fa=fopen(argv[3],"a"); if(fa){ fprintf(fa,"group %ld %a %a %a %ld %ld %ld end\n",dj,t1,t2,t3,mb,mc,mev); fclose(fa); } } } }
      free(A); free(B); free(C); }
    if(badr || !iv_check()){ printf("NO BOUND: rounding\n"); return 1; }
    double tot1=0,tot2=0,tot3=0; long nbox=0,ncut=0,nevt=0;
    for(long g=0;g<NG;g++){ if(!done[g]){ printf("NO BOUND: a group is missing\n"); return 1; } tot1=dn_add(tot1,v1[g]); tot2=dn_add(tot2,v2[g]); tot3=dn_add(tot3,v3[g]); nbox+=nbx[g]; ncut+=ncx[g]; nevt+=nvx[g]; }
    double M6=up_mul((double)(M*M*M),(double)(M*M*M));
    double den=up_mul(up_mul(up_mul(6.0,M6),1000.0),(double)M), den2=up_mul(up_mul(12.0,M6),(double)M), den3=up_mul(up_mul(up_mul(540.0,M6),1000.0),(double)M);
    /* first part: pi^2 (2i+1)(2j+1)(2k+1) mult H0 / (6 M^6 1000 M); second: pi^2 mult ijk (16 c_E) Q / (12 M^7); third: 8 pi^2 (mult/6) N H0 / (720 M^6 1000 M) = pi^2 mult N H0 / (540 M^6 1000 M) */
    double G1=dn_div(tot1,den), G2=dn_div(tot2,den2), G3=dn_div(tot3,den3), G12=dn_add(G1,G2), G=dn_add(G12,G3);
    if(!(G>=0) || !isfinite(G)){ printf("NO BOUND\n"); return 1; }
    printf("table %s: K=%d, %d classes, F=%d/1000, monotone\n",argv[1],K,NCL,FMAX1000);
    printf("boxes of side 1/%ld: inside the region with g_lo > 0: %ld; cut boxes used: %ld; union volumes: %ld; slices %d\n",M,nbox,ncut,nevt,NSL);
    /* safe decimals: (floor(G 10^10) - 1)/10^10; the library may round the print up by one unit, which the -1 covers */
    #define SD(x) ((floor(dn_mul((x),1e10))-1.0>0? floor(dn_mul((x),1e10))-1.0 : 0.0)/1e10)
    printf("first part  (main rule, boxes inside the region)  >= %.10f  (%a)\n",SD(G1),G1);
    printf("second part (the sides inside the box)            >= %.10f  (%a)\n",SD(G2),G2);
    printf("third part  (boxes cut by c = a + b, k = i + j)   >= %.10f  (%a)\n",SD(G3),G3);
    printf("B2k: G(f) >= first + second >= %.10f  (%a)\n",SD(G12),G12);
    printf("B2k: G(f) >= first + second + third >= %.10f  (%a)\n",SD(G),G);
    return 0; }
