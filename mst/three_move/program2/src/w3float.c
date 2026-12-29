/* Float tools for rule W3 (third move of the search, 3D spanning tree upper bound).  Not part of any proof.
   Written from W3_LEMMA.md only.
     w3float mc N SEED      Monte Carlo of the integral (G3), with several weakened integrands beside the exact one
     w3float sim N SEED     direct simulation of the search on a Poisson process: 2.5 * P(E3) for r uniform in (0, 5/2)
     w3float pt xq rq x2 y2 z2 x3 y3 z3     the values A3, L3 and the integrand at one point
   Volumes: slices p1 = const (midpoint rule, NS slices per unit), area of a union of discs by its boundary arcs. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>
#ifndef NS
#define NS 256
#endif
static const double PI=3.14159265358979323846;
/* area of the union of n discs (centres cx, cy, radii r; discs with r <= 0 are skipped) */
static double uarea(int n,const double *cx,const double *cy,const double *r){
    double tot=0; int keep[8];
    for(int i=0;i<n;i++){ keep[i]= r[i]>0; if(!keep[i]) continue;
        for(int j=0;j<n;j++){ if(j==i||r[j]<=0) continue; double d=hypot(cx[i]-cx[j],cy[i]-cy[j]);
            if(d+r[i]<r[j] || (d+r[i]==r[j] && j<i)){ keep[i]=0; break; } } }
    for(int i=0;i<n;i++){ if(!keep[i]) continue; double lo[16],hi[16]; int m=0;
        for(int j=0;j<n;j++){ if(j==i||!keep[j]) continue; double dx=cx[j]-cx[i],dy=cy[j]-cy[i],d=hypot(dx,dy);
            if(d>=r[i]+r[j]) continue; if(d<=fabs(r[i]-r[j])) continue;       /* disjoint, or j inside i */
            double c=(r[i]*r[i]-r[j]*r[j]+d*d)/(2*r[i]*d); if(c>1) c=1; if(c<-1) c=-1;
            double th=atan2(dy,dx),al=acos(c),a=th-al,b=th+al;
            while(a<0){ a+=2*PI; b+=2*PI; } while(a>=2*PI){ a-=2*PI; b-=2*PI; }
            if(b>2*PI){ lo[m]=a; hi[m]=2*PI; m++; lo[m]=0; hi[m]=b-2*PI; m++; } else { lo[m]=a; hi[m]=b; m++; } }
        /* uncovered arcs of circle i */
        for(int a=1;a<m;a++){ double l=lo[a],h=hi[a]; int b=a-1; while(b>=0&&lo[b]>l){ lo[b+1]=lo[b]; hi[b+1]=hi[b]; b--; } lo[b+1]=l; hi[b+1]=h; }
        double pos=0;
        for(int k=0;k<=m;k++){ double a=pos, b=(k<m)?lo[k]:2*PI;
            if(b>a) tot+=0.5*(r[i]*r[i]*(b-a)+r[i]*(cx[i]*(sin(b)-sin(a))-cy[i]*(cos(b)-cos(a))));
            if(k<m && hi[k]>pos) pos=hi[k]; } }
    return tot; }
typedef struct { double A3,L3,U3m,seen,l1,l2,l3,naive,sl2,J0p,Jqp,J0m,Jqm,cap2,Glo,Gmid; double J0,Jq,J2,T0q,T02,Tq2,cap; double P,P2,K0q; } Val;
static double capv(double x){ return x>=1?0: PI*(1-x)*(1-x)*(2+x)/3; }
static double Vslab(double m){ if(m>1) m=1; if(m<0) m=0; return PI*(m-m*m*m/3); }
static inline double rad(double s,double x){ double u=1-(s-x)*(s-x); return u>0?sqrt(u):0; }
/* all volumes at one point; q = (xq, rq, 0), q2 = (x2,y2,z2), q3 = (x3,y3,z3) */
static void eval(double xq,double rq,double x2,double y2,double z2,double x3,double y3,double z3,Val *v){
    double cx[4]={0,rq,y2,y3}, cy[4]={0,0,z2,z3}, X[4]={0,xq,x2,x3}, r[4];
    double h=1.0/NS; memset(v,0,sizeof(*v));
    double m1=fmax(xq,fmax(x2,x3)), m2=fmax(x2,x3);
    /* left side: s in (-1, 0) */
    for(int k=0;k<NS;k++){ double s=-(k+0.5)*h; for(int i=0;i<4;i++) r[i]=rad(s,X[i]);
        double a1=PI*r[0]*r[0], a2=uarea(2,cx,cy,r), a3=uarea(3,cx,cy,r), a4=uarea(4,cx,cy,r);
        v->U3m+=a3*h; v->L3+=(a4-a3)*h; v->P+=(a2-a1)*h; v->P2+=(a3-a2)*h;
        /* pieces for the weakened bounds: intersections of B(q3)^- with one or two of the other balls */
        double c2x[2],c2y[2],r2[2]; double a_3=PI*r[3]*r[3];
        #define PAIR(i) (c2x[0]=cx[i],c2y[0]=cy[i],r2[0]=r[i],c2x[1]=cx[3],c2y[1]=cy[3],r2[1]=r[3], PI*r[i]*r[i]+a_3-uarea(2,c2x,c2y,r2))
        double j0=PAIR(0), jq=PAIR(1), j2=PAIR(2);
        v->J0+=j0*h; v->Jq+=jq*h; v->J2+=j2*h;
        double c3x[3],c3y[3],r3[3];
        #define TRIP(i,j,ji,jj) (c3x[0]=cx[i],c3y[0]=cy[i],r3[0]=r[i],c3x[1]=cx[j],c3y[1]=cy[j],r3[1]=r[j],c3x[2]=cx[3],c3y[2]=cy[3],r3[2]=r[3], \
            (ji)+(jj)-(a_3+uarea(2,c3x,c3y,r3)-uarea(3,c3x,c3y,r3)))      /* |D3 n Di n Dj| = |D3 n Di| + |D3 n Dj| - |D3 n (Di u Dj)| */
        v->T0q+=TRIP(0,1,j0,jq)*h; v->T02+=TRIP(0,2,j0,j2)*h; v->Tq2+=TRIP(1,2,jq,j2)*h;
        v->K0q+=(a1+PI*r[1]*r[1]-a2)*h; }
    /* right side layers */
    v->l1=Vslab(m1);
    { int n=(int)ceil(fmin(m2,2.0)*NS); double hh= n? fmin(m2,2.0)/n : 0; for(int k=0;k<n;k++){ double s=(k+0.5)*hh; for(int i=0;i<2;i++) r[i]=rad(s,X[i]); v->l2+=(uarea(2,cx,cy,r)-PI*r[0]*r[0])*hh; } }
    { int n=(int)ceil(x3*NS); double hh= n? x3/n : 0; for(int k=0;k<n;k++){ double s=(k+0.5)*hh; for(int i=0;i<3;i++) r[i]=rad(s,X[i]); v->l3+=(uarea(3,cx,cy,r)-uarea(2,cx,cy,r))*hh;
          double ex[2],ey[2],er[2]; ex[0]=cx[2]; ey[0]=cy[2]; er[0]=r[2]; v->sl2+=PI*r[2]*r[2]*hh;
          ex[1]=cx[0]; ey[1]=cy[0]; er[1]=r[0]; v->J0p+=(PI*r[2]*r[2]+PI*r[0]*r[0]-uarea(2,ex,ey,er))*hh;
          ex[1]=cx[1]; ey[1]=cy[1]; er[1]=r[1]; v->Jqp+=(PI*r[2]*r[2]+PI*r[1]*r[1]-uarea(2,ex,ey,er))*hh; } }
    for(int k=0;k<NS;k++){ double s=-(k+0.5)*h; for(int i=0;i<3;i++) r[i]=rad(s,X[i]); double ex[2],ey[2],er[2]; ex[0]=cx[2]; ey[0]=cy[2]; er[0]=r[2];
          ex[1]=cx[0]; ey[1]=cy[0]; er[1]=r[0]; v->J0m+=(PI*r[2]*r[2]+PI*r[0]*r[0]-uarea(2,ex,ey,er))*h;
          ex[1]=cx[1]; ey[1]=cy[1]; er[1]=r[1]; v->Jqm+=(PI*r[2]*r[2]+PI*r[1]*r[1]-uarea(2,ex,ey,er))*h; }
    v->cap2=capv(x2);
    v->seen=v->l1+v->l2+v->l3; v->A3=v->U3m+v->seen; v->cap=capv(x3);
    /* a wrong formula on purpose (test of the test): layers cut at x_q, x2, x3 without the maxima */
    { double l2n=0; int n=(int)ceil(fmin(x2,2.0)*NS); double hh= n? fmin(x2,2.0)/n : 0; for(int k=0;k<n;k++){ double s=(k+0.5)*hh; for(int i=0;i<2;i++) r[i]=rad(s,X[i]); l2n+=(uarea(2,cx,cy,r)-PI*r[0]*r[0])*hh; }
      v->naive=v->U3m+Vslab(xq)+l2n+v->l3; } }
/* G3(c) = int_0^{5/2} r^9 exp(-c r^3) dr = (1/3) int_0^U t^{7/3} e^{-c t} dt, U = 125/8 */
static double G3(double c){ int n=2000; double U=15.625,s=0; for(int k=0;k<n;k++){ double r=2.5*(k+0.5)/n; s+=pow(r,9)*exp(-c*r*r*r); } (void)U; return s*2.5/n; }
static double GT[200001]; static void initG(void){
    #pragma omp parallel for
    for(int i=0;i<=200000;i++) GT[i]=G3(i*1e-4); }
static inline double Gf(double c){ if(c<0) c=0; if(c>=19.999) return 0; double x=c*1e4; int i=(int)x; double f=x-i; return GT[i]*(1-f)+GT[i+1]*f; }
static inline double gain(double A,double L){ return L>0? Gf(A)-Gf(A+L) : 0; }
/* membership */
static int inF2(double xq,double rq,double x2,double y2,double z2){ if(x2<0) return 0; double n0=x2*x2+y2*y2+z2*z2, nq=(x2-xq)*(x2-xq)+(y2-rq)*(y2-rq)+z2*z2;
    if(n0<=1) return x2>xq; return nq<=1; }
static int inF3(double xq,double rq,double x2,double y2,double z2,double x3,double y3,double z3){ if(x3<0) return 0;
    double n0=x3*x3+y3*y3+z3*z3, nq=(x3-xq)*(x3-xq)+(y3-rq)*(y3-rq)+z3*z3, n2=(x3-x2)*(x3-x2)+(y3-y2)*(y3-y2)+(z3-z2)*(z3-z2);
    if(n0<=1||nq<=1) return inF2(xq,rq,x3,y3,z3) && x3>x2;        /* in U_2: must be in F_2 and to the right of q2 */
    return n2<=1; }
typedef struct { unsigned long s; } Rng;
static inline double uni(Rng *g){ g->s^=g->s<<13; g->s^=g->s>>7; g->s^=g->s<<17; return (g->s>>11)*(1.0/9007199254740992.0); }
static void ball(Rng *g,double *p){ for(;;){ p[0]=2*uni(g)-1; p[1]=2*uni(g)-1; p[2]=2*uni(g)-1; if(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]<=1) return; } }
#define NV 16
int main(int argc,char **argv){
    if(argc<2) return 1; initG();
    if(!strcmp(argv[1],"pt")){ Val v; double a[8]; for(int i=0;i<8;i++) a[i]=atof(argv[2+i]); eval(a[0],a[1],a[2],a[3],a[4],a[5],a[6],a[7],&v);
        printf("inF2 %d inF3 %d\nA3 %.9f = U3- %.9f + seen %.9f (layers %.9f %.9f %.9f)\nL3 %.9f  cap %.9f J0 %.9f Jq %.9f J2 %.9f T0q %.9f T02 %.9f Tq2 %.9f\nP %.9f P2 %.9f K0q %.9f\nintegrand %.12g  G3(A3) %.12g\n",
            inF2(a[0],a[1],a[2],a[3],a[4]),inF3(a[0],a[1],a[2],a[3],a[4],a[5],a[6],a[7]),v.A3,v.U3m,v.seen,v.l1,v.l2,v.l3,v.L3,v.cap,v.J0,v.Jq,v.J2,v.T0q,v.T02,v.Tq2,v.P,v.P2,v.K0q,gain(v.A3,v.L3),Gf(v.A3)); return 0; }
    long N=atol(argv[2]); unsigned long seed=strtoul(argv[3],0,10);
    if(!strcmp(argv[1],"mc")){
        /* q uniform in the right half of B(0); q2 from the mixture of the uniform laws on B(0), B(q); q3 from the mixture on B(0), B(q), B(q2) */
        double S[NV]={0},S2[NV]={0}; long nin=0; const double VB=4*PI/3;
        #pragma omp parallel
        { Rng g; g.s=seed*0x9E3779B97F4A7C15UL+0x1234567UL*(omp_get_thread_num()+1); for(int i=0;i<20;i++) uni(&g);
          double s[NV]={0},s2[NV]={0}; long ni=0;
          #pragma omp for schedule(dynamic,256)
          for(long it=0;it<N;it++){ double p[3],q2[3],q3[3]; ball(&g,p); double xq=fabs(p[0]),rq=hypot(p[1],p[2]);
              ball(&g,q2); if(uni(&g)<0.5){ q2[0]+=xq; q2[1]+=rq; }
              if(!inF2(xq,rq,q2[0],q2[1],q2[2])) continue;
              ball(&g,q3); { double u=uni(&g); if(u<1.0/3){ } else if(u<2.0/3){ q3[0]+=xq; q3[1]+=rq; } else { q3[0]+=q2[0]; q3[1]+=q2[1]; q3[2]+=q2[2]; } }
              if(q3[0]>=1 || !inF3(xq,rq,q2[0],q2[1],q2[2],q3[0],q3[1],q3[2])) continue;
              /* densities */
              double d2=0.5*((q2[0]*q2[0]+q2[1]*q2[1]+q2[2]*q2[2]<=1)+((q2[0]-xq)*(q2[0]-xq)+(q2[1]-rq)*(q2[1]-rq)+q2[2]*q2[2]<=1))/VB;
              double d3=(( q3[0]*q3[0]+q3[1]*q3[1]+q3[2]*q3[2]<=1)+((q3[0]-xq)*(q3[0]-xq)+(q3[1]-rq)*(q3[1]-rq)+q3[2]*q3[2]<=1)
                        +((q3[0]-q2[0])*(q3[0]-q2[0])+(q3[1]-q2[1])*(q3[1]-q2[1])+(q3[2]-q2[2])*(q3[2]-q2[2])<=1))/(3*VB);
              double w=(2*PI/3)/(d2*d3);
              Val v; eval(xq,rq,q2[0],q2[1],q2[2],q3[0],q3[1],q3[2],&v); ni++;
              double f[NV];
              f[0]=gain(v.A3,v.L3);                                                         /* exact */
              double T[3]={v.T0q,v.T02,v.Tq2}; double tmin=fmin(T[0],fmin(T[1],T[2]));
              f[1]=gain(v.A3,v.cap-v.J0-v.Jq-v.J2+T[0]+T[1]+T[2]-tmin);                    /* L3 of remark 8 (two largest T) */
              f[2]=gain(v.A3,v.cap-v.J0-v.Jq-v.J2);                                        /* L3 by the union bound */
              /* A3 weakened: |P2| <= cap(x2) - J0(q2) - Jq(q2) + min(J0, Jq, K0q) is not available here; use exact A3 */
              f[3]=gain(v.A3,v.cap-v.J0-v.Jq-v.J2+fmax(T[0],fmax(T[1],T[2])));              /* one T */
              f[4]=gain(v.A3,fmax(v.cap-v.J0-v.Jq-v.J2, fmax(v.cap-v.J0-v.Jq-v.J2+T[0],0)));
              f[5]=v.L3>0;
              f[6]=gain(v.A3,v.cap-v.J0-v.Jq-v.J2+T[0]+T[1]);                                /* T0q + T02 */
              f[7]=gain(v.A3,v.cap-v.J0-v.Jq-v.J2+T[0]+T[2]);                                /* T0q + Tq2 */
              f[8]=gain(v.A3,v.cap-v.J0-v.Jq-v.J2+T[1]+T[2]);                                /* T02 + Tq2 */
              f[9]=gain(v.naive,v.L3);
              { double l3c=v.sl2-fmax(v.J0p,v.Jqp), P2c=v.cap2-fmax(v.J0m,v.Jqm);
                f[10]=gain(v.A3-v.l3+l3c,v.L3);                              /* layer 3 without its triple term (upper bound of A) */
                f[11]=gain(v.A3-v.P2+P2c,v.L3);                              /* P2 without its triple term */
                f[12]=gain(v.A3-v.l3+l3c-v.P2+P2c,v.L3);
                f[13]=gain(v.A3-v.l3+l3c,v.cap-v.J0-v.Jq-v.J2+T[0]+T[1]);
                /* the rule of the planned program without the triple terms of A3: upper A with max, lower A + L with sums */
                double Aup=v.A3-v.l3+l3c-v.P2+P2c, Alo=v.A3-v.l3+(v.sl2-v.J0p-v.Jqp)-v.P2+(v.cap2-v.J0m-v.Jqm), Ll=v.cap-v.J0-v.Jq-v.J2+T[0]+T[1];
                f[14]=(Ll>0&&Alo+Ll>Aup)? Gf(Aup)-Gf(Alo+Ll) : 0;
                f[15]=gain(v.A3,Ll)>0? Gf(Aup)-Gf(v.A3+Ll) : 0; if(f[15]<0) f[15]=0; }                                                       /* wrong on purpose */
              for(int k=0;k<NV;k++){ double x=f[k]*w; s[k]+=x; s2[k]+=x*x; } }
          #pragma omp critical
          { for(int k=0;k<NV;k++){ S[k]+=s[k]; S2[k]+=s2[k]; } nin+=ni; } }
        const char *nm[NV]={"exact","L3 with the two largest T (remark 8)","L3 union bound (no T)","L3 with the largest T","L3 with T0q only","volume of the domain with L3 > 0","L3 with T0q + T02","L3 with T0q + Tq2","L3 with T02 + Tq2","WRONG ON PURPOSE: layers without the maxima","A3: layer 3 without triple term","A3: P2 without triple term","A3: both without triple terms","A3 layer 3 no triple; L3 with T0q + T02","planned rule, no triple terms in A3 at all","planned rule, triple terms only in the lower A3"};
        printf("N %ld, in the domain %ld\n",N,nin);
        for(int k=0;k<NV;k++){ double m=S[k]/N, sd=sqrt((S2[k]/N-m*m)/N); printf("%-40s %.6f +- %.6f\n",nm[k],m,sd); }
        return 0; }
    if(!strcmp(argv[1],"sim")){
        /* Poisson process of intensity t = r^3 in the cube [-4,4]^3 with v = 0 added; the search of section 2 */
        long succ3=0,succ2=0,succ1=0,nolft=0;
        #pragma omp parallel reduction(+:succ3,succ2,succ1,nolft)
        { Rng g; g.s=seed*0x9E3779B97F4A7C15UL+0x7654321UL*(omp_get_thread_num()+1); for(int i=0;i<20;i++) uni(&g);
          double (*P)[3]=malloc(sizeof(double[3])*40000);
          #pragma omp for schedule(dynamic,64)
          for(long it=0;it<N;it++){ double r=2.5*uni(&g), t=r*r*r, lam=256*t;
              /* U_1^- is empty with probability exp(-t 2pi/3); given that, the rest of the process is a Poisson process outside U_1^-.
                 Box [-1,3] x [-4,4]^2 holds all regions of the search (they lie in U_4 and in {p1 >= -1}). */
              if(uni(&g)>=exp(-t*2*PI/3)) continue;
              long n=0; { double acc=0; for(;;){ acc-=log(1-uni(&g)); if(acc>lam) break; n++; } }
              if(n>40000) n=40000;
              { long m=0; for(long i=0;i<n;i++){ P[m][0]=4*uni(&g)-1; P[m][1]=8*uni(&g)-4; P[m][2]=8*uni(&g)-4;
                    if(P[m][0]<0 && P[m][0]*P[m][0]+P[m][1]*P[m][1]+P[m][2]*P[m][2]<=1) continue; m++; } n=m; }
              #define D2(a,b) (((a)[0]-(b)[0])*((a)[0]-(b)[0])+((a)[1]-(b)[1])*((a)[1]-(b)[1])+((a)[2]-(b)[2])*((a)[2]-(b)[2]))
              double O[3]={0,0,0}; int left=0; for(long i=0;i<n;i++) if(P[i][0]<0 && D2(P[i],O)<=1){ left=1; break; }
              if(left) continue; nolft++;
              /* move 1 */
              long iq=-1; for(long i=0;i<n;i++) if(P[i][0]>=0 && D2(P[i],O)<=1 && (iq<0||P[i][0]<P[iq][0])) iq=i;
              if(iq<0) continue; double *q=P[iq]; int ok=0;
              for(long i=0;i<n;i++) if(P[i][0]<0 && D2(P[i],q)<=1 && D2(P[i],O)>1){ ok=1; break; }
              if(ok){ succ1++; continue; }
              /* move 2: F_2 = U_2^+ minus (U_1^+ n {p1 <= xq}) */
              long i2=-1; for(long i=0;i<n;i++){ if(P[i][0]<0) continue; int in0=D2(P[i],O)<=1, inq=D2(P[i],q)<=1; if(!(in0||inq)) continue;
                  if(in0 && P[i][0]<=q[0]) continue; if(i2<0||P[i][0]<P[i2][0]) i2=i; }
              if(i2<0) continue; double *q2=P[i2];
              for(long i=0;i<n;i++) if(P[i][0]<0 && D2(P[i],q2)<=1 && D2(P[i],O)>1 && D2(P[i],q)>1){ ok=1; break; }
              if(ok){ succ2++; continue; }
              /* move 3: F_3 = U_3^+ minus [(U_1^+ n {p1 <= xq}) u (F_2 n {p1 <= x2})] */
              long i3=-1; for(long i=0;i<n;i++){ if(P[i][0]<0) continue; int in0=D2(P[i],O)<=1, inq=D2(P[i],q)<=1, in2=D2(P[i],q2)<=1; if(!(in0||inq||in2)) continue;
                  if(in0 && P[i][0]<=q[0]) continue;
                  int inF2_= (in0||inq) && !(in0 && P[i][0]<=q[0]); if(inF2_ && P[i][0]<=q2[0]) continue;
                  if(i3<0||P[i][0]<P[i3][0]) i3=i; }
              if(i3<0) continue; double *q3=P[i3];
              for(long i=0;i<n;i++) if(P[i][0]<0 && D2(P[i],q3)<=1 && D2(P[i],O)>1 && D2(P[i],q)>1 && D2(P[i],q2)>1){ ok=1; break; }
              if(ok) succ3++; }
          free(P); }
        double p3=(double)succ3/N, p2=(double)succ2/N, p1=(double)succ1/N;
        printf("N %ld: no left neighbour %ld, success at move 1: %ld, move 2: %ld, move 3: %ld\n",N,nolft,succ1,succ2,succ3);
        printf("2.5 P(move 1 succeeds) = %.6f +- %.6f\n2.5 P(move 2 succeeds) = %.6f +- %.6f   (Gain_W)\n2.5 P(E3) = %.6f +- %.6f   (Gain_3)\n",
            2.5*p1,2.5*sqrt(p1*(1-p1)/N),2.5*p2,2.5*sqrt(p2*(1-p2)/N),2.5*p3,2.5*sqrt(p3*(1-p3)/N)); return 0; }
    return 1; }
