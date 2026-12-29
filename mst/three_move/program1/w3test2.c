/* w3test.c: tests of w3core.h against the float program w3mc.c (no bound comes from this file).
   usage: w3test pt N seed H MOVES     the linear bounds of leaves against float values of A and L at random points
          w3test meas N seed H MOVES   the lower bounds of the share of cut leaves against counted points
          w3test yield N seed H MOVES  where the integral is lost (Monte Carlo over the domain)
   build: gcc -O2 -fopenmp -ffp-contract=off -o w3test w3test.c -lm */
#define main w3mc_main
#define frac w3mc_frac
#include "w3mc.c"
#undef main
#undef frac
#include "w3core2.h"
/* a point of the domain in the reduced coordinates, with its weight w (density of the sampler removed); 0 if none */
static int draw(Rng*g,double*z,double*w){ double c[4][3],w2=0,w3=0; int r=sample(g,c,&w2,&w3); if(r<MOVES) return 0;
    double rho=hypot(c[1][1],c[1][2]),cs=rho>0?c[1][1]/rho:1,sn=rho>0?c[1][2]/rho:0;
    z[0]=c[1][0]; z[1]=rho; for(int j=2;j<=3;j++){ double y=c[j][1]*cs+c[j][2]*sn,zz=-c[j][1]*sn+c[j][2]*cs; z[3*j-4]=c[j][0]; z[3*j-3]=y; z[3*j-2]=zz; }
    if(z[4]<0){ z[4]=-z[4]; z[7]=-z[7]; }
    if(MOVES==2){ z[5]=z[6]=z[7]=0; }
    *w=MOVES==3?w3:w2; return 1; }
static void truth(const double*z,double*A,double*L){ double c[4][3]; fromz(z,c); AL(c,MOVES,A,L); }
static int in_dom(const double*z){ if(z[2]>1||(MOVES==3&&z[5]>=1)) return 0; return inside_z(z,MOVES); }
int main(int argc,char**argv){
    if(argc<6){ printf("usage: w3test pt|terms|meas|cut|yield N seed H MOVES\n"); return 2; }
    long N=atol(argv[2]); uint64_t seed=strtoull(argv[3],0,10); double num=atof(argv[4]),den=1; { char*sl=strchr(argv[4],'/'); if(sl) den=atof(sl+1); }
    if(getenv("DEPTH")) DEPTH=atoi(getenv("DEPTH")); if(getenv("MULTI")) MULTI=atoi(getenv("MULTI")); if(getenv("USE_TV")) USE_TV=atoi(getenv("USE_TV")); if(getenv("CUTM")) CUTM=atoi(getenv("CUTM")); if(getenv("THR")) THR=atof(getenv("THR")); if(getenv("V2M")) V2M=atoi(getenv("V2M")); if(getenv("V3S")) V3S=atoi(getenv("V3S")); if(getenv("V3Y")) V3Y=atoi(getenv("V3Y"));
    if(guard()){ printf("guard failed\n"); return 3; }
    setup(num/den,atoi(argv[5])); for(int k=1;k<=3;k++) GC[k]=tgamma(k+1.0/3)/3; NS=256;
    printf("w3test %s: N %ld, seed %llu, cell side %s, moves %d, depth %d\n",argv[1],N,(unsigned long long)seed,argv[4],MOVES,DEPTH);
    if(!strcmp(argv[1],"pt")){
        long nc=0,np=0,bad=0; double mA=1e300,mL=1e300,sA=0,sL=0,sAl=0,sLl=0; long nl=0; const double tol=3e-4;
        #pragma omp parallel
        { Rng g={seed*1000003ULL+omp_get_thread_num()*7919ULL+17}; long lc=0,lp=0,lbad=0,lnl=0; double lmA=1e300,lmL=1e300,lsA=0,lsL=0,lsAl=0,lsLl=0;
          #pragma omp for schedule(dynamic,8)
          for(long t=0;t<N;t++){ double z[8],w; if(!draw(&g,z,&w)||!in_dom(z)) continue;
              Cell c; for(int i=0;i<8;i++) c.k[i]=(int)floor(z[i]/HC); if(MOVES==2) c.k[5]=c.k[6]=c.k[7]=0; cell_setup(&c); lc++;
              double lo[8],hi[8]; if(!cell_box(c.k,lo,hi)) continue;
              for(int i=0;i<ND;i++){ if(z[i]>c.pc[i]) lo[i]=c.pc[i]; else if(hi[i]>c.pc[i]) hi[i]=c.pc[i]; }
              for(int rep=0;rep<6;rep++){                       /* rep 0: the half-cell of z; then smaller and smaller boxes that contain z */
                  if(rep>0){ for(int s=0;s<3;s++){ int ax=(int)(unif(&g)*ND); double mid=0.5*(lo[ax]+hi[ax]); if(z[ax]<mid) hi[ax]=mid; else lo[ax]=mid; } }
                  LB o; leaf_bounds(&c,lo,hi,&o);
                  for(int pt=0;pt<4;pt++){ double p[8]; if(pt==0) memcpy(p,z,sizeof p); else { for(int i=0;i<8;i++) p[i]=lo[i]+unif(&g)*(hi[i]-lo[i]); if(!in_dom(p)) continue; }
                      double A,L,cb=o.C,lb=o.Lam; truth(p,&A,&L); for(int i=0;i<ND;i++){ double d=p[i]-0.5*(lo[i]+hi[i]); cb+=o.a[i]*d; lb+=o.b[i]*d; }
                      lp++; if(cb-A<lmA) lmA=cb-A; if(L-lb<lmL) lmL=L-lb;
                      if(cb<A-tol||lb>L+tol){ lbad++;
                          #pragma omp critical
                          if(lbad<5){ printf("VIOLATION rep %d: A %.6f bound %.6f, L %.6f bound %.6f at",rep,A,cb,L,lb); for(int i=0;i<ND;i++) printf(" %.4f",p[i]); printf("\n"); } }
                      if(pt==0){ if(rep==0){ lsA+=cb-A; lsL+=L-lb; lnl++; } if(rep==5){ lsAl+=cb-A; lsLl+=L-lb; } } } } }
          #pragma omp critical
          { nc+=lc; np+=lp; bad+=lbad; nl+=lnl; if(lmA<mA) mA=lmA; if(lmL<mL) mL=lmL; sA+=lsA; sL+=lsL; sAl+=lsAl; sLl+=lsLl; } }
        printf("cells %ld, points %ld, violations beyond %.0e: %ld\n",nc,np,tol,bad);
        printf("smallest slack: A %.2e, L %.2e (negative values within the tolerance are errors of the float values)\n",mA,mL);
        printf("mean slack at the sample point: half-cell A %.4f, L %.4f; smallest box A %.4f, L %.4f\n",sA/nl,sL/nl,sAl/nl,sLl/nl);
        return bad!=0; }
    if(!strcmp(argv[1],"terms")){            /* mean slack of every term at the sample point (float): where the bounds lose */
        double slm[NTERM][3],wm[NTERM][3],tvm[NTERM][3],wtot=0,wA=0,wL=0; memset(slm,0,sizeof slm); memset(wm,0,sizeof wm); memset(tvm,0,sizeof tvm);
        double sl[2][NTERM+4]; memset(sl,0,sizeof sl); long cnt[NTERM][3]; memset(cnt,0,sizeof cnt); long n=0; Rng g={seed*7+3};
        for(long t=0;t<N;t++){ double z[8],w; if(!draw(&g,z,&w)||!in_dom(z)) continue;
            Cell c; for(int i=0;i<8;i++) c.k[i]=(int)floor(z[i]/HC); if(MOVES==2) c.k[5]=c.k[6]=c.k[7]=0; cell_setup(&c); double lo[8],hi[8]; if(!cell_box(c.k,lo,hi)) continue; n++;
            double cc[4][3]; fromz(z,cc); const double*O=cc[0],*q=cc[1],*q2=cc[2],*q3=cc[3]; double tv[NTERM];
            double wf; { double A,L; truth(z,&A,&L); wf=w*(G(MOVES,A)-G(MOVES,A+L)); wtot+=wf; wA+=wf*A; wL+=wf*L; }
            if(MOVES==3){ tv[TA1]=jleft(O,q)+jslab(O,q,0,z[c.a1var]); tv[TA2]=jleft(O,q2)+jslab(O,q2,0,z[5]); tv[TA3]=jleft(q,q2)+jslab(q,q2,0,z[5]);
                tv[TU1]=jleft(O,q3); tv[TU2]=jleft(q,q3); tv[TU3]=jleft(q2,q3); tv[TT1]=tleft(O,q,q3); tv[TT2]=tleft(O,q2,q3); tv[TTV]=tleft(O,q,q2)+tslab(O,q,q2,0,z[5]); }
            else { tv[TA1]=jleft(O,q)+jslab(O,q,0,z[2]); tv[TA2]=tv[TA3]=0; tv[TU1]=jleft(O,q2); tv[TU2]=jleft(q,q2); tv[TU3]=0; tv[TT1]=tleft(O,q,q2); tv[TT2]=0; }
            for(int rep=0;rep<2;rep++){
                if(rep==0) for(int i=0;i<ND;i++){ if(z[i]>c.pc[i]) lo[i]=c.pc[i]; else if(hi[i]>c.pc[i]) hi[i]=c.pc[i]; }       /* the half-cell of the point */
                if(rep==1) for(int s=0;s<16;s++){ int ax=s%ND; double mid=0.5*(lo[ax]+hi[ax]); if(z[ax]<mid) hi[ax]=mid; else lo[ax]=mid; }
                double D[8],e[8],d[8]; for(int i=0;i<8;i++){ D[i]=0.5*(lo[i]+hi[i])-c.pc[i]; e[i]=0.5*(hi[i]-lo[i]); d[i]=z[i]-0.5*(lo[i]+hi[i]); }
                { int sg[8]; double Dh[8],slp[8]; for(int i=0;i<8;i++){ sg[i]=0.5*(lo[i]+hi[i])>c.pc[i]; Dh[i]=D[i]-(sg[i]?0.5*UH:-0.5*UH); }
                  for(int id=0;id<NTERM;id++){ double bv=0; int up=(id>=TU1&&id<=TU3)||id==TTV,md=0;
                    if(MOVES==2&&(id==TA2||id==TA3||id==TU3||id==TT2||id==TTV)) continue;
                    if(up){ const Sec*l=id==TTV?&c.tv:&c.u[id-TU1]; md=l->mode; if(md){ bv=sec_val(l,D,e,sg,slp); for(int i=0;i<ND;i++) bv+=slp[i]*d[i]; } else bv=1e9; }
                    else if(id<=TA3){ int tt=id-TA1,sub=0; for(int j=0;j<c.anv[tt];j++) sub|=sg[c.av[tt][j]]<<j; const Lin*l=tt==0?&c.a1[sub]:(tt==1?&c.a2[sub]:&c.a3[sub]); md=l->mode;
                        if(md){ double tp=l->tau,x=0; for(int i=0;i<ND;i++){ tp+=l->m[i]*Dh[i]; x+=l->m[i]*d[i]; } bv=tp>0?tp*tp*tp+3*tp*tp*x:0; } }
                    else { const Lin*l=&c.t[id-TT1]; md=l->mode; if(md){ double tp=l->tau,x=0; for(int i=0;i<ND;i++){ tp+=l->m[i]*D[i]; x+=l->m[i]*d[i]; } bv=tp>0?tp*tp*tp+3*tp*tp*x:0; } }
                    if(rep==0) cnt[id][md]++;
                    if(id==TTV&&!md) continue;
                    sl[rep][id]+=up?bv-tv[id]:tv[id]-bv; if(rep==0){ slm[id][md]+=wf*(up?bv-tv[id]:tv[id]-bv); wm[id][md]+=wf; tvm[id][md]+=wf*tv[id]; } } }
                LB o; leaf_bounds(&c,lo,hi,&o); double A,L,cb=o.C,lb=o.Lam,E0,gg[8]; truth(z,&A,&L); for(int i=0;i<ND;i++){ cb+=o.a[i]*d[i]; lb+=o.b[i]*d[i]; }
                e_part(lo,hi,&E0,gg); for(int i=0;i<ND;i++) E0+=gg[i]*d[i];
                sl[rep][NTERM]+=cb-A; sl[rep][NTERM+1]+=L-lb;
                if(MOVES==3){ double Et=A+tv[TA1]+tv[TA2]+tv[TA3]-(tleft(O,q,q2)+tslab(O,q,q2,0,z[5])); sl[rep][NTERM+2]+=E0-Et;      /* E against its true value (uses the triple of the void) */
                    double m3=fmin(tv[TA1],fmin(tv[TA2],tv[TA3]))-(tleft(O,q,q2)+tslab(O,q,q2,0,z[5])); sl[rep][NTERM+3]+=m3; } } }
        const char*nm[NTERM]={"a1","a2","a3","u1","u2","u3","t1","t2","tv"};
        printf("points %ld. Mean slack of the bound of each term at the point (volume units): half-cell | box after 16 more halvings; and how often the term had no bound / a linear bound / a constant bound\n",n);
        for(int id=0;id<NTERM;id++) printf("  %s  %.4f | %.4f   %ld / %ld / %ld\n",nm[id],sl[0][id]/n,sl[1][id]/n,cnt[id][0],cnt[id][1],cnt[id][2]);
        printf("weighted by the integrand (half-cell): mean A %.3f, mean L %.3f; per term and kind of bound (none / linear / constant): share of the weight, mean value of the term, mean slack\n",wA/wtot,wL/wtot);
        for(int id=0;id<NTERM;id++){ printf("  %s ",nm[id]); for(int md=0;md<3;md++) printf(" | %.3f %.4f %.4f",wm[id][md]/wtot,wm[id][md]>0?tvm[id][md]/wm[id][md]:0,wm[id][md]>0?slm[id][md]/wm[id][md]:0); printf("\n"); }
        printf("  A in all %.4f | %.4f;  L in all %.4f | %.4f;  E alone %.4f | %.4f;  loss of the tree bound of the void %.4f\n",sl[0][NTERM]/n,sl[1][NTERM]/n,sl[0][NTERM+1]/n,sl[1][NTERM+1]/n,sl[0][NTERM+2]/n,sl[1][NTERM+2]/n,sl[0][NTERM+3]/n);
        return 0; }
    if(!strcmp(argv[1],"meas")){
        long nb=0,bad=0,nz=0; double sf=0,sm=0;
        #pragma omp parallel
        { Rng g={seed*1000003ULL+omp_get_thread_num()*7919ULL+29}; long lnb=0,lbad=0,lnz=0; double lsf=0,lsm=0;
          #pragma omp for schedule(dynamic,8)
          for(long t=0;t<N;t++){ double z[8],w; if(!draw(&g,z,&w)||!in_dom(z)) continue;
              int k[8]; for(int i=0;i<8;i++) k[i]=(int)floor(z[i]/HC); double lo[8],hi[8]; if(!cell_box(k,lo,hi)) continue;
              for(int depth=0;depth<=12;depth++){ unsigned rel,eff,base; int at,vl,r=classify3(lo,hi,&rel,&at,&vl,&eff,&base); if(r==1||r<0) break;
                  double f=r==2?frac_single(at,vl,lo,hi):frac_multi(eff,base,lo,hi); int M=4000,in=0; double p[8];
                  for(int m=0;m<M;m++){ for(int i=0;i<8;i++) p[i]=lo[i]+unif(&g)*(hi[i]-lo[i]); in+=in_dom(p); }
                  double mc=(double)in/M,sd=sqrt(mc*(1-mc)/M+1e-8); lnb++; lsf+=f; lsm+=mc; if(f>0) lnz++;
                  if(f>mc+5*sd+1e-3){ lbad++;
                      #pragma omp critical
                      if(lbad<5) printf("VIOLATION: bound %.4f, counted %.4f, kind %d\n",f,mc,r); }
                  int ax=-1; double bw=0; for(int i=0;i<ND;i++) if(rel>>i&1){ double ww=hi[i]-lo[i]; if(ww>bw*(1+1e-9)){ bw=ww; ax=i; } } if(ax<0) break;
                  double mid=0.5*(lo[ax]+hi[ax]); if(z[ax]<mid) hi[ax]=mid; else lo[ax]=mid; } }
          #pragma omp critical
          { nb+=lnb; bad+=lbad; nz+=lnz; sf+=lsf; sm+=lsm; } }
        printf("cut boxes %ld, with a positive bound %ld, violations %ld; mean bound %.4f, mean counted share %.4f\n",nb,nz,bad,sf/nb,sm/nb);
        return bad!=0; }
    if(!strcmp(argv[1],"cut")){
        /* the value the program gives to a cut leaf against a Monte Carlo value of Int_{leaf n Dom} rho f */
        long nl=0,bad=0,npos=0; double sb=0,sm=0;
        #pragma omp parallel
        { Rng g={seed*1000003ULL+omp_get_thread_num()*7919ULL+37}; long lnl=0,lbad=0,lnp=0; double lsb=0,lsm=0;
          #pragma omp for schedule(dynamic,4)
          for(long t=0;t<N;t++){ double z[8],w; if(!draw(&g,z,&w)||!in_dom(z)) continue;
              Cell c; for(int i=0;i<8;i++) c.k[i]=(int)floor(z[i]/HC); if(MOVES==2) c.k[5]=c.k[6]=c.k[7]=0; double lo[8],hi[8]; if(!cell_box(c.k,lo,hi)) continue; cell_setup(&c);
              for(int i=0;i<ND;i++){ if(z[i]>c.pc[i]) lo[i]=c.pc[i]; else if(hi[i]>c.pc[i]) hi[i]=c.pc[i]; }
              for(int depth=0;;depth++){ unsigned rel,eff,base; int at,vl,r=classify3(lo,hi,&rel,&at,&vl,&eff,&base); if(r<0||r==1) break;
                  if(depth>=DEPTH){ double fr=r==2?frac_single(at,vl,lo,hi):frac_multi(eff,base,lo,hi); if(!(fr>0)) break;
                      LB o; leaf_bounds(&c,lo,hi,&o); double v=leaf_cut(&o,lo,hi,fr),vol=box_vol(lo,hi); if(!(v>0)) break;
                      int M=600; double s1=0,s2=0,p[8]; for(int m=0;m<M;m++){ for(int i=0;i<8;i++) p[i]=lo[i]+unif(&g)*(hi[i]-lo[i]); double x=0; if(in_dom(p)){ double A,L; truth(p,&A,&L); x=p[1]*(G(MOVES,A)-G(MOVES,A+L)); } s1+=x; s2+=x*x; }
                      double mean=s1/M,sd=sqrt((s2/M-mean*mean)/M+1e-30); lnl++; lnp++; lsb+=v/vol; lsm+=mean;
                      if(v/vol>mean+5*sd+1e-9){ lbad++;
                          #pragma omp critical
                          if(lbad<5) printf("VIOLATION: bound %.6g, Monte Carlo %.6g +- %.2g (per unit volume), kind %d, share bound %.3f\n",v/vol,mean,sd,r,fr); }
                      break; }
                  int ax=-1; double bw=0; for(int i=0;i<ND;i++) if(rel>>i&1){ double ww=hi[i]-lo[i]; if(ww>bw*(1+1e-9)){ bw=ww; ax=i; } } if(ax<0) break;
                  double mid=0.5*(lo[ax]+hi[ax]); if(z[ax]<mid) hi[ax]=mid; else lo[ax]=mid; } }
          #pragma omp critical
          { nl+=lnl; bad+=lbad; npos+=lnp; sb+=lsb; sm+=lsm; } }
        printf("cut leaves with a positive value %ld, violations %ld; mean bound %.6g, mean Monte Carlo value %.6g (per unit volume): the bound keeps %.1f percent\n",npos,bad,nl?sb/nl:0,nl?sm/nl:0,sm>0?100*sb/sm:0);
        return bad!=0; }
    if(!strcmp(argv[1],"yield")){
        /* sums of w f over sample points: all; by kind of the leaf that holds the point; and what the program gets there */
        double tot=0,cut=0,in_t=0,in_b=0,in_r=0,sg_t=0,sg_b=0,mu_t=0,mu_b=0,dr_t=0,sk_t=0,sg_f=0,mu_f=0; long n=0;
        #pragma omp parallel
        { Rng g={seed*1000003ULL+omp_get_thread_num()*7919ULL+31}; double a[13]={0}; long ln=0;
          #pragma omp for schedule(dynamic,8)
          for(long t=0;t<N;t++){ double z[8],w,A,L; if(!draw(&g,z,&w)) continue; truth(z,&A,&L); double f=w*(G(MOVES,A)-G(MOVES,A+L)); a[0]+=f; ln++;
              if(!in_dom(z)) continue; a[1]+=f;
              Cell c; for(int i=0;i<8;i++) c.k[i]=(int)floor(z[i]/HC); if(MOVES==2) c.k[5]=c.k[6]=c.k[7]=0; double lo[8],hi[8]; if(!cell_box(c.k,lo,hi)) continue; cell_setup(&c);
              for(int i=0;i<ND;i++){ if(z[i]>c.pc[i]) lo[i]=c.pc[i]; else if(hi[i]>c.pc[i]) hi[i]=c.pc[i]; }
              { LB o; leaf_bounds(&c,lo,hi,&o); if(!(leaf_pot(&o,lo,hi)>THR)){ a[10]+=f; continue; } }
              for(int depth=0;;depth++){ unsigned rel,eff,base; int at,vl,r=classify3(lo,hi,&rel,&at,&vl,&eff,&base);
                  if(r<0){ printf("point of the domain in an outside box\n"); break; }
                  if(r==1){ LB o; leaf_bounds(&c,lo,hi,&o); double cb=o.C,lb=o.Lam,vol=1; for(int i=0;i<ND;i++){ double d=z[i]-0.5*(lo[i]+hi[i]); cb+=o.a[i]*d; lb+=o.b[i]*d; vol*=hi[i]-lo[i]; }
                      a[2]+=f; if(lb>0) a[3]+=w*(G(MOVES,cb)-G(MOVES,cb+lb)); a[4]+=w*leaf_R(&o,lo,hi)/(vol*z[1]>0?vol*0.5*(lo[1]+hi[1]):1); break; }
                  if(depth>=DEPTH){ double fr=r==2?frac_single(at,vl,lo,hi):(MULTI?frac_multi(eff,base,lo,hi):0);
                      if(!(fr>0)){ a[9]+=f; break; }
                      LB o; leaf_bounds(&c,lo,hi,&o); double fm=leaf_fmin(&o,lo,hi),lv=CUTM?leaf_cut(&o,lo,hi,fr)/box_vol(lo,hi):fm*lo[1]*fr;
                      /* the leaf gives fm rho_lo fr vol; per point of the domain in the leaf this is about fm rho_lo/rho */
                      int M=200,in=0; double p[8]; for(int m=0;m<M;m++){ for(int i=0;i<8;i++) p[i]=lo[i]+unif(&g)*(hi[i]-lo[i]); in+=in_dom(p); } double sh=(in+1.0)/(M+1.0);      /* counted share of the leaf in the domain */
                      if(r==2){ a[5]+=f; a[6]+=w*fm*(z[1]>0?lo[1]/z[1]:0); a[11]+=w*(z[1]>0?lv/z[1]:0)/sh; } else { a[7]+=f; a[8]+=w*fm*(z[1]>0?lo[1]/z[1]:0); a[12]+=w*(z[1]>0?lv/z[1]:0)/sh; } break; }
                  int ax=-1; double bw=0; for(int i=0;i<ND;i++) if(rel>>i&1){ double ww=hi[i]-lo[i]; if(ww>bw*(1+1e-9)){ bw=ww; ax=i; } } if(ax<0){ a[9]+=f; break; }
                  double mid=0.5*(lo[ax]+hi[ax]); if(z[ax]<mid) hi[ax]=mid; else lo[ax]=mid; } }
          #pragma omp critical
          { tot+=a[0]; cut+=a[1]; in_t+=a[2]; in_b+=a[3]; in_r+=a[4]; sg_t+=a[5]; sg_b+=a[6]; mu_t+=a[7]; mu_b+=a[8]; dr_t+=a[9]; sk_t+=a[10]; sg_f+=a[11]; mu_f+=a[12]; n+=ln; } }
        printf("integral (float) %.6f; in the cut domain %.1f percent\n",tot/N,100*cut/tot);
        printf("shares of the integral by the kind of leaf that holds the point, and what the bounds keep of it:\n");
        printf("  inside leaves      %.1f percent; with the linear bounds at the point %.1f, with Lemma R %.1f\n",100*in_t/tot,100*in_b/tot,100*in_r/tot);
        printf("  one-surface leaves %.1f percent; fmin keeps %.1f, with the share bound about %.1f\n",100*sg_t/tot,100*sg_b/tot,100*sg_f/tot);
        printf("  several surfaces   %.1f percent; fmin keeps %.1f, with the share bound about %.1f\n",100*mu_t/tot,100*mu_b/tot,100*mu_f/tot);
        printf("  estimate of the yield of the program: %.1f percent of the integral\n",100*(in_r+sg_f+mu_f)/tot);
        printf("  dropped leaves     %.1f percent; skipped cells %.1f percent\n",100*dr_t/tot,100*sk_t/tot);
        return 0; }
    return 2;
}
