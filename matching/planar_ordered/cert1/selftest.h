/* selftest.h: random boxes of program 1 against sampling of the integrand (floats; a test, no part of the proof).
   CHK=n ./c113a_test up3|lo2 ...: n random boxes; for each, 4000 random points of the box (weight s ds dt dx), the mean of [Omega] psi_k
   with its standard error, and the bound of the program. Reports the boxes where the bound is on the wrong side by more than 5 standard errors. */
static unsigned long long rs_=88172645463325252ULL;
static double rnd(void){ rs_^=rs_<<13; rs_^=rs_>>7; rs_^=rs_<<17; return (rs_>>11)/9007199254740992.0; }
static double mid(I a){ return 0.5*a.lo+0.5*a.hi; }
/* the integrand [Omega] psi_k at k points and a level x (floats, areas by the interval routine at point radii) */
static double integrand(int k,const double* s,const double* th,double x,int* in){ DiscI d[6]; double b=1-20*x/17; *in=1;
    for(int i=0;i<k;i++){ d[i].x=s[i]*cos(th[i]); d[i].y=s[i]*sin(th[i]); double c=(20*s[i]-3-20*x)/17; d[i].r.lo=d[i].r.hi=c; if(!(s[i]<1+20*x/3)) *in=0; if(sqrt((d[i].x-1)*(d[i].x-1)+d[i].y*d[i].y)<c) *in=0; }
    for(int i=0;i<k;i++) for(int j=i+1;j<k;j++){ double dd=sqrt((d[i].x-d[j].x)*(d[i].x-d[j].x)+(d[i].y-d[j].y)*(d[i].y-d[j].y)); if(dd<fmax(d[i].r.lo,d[j].r.lo)) *in=0; }
    if(!*in) return 0;
    d[k]=B0disc; double u=mid(UA(d,k+1))-3.14159265358979323846; d[k+1].x=1; d[k+1].y=0; d[k+1].r.lo=d[k+1].r.hi=b; double v=mid(UA(d,k+2))-3.14159265358979323846;
    return pow(1+u/3.14159265358979323846,-(k+1.5))-pow(1+v/3.14159265358979323846,-(k+1.5)); }
static void sample_cell(const Cell* c,double* s,double* th){ s[0]=sqrt(c->s0*c->s0+rnd()*(c->s1*c->s1-c->s0*c->s0)); double tm=3.14159265358979323846*(2*c->j+1-c->nt)/c->nt; th[0]=tm+(rnd()-0.5)*2*3.14159265358979323846/c->nt; }
static void selftest3(const PT* tab,int n){ int bad=0,done=0,edge=0; double worst=1e9,sumB=0,sumT=0;
    for(int t=0;t<n*1000 && done<n;t++){ int i=(int)(rnd()*nc), j=(int)(rnd()*nc), k=(int)(rnd()*nc); if(!(i<j && j<k)) continue;
        if(tab[(size_t)i*nc+j].feas<0 || tab[(size_t)i*nc+k].feas<0 || tab[(size_t)j*nc+k].feas<0) continue;
        long nun=0; double B=triple_box(i,j,k,tab,&nun); int NS=4000; double m=0,m2=0; int nin=0;
        for(int q=0;q<NS;q++){ double s[3],th[3]; sample_cell(C+i,s,th); sample_cell(C+j,s+1,th+1); sample_cell(C+k,s+2,th+2); double x=x0+rnd()*(x1-x0); int in; double v=integrand(3,s,th,x,&in); nin+=in; m+=v; m2+=v*v; }
        m/=NS; double se=sqrt(fmax(m2/NS-m*m,0)/NS); done++; if(nin<NS) edge++; sumB+=B; sumT+=m;
        double z= se>0? (B-m)/se: (B>=m? 99: -99); if(z<worst) worst=z;
        if(B<m-5*se-1e-15){ bad++; printf("BAD triple %d %d %d: bound %.6e mean %.6e +- %.2e (in Omega %d of %d)\n",i,j,k,B,m,se,nin,NS); } }
    printf("selftest up3: %d boxes (%d at the edge of Omega), bound below the sampled mean by more than 5 standard errors: %d; smallest (bound - mean)/se: %.2f; sum of bounds / sum of means: %.3f\n",done,edge,bad,worst,sumB/sumT); }
static void selftest2(int n){ int bad=0,done=0,edge=0; double worst=1e9,sumB=0,sumT=0; Pair P;
    for(int t=0;t<n*1000 && done<n;t++){ int i=(int)(rnd()*nc), j=(int)(rnd()*nc); if(!(i<j)) continue; pair(i,j,&P); if(P.feas<0) continue;
        double B=pair_box(i,j,&P); int NS=4000; double m=0,m2=0; int nin=0;
        for(int q=0;q<NS;q++){ double s[2],th[2]; sample_cell(C+i,s,th); sample_cell(C+j,s+1,th+1); double x=x0+rnd()*(x1-x0); int in; double v=integrand(2,s,th,x,&in); nin+=in; m+=v; m2+=v*v; }
        m/=NS; double se=sqrt(fmax(m2/NS-m*m,0)/NS); done++; if(nin<NS) edge++; sumB+=B; sumT+=m;
        double z= se>0? (m-B)/se: (m>=B? 99: -99); if(z<worst) worst=z;
        if(B>m+5*se+1e-15){ bad++; printf("BAD pair %d %d: bound %.6e mean %.6e +- %.2e (in Omega %d of %d)\n",i,j,B,m,se,nin,NS); } }
    printf("selftest lo2: %d boxes (%d at the edge of Omega), bound above the sampled mean by more than 5 standard errors: %d; smallest (mean - bound)/se: %.2f; sum of bounds / sum of means: %.3f\n",done,edge,bad,worst,sumB/sumT); }
