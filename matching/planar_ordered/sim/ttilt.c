/* ttilt.c: test of the tilted form of program 2 (Lemma 9B.4; ord2.c, cell_add) where (F3) is an
   equality. Built on top of ord2.c (its main renamed). Model: the cube [-1, 1]^5 (h = 1) and
       omega(x) = wclo + sum_k l_k x_k + qlo(x),
       qlo(x) = - sum_k rad_k |x_k| + (1/2) sum_k Hd_k x_k^2 + sum_{k<j} (Hmid_kj x_k x_j - Hrad_kj |x_k x_j|).
   The program's value "full" for (l, rad, Hd, Hmid, Hrad, Qb) must be at least the mean of exp(-v omega) over the cube.
   The mean by sampling. Wrong inputs are tried as well: they must fail here.
   build: gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -Dmain=ord2_main -include ord2.c ttilt.c -o ttilt -lm
   usage: ttilt cases n seed [rule]   rule: 0 right; 1 the program gets l/2 in place of l; 2 Qb = 0 given to the program;
                                           3 the program gets Hd from above (the upper end of the second derivative) */
static unsigned long long TS;
static double tr(void){ TS+=0x9E3779B97F4A7C15ULL; unsigned long long z=TS; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; z^=z>>31; return ((z>>11)+0.5)*(1.0/9007199254740992.0); }
#undef main
int main(int argc,char** argv){ iv_init(); consts();
    int cases=atoi(argv[1]); long n=atol(argv[2]); TS=strtoull(argv[3],0,10)*1000003ULL+29; int rule= argc>4? atoi(argv[4]):0;
    long fails=0, used=0, nsm=0; double worst=-1e9, rmin=1e9, rmax=0, sumf=0, summ=0, smin=1e9, smax=0;
    for(int cs=0;cs<cases;cs++){ OC o; memset(&o,0,sizeof o); o.kind=1; o.sec=1; o.vol=1; o.rm1=0; o.out=0; o.whigh=1e6; o.wchi=1e6;
        int j0=(int)floor(8*tr())-4; double v=vsize(j0); double target=(0.02+1.7*tr()*tr())/v;      /* Qb about target */
        double l[NV], rad[NV], Hd[NV], Hm[NV][NV], Hr[NV][NV], Qb=0, sc=tr();
        for(int k=0;k<NV;k++){ l[k]=(2*tr()-1)*3/v*tr(); rad[k]=0.05*target*tr(); Hd[k]=target*0.3*(2*tr()-1-0.3*sc); Qb+=rad[k]+0.5*fabs(Hd[k]);
            for(int j=k+1;j<NV;j++){ Hm[k][j]=target*0.1*(2*tr()-1); Hr[k][j]=target*0.03*tr(); Qb+=fabs(Hm[k][j])+Hr[k][j]; } }
        o.wclo=0.2*tr(); o.wlow=-60/v; for(int k=0;k<NV;k++){ o.a[k]=40/v; o.b[k]=40/v; }
        for(int k=0;k<NV;k++){ o.ah[k]= rule==1? 0.5*l[k] : l[k]; o.rh[k]=rad[k]; double hd= rule==3? Hd[k]+0.6*target : Hd[k]; o.hd[k]=iscale(ip(fabs(hd)),0.5); if(hd<0) o.hd[k]=ineg(o.hd[k]);
            for(int j=k+1;j<NV;j++){ o.hm[k][j]=ip(Hm[k][j]); o.hr[k][j]=Hr[k][j]; } }
        o.Qb= rule==2? 0 : Qb*(1+1e-12);
        if(!(v*Qb<1.99)){ cs--; continue; }
        double s1=0, s2=0;
        #pragma omp parallel for reduction(+:s1,s2)
        for(long it=0;it<n;it++){ unsigned long long z=TS+0x632BE59BD9B4E019ULL*(unsigned long long)(it+1); double x[NV], om=o.wclo;
            for(int k=0;k<NV;k++){ z^=z>>12; z^=z<<25; z^=z>>27; unsigned long long y=z*0x2545F4914F6CDD1DULL; x[k]=2*((y>>11)+0.5)*(1.0/9007199254740992.0)-1; }
            for(int k=0;k<NV;k++){ om+=l[k]*x[k]-rad[k]*fabs(x[k])+0.5*Hd[k]*x[k]*x[k]; for(int j=k+1;j<NV;j++) om+=Hm[k][j]*x[k]*x[j]-Hr[k][j]*fabs(x[k]*x[j]); }
            double f=exp(-v*om); s1+=f; s2+=f*f; }
        TS+=977*(unsigned long long)n;
        double mean=s1/n, err=sqrt(fabs(s2/n-mean*mean)/n), sum=0; cell_add(&o,j0,1,&sum);
        used++; sumf+=sum; summ+=mean; double r=sum/mean; if(r<rmin) rmin=r; if(r>rmax) rmax=r; if(v*Qb<0.3){ nsm++; if(r<smin) smin=r; if(r>smax) smax=r; }
        double under=(mean-sum)/(err+1e-300); if(under>worst) worst=under; if(sum<mean-5*err) fails++; }
    printf("rule %d: %ld cases, %ld points each; full below the sampled mean of exp(-v omega) (by more than 5 errors): %ld; largest (mean - full)/error %.2f\n",rule,used,n,fails,worst);
    printf("  sum of full / sum of the means %.4f; the ratio full / mean lies between %.4f and %.4f; in the %ld cases with v Qb < 0.3 between %.4f and %.4f\n",sumf/summ,rmin,rmax,nsm,smin,smax);
    return 0; }
