/* tcut.c: test of the cut of program 2 (Lemma 9B.5; ord2.c, cell_add) at the place where it is tight.
   Built on top of ord2.c itself (its main renamed), so the lines of the program that form the cut are the ones run.
   Model: the cube [-1, 1]^5, the lower envelope E(x) = exp(-v wchi) prod_k n_k(x_k), n_k = exp(-v b_k x) for x > 0 and
   exp(v a_k x) for x < 0 (a_k = w_k - lam_k, b_k = w_k + lam_k, w_k >= 0), and a half space S = { sum_k c_k sgn_k x_k >= t }.
   The program's cut for (a, b, sgn, out = a lower bound of the share of S) must be at most the mean of 1_S E over the cube.
   The mean is found by sampling (n points; error from the spread). Wrong rules are tried as well: they must fail here.
   build (in the folder ord2):
     gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -Dmain=ord2_main -include ord2.c tcut.c -o tcut -lm
   usage: tcut cases n seed [rule]     rule: 0 as the program; 1 every variable taken as good; 2 signs of S turned;
                                            3 the mean taken for the variables that are not good in place of the least value  */
static unsigned long long TS;
static double tr(void){ TS+=0x9E3779B97F4A7C15ULL; unsigned long long z=TS; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; z^=z>>31; return ((z>>11)+0.5)*(1.0/9007199254740992.0); }
#undef main
int main(int argc,char** argv){ iv_init(); consts();
    int cases=atoi(argv[1]); long n=atol(argv[2]); TS=strtoull(argv[3],0,10)*1000003ULL+17; int rule= argc>4? atoi(argv[4]):0;
    long fails=0, used=0, ngood=0, nbad=0, nfree=0; double worst=-1e9, sumc=0, sumt=0, rmin=1e9, rmax=0;
    for(int cs=0;cs<cases;cs++){ OC o; memset(&o,0,sizeof o); o.kind=1; o.sec=0; o.vol=1; o.rm1=0; o.wlow=0; o.whigh=1e6;
        double scale=0.2+2.5*tr(), lam[NV], w[NV], c[NV]; int sg[NV];
        for(int k=0;k<NV;k++){ lam[k]=scale*(2*tr()-1); w[k]=scale*0.6*tr()*tr(); o.a[k]=w[k]-lam[k]; o.b[k]=w[k]+lam[k];
            double u=tr(); sg[k]= u<0.2? 0 : (u<0.6? 1:-1); c[k]= sg[k]? 0.1+tr() : 0; }
        double tot=0; for(int k=0;k<NV;k++) tot+=c[k]; if(!(tot>0)){ cs--; continue; } double t=tot*(1.6*tr()-0.8);
        o.wchi=0.3*tr(); o.wclo=o.wchi;
        int j0=(int)floor(8*tr())-4; double v=vsize(j0);
        /* sampling: the share of S and the mean of 1_S E */
        double s0=0, s1=0, s2=0;
        #pragma omp parallel for reduction(+:s0,s1,s2)
        for(long it=0;it<n;it++){ unsigned long long z=TS+0x632BE59BD9B4E019ULL*(unsigned long long)(it+1); double x[NV], lin=0, e=-v*o.wchi;
            for(int k=0;k<NV;k++){ z^=z>>12; z^=z<<25; z^=z>>27; unsigned long long y=z*0x2545F4914F6CDD1DULL; x[k]=2*((y>>11)+0.5)*(1.0/9007199254740992.0)-1;
                lin+=c[k]*sg[k]*x[k]; e+= x[k]>0? -v*o.b[k]*x[k] : v*o.a[k]*x[k]; }
            if(lin>=t){ double f=exp(e); s0+=1; s1+=f; s2+=f*f; } }
        TS+=977*(unsigned long long)n;
        double share=s0/n, mean=s1/n, err=sqrt(fabs(s2/n-mean*mean)/n), she=sqrt(share*(1-share)/n);
        double out=share-5*she-1e-9; if(!(out>0.002)){ cs--; continue; }
        o.out=out; for(int k=0;k<NV;k++) o.sgn[k]= rule==2? -sg[k] : sg[k];
        if(rule==1){ for(int k=0;k<NV;k++) o.sgn[k]=0; }
        double cut;
        if(rule==3){ double G=exp(-v*o.wchi); for(int k=0;k<NV;k++){ double ya=v*o.a[k], yb=v*o.b[k]; G*=0.5*((1-exp(-ya))/ya+(1-exp(-yb))/yb); } cut=out*G; }
        else { double sum=0; dbg_cut=0; cell_add(&o,j0,1,&sum); cut=dbg_cut; }
        for(int k=0;k<NV;k++){ if(sg[k]==0) nfree++; else if(sg[k]>0? o.b[k]<=0 : o.a[k]<=0) ngood++; else nbad++; }
        used++; sumc+=cut; sumt+=mean; double r=cut/mean; if(r<rmin) rmin=r; if(r>rmax) rmax=r;
        double over=(cut-mean)/(err+1e-300); if(over>worst) worst=over; if(cut>mean+5*err) fails++; }
    printf("rule %d: %ld cases, %ld points each; cut above the sampled mean of 1_S E (by more than 5 errors): %ld; largest (cut - mean)/error %.2f\n",rule,used,n,fails,worst);
    printf("  sum of the cuts / sum of the means %.4f; the ratio cut / mean lies between %.4f and %.4f; variables: S free of it %ld, good %ld, not good %ld\n",sumc/sumt,rmin,rmax,nfree,ngood,nbad);
    return 0; }
