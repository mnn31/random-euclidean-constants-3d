/* w3cert.c: certified lower bound of Gain_3 (third search move, W3_LEMMA.md) or, with MOVES = 2, of the gain of the
   second move (rule W). Facts and proofs: W3_CERT.md. The work is done in parts (k0, k1, k2) = the cells of
   (x_q, rho_q, x2); each finished part is one line of the progress file, and a new start skips the finished parts.
   usage: w3cert H MOVES progressfile [mod rem]      H = cell side as a fraction, for example 1/8 or 3/32
          (with mod and rem only the parts whose scrambled number is rem modulo mod are done: a sample, no bound of the whole)
   environment: DEPTH (splits of a mixed box, default 8), THR (skip threshold, default 0), V2M, V3S, V3Y (precision
   of the tables), RBINS=1 (float diagnostic by range of r)
   build: gcc -O2 -fopenmp -ffp-contract=off -o w3cert w3cert.c -lm */
#include "w3core2.h"
typedef struct { int k[3]; double s; Stats st; int done; } Part;
int main(int argc,char**argv){
    if(argc<4){ printf("usage: w3cert H MOVES progressfile [mod rem]\n"); return 2; }
    double num=atof(argv[1]),den=1; { char*sl=strchr(argv[1],'/'); if(sl) den=atof(sl+1); }
    double h=num/den; int moves=atoi(argv[2]); const char*pf=argv[3]; int mod=argc>5?atoi(argv[4]):1,rem=argc>5?atoi(argv[5]):0;
    if(getenv("DEPTH")) DEPTH=atoi(getenv("DEPTH")); if(getenv("THR")) THR=atof(getenv("THR"));
    if(getenv("V2M")) V2M=atoi(getenv("V2M")); if(getenv("V3S")) V3S=atoi(getenv("V3S")); if(getenv("V3Y")) V3Y=atoi(getenv("V3Y")); if(getenv("RBINS")) RBINS=atoi(getenv("RBINS")); if(getenv("MULTI")) MULTI=atoi(getenv("MULTI")); if(getenv("USE_TV")) USE_TV=atoi(getenv("USE_TV")); if(getenv("CUTM")) CUTM=atoi(getenv("CUTM"));
    if(guard()){ printf("guard failed\n"); return 3; }
    { double t=h*1048576.0; if(t!=floor(t)||h<=0||h>0.5||(moves!=2&&moves!=3)){ printf("bad arguments\n"); return 2; } }
    setup(h,moves);
    char head[256]; snprintf(head,sizeof head,"# w3cert h=%s moves=%d depth=%d thr=%.6g v2m=%d v3s=%d v3y=%d",argv[1],moves,DEPTH,THR,V2M,V3S,V3Y);
    int np=N1*N1*N1; Part*P=(Part*)calloc(np,sizeof(Part)); for(int i=0;i<np;i++){ P[i].k[0]=i/(N1*N1); P[i].k[1]=i/N1%N1; P[i].k[2]=i%N1; }
    FILE*f=fopen(pf,"r"); int ndone=0;
    if(f){ char line[1024]; if(!fgets(line,sizeof line,f)||strncmp(line,head,strlen(head))){ printf("the progress file belongs to another run\n"); return 2; }
        while(fgets(line,sizeof line,f)){ int a,b,c; double s; Stats st; memset(&st,0,sizeof st);
            if(sscanf(line,"P %d %d %d %lg %ld %ld %ld %ld %ld %lg %lg",&a,&b,&c,&s,&st.cells,&st.kept,&st.nin,&st.nsingle,&st.ndrop,&st.sin,&st.ssingle)==11&&a>=0&&a<N1&&b>=0&&b<N1&&c>=0&&c<N1){
                Part*p=&P[(a*N1+b)*N1+c]; if(!p->done) ndone++; p->s=s; p->st=st; p->done=1; } }
        fclose(f); f=fopen(pf,"a"); }
    else { f=fopen(pf,"w"); fprintf(f,"%s\n",head); fflush(f); }
    printf("%s\nparts %d, finished before %d, threads %d\n",head,np,ndone,omp_get_max_threads()); fflush(stdout);
    double t0=omp_get_wtime(); int nnew=0; double bins[6]={0};
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<np;i++){ Part*p=&P[i]; if(p->done||(int)(((unsigned)i*2654435761u>>12)%(unsigned)mod)!=rem) continue;
        memset(&p->st,0,sizeof p->st); p->s=do_part(p->k[0],p->k[1],p->k[2],&p->st);
        #pragma omp critical
        { p->done=1; nnew++; for(int b=0;b<6;b++) bins[b]+=p->st.bins[b];
          fprintf(f,"P %d %d %d %.17g %ld %ld %ld %ld %ld %.17g %.17g\n",p->k[0],p->k[1],p->k[2],p->s,p->st.cells,p->st.kept,p->st.nin,p->st.nsingle,p->st.ndrop,p->st.sin,p->st.ssingle); fflush(f);
          if(nnew%20==0){ printf("  %d new parts, %.0f s, table entries %ld %ld %ld %ld\n",nnew,omp_get_wtime()-t0,cnt_jh,cnt_t5,cnt_t6,cnt_tv); fflush(stdout); } } }
    fclose(f);
    double S=0,Sin=0,Ssg=0; Stats T; memset(&T,0,sizeof T); int all=0;
    for(int i=0;i<np;i++) if(P[i].done){ all++; S+=P[i].s; Sin+=P[i].st.sin; Ssg+=P[i].st.ssingle; T.cells+=P[i].st.cells; T.kept+=P[i].st.kept; T.nin+=P[i].st.nin; T.nsingle+=P[i].st.nsingle; T.ndrop+=P[i].st.ndrop; }
    double gain=4*PI_LO*S*(1-1e-12);
    printf("time %.0f s for %d new parts; table entries computed: two balls %ld, triples %ld, %ld and %ld\n",omp_get_wtime()-t0,nnew,cnt_jh,cnt_t5,cnt_t6,cnt_tv);
    printf("cells met %ld, half-cells kept %ld; leaves inside %ld, cut by one surface %ld, dropped %ld; share of the sum from inside leaves %.4f\n",T.cells,T.kept,T.nin,T.nsingle,T.ndrop,S>0?Sin/S:0);
    if(RBINS){ printf("float diagnostic, 4 pi times the centre values of the inside leaves by range of r (new parts only):"); for(int b=0;b<6;b++) printf(" %.5f",4*W3PI*bins[b]); printf("\n"); }
    if(all==np) printf("ALL %d PARTS DONE. Certified: %s >= %.10f\n",np,moves==3?"Gain_3":"Gain_W",gain);
    else printf("parts done %d of %d (no bound of the whole yet); sum so far times 4 pi: %.10f%s\n",all,np,gain,mod>1?" (sample)":"");
    return 0;
}
