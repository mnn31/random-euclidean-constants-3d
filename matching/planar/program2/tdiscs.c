/* tdiscs.c: prints the enclosures of discs.h for the cases on standard input.
   A line: n  x1 y1 r1 ... xn yn rn   (n = 1..4; decimal numbers, read as doubles)
   Output per line: fail flag, then for every mask 1..2^n-1 the intersection [lo, hi], then the union [lo, hi],
   then for n = 2 the same lens by Green's formula (a second way inside the program). */
#include "discs.h"
#include <string.h>
int main(void){ iv_init(); char line[1000];
    while(fgets(line,sizeof line,stdin)){ if(line[0]=='#'||line[0]=='\n') continue;
        char* p=line; int n=(int)strtol(p,&p,10); if(n<1||n>DMAX) continue; Disc D[DMAX];
        for(int i=0;i<n;i++){ D[i].x=strtod(p,&p); D[i].y=strtod(p,&p); D[i].r=strtod(p,&p); }
        if(n>4){ /* more than four discs: only the second way (sweep): every intersection and the union */
            iv_fail=0; printf("0 %d",n); int f=0;
            for(unsigned m=1;m<(1u<<n);m++){ Disc E[DMAX]; int k=0; for(int i=0;i<n;i++) if(m>>i&1) E[k++]=D[i]; I v=inter_fast(E,k); printf(" %.17g %.17g",v.lo,v.hi); }
            I U=union_fast(D,n); f=iv_fail; printf(" U %.17g %.17g F %d\n",U.lo,U.hi,f); continue; }
        iv_fail=0; I out[16]; inter_all(D,n,out); I U=union_area(D,n);
        printf("%d %d",iv_fail,n); for(unsigned m=1;m<(1u<<n);m++) printf(" %.17g %.17g",out[m].lo,out[m].hi);
        printf(" U %.17g %.17g",U.lo,U.hi);
        { /* the second way (sweep) for the same cases: S = union, then every intersection of 2 or more discs */
          int f0=iv_fail; iv_fail=0; I S=union_fast(D,n); printf(" S %.17g %.17g",S.lo,S.hi);
          for(unsigned m=1;m<(1u<<n);m++){ Disc E[4]; int k=0; for(int i=0;i<n;i++) if(m>>i&1) E[k++]=D[i]; I v=inter_fast(E,k); printf(" %.17g %.17g",v.lo,v.hi); }
          printf(" F %d",iv_fail); iv_fail=f0; }
        if(n==2 && D[0].r>0 && D[1].r>0 && !(D[0].x==D[1].x&&D[0].y==D[1].y&&D[0].r==D[1].r)){ int idx[2]={0,1}; I g=inter_green(D,idx,2); printf(" G %.17g %.17g",g.lo,g.hi); }
        printf("\n"); }
    return 0; }
