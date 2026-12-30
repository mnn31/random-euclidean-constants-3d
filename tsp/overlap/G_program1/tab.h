/* tab.h -- reading of the table file and the classes (shared by A2 and B2) */
#ifndef TAB_H
#define TAB_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef KMAX                           /* the two limits can be set at compile time: -DKMAX=20 -DNCMAX=1771 */
#define KMAX 10
#define NCMAX 286                      /* C(KMAX+3,3) */
#endif
static int K, RHO20[KMAX+2], NCL, CS[NCMAX][3], CIDX[KMAX+2][KMAX+2][KMAX+2], FT1000[NCMAX], FMAX1000, INS[NCMAX][KMAX+2], TOPC;
static int cls(int a,int b,int c){ int t; if(a>b){t=a;a=b;b=t;} if(b>c){t=b;b=c;c=t;} if(a>b){t=a;a=b;b=t;} return CIDX[a][b][c]; }
static void read_table(const char* fn){ FILE* f=fopen(fn,"r"); if(!f){ fprintf(stderr,"cannot read %s\n",fn); exit(2); } char line[512]; K=0; int nr=0, got[NCMAX]; memset(got,0,sizeof got); int have=0;
    while(fgets(line,sizeof line,f)){ char* p=line; while(*p==' '||*p=='\t') p++; if(*p=='#'||*p=='\n'||*p==0) continue;
        if(!strncmp(p,"K ",2)){ K=atoi(p+2); if(K<1||K>KMAX){ fprintf(stderr,"K out of range\n"); exit(2); }
            NCL=0; for(int a=1;a<=K+1;a++) for(int b=a;b<=K+1;b++) for(int c=b;c<=K+1;c++){ CS[NCL][0]=a; CS[NCL][1]=b; CS[NCL][2]=c; CIDX[a][b][c]=NCL; NCL++; } continue; }
        if(!strncmp(p,"RHO20",5)){ char* q=p+5; nr=0; RHO20[0]=0; for(;;){ char* e; long v=strtol(q,&e,10); if(e==q) break; if(nr>=KMAX){ fprintf(stderr,"too many radii\n"); exit(2); } RHO20[++nr]=(int)v; q=e; } continue; }
        int a,b,c,v; char junk[8]; if(!K || sscanf(p,"%d %d %d %d %7s",&a,&b,&c,&v,junk)!=4 || a<1 || a>b || b>c || c>K+1){ fprintf(stderr,"bad line in %s: %s",fn,line); exit(2); }
        int i=CIDX[a][b][c]; if(got[i]){ fprintf(stderr,"class twice\n"); exit(2); } got[i]=1; FT1000[i]=v; have++; }
    fclose(f);
    if(nr!=K || have!=NCL){ fprintf(stderr,"table not complete (%d radii, %d of %d classes)\n",nr,have,NCL); exit(2); }
    for(int k=1;k<=K;k++) if(RHO20[k]<=RHO20[k-1]){ fprintf(stderr,"radii not increasing\n"); exit(2); }
    FMAX1000=FT1000[0]; for(int i=0;i<NCL;i++) if(FT1000[i]>FMAX1000) FMAX1000=FT1000[i];
    /* monotone: f_c <= f_c' whenever c <= c' in every coordinate */
    for(int i=0;i<NCL;i++) for(int j=0;j<NCL;j++) if(CS[i][0]<=CS[j][0] && CS[i][1]<=CS[j][1] && CS[i][2]<=CS[j][2] && FT1000[i]>FT1000[j]){ fprintf(stderr,"table not monotone\n"); exit(2); }
    /* INS[c][s]: class after one more point in shell s (the three smallest of the four numbers) */
    for(int i=0;i<NCL;i++) for(int s=1;s<=K+1;s++){ int v[4]={CS[i][0],CS[i][1],CS[i][2],s}; for(int x=0;x<4;x++) for(int y=x+1;y<4;y++) if(v[y]<v[x]){ int t=v[x]; v[x]=v[y]; v[y]=t; } INS[i][s]=CIDX[v[0]][v[1]][v[2]]; }
    TOPC=CIDX[K+1][K+1][K+1]; }
#endif
