#include "ivexp.h"
int main(){ iv_init(); int bad=0; double maxw=0; srand(1);
  for(int i=0;i<2000000;i++){ double x=(i%2? (rand()/(double)RAND_MAX)*60 : (rand()/(double)RAND_MAX)*1e-3);
    I e=iexpneg_pt(x); fesetround(FE_TONEAREST); long double t=expl(-(long double)x); fesetround(FE_DOWNWARD);
    if(!(e.lo<=t && t<=e.hi)) bad++; double w=(e.hi-e.lo)/e.hi; if(w>maxw) maxw=w; }
  printf("bad %d  max rel width %.3g\n",bad,maxw); return 0; }
