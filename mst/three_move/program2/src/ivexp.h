#pragma once
/* Enclosure of exp(-x) for x >= 0, with the conventions of iv.h (FE_DOWNWARD globally).
   exp(-x) = (exp(-z))^(2^k), z = x / 2^k <= 1/256 (exact scaling by a power of two).
   exp(-z) = sum_{j<=7} (-z)^j / j! + R, 0 <= R <= z^8/8! (alternating series with decreasing terms, last kept term
   negative). Powers by isqr (outward rounded). */
#include "iv.h"
static I iexpneg_pt(double x){
    if(x<0){ iv_fail=1; I r={0,INFINITY}; return r; }
    if(x>700){ I r={0,1e-300}; return r; }                 /* exp(-700) < 1e-304 */
    int k=0; double z=x; while(z>1.0/256){ z=ldexp(z,-1); k++; }
    I Z=ip(z), term=ip(1.0), s=ip(1.0);
    for(int j=1;j<=7;j++){ term=idiv(imul(term,Z),ip((double)j)); s=(j&1)? isub(s,term) : iadd(s,term); }
    double R=up_div(up_mul(term.hi,z),8.0);                  /* term = z^7/7!, so R <= z^8/8! */
    s.hi=up_add(s.hi,R); if(s.lo<0) s.lo=0;
    for(int i=0;i<k;i++) s=isqr(s);
    return s;
}
static inline I iexpneg(I a){ double lo=a.lo<0?0:a.lo; I u=iexpneg_pt(a.hi), v=iexpneg_pt(lo); I r={u.lo,v.hi}; return r; }
