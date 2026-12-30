/* Additions to iv.h: enclosures of exp(-x) and of om = 4 pi/3. Rounding mode FE_DOWNWARD as in iv.h. */
static inline I icube(I a){ return imul(isqr(a),a); }      /* for a >= 0 */
static inline I ipi43(void){ return idiv(iscale(IPI,4.0),ip(3.0)); }
/* exp(-x) for an interval x with 0 <= x.lo <= x.hi <= 700.
   y = x/2^m <= 1/16; e^y = sum_{k<=12} y^k/k! + R with 0 <= R <= (y^13/13!)/(1 - y/14) <= 1.01 y^13/13!;
   then m squarings and one division. All quantities are positive. */
static I iexp_neg(I x){
    if(!(x.lo>=0) || !(x.hi<=700)){ iv_fail=1; I r={0,1}; return r; }
    if(x.hi==0){ return ip(1.0); }
    int m=0; double sc=1.0; while(x.hi*sc>0.0625){ sc*=0.5; m++; }        /* sc is a power of two: exact */
    I y={x.lo*sc, x.hi*sc};                                             /* exact scaling */
    I term=ip(1.0), s=ip(1.0);
    for(int k=1;k<=12;k++){ term=idiv(imul(term,y),ip((double)k)); s=iadd(s,term); }
    I t13=idiv(imul(term,y),ip(13.0)); s.hi=up_add(s.hi,up_mul(t13.hi,1.01));
    for(int k=0;k<m;k++) s=isqr(s);
    I r=idiv(ip(1.0),s); if(r.hi>1) r.hi=1; if(r.lo<0) r.lo=0; return r; }
