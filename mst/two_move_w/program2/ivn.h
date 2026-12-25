/* ivn.h: interval arithmetic with no rounding-mode changes.
   Every operation is done in the default round-to-nearest mode and the result is then moved one ulp outward
   (up/dn). Round-to-nearest is within half an ulp of the exact result, so the true value lies in [dn(r), up(r)].
   Build with -ffp-contract=off and without -ffast-math. */
#ifndef IVN_H
#define IVN_H
#include <math.h>
#include <stdint.h>
#include <string.h>
typedef struct { double lo, hi; } I;
static inline double up(double x){
  if (x != x || isinf(x)) return x;
  if (x == 0) return 0x1p-1074;
  uint64_t u; memcpy(&u, &x, 8); if (x > 0) u++; else u--; memcpy(&x, &u, 8); return x; }
static inline double dn(double x){
  if (x != x || isinf(x)) return x;
  if (x == 0) return -0x1p-1074;
  uint64_t u; memcpy(&u, &x, 8); if (x > 0) u--; else u++; memcpy(&x, &u, 8); return x; }
static inline I ip(double x){ I r = {x, x}; return r; }
static inline I iv(double a, double b){ I r = {a, b}; return r; }
static inline I iadd(I a, I b){ I r = {dn(a.lo + b.lo), up(a.hi + b.hi)}; return r; }
static inline I isub(I a, I b){ I r = {dn(a.lo - b.hi), up(a.hi - b.lo)}; return r; }
static inline I ineg(I a){ I r = {-a.hi, -a.lo}; return r; }
static inline I imul(I a, I b){
  double p1 = a.lo*b.lo, p2 = a.lo*b.hi, p3 = a.hi*b.lo, p4 = a.hi*b.hi;
  double mn = fmin(fmin(p1, p2), fmin(p3, p4)), mx = fmax(fmax(p1, p2), fmax(p3, p4));
  I r = {dn(mn), up(mx)}; return r; }
static inline I idiv(I a, I b){ /* b must not contain 0 */
  double p1 = a.lo/b.lo, p2 = a.lo/b.hi, p3 = a.hi/b.lo, p4 = a.hi/b.hi;
  double mn = fmin(fmin(p1, p2), fmin(p3, p4)), mx = fmax(fmax(p1, p2), fmax(p3, p4));
  I r = {dn(mn), up(mx)}; return r; }
static inline I isqr(I a){
  if (a.lo >= 0) { I r = {dn(a.lo*a.lo), up(a.hi*a.hi)}; return r; }
  if (a.hi <= 0) { I r = {dn(a.hi*a.hi), up(a.lo*a.lo)}; return r; }
  double m = fmax(-a.lo, a.hi); I r = {0, up(m*m)}; return r; }
static inline I isqrt(I a){
  double l = a.lo > 0 ? dn(sqrt(a.lo)) : 0; if (l < 0) l = 0;
  I r = {l, up(sqrt(a.hi > 0 ? a.hi : 0))}; return r; }
static inline I iscal(I a, double c){ return imul(a, ip(c)); }
static inline I imax0(I a){ I r = {a.lo > 0 ? a.lo : 0, a.hi > 0 ? a.hi : 0}; return r; }
static inline I ihull(I a, I b){ I r = {fmin(a.lo, b.lo), fmax(a.hi, b.hi)}; return r; }
static inline double imid(I a){ return 0.5*(a.lo + a.hi); }
/* pi: the two doubles around pi (checked with mpmath in check_consts.py) */
static const I IPI = {0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1};

/* atan on t in [0,1] (interval): three argument halvings, then the alternating Taylor series to x^17 with the
   remainder bound |x|^19/19 (terms decrease since |x| <= tan(pi/32) < 0.1). */
static I iatan01(I t){
  for (int k = 0; k < 3; k++) t = idiv(t, iadd(ip(1.0), isqrt(iadd(ip(1.0), isqr(t)))));
  I y = isqr(t), s = ip(0.0);
  for (int n = 8; n >= 0; n--) { /* s = sum_{n} (-1)^n y^n/(2n+1), Horner */
    I c = idiv(ip(n % 2 ? -1.0 : 1.0), ip(2.0*n + 1)); s = iadd(c, imul(y, s)); }
  s = imul(t, s);
  double xm = fmax(fabs(t.lo), fabs(t.hi)), rem = xm; for (int k = 0; k < 18; k++) rem = up(rem*xm);
  rem = up(rem/19.0);
  s = iadd(s, iv(-rem, rem));
  return iscal(s, 8.0); }
/* atan of an interval t (any sign, any size), using monotonicity of atan at both ends. */
static I iatan_pt(double x){
  int neg = x < 0; double a = fabs(x); I r;
  if (a <= 1) r = iatan01(ip(a));
  else r = isub(iscal(IPI, 0.5), iatan01(idiv(ip(1.0), ip(a))));
  return neg ? ineg(r) : r; }
static I iatan(I t){ I a = iatan_pt(t.lo), b = iatan_pt(t.hi); I r = {a.lo, b.hi}; return r; }
/* angle of the vector (x, y): returns an interval enclosing one representative of the angle mod 2 pi.
   ok = 0 if the box (x, y) may contain the origin. */
static I iatan2(I y, I x, int *ok){
  *ok = 1;
  if (x.lo > 0) return iatan(idiv(y, x));
  if (y.lo > 0) return isub(iscal(IPI, 0.5), iatan(idiv(x, y)));
  if (y.hi < 0) return isub(iscal(IPI, -0.5), iatan(idiv(x, y)));
  if (x.hi < 0) return iadd(IPI, iatan(idiv(y, x)));
  *ok = 0; I r = {0, 0}; return r; }
#endif
