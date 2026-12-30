/* total.c : lower bound of E r / 2 and the final line of SPEC.md, section 8.
   E r = int_0^inf exp(-K r^3) dr  >=  int_0^R exp(-K r^3) dr = sum_{n>=0} (-K)^n R^(3n+1) / (n! (3n+1)),   R = 3/2,
   K = 4 pi/3.  The series is summed in interval arithmetic to n = 150; from n = 14 on the terms fall
   (ratio K R^3 (3n+1) / ((n+1)(3n+4)) < 1), so the rest is below the term n = 151 (< 1e-90).
   Usage: total [d c s j]   with the lower bounds (hex or decimal) of I1 - I20, I2c, I3', J.               */
#include "ball.h"
int main(int argc, char **argv){
  iv K, y, term, sum, R; int n; double erh;
  ball_init(); R = idiv(pt(3), pt(2));
  K = idiv(imul(pt(4), PI_), pt(3)); y = imul(K, imul(R, imul(R, R)));          /* K R^3 */
  term = pt(1); sum = pt(0);                                                     /* term = y^n / n! */
  for (n = 0; n <= 150; n++){ iv c = idiv(term, pt(3.0*n + 1)); if (n & 1) c = ineg(c); sum = iadd(sum, c);
    term = idiv(imul(term, y), pt(n + 1.0)); }
  sum = iadd(sum, mk(-1e-90, 1e-90)); sum = imul(sum, R);
  erh = lo(imul(pt(0.5), sum));
  fesetround(FE_DOWNWARD); printf("E r / 2 >= %.15f (%a)   [float value 0.276980139183]\n", erh, erh); fesetround(FE_UPWARD);
  if (argc == 5){ double d, c, s, j, nb, b; char *e1, *e2, *e3, *e4;
    fesetround(FE_DOWNWARD);                                                     /* decimal input is rounded down; hex input is exact */
    d = strtod(argv[1], &e1); c = strtod(argv[2], &e2); s = strtod(argv[3], &e3); j = strtod(argv[4], &e4);
    fesetround(FE_UPWARD);
    if (*e1 || *e2 || *e3 || *e4 || d < 0 || c < 0 || s < 0 || j < 0) die("arguments");
    nb = (((-1.0 - d) - c) - s) - j;                                             /* >= -(1 + d + c + s + j) */
    b = -(nb*erh);                                                               /* nb < 0, erh > 0 */
    fesetround(FE_DOWNWARD);
    printf("1 + (I1 - I20) + I2c + I3' + J >= %.12f\n", -nb);
    printf("beta_MM(3) >= %.10f (%a)\n", b, b); }
  return 0; }
