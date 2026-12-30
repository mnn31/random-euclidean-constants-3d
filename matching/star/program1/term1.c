/* term1.c : the capped first moment of SPEC.md, section 4:  lower bound of  I1 - I2.
   I2 = I20 - I2c with
     I20 = int 2 s^2 (1 + Ucap(x,s)) [ f(At) - f(At + Bt) ] ds dx          (u integrated out; upper bound),
     I2c = int 2 s^2 [ f(At + Bt - Vcut) - f(At + Bt) ] du ds dx           (>= 0; lower bound),
   f(v) = (1+v)^(-7/3).  Grids: x_i = 8 i/(25 N), s_j = 1 + 32 j/(25 N RS), so that m(x_i) = s_(RS i).
   Usage: term1 N1 N RS            (I1 with N1 cells, I20 with N, RS)
          term1 cut N RS NU DT     (I2c)                                                          */
#include <omp.h>
#include "ball.h"

static int N, RS;
static iv cfun(int i, int j){ return iadd(pt(1), idiv(pt(32.0*(4*j - RS*i)), pt(75.0*N*RS))); }   /* c(x_i, s_j) */
static iv sfun(int j){ return iadd(pt(1), idiv(pt(32.0*j), pt(25.0*N*RS))); }
static iv Btf(iv b){ return idiv(imul(imul(b, imul(b, b)), iadd(pt(8), imul(pt(3), b))), pt(16)); }   /* b^3 (8 + 3b)/16, grows with b */
/* At = c^3 - lens(1, c; s)/K = |B(s e, c) minus B(0,1)|/K : lower end at (c lower, s lower), upper end at (c upper, s upper) */
static double At_dn(double c, double s){ iv C = pt(c), L = lens3n(pt(1), C, pt(s)); return lo(isub(imul(C, imul(C, C)), mk(L.h, L.h))); }
static double At_up(double c, double s){ iv C = pt(c), L = lens3n(pt(1), C, pt(s)); return isub(imul(C, imul(C, C)), mk(lo(L), lo(L))).h; }

int main(int argc, char **argv){
  ball_init();
  if (argc == 6 && !strcmp(argv[1], "cut")){
    int NU, i; double ntot = 0, t0 = omp_get_wtime();
    N = atoi(argv[2]); RS = atoi(argv[3]); NU = atoi(argv[4]); DT = atof(argv[5]);
    if (N < 1 || RS < 1 || NU < 2 || (NU & (NU - 1)) || !(DT > 0)) die("parameters");
    { double *pv = calloc(N, sizeof(double)); iv hx = idiv(pt(8), pt(25.0*N)), hs = idiv(pt(32), pt(25.0*N*RS));
      #pragma omp parallel
      { fesetround(FE_UPWARD);
        #pragma omp for schedule(dynamic,1)
        for (i = 0; i < N; i++){
          int M = RS*(i + 1), j; double nacc = 0;
          double bhi = cfun(i, 0).h, blo = lo(cfun(i + 1, 0)), Bth = Btf(pt(bhi)).h;
          for (j = 0; j < M; j++){
            iv sj = sfun(j), sj1 = sfun(j + 1); double clo = lo(cfun(i + 1, j)), chi = cfun(i, j + 1).h;
            double Eh = At_up(chi, sj1.h) + Bth, fE = ipowm(iadd(pt(1), pt(Eh)), 7).h, ucap, nrow = 0, wgt; int l;
            { iv uc = idiv(isub(iadd(isqr(sj), pt(1)), isqr(pt(chi))), imul(pt(2), sj)); ucap = lo(uc); if (ucap > 1) ucap = 1; }
            for (l = NU - 1; l >= 0; l--){
              double u1 = -1.0 + 2.0*l/NU, u2 = -1.0 + 2.0*(l + 1)/NU, zx, zy, rho, R, V, ng; iv fl;
              if (!(u1 < ucap)) continue; if (u2 > ucap) u2 = ucap;
              arc_ball(sj, u1, -1.0 + 2.0*(l + 1)/NU, &zx, &zy, &rho);
              R = -(rho - clo); if (R <= 0) break;                    /* the ball B(zc, c - rho) lies in every ball of the cell */
              V = P_lo(blo, 1.0, zx, zy, R); if (V <= 0) break;       /* further cells are farther from e1 */
              if (V > Eh) V = Eh;
              fl = ipowm(isub(iadd(pt(1), pt(Eh)), pt(V)), 7);         /* f(E - V) */
              ng = fE + fl.nl; if (ng >= 0) continue;                 /* >= -(f(E-V) - f(E)) */
              nrow += (-ng)*(u1 - u2); }
            if (nrow >= 0) continue;
            { double sl = lo(sj), s2 = -((-sl)*sl), hsl = lo(hs), t;
              if (j < RS*i) wgt = lo(idiv(isub(imul(sj1, imul(sj1, sj1)), imul(sj, imul(sj, sj))), pt(3)));
              else { double sh = lo(isub(pt(1), idiv(pt(2.0*(j - RS*i) + 1), pt(2.0*RS)))); if (sh < 0) sh = 0;
                     t = -((-s2)*hsl); wgt = -((-t)*sh); } }
            nacc += (-nrow)*(-wgt); }
          pv[i] = nacc; }
      }
      { double k = lo(hx), v; k = -((-k)*2.0);
        for (i = 0; i < N; i++){ double p = -(pv[i]*k); printf("PART I2c %d %a .\n", i, p); ntot += -p; }   /* p <= part i; ntot >= -(sum) */
        v = -ntot;
        fesetround(FE_DOWNWARD);
        printf("RESULT term1-2 cut N=%d RS=%d NU=%d DT=%a : I2c >= %.12f (%a)   times E r/2: %.8f   %.1f s\n", N, RS, NU, DT, v, v, v*0.27698013, omp_get_wtime() - t0); } }
    return 0; }
  if (argc != 4){ fprintf(stderr, "usage: term1 N1 N RS | term1 cut N RS NU DT\n"); return 2; }
  { long N1 = atol(argv[1]), n; double nI1 = 0, I20 = 0; int i; double t0 = omp_get_wtime();
    N = atoi(argv[2]); RS = atoi(argv[3]);
    if (N1 < 1 || N < 1 || RS < 1) die("parameters");
    /* I1: the integrand 1 - (1 + Bt(b(x)))^(-4/3) falls with x: value at the right end of each cell */
    { int NB = 64, t; double acc[64]; iv h = idiv(pt(8), pt(25.0*N1));
      #pragma omp parallel
      { fesetround(FE_UPWARD);
        #pragma omp for schedule(dynamic,1)
        for (t = 0; t < NB; t++){ long q, q0 = N1/NB*t, q1 = (t == NB - 1) ? N1 : N1/NB*(t + 1); double a = 0;
          for (q = q0; q < q1; q++){ iv b = isub(pt(1), idiv(pt(32.0*(q + 1)), pt(75.0*N1)));     /* b(x) = 1 - 4x/3, x = 8(q+1)/(25 N1) */
            iv B = Btf(mk(lo(b), lo(b))); iv f = ipowm(iadd(pt(1), mk(lo(B), lo(B))), 4);
            a += f.h - 1.0; }                                            /* >= -(1 - f) */
          acc[t] = a*lo(h); }                                            /* a <= 0: rounded up, >= -(block t) */
      }
      for (t = 0; t < NB; t++){ printf("PART I1 %d %a .\n", t, -acc[t]); nI1 += acc[t]; } (void)n; }
    /* I20: upper sums */
    { double *pv = calloc(N, sizeof(double)); iv hx = idiv(pt(8), pt(25.0*N)), hs = idiv(pt(32), pt(25.0*N*RS));
      #pragma omp parallel
      { fesetround(FE_UPWARD);
        #pragma omp for schedule(dynamic,8)
        for (i = 0; i < N; i++){
          int M = RS*(i + 1), j; double acc = 0;
          double bhi = cfun(i, 0).h, Bth = Btf(pt(bhi)).h;
          for (j = 0; j < M; j++){
            iv sj = sfun(j), sj1 = sfun(j + 1), sc = mk(lo(sj), sj1.h); double clo = lo(cfun(i + 1, j)), chi = cfun(i, j + 1).h;
            iv cc = mk(clo, chi);
            double Al = At_dn(clo, lo(sj)), br, wgt, uc;
            iv f1 = ipowm(iadd(pt(1), pt(Al)), 7), f2 = ipowm(iadd(iadd(pt(1), pt(Al)), pt(Bth)), 7);
            br = f1.h + f2.nl; if (br <= 0) continue;                    /* f(At) - f(At + Bt) from above */
            uc = iadd(pt(1), idiv(isub(iadd(isqr(sc), pt(1)), isqr(cc)), imul(pt(2), sc))).h;   /* 1 + Ucap from above */
            if (uc <= 0) continue; if (uc > 2) uc = 2;
            if (j < RS*i) wgt = idiv(isub(imul(sj1, imul(sj1, sj1)), imul(sj, imul(sj, sj))), pt(3)).h;
            else { double sh = isub(pt(1), idiv(pt(2.0*(j - RS*i) + 1), pt(2.0*RS))).h; wgt = sj1.h*sj1.h*hs.h*sh; }
            acc += br*uc*wgt; }
          pv[i] = acc; }
      }
      for (i = 0; i < N; i++){ double p = pv[i]*hx.h*2.0; printf("PART I20 %d %a .\n", i, p); I20 += p; }
      free(pv); }
    { double I1 = -nI1, d = -(I20 - I1);
      printf("RESULT term1-2 N1=%ld N=%d RS=%d : I1 >= ", N1, N, RS); fesetround(FE_DOWNWARD); printf("%.12f (%a)", I1, I1);
      fesetround(FE_UPWARD); printf("   I20 <= %.12f (%a)", I20, I20);
      fesetround(FE_DOWNWARD); printf("   I1 - I20 >= %.12f (%a)   %.1f s\n", d, d, omp_get_wtime() - t0); } }
  return 0; }
