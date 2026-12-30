/* bloss.c : lower bound of the blossom integral J of SPEC.md, section 6,
     J = 4 int sigma^2 V3(sigma,u,tau)^(-7/3) dtau du dsigma,   sigma > 1, -1 < u < 1/(2 sigma), tau > 0,
   a = 3/4, b0 = 8/25.  Cells: sigma on [1,2] (NS cells) and [2,5] (NS cells); u cells of width 2/NU, cut at
   1/(2 sigma); tau on [0,1/10], [1/10,1/2], [1/2,3] (NT cells each).  On a cell the radii rho_x, rho_z are taken
   at the upper ends of sigma and tau (they do not fall), the third centre at the middle of the cell, and the
   move of the third ball inside the cell costs at most (3/4) rho_z^2 delta (times K).  The part with sigma > 5
   or tau > 3 is left out (the integrand is positive).
   Usage: bloss NS NT NU DT progressfile                                                                   */
#include <omp.h>
#include "ball.h"

/* grids: sigma: NS cells on [1,2] and NS cells on [2,5];
          tau:   NT cells on [0,1/10], NT cells on [1/10,1/2], NT cells on [1/2,3].   (exact rational ends) */
static int NS, NT;
static iv sig(int j){ if (j <= NS) return iadd(pt(1), idiv(pt(j), pt(NS))); return iadd(pt(2), idiv(pt(3.0*(j - NS)), pt(NS))); }
static iv tauf(int t){ if (t <= NT) return idiv(pt(t), pt(10.0*NT));
  if (t <= 2*NT) return iadd(idiv(pt(1), pt(10)), idiv(pt(2.0*(t - NT)), pt(5.0*NT)));
  return iadd(pt(0.5), idiv(pt(5.0*(t - 2*NT)), pt(2.0*NT))); }

int main(int argc, char **argv){
  int NU, j; char tag[300], line[400]; FILE *f; double DT0;
  ball_init();
  if (argc != 6){ fprintf(stderr, "usage: bloss NS NT NU DT progressfile\n"); return 2; }
  NS = atoi(argv[1]); NT = atoi(argv[2]); NU = atoi(argv[3]); DT0 = atof(argv[4]);
  if (NS < 1 || NT < 1 || NU < 2 || (NU & (NU - 1)) || !(DT0 > 0)) die("parameters");
  snprintf(tag, sizeof tag, "bloss-2 NS=%d NT=%d NU=%d DT=%a", NS, NT, NU, DT0);
  { int NSS = 2*NS, NTT = 3*NT; double *pv = malloc(NSS*sizeof(double)); char *done = calloc(NSS, 1); double ntot = 0, t0 = omp_get_wtime(); int all = 1;
    f = fopen(argv[5], "r");
    if (f){ if (!fgets(line, sizeof line, f) || strncmp(line, tag, strlen(tag))) die("progress file is for other parameters");
      while (fgets(line, sizeof line, f)){ int jj; double v; char e;
        if (sscanf(line, "PART %d %la %c", &jj, &v, &e) == 3 && e == '.' && jj >= 0 && jj < NSS){ pv[jj] = v; done[jj] = 1; } }
      fclose(f); }
    else { f = fopen(argv[5], "w"); if (!f) die("progress file"); fprintf(f, "%s\n", tag); fclose(f); }
    printf("%s  threads %d\n", tag, omp_get_max_threads()); fflush(stdout);
    #pragma omp parallel
    { fesetround(FE_UPWARD);
      #pragma omp for schedule(dynamic,1)
      for (j = NSS - 1; j >= 0; j--){
        iv sa, sb, sm, W; double umax, nacc = 0, hd; int l, t;
        if (done[j]) continue;
        sa = sig(j); sb = sig(j + 1); sm = imul(pt(0.5), iadd(sa, sb));
        W = idiv(isub(imul(sb, imul(sb, sb)), imul(sa, imul(sa, sa))), pt(3));
        umax = lo(idiv(pt(1), imul(pt(2), sb))); hd = 0.5*(sb.h + sa.nl);                 /* half width of the sigma cell, from above */
        for (l = 0; l < NU; l++){
          double u1 = -1.0 + 2.0*l/NU, u2 = -1.0 + 2.0*(l + 1)/NU, zx, zy, rho, delta, du, nrow = 0;
          if (!(u1 < umax)) break; if (u2 > umax) u2 = umax; du = -(u1 - u2);
          arc_ball(sm, u1, -1.0 + 2.0*(l + 1)/NU, &zx, &zy, &rho); delta = rho + hd;
          for (t = 0; t < NTT; t++){
            iv ta = tauf(t), tau = tauf(t + 1), one = pt(1), a1 = iadd(one, imul(pt(2), tau));
            iv m1 = idiv(imul(pt(25), a1), pt(17)), m2 = iadd(one, imul(pt(8), tau));
            iv Yz, w, n1, n2; double rx, rz, V3, mn, dtau = -(ta.h + tau.nl); iv fv;       /* dtau <= tau_(t+1) - tau_t */
            mn = m1.h < m2.h ? m1.h : m2.h; rx = sb.h; if (a1.h > rx) rx = a1.h; if (mn > rx) rx = mn;
            { iv y1 = isub(idiv(imul(pt(7), sb), pt(8)), idiv(pt(3), pt(8))), y2 = idiv(imul(pt(33), sb), pt(50));
              Yz = y1.h < y2.h ? y1 : y2; Yz = mk(Yz.h, Yz.h); }
            w = imul(pt(2), iadd(Yz, tau)); n1 = idiv(imul(pt(25), w), pt(17)); n2 = isub(imul(pt(4), w), imul(pt(3), sb));
            mn = n1.h < n2.h ? n1.h : n2.h; rz = sb.h; if (w.h > rz) rz = w.h; if (mn > rz) rz = mn;
            V3 = U_hi_dt(rx, 1.0, rx, zx, zy, rz, DT0*rx) + 1.0 + (0.75*rz)*rz*delta;       /* slices of width about DT0 rho_x */
            fv = ipowm(pt(V3), 7);
            if (dtau > 0) nrow += fv.nl*dtau; }                             /* -(lower bound of V3^(-7/3)) times the width from below */
          if (nrow < 0) nacc += (-nrow)*(-du); }
        { double v = (-nacc)*(-lo(W)); v = (-v)*(-4.0);                      /* each product: (>=0) times (<=0), rounded up */
          pv[j] = -v; done[j] = 1; }
        #pragma omp critical
        { FILE *g = fopen(argv[5], "a"); fprintf(g, "PART %d %a .\n", j, pv[j]); fclose(g); }
      }
    }
    for (j = 0; j < NSS; j++){ if (!done[j]) all = 0; else ntot += -pv[j]; }
    fesetround(FE_DOWNWARD);
    printf("%s: J >= %.12f (%a)   times E r/2 (0.27698013): %.8f   %.1f s\n", all ? "RESULT" : "PARTIAL", -ntot, -ntot, -ntot*0.27698013, omp_get_wtime() - t0); }
  return 0; }
