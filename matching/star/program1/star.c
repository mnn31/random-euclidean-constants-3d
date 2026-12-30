/* star.c : certified lower bound of the star integral I3' of SPEC.md, section 5.
   a = 3/4, b0 = 8/25.  All arithmetic that enters the result is done with the rounding
   mode "upward" (see ball.h).

   Grid.  x_i = 8 i/(25 N), s_j = 1 + 32 j/(25 N RS) (so m(x_i) = s_(RS i)); cells of width 2/NU on [-1,1] for u_q
   (cosine of the angle between q and e1) and for the table of P_z; cells of width 2/NW for
   w (cosine of the angle between q and z); NPHI cells of width pi/NPHI for psi, the angle of z
   round the axis of q, counted from the half plane of e1 (the other half by symmetry), so
   u_z = u_q w + sqrt(1-u_q^2) sqrt(1-w^2) cos(psi)  and  dq dz = 2 pi s_q^2 ds_q du_q * 2 s_z^2 ds_z dw dpsi.
   Box (i; j,k; lw; lq; m): x in [x_i,x_i+1], s_q in [s_j,s_j+1], s_z in [s_k,s_k+1], w, u_q, psi in cells.
   Only boxes on which all conditions of G(x) hold are counted (the cells of u_q and w are cut at
   the limit; where s_q <= s_z or s_z < m(x) cuts the box, the exact share of the box is taken).
   On a box:  U <= Ul: the balls B(0,s_q), B(q,c_q), B(z,c_z) grow with s_q, s_z and fall with x, so the
              corner (x_i, s_j+1, s_k+1) holds them all; the arc of z over the w cell costs (3/4) R^2 rho;
              the union of three balls by slices along the axis 0q (lower sum of disc lenses).
              Vlo >= [b^3 - L](b at x_i+1, s_q at s_j+1) - Pq - Pz, Pq and Pz from above (upper sums of
              slices along the axis 0 e1, balls made larger by the arc of the cell).
              integrand >= f(Ul) - f(Ul + Vlo),   f(v) = (1+v)^(-10/3) from a table of step 1/8192.
   Usage: star N RS NU NPHI NW DT progressfile [i_from i_to]        or   star test          */
#include <omp.h>

#include "ball.h"

/* f(v) = (1+v)^(-10/3) on the grid v = n/FD: FHI[n] >= f on [n/FD,(n+1)/FD], FLO[n] <= f there */
#define FD 8192
static double *FHI, *FLO; static long FN;
static iv f_iv(double v){ return ipowm(pt(1.0 + v), 10); }             /* v = n/FD: 1 + v is exact */

static int N, RS, NU, NPHI, NW;
static iv *X, *S; static double *CH, *CL;
static iv cfun(int i, int j){ return iadd(pt(1), idiv(pt(32.0*(4*j - RS*i)), pt(75.0*N*RS))); }   /* c(x_i, s_j), s_j = 1 + 32 j/(25 N RS) */

typedef struct { int nv; iv *U, *T; double *du; double ucap; } side;   /* u cells of one (i, s-index) */

static void setup(void){
  int i, m; long n;
  X = malloc((N + 2)*sizeof(iv)); S = malloc(((N + 1)*RS + 2)*sizeof(iv));
  for (i = 0; i <= N + 1; i++) X[i] = idiv(pt(8.0*i), pt(25.0*N));
  for (i = 0; i <= (N + 1)*RS + 1; i++) S[i] = iadd(pt(1), idiv(pt(32.0*i), pt(25.0*N*RS)));
  CH = malloc(NPHI*sizeof(double)); CL = malloc(NPHI*sizeof(double));
  for (m = 0; m < NPHI; m++){ iv p1 = idiv(imul(PI_, pt(m)), pt(NPHI)), p2 = idiv(imul(PI_, pt(m + 1)), pt(NPHI));
    iv c1 = icos(p1), c2 = icos(p2); CH[m] = c1.h > 1 ? 1 : c1.h; CL[m] = lo(c2) < -1 ? -1 : lo(c2); }
  FN = (long)FD*130; FHI = malloc((FN + 2)*sizeof(double)); FLO = malloc((FN + 2)*sizeof(double));
  { double prev = f_iv(0.0).h; for (n = 0; n <= FN; n++){ iv nx = f_iv((double)(n + 1)/FD); FHI[n] = prev; FLO[n] = lo(nx); prev = nx.h; } } }

/* the part of x cell i */
static double part(int i, long *boxes){
  int M = RS*(i + 1), np = M*(M + 1)/2, j, p; long nb = 0;      /* s cells 0 .. M-1; the cells from RS*i on are cut by s_z < m(x) */
  double bhi = cfun(i, 0).h, blo = lo(cfun(i + 1, 0));
  side *sd = malloc(M*sizeof(side)); double *base0 = malloc(M*sizeof(double)), *W = malloc(M*sizeof(double));
  double **Pq = malloc(M*sizeof(double *)); double *val = calloc(np, sizeof(double));
  int *pj = malloc(np*sizeof(int)), *pk = malloc(np*sizeof(int)); double tot = 0;
  iv hx = idiv(pt(8), pt(25.0*N)), hs = idiv(pt(32), pt(25.0*N*RS));
  for (j = 0, p = 0; j < M; j++){ int k; for (k = j; k < M; k++){ pj[p] = j; pk[p] = k; p++; } }
  for (j = 0; j < M; j++){
    iv sj = S[j], cm = cfun(i, j + 1); int l;
    iv uc = idiv(isub(iadd(isqr(sj), pt(1)), isqr(cm)), imul(pt(2), sj));
    side *q = &sd[j]; q->ucap = lo(uc); if (q->ucap > 1) q->ucap = 1;
    q->U = malloc(NU*sizeof(iv)); q->T = malloc(NU*sizeof(iv)); q->du = malloc(NU*sizeof(double)); q->nv = 0;
    for (l = 0; l < NU; l++){ double u1 = -1.0 + 2.0*l/NU, u2 = -1.0 + 2.0*(l + 1)/NU; iv uu;
      if (!(u1 < q->ucap)) break; if (u2 > q->ucap) u2 = q->ucap;
      uu = mk(u1, u2); q->U[l] = uu; q->T[l] = isqrt(isub(pt(1), isqr(uu))); q->du[l] = -(u1 - u2); q->nv = l + 1; }
    /* base0 <= |B(e1,b) minus B(0,s_q)|/K on the cell: this volume grows with b and falls with s_q */
    { iv sh = pt(S[j + 1].h), bb = pt(blo), b3 = imul(bb, imul(bb, bb));
      if (contained3(sh, bb, pt(1))) base0[j] = 0; else { iv L = lens3n(bb, sh, pt(1)); base0[j] = lo(isub(b3, mk(L.h, L.h))); } }
    /* W[j] <= integral of s^2 over the s cell j */
    { iv a = S[j], b = S[j + 1]; W[j] = lo(idiv(isub(imul(b, imul(b, b)), imul(a, imul(a, a))), pt(3))); } }
  #pragma omp parallel
  { fesetround(FE_UPWARD);
    #pragma omp for schedule(dynamic,1)
    for (j = 0; j < M; j++){ int l; side *q = &sd[j]; double R = cfun(i, j + 1).h, s0 = lo(S[j]);
      Pq[j] = malloc(NU*sizeof(double));
      for (l = 0; l < q->nv; l++){ double zx, zy, rho; arc_ball(S[j + 1], -1.0 + 2.0*l/NU, -1.0 + 2.0*(l + 1)/NU, &zx, &zy, &rho);
        Pq[j][l] = base0[j] > 0 ? P_hi(bhi, s0, zx, zy, R + rho) : 0.0; } }
  }
  #pragma omp parallel reduction(+:nb)
  { double *Pzb = malloc(NU*sizeof(double));
    fesetround(FE_UPWARD);
    #pragma omp for schedule(dynamic,1)
    for (p = 0; p < np; p++){
      int jj = pj[p], kk = pk[p], l, lq, lw; side *sq = &sd[jj], *sz = &sd[kk]; double *Pz, nacc = 0;
      double base = base0[jj], R0, qx, Rq, Rzc, wthr, s0 = lo(S[jj]), ucz = sz->ucap; int lzmax = sz->nv - 1;
      if (base <= 0 || sq->nv == 0 || sz->nv == 0) continue;
      R0 = S[jj + 1].h; qx = R0; Rq = cfun(i, jj + 1).h + (S[jj + 1].h + S[jj + 1].nl); Rzc = cfun(i, kk + 1).h;
      { iv a1 = S[jj], b1 = S[kk], cm = pt(Rzc), num = isub(iadd(isqr(a1), isqr(b1)), isqr(cm));
        if (lo(num) >= 0) wthr = lo(idiv(pt(lo(num)), imul(pt(2), imul(pt(S[jj + 1].h), pt(S[kk + 1].h)))));
        else wthr = lo(idiv(pt(lo(num)), imul(pt(2), imul(pt(lo(a1)), pt(lo(b1)))))); }
      if (wthr <= -1) continue;
      if (kk == jj) Pz = Pq[jj];
      else { Pz = Pzb; for (l = 0; l < sz->nv; l++){ double zx, zy, rho;
               arc_ball(S[kk + 1], -1.0 + 2.0*l/NU, -1.0 + 2.0*(l + 1)/NU, &zx, &zy, &rho);
               Pz[l] = P_hi(bhi, s0, zx, zy, Rzc + rho); } }
      for (lw = 0; lw < NW; lw++){
        double w1 = -1.0 + 2.0*lw/NW, w2 = -1.0 + 2.0*(lw + 1)/NW, w2t, zx, zy, rho, Ul, FUl, dw, nrow = 0; iv ww, tw; long n;
        if (!(w1 < wthr)) break;
        w2t = w2 > wthr ? wthr : w2; dw = -(w1 - w2t); if (!(dw > 0)) continue;
        /* U on the cell: the ball of z at the middle of the arc, plus |B(z) minus B(middle)| <= (3/4) R^2 rho (times K) */
        arc_ball(S[kk + 1], w1, w2, &zx, &zy, &rho);
        Ul = U_hi(R0, qx, Rq, zx, zy, Rzc) + (0.75*Rzc)*Rzc*rho; if (Ul < 0) Ul = 0;
        n = (long)(Ul*FD); if (n >= FN) die("f table too short"); FUl = FLO[n];
        ww = mk(w1, w2t); tw = isqrt(isub(pt(1), isqr(ww)));
        for (lq = 0; lq < sq->nv; lq++){
          double b1 = -((Pq[jj][lq]) - base), nin = 0; iv A, B; double Bl; int m;      /* b1 <= base - Pq */
          if (b1 <= 0) continue;
          A = imul(sq->U[lq], ww); B = imul(sq->T[lq], tw); Bl = -B.nl; if (Bl < 0) Bl = 0;
          for (m = 0; m < NPHI; m++){
            double ch = CH[m], cl = CL[m], uh, nul, pm, nV, ng; long l1, l2, ll;
            uh = A.h + (ch >= 0 ? B.h*ch : Bl*ch);                  /* u_z <= uh on the box */
            if (uh > ucz) continue;
            nul = A.nl + (cl >= 0 ? (-Bl)*cl : B.h*(-cl));
            l2 = (long)floor((uh + 1.0)*(NU/2)); if (l2 > lzmax) l2 = lzmax; if (l2 < 0) l2 = 0;
            l1 = (long)floor(-((nul - 1.0)*(NU/2))); if (l1 < 0) l1 = 0; if (l1 > l2) l1 = l2;
            pm = Pz[l1]; for (ll = l1 + 1; ll <= l2; ll++) if (Pz[ll] > pm) pm = Pz[ll];
            nV = pm - b1;                                            /* >= -(Vlo) */
            if (nV >= 0) continue;
            n = (long)(-((nV - Ul)*FD)); if (n >= FN) n = FN - 1;    /* floor of a lower bound of (Ul + Vlo) FD */
            ng = FHI[n] - FUl;                                       /* >= -(integrand bound) */
            if (ng >= 0) continue;
            nin += ng; nb++; }
          if (nin < 0) nrow += (-nin)*(-sq->du[lq]); }               /* nrow >= -(sum over u_q, psi) */
        if (nrow < 0) nacc += (-nrow)*(-dw); }                       /* (-nrow) > 0 times (-dw) < 0, rounded up */
      { double wp, t, hsl = lo(hs);
        /* weight: integral of s_q^2 s_z^2 over the valid part of the two s cells, divided by ... (lower bound).
           full cells: W; a cell k >= RS*i (number tt = k - RS*i) is valid for a share 1 - (2 tt + 1)/(2 RS) of the x cell
           (s_z < 1 + 4x); on the diagonal j = k the share of {s_q <= s_z} is 1/2, and for k >= RS*i it is 1/2 - tt/(2 RS) - 1/(3 RS). */
        if (kk < RS*i){ if (jj < kk) wp = -((-W[jj])*W[kk]); else { t = -((-W[jj])*W[jj]); wp = -((-t)*0.5); } }
        else { int tt = kk - RS*i; double sa = lo(S[kk]), s2 = -((-sa)*sa), sh;
          if (jj < kk){ sh = lo(isub(pt(1), idiv(pt(2.0*tt + 1), pt(2.0*RS)))); if (sh < 0) sh = 0;
            t = -((-s2)*hsl); t = -((-t)*sh); wp = -((-W[jj])*t); }
          else { sh = lo(isub(isub(pt(0.5), idiv(pt(tt), pt(2.0*RS))), idiv(pt(1), pt(3.0*RS)))); if (sh < 0) sh = 0;
            t = -((-s2)*hsl); t = -((-t)*t); wp = -((-t)*sh); } }
        val[p] = (-nacc)*(-wp); }                                    /* >= -(contribution) */
    }
    free(Pzb);
  }
  for (p = 0; p < np; p++) tot += val[p];                        /* tot >= -(part) */
  for (j = 0; j < M; j++){ free(sd[j].U); free(sd[j].T); free(sd[j].du); free(Pq[j]); }
  free(sd); free(base0); free(W); free(Pq); free(val); free(pj); free(pk);
  *boxes = nb;
  { /* times hx * dpsi * 7/pi, all from below */
    iv dphi = idiv(PI_, pt(NPHI)), c7 = idiv(pt(7), PI_);
    double k = lo(hx); double nk; k = -((-k)*lo(dphi)); k = -((-k)*lo(c7));
    nk = tot*k;                                                  /* tot <= 0, k > 0: rounded up */
    return -nk; } }

int main(int argc, char **argv){
  ball_init();
  if (argc >= 2 && !strcmp(argv[1], "test")){
    N = 100; RS = 1; NU = 64; NPHI = 64; NW = 64; if (argc >= 3) DT = atof(argv[2]); setup();
    { iv a = iatan01(pt(0.7)), c = icos(pt(2.5)), ac = iacos(pt(-0.3)), f = f_iv(3.5);
      printf("atan(0.7)  [%.17g, %.17g]  libm %.17g\n", lo(a), a.h, atan(0.7));
      printf("cos(2.5)   [%.17g, %.17g]  libm %.17g\n", lo(c), c.h, cos(2.5));
      printf("acos(-0.3) [%.17g, %.17g]  libm %.17g\n", lo(ac), ac.h, acos(-0.3));
      printf("f(3.5)     [%.17g, %.17g]  libm %.17g\n", lo(f), f.h, pow(4.5, -10.0/3));
      { iv l = lens2(1.0, 0.8, 0.9); printf("lens2(1,0.8;0.9) [%.15g, %.15g]\n", lo(l), l.h); }
      { iv l = lens3n(pt(11.0/15), pt(1.2), pt(1)); printf("lens3n(11/15,6/5;1) [%.15g, %.15g]  (SPEC B: 0.229393)\n", lo(l), l.h); } }
    { double w = 0.15, zx = 1.5*w, zy = 1.5*sqrt(1 - w*w);
      printf("U test B  (SPEC 3.57207): %.6f\n", U_hi(1.2, 1.2, 1.0, zx, zy, 1.4)); }
    { double w = 0.4*0.2, zx = 1.5*w, zy = 1.5*sqrt(1 - w*w); double b = 11.0/15;
      printf("U test B2 (SPEC 3.58895): %.6f\n", U_hi(1.2, 1.2, 1.0, zx, zy, 1.4));
      printf("P_q test B2 (SPEC 0.01284): %.6f\n", P_hi(b, 1.2, 1.2*0.4, 1.2*sqrt(1 - 0.16), 1.0));
      printf("P_z test B2 (SPEC 0.01504): %.6f\n", P_hi(b, 1.2, 1.5*0.2, 1.5*sqrt(1 - 0.04), 1.4)); }
    return 0; }
  if (argc < 8){ fprintf(stderr, "usage: star N RS NU NPHI NW DT progressfile [i_from i_to] | star test\n"); return 2; }
  N = atoi(argv[1]); RS = atoi(argv[2]); NU = atoi(argv[3]); NPHI = atoi(argv[4]); NW = atoi(argv[5]); DT = atof(argv[6]); argv++; argc--;
  if (N < 1 || RS < 1 || NU < 2 || NW < 2 || (NU & (NU - 1)) || (NW & (NW - 1)) || NPHI < 1 || !(DT > 0)) die("parameters (NU, NW powers of two)");
  setup();
  { int i, i0 = 0, i1 = N - 1; char tag[200], line[400]; double *pv = malloc(N*sizeof(double)); char *done = calloc(N, 1);
    FILE *f; double ntot = 0; long nbt = 0; double t0 = omp_get_wtime();
    if (argc >= 9){ i0 = atoi(argv[7]); i1 = atoi(argv[8]); }
    snprintf(tag, sizeof tag, "star-3 N=%d RS=%d NU=%d NPHI=%d NW=%d DT=%a", N, RS, NU, NPHI, NW, DT);
    f = fopen(argv[6], "r");
    if (f){ if (!fgets(line, sizeof line, f) || strncmp(line, tag, strlen(tag))) die("progress file is for other parameters");
      while (fgets(line, sizeof line, f)){ int ii; double v; long nb; char e;
        if (sscanf(line, "PART %d %la %ld %c", &ii, &v, &nb, &e) == 4 && e == '.' && ii >= 0 && ii < N){ pv[ii] = v; done[ii] = 1; } }
      fclose(f); }
    else { f = fopen(argv[6], "w"); if (!f) die("progress file"); fprintf(f, "%s\n", tag); fclose(f); }
    printf("%s  threads %d\n", tag, omp_get_max_threads()); fflush(stdout);
    for (i = i0; i <= i1; i++){ long nb = 0; double t1 = omp_get_wtime(), v;
      if (done[i]) continue;
      v = part(i, &nb); pv[i] = v; done[i] = 1; nbt += nb;
      f = fopen(argv[6], "a"); fprintf(f, "PART %d %a %ld .\n", i, v, nb); fclose(f);
      printf("PART %d %a boxes %ld  %.1f s (total %.1f s)\n", i, v, nb, omp_get_wtime() - t1, omp_get_wtime() - t0); fflush(stdout); }
    { int all = 1; for (i = 0; i < N; i++){ if (!done[i]) all = 0; else ntot += -pv[i]; }
      fesetround(FE_DOWNWARD);
      printf("%s: I3' >= %.12f (%a)   times E r/2 (0.27698013): %.8f\n", all ? "RESULT" : "PARTIAL (not all parts)", -ntot, -ntot, -ntot*0.27698013); } }
  return 0; }
