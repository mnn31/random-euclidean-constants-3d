/* prog2.c: second program for the box rule with the look (planar matching, upper bound).
   Manan Gupta, December 2026. Computer-assisted, not peer reviewed. See README.md.
   Written from SPEC.md alone (from its version 1; version 2.0, the one of this folder, changes no formula).
   Integers only; every rounding goes up.

   build:  gcc -O3 -march=native -fopenmp -o prog2 prog2.c     (other flags give the same integers)
   run:    ./prog2 H A m S [sweeps [file]]     (n = 384; default 30 sweeps)
           With a file name the potential is saved there after every sweep (written under the name
           with ".new" added, then renamed), and a run that finds the file goes on after its sweep.

   How this program differs from the SPEC taken word for word (all of it is bookkeeping, the numbers
   are the same):
   1. A waiting point is stored by its PLACE z = (number of its box) mod D, not by its age. The age
      before box b is ((b - z - 1) mod D) + 1. Opening a box then moves no point: "G + 1" is the same
      set of places, "age 1 added" is the place b mod D, the point of age D sits on the place b mod D,
      and the place of age D - H is (b + H) mod D.
   2. States are numbered by the increasing lists of their places: lists with fewer places first,
      lists of one length in the order of the dictionary. The lists P + {a} with one P and a running
      over the places after P then have numbers in a row, and so have the lists that come from them
      by taking places of P away. Step F is done for all such a at once (groupF).
   3. One sweep plays one column backwards; the next sweep plays the column before it, so the array
      of the potential is never moved. Only the comparison W - phi needs the same state in the two
      frames: the places of phi are those of W moved by H.
   4. Tables: the two trapezoid weights of one coordinate are folded into one weight for each
      difference of nodes, and the sum over the second coordinate is made once for each first
      coordinate.                                                                                  */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <sys/mman.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef int64_t i64;
typedef uint32_t u32;

#define MAXM 8
#define SS 16                      /* room for the sub-boxes of one pair of places (S <= 4) */
#define LIM ((u64)1 << 31)         /* every value must stay below this */

static int H, A, D, M, S, S2, NN = 384, L;
static u64 VOLu, POl, POu, PEu, CARRY, C00, CSTu;

static void die(const char *s) { fprintf(stderr, "STOP: %s\n", s); exit(1); }

/* ---------------------------------------------------------------- constants (section 4) */
static u64 cdiv(u128 a, u128 b) { return (u64)((a + b - 1) / b); }

static void constants(void) {
    VOLu = cdiv((u128)46 << 32, 325);
    /* exp(-x), x = 92/325, in units of 2^-100: lower and upper bounds of every term x^j / j! */
    u128 one = (u128)1 << 100, tl = one, tu = one, pl = one, pu = one, nl = 0, nu = 0;
    for (int j = 1; j <= 60; j++) {
        u128 d = (u128)325 * j;
        tl = tl * 92 / d;
        tu = (tu * 92 + d - 1) / d;
        if (j & 1) { nl += tl; nu += tu; } else { pl += tl; pu += tu; }
    }
    /* the terms decrease, so what is left after term 60 is at most term 60 in size, at most tu */
    u128 elo = pl - nu - tu, ehi = pu - nl + tu;
    u64 a = (u64)((one - ehi) >> 69), b = (u64)((one - elo) >> 69);   /* floor(2^32 (1 - e)/2) */
    if (a != b) die("the bracket of exp is too wide");
    POl = a; POu = POl + 1; PEu = ((u64)1 << 32) - POl;
    CARRY = cdiv((u128)2 << 26, 5);
}

/* ---------------------------------------------------------------- tables (section 5) */
static u32 *TT; static int KX, KY;          /* TT[kx * (KY + 1) + ky], 0 <= kx <= KX, 0 <= ky <= KY */
static u32 *ET;                             /* E_s(dc, dr) */
#define EIDX(dc, dr, s) ((((dc) + A) * (2 * H - 1) + ((dr) + H - 1)) * S2 + (s))

static u32 Tval(u64 kx, u64 ky) {
    u128 R = (u128)(676 * kx * kx + 529 * ky * ky) << 52;
    u64 c = (u64)65 * NN, lo = 0, hi = (u64)1 << 30;
    if (R == 0) return 0;
    if ((u128)(c * hi) * (c * hi) < R) die("T out of range");
    while (hi - lo > 1) {                   /* f(lo) false, f(hi) true */
        u64 mid = (lo + hi) / 2;
        if ((u128)(c * mid) * (c * mid) >= R) hi = mid; else lo = mid;
    }
    return (u32)hi;
}
static inline u64 Tabs(int kx, int ky) {
    if (kx < 0) kx = -kx;
    if (ky < 0) ky = -ky;
    if (kx > KX || ky > KY) die("T index");
    return TT[(size_t)kx * (KY + 1) + ky];
}
/* weight of the difference u = f - a of a node f of 0..n and a node a of 0..l; index u + l */
static void fold(int l, u64 *w) {
    for (int i = 0; i <= NN + l; i++) w[i] = 0;
    for (int a = 0; a <= l; a++) for (int f = 0; f <= NN; f++)
        w[f - a + l] += (u64)((a == 0 || a == l) ? 1 : 2) * ((f == 0 || f == NN) ? 1 : 2);
}
static void tables(void) {
    KX = (A + 1) * NN; KY = H * NN;
    TT = malloc((size_t)(KX + 1) * (KY + 1) * sizeof(u32));
    if (!TT) die("memory for T");
    #pragma omp parallel for schedule(dynamic, 16)
    for (int kx = 0; kx <= KX; kx++) for (int ky = 0; ky <= KY; ky++)
        TT[(size_t)kx * (KY + 1) + ky] = Tval(kx, ky);

    /* Ebox(0, 0): the whole box against itself */
    {
        u64 *w = malloc((2 * NN + 1) * sizeof(u64)); fold(NN, w);
        u128 sum = 0;
        for (int u = -NN; u <= NN; u++) {
            u64 in = 0;
            for (int v = -NN; v <= NN; v++) in += w[v + NN] * Tabs(u, v);
            sum += (u128)w[u + NN] * in;
        }
        u128 den = (u128)(2 * NN) * (2 * NN) * (2 * NN) * (2 * NN);
        C00 = cdiv(sum, den);
        free(w);
    }
    CSTu = cdiv((u128)C00 * (VOLu - POl), (u128)1 << 33);

    /* E_s(dc, dr) */
    L = NN / S;
    u64 *w = malloc((NN + L + 1) * sizeof(u64)); fold(L, w);
    int nr = 2 * H - 1;
    u64 *R = malloc((size_t)(KX + 1) * nr * S * sizeof(u64));     /* R[kx][dr][j]: sum over the y side */
    if (!R) die("memory for R");
    #pragma omp parallel for schedule(dynamic, 16)
    for (int kx = 0; kx <= KX; kx++) for (int dr = -(H - 1); dr <= H - 1; dr++) for (int j = 0; j < S; j++) {
        u64 in = 0;
        for (int v = -L; v <= NN; v++) in += w[v + L] * Tabs(kx, dr * NN - j * L + v);
        R[((size_t)kx * nr + (dr + H - 1)) * S + j] = in;
    }
    ET = malloc((size_t)(2 * A + 1) * nr * S2 * sizeof(u32));
    u128 den = (u128)(2 * L) * (2 * L) * (2 * NN) * (2 * NN);
    for (int dc = -A; dc <= A; dc++) for (int dr = -(H - 1); dr <= H - 1; dr++)
        for (int i = 0; i < S; i++) for (int j = 0; j < S; j++) {
            u128 sum = 0;
            for (int u = -L; u <= NN; u++) {
                int kx = dc * NN - i * L + u; if (kx < 0) kx = -kx;
                if (kx > KX) die("R index");
                sum += (u128)w[u + L] * R[((size_t)kx * nr + (dr + H - 1)) * S + j];
            }
            u64 e = cdiv(sum, den);
            if (e >= LIM) die("E too large");
            ET[EIDX(dc, dr, i * S + j)] = (u32)e;
        }
    free(R); free(w); free(TT); TT = NULL;
    /* own test of the table: turning the picture by a half turn, or mirroring it in x or in y, moves the
       sub-box and the offset and must leave the integer as it is */
    for (int dc = -A; dc <= A; dc++) for (int dr = -(H - 1); dr <= H - 1; dr++)
        for (int i = 0; i < S; i++) for (int j = 0; j < S; j++) {
            u32 e = ET[EIDX(dc, dr, i * S + j)];
            if (e != ET[EIDX(-dc, dr, (S - 1 - i) * S + j)] || e != ET[EIDX(dc, -dr, i * S + (S - 1 - j))]
                || e != ET[EIDX(-dc, -dr, (S - 1 - i) * S + (S - 1 - j))]) die("table: symmetry");
        }
}
/* c_s(x -> y; r) for ages x, y in 0..D (section 5, end) */
static inline u32 look(int x, int y, int r, int s) {
    int B = r + D, pb = B - x, qb = B - y;
    int dc = qb / H - pb / H, dr = qb % H - pb % H;
    return ET[EIDX(dc, dr, s)];
}

/* ---------------------------------------------------------------- states */
static u64 LQ[MAXM + 1][257];     /* LQ[r][a]: sum over c < a of C(D - 1 - c, r) */
static u64 OFF[MAXM + 2];         /* OFF[k]: number of lists with fewer than k places */
static u64 NST;

static void numbering(void) {
    static u64 C[257][MAXM + 2];
    for (int n = 0; n <= D; n++) for (int t = 0; t <= M; t++)
        C[n][t] = (t == 0) ? 1 : (n == 0 ? 0 : C[n - 1][t - 1] + C[n - 1][t]);
    for (int r = 0; r <= M; r++) {
        LQ[r][0] = 0;
        for (int a = 0; a < D; a++) LQ[r][a + 1] = LQ[r][a] + C[D - 1 - a][r];
    }
    OFF[0] = 0;
    for (int k = 0; k <= M; k++) OFF[k + 1] = OFF[k] + C[D][k];
    NST = OFF[M + 1];
    if (NST >= ((u64)1 << 32)) die("too many states for 32 bits");
}
/* number of the list x[0] < ... < x[k-1]: the place x[i] has k - 1 - i places after it */
static inline u64 rk64(const int *x, int k) {
    u64 r = OFF[k]; int prev = 0;
    for (int i = 0; i < k; i++) { const u64 *q = LQ[k - 1 - i]; r += q[x[i]] - q[prev]; prev = x[i] + 1; }
    return r;
}
static inline u32 rk(const int *x, int k) { return (u32)rk64(x, k); }
/* number of the list x without the entries i and j (pass -1 for none), with the place ins put in (-1: none) */
static inline u64 rkmod64(const int *x, int k, int i, int j, int ins) {
    int y[MAXM + 2], n = 0;
    for (int t = 0; t < k; t++) {
        if (t == i || t == j) continue;
        if (ins >= 0 && x[t] > ins) { y[n++] = ins; ins = -1; }
        y[n++] = x[t];
    }
    if (ins >= 0) y[n++] = ins;
    return rk64(y, n);
}
static inline u32 rkmod(const int *x, int k, int i, int j, int ins) { return (u32)rkmod64(x, k, i, j, ins); }

/* ---------------------------------------------------------------- one box, backwards (section 6) */
static u32 *Vp, *Vn;              /* values before the next box (read) and before this box (written) */
static int BETA, GAMMA, ROW;      /* place of the box being opened, place of age D - H, its row */
static u32 *CF;                   /* CF[(zx * D + zy) * SS + s]: looked point on place zx, partner on zy;
                                     the place BETA stands for the box being opened (age 0) */
static u32 *CD;                   /* CD[zq * SS + s]: looked point of age D, partner on the place zq */
static int BAD;                    /* set when a value leaves its range; read only after the parallel loops */
static inline void setbad(void) {
#pragma omp atomic write
    BAD = 1;
}

static inline int age(int z) { int a = (BETA - z - 1) % D; if (a < 0) a += D; return a + 1; }

static void boxtables(void) {
    for (int zx = 0; zx < D; zx++) for (int zy = 0; zy < D; zy++) {
        int ax = (zx == BETA) ? 0 : age(zx), ay = (zy == BETA) ? 0 : age(zy);
        for (int s = 0; s < SS; s++)
            CF[((size_t)zx * D + zy) * SS + s] = (s < S2) ? look(ax, ay, ROW, s) : 0;
    }
    for (int zq = 0; zq < D; zq++) for (int s = 0; s < SS; s++)
        CD[zq * SS + s] = (s < S2 && zq != BETA) ? look(D, age(zq), ROW, s) : 0;
}

/* The S^2 sub-boxes of one pair of places are handled as one block of 16 numbers of 32 bits (entries past
   S^2 are padding and are masked out before the sum). This is the vector type of the compiler; on a
   machine without wide registers the compiler splits it, the numbers are the same. */
typedef u32 v16 __attribute__((vector_size(64)));
typedef u32 v16u __attribute__((vector_size(64), aligned(4), may_alias));
static v16 MASK;                  /* all ones for the S^2 sub-boxes, zero for the padding */
#define NONE (~(v16){ 0 })        /* no option yet */
/* mean over the sub-boxes, rounded up. An entry of 2^31 or more (an option that was never filled in, or
   a value out of range) stops the run. */
static inline u64 meanup(v16 m) {
    u32 t[SS]; v16 mm = m & MASK; memcpy(t, &mm, sizeof t);
    u64 sum = 0; u32 any = 0;
    for (int s = 0; s < SS; s++) { sum += t[s]; any |= t[s]; }
    if (any >> 31) setbad();
    switch (S2) {                  /* the same quotient in every line; a fixed divisor is much faster */
    case 1: return sum;
    case 4: return (sum + 3) / 4;
    case 9: return (sum + 8) / 9;
    case 16: return (sum + 15) / 16;
    default: return (sum + S2 - 1) / S2;
    }
}
/* min(m, c + v), entry by entry, for a row c of the table. c[s] and v are below 2^31, so the sum does
   not leave 32 bits. */
static inline v16 addmin(v16 m, const u32 *c, u32 v) {
    v16 t = *(const v16u *)c + v;
    v16 less = (v16)(t < m);
    return (t & less) | (m & ~less);
}

/* step F for one state without the place BETA, the values of the next box being at hand:
   f1 = V'(G + 1); f3 = V'((G + 1) with age 1 added) or all ones if k = m; vp[i]: without x[i];
   vpq[i][j]: without x[i], x[j]; wpq[i][j]: without x[i], x[j], with BETA */
static inline void finishF(const int *x, int k, u32 num, u64 f1, u64 f3, const u32 *vp,
                           u32 vpq[][MAXM], u32 wpq[][MAXM]) {
    u64 b0 = f1;                                                    /* F1 */
    if (k >= 2) for (int p = 0; p < k; p++) {                       /* F2 */
        const u32 *row = CF + (size_t)x[p] * D * SS;
        v16 m = NONE;
        for (int q = 0; q < k; q++) if (q != p) m = addmin(m, row + x[q] * SS, vpq[p][q]);
        u64 t = meanup(m); if (t < b0) b0 = t;
    }
    u64 b1 = f3;                                                    /* F3 */
    if (k >= 1) {                                                   /* F4 */
        const u32 *row = CF + (size_t)BETA * D * SS;
        v16 m = NONE;
        for (int q = 0; q < k; q++) m = addmin(m, row + x[q] * SS, vp[q]);
        u64 t = meanup(m); if (t < b1) b1 = t;
    }
    for (int p = 0; p < k; p++) {                                   /* F5 */
        const u32 *row = CF + (size_t)x[p] * D * SS;
        v16 m = addmin(NONE, row + BETA * SS, vp[p]);
        for (int q = 0; q < k; q++) if (q != p) m = addmin(m, row + x[q] * SS, wpq[p][q]);
        u64 t = meanup(m); if (t < b1) b1 = t;
    }
    if (b0 >= LIM || b1 >= LIM) { setbad(); return; }
    u64 v = ((PEu * b0 + POu * b1 + (((u64)1 << 32) - 1)) >> 32) + CSTu;
    if (v >= LIM) { setbad(); return; }
    Vn[num] = (u32)v;
}
/* step F, plain form: every number worked out from the list itself (used for the empty state, and for
   every state in a build with -DCHECK, where it must write what groupF has written) */
static inline void doF(const int *x, int k) {
    u32 vp[MAXM], vpq[MAXM][MAXM], wpq[MAXM][MAXM];
    for (int i = 0; i < k; i++) vp[i] = Vp[rkmod(x, k, i, -1, -1)];
    for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++) {
        vpq[i][j] = vpq[j][i] = Vp[rkmod(x, k, i, j, -1)];
        wpq[i][j] = wpq[j][i] = Vp[rkmod(x, k, i, j, BETA)];
    }
    u32 num = rk(x, k);
    finishF(x, k, num, Vp[num], k < M ? (u64)Vp[rkmod(x, k, -1, -1, BETA)] : ~(u64)0, vp, vpq, wpq);
}
/* step F for all states P + {a}, a a place after the last place of P, a != BETA (P itself has no BETA).
   While a runs, the number of every list needed is (a constant) + a if a is its last place, and
   (a constant) + LQ[1][a] - a if a is its last place but one and BETA its last (that is for a < BETA).
   The constants are taken from the plain rank function at one place a below BETA and one above. */
static void groupF(const int *P, int n) {
    int k = n + 1, first = n ? P[n - 1] + 1 : 0;
    int ref[2] = { first, first > BETA ? first : BETA + 1 };
    int have[2] = { first < BETA, ref[1] < D };
    if (!have[0] && !have[1]) return;
    int x[MAXM + 2];
    u32 vp[MAXM], vpq[MAXM][MAXM], wpq[MAXM][MAXM];
    u64 b0, b1[MAXM], b2[MAXM][MAXM], w[2][MAXM][MAXM], u[2] = { 0, 0 };
    for (int i = 0; i < n; i++) x[i] = P[i];
    vp[n] = Vp[rk(P, n)];                                           /* the lists without a: the same for all a */
    for (int i = 0; i < n; i++) {
        vpq[i][n] = vpq[n][i] = Vp[rkmod(P, n, i, -1, -1)];
        wpq[i][n] = wpq[n][i] = Vp[rkmod(P, n, i, -1, BETA)];
    }
    int any = have[0] ? ref[0] : ref[1];
    x[n] = any;
    b0 = rk64(x, k) - (u64)any;
    for (int i = 0; i < n; i++) b1[i] = rkmod64(x, k, i, -1, -1) - (u64)any;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) b2[i][j] = rkmod64(x, k, i, j, -1) - (u64)any;
    for (int g = 0; g < 2; g++) if (have[g]) {
        x[n] = ref[g];
        u64 f = g ? (u64)ref[g] : LQ[1][ref[g]] - (u64)ref[g];
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) w[g][i][j] = rkmod64(x, k, i, j, BETA) - f;
        if (k < M) u[g] = rkmod64(x, k, -1, -1, BETA) - f;
    }
    for (int a = first; a < D; a++) {
        if (a == BETA) continue;
        int g = a > BETA; u64 f = g ? (u64)a : LQ[1][a] - (u64)a;
        x[n] = a;
        u32 num = (u32)(b0 + (u64)a);
        u32 i3 = (k < M) ? (u32)(u[g] + f) : 0;
#ifdef CHECK
        if (num != rk(x, k)) die("groupF: number of the state");
        if (k < M && i3 != rkmod(x, k, -1, -1, BETA)) die("groupF: F3");
        for (int i = 0; i < n; i++) if ((u32)(b1[i] + (u64)a) != rkmod(x, k, i, -1, -1)) die("groupF: one place away");
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
            if ((u32)(b2[i][j] + (u64)a) != rkmod(x, k, i, j, -1)) die("groupF: two places away");
            if ((u32)(w[g][i][j] + f) != rkmod(x, k, i, j, BETA)) die("groupF: two places away, BETA in");
        }
        if (vp[n] != Vp[rkmod(x, k, n, -1, -1)]) die("groupF: last place away");
        for (int i = 0; i < n; i++)
            if (vpq[i][n] != Vp[rkmod(x, k, i, n, -1)] || wpq[i][n] != Vp[rkmod(x, k, i, n, BETA)]) die("groupF: last and one more away");
#endif
        for (int i = 0; i < n; i++) vp[i] = Vp[(u32)(b1[i] + (u64)a)];
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
            vpq[i][j] = vpq[j][i] = Vp[(u32)(b2[i][j] + (u64)a)];
            wpq[i][j] = wpq[j][i] = Vp[(u32)(w[g][i][j] + f)];
        }
        finishF(x, k, num, Vp[num], k < M ? (u64)Vp[i3] : ~(u64)0, vp, vpq, wpq);
#ifdef CHECK
        { u32 got = Vn[num]; doF(x, k); if (Vn[num] != got) die("groupF: value"); }
#endif
    }
}
/* every list P without BETA of at least n and at most M - 1 places that begins with the n places given */
static void walkP(int *P, int n) {
    groupF(P, n);
    if (n == M - 1) return;
    for (int a = n ? P[n - 1] + 1 : 0; a < D; a++) if (a != BETA) { P[n] = a; walkP(P, n + 1); }
}
/* step A: a state with the place BETA (its point has age D) */
static inline void doA(const int *x, int k) {
    int ib = -1, ig = -1;
    for (int i = 0; i < k; i++) { if (x[i] == BETA) ib = i; if (x[i] == GAMMA) ig = i; }
    u64 best;
    if (ig < 0) best = CARRY + Vn[rkmod(x, k, ib, -1, GAMMA)];      /* A1 */
    else best = CARRY + C00 + Vn[rkmod(x, k, ib, ig, -1)];
    if (k >= 2) {                                                   /* A2 */
        v16 m = NONE;
        for (int q = 0; q < k; q++) if (q != ib) m = addmin(m, CD + x[q] * SS, Vn[rkmod(x, k, ib, q, -1)]);
        u64 t = meanup(m); if (t < best) best = t;
    }
    if (best >= LIM) { setbad(); return; }
    Vn[rk(x, k)] = (u32)best;
}
static void walkA(int *x, int k, int has) {
    if (has) doA(x, k);
    if (k == M) return;
    for (int a = k ? x[k - 1] + 1 : 0; a < D; a++) {
        if (!has && a > BETA) break;
        if (has || a == BETA || k + 1 < M) { x[k] = a; walkA(x, k + 1, has || a == BETA); }
    }
}
static void onebox(void) {
    boxtables();
    /* step F. Pieces of work: the empty state and the lists of one place; then, for every list P of one
       place, its group; then, for every list of two places, all lists that begin with it. */
    int np = 1 + (M >= 2 ? D : 0) + (M >= 3 ? D * D : 0);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int t = 0; t < np; t++) {
        int P[MAXM + 2];
        if (t == 0) { doF(P, 0); groupF(P, 0); }
        else if (t <= D) { P[0] = t - 1; if (P[0] != BETA) groupF(P, 1); }
        else {
            P[0] = (t - 1 - D) / D; P[1] = (t - 1 - D) % D;
            if (P[0] < P[1] && P[0] != BETA && P[1] != BETA) walkP(P, 2);
        }
    }
    if (BAD) die("a value reached 2^31 in step F");
    #pragma omp parallel for schedule(dynamic, 1)
    for (int a = 0; a <= BETA; a++) {
        int x[MAXM + 2];
        x[0] = a; walkA(x, 1, a == BETA);
    }
    if (BAD) die("a value reached 2^31 in step A");
}

/* ---------------------------------------------------------------- comparison of W and phi */
static u32 *WW, *PH;
typedef struct { i64 lo, up; u64 mn; u64 cnt; } cmp_t;
static void walkC(int *x, int k, cmp_t *c) {
    /* the same state in the frame of phi: every place moved by H (mod D) */
    int y[MAXM + 2], n = 0, first = 0;
    while (first < k && x[first] + H < D) first++;
    for (int i = first; i < k; i++) y[n++] = x[i] + H - D;
    for (int i = 0; i < first; i++) y[n++] = x[i] + H;
    u32 num = rk(x, k);
    i64 d = (i64)WW[num] - (i64)PH[rk(y, k)];
    if (d < c->lo) c->lo = d;
    if (d > c->up) c->up = d;
    if (WW[num] < c->mn) c->mn = WW[num];
    c->cnt++;
    if (k == M) return;
    for (int a = k ? x[k - 1] + 1 : 0; a < D; a++) { x[k] = a; walkC(x, k + 1, c); }
}
/* test of the numbering: the lists of k places, in the order of the dictionary, have the numbers
   OFF[k], OFF[k] + 1, ... ; so every number below NST is the number of one list */
static void walkT(int *x, int d, int k, u64 *next) {
    if (d == k) { if (rk64(x, k) != *next) die("numbering: a list has not the next number"); (*next)++; return; }
    for (int a = d ? x[d - 1] + 1 : 0; a <= D - (k - d); a++) { x[d] = a; walkT(x, d + 1, k, next); }
}
static void testnumbering(void) {
    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k <= M; k++) {
        int x[MAXM + 2]; u64 next = OFF[k];
        walkT(x, 0, k, &next);
        if (next != OFF[k + 1]) die("numbering: count of the lists of one length");
    }
}

/* ---------------------------------------------------------------- saving the potential (not part of the SPEC) */
typedef struct { u64 magic, h, a, m, s, n, nst, sweep, col, sum, wsum; } head_t;
#define MAGIC 0x3270756b63503333ULL       /* names the kind of file and the numbering of the states */
#define HMIX(sw, co) ((sw) * 0x9E3779B97F4A7C15ULL + (co) * 0xC2B2AE3D27D4EB4FULL)
static void sums(const u32 *p, u64 *sum, u64 *wsum) {
    u64 a = 0, b = 0;
    #pragma omp parallel for reduction(+:a, b)
    for (u64 i = 0; i < NST; i++) { a += p[i]; b += (i + 1) * (u64)p[i]; }
    *sum = a; *wsum = b;
}
static void save(const char *name, const u32 *p, int sweep, int col) {
    char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.new", name);
    head_t h = { MAGIC, H, A, M, S, NN, NST, sweep, col, 0, 0 };
    sums(p, &h.sum, &h.wsum);
    h.wsum += HMIX(h.sweep, h.col);            /* so that the sweep and the column are under the check too */
    FILE *f = fopen(tmp, "wb");
    if (!f || fwrite(&h, sizeof h, 1, f) != 1 || fwrite(p, sizeof(u32), NST, f) != NST || fflush(f) || fclose(f)) {
        fprintf(stderr, "the potential could NOT be saved after sweep %d (the run goes on)\n", sweep); return;
    }
    if (rename(tmp, name)) fprintf(stderr, "the saved potential could NOT be renamed after sweep %d\n", sweep);
}
/* returns the sweep of the file, or 0 if there is no file; stops on a file that does not fit */
static int load(const char *name, u32 *p, int *col) {
    FILE *f = fopen(name, "rb"); if (!f) return 0;
    head_t h; u64 a, b;
    if (fread(&h, sizeof h, 1, f) != 1) die("saved potential: head");
    if (h.magic != MAGIC || h.h != (u64)H || h.a != (u64)A || h.m != (u64)M || h.s != (u64)S || h.n != (u64)NN
        || h.nst != NST || h.sweep < 1 || h.col >= (u64)A) die("saved potential: it is of another run");
    if (fread(p, sizeof(u32), NST, f) != NST) die("saved potential: too short");
    if (fgetc(f) != EOF) die("saved potential: too long");
    fclose(f);
    sums(p, &a, &b);
    if (a != h.sum || b + HMIX(h.sweep, h.col) != h.wsum) die("saved potential: check sums");
    for (u64 i = 0; i < NST; i++) if (p[i] >= LIM) die("saved potential: a value is too large");
    *col = (int)h.col; return (int)h.sweep;
}

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "use: prog2 H A m S [sweeps [file]]\n"); return 2; }
    const char *ck = argc > 6 ? argv[6] : NULL;
    H = atoi(argv[1]); A = atoi(argv[2]); M = atoi(argv[3]); S = atoi(argv[4]);
    int sweeps = argc > 5 ? atoi(argv[5]) : 30;
    D = H * A; S2 = S * S;
    if (H < 1 || A < 2 || M < 1 || M > MAXM || S < 1 || S2 > SS || NN % S || D > 255) die("parameters");
    for (int s = 0; s < SS; s++) MASK[s] = s < S2 ? 0xFFFFFFFFu : 0;
    if (SS != 16) die("the block of sub-boxes must have 16 entries");
    constants(); tables(); numbering();
    printf("H %d A %d D %d m %d S %d n %d\n", H, A, D, M, S, NN);
    printf("VOLu %llu POl %llu POu %llu PEu %llu CARRY %llu C00 %llu CSTu %llu\n", (unsigned long long)VOLu,
           (unsigned long long)POl, (unsigned long long)POu, (unsigned long long)PEu, (unsigned long long)CARRY,
           (unsigned long long)C00, (unsigned long long)CSTu);
    { u64 sum = 0;
      for (int dc = -A; dc <= A; dc++) for (int dr = -(H - 1); dr <= H - 1; dr++) for (int s = 0; s < S2; s++)
          sum += ET[EIDX(dc, dr, s)];
      printf("sum of all E_s(dc, dr), |dc| <= A, |dr| <= H-1: %llu\n", (unsigned long long)sum);
      static const int show[4][2] = { { -2, 3 }, { 0, -1 }, { 0, 0 }, { 1, 0 } };
      for (int t = 0; t < 4; t++) {
          int dc = show[t][0], dr = show[t][1];
          if (dc < -A || dc > A || dr < -(H - 1) || dr > H - 1) continue;
          printf("E dc %d dr %d :", dc, dr);
          for (int s = 0; s < S2; s++) printf(" %u", ET[EIDX(dc, dr, s)]);
          printf("\n");
      } }
    testnumbering();
    printf("states %llu\n", (unsigned long long)NST); fflush(stdout);

    u32 *buf[3];
    for (int i = 0; i < 3; i++) {             /* zero-filled; large pages asked for (speed only) */
        size_t two = (size_t)1 << 21, len = ((size_t)NST * sizeof(u32) + two - 1) / two * two;
        buf[i] = aligned_alloc(two, len);
        if (!buf[i]) die("memory for the states");
#ifdef MADV_HUGEPAGE
        madvise(buf[i], len, MADV_HUGEPAGE);
#endif
        memset(buf[i], 0, len);
    }
    CF = malloc((size_t)D * D * SS * sizeof(u32)); CD = malloc((size_t)D * SS * sizeof(u32));
    int ip = 0, col = 0, done = 0;             /* buf[ip] is phi */
    if (ck) {
        done = load(ck, buf[0], &col);
        if (done) { printf("taken up after sweep %d from the saved potential\n", done); fflush(stdout); }
    }
    for (int t = done + 1; t <= sweeps; t++) {
        double t0 = now();
        col = (col + A - 1) % A;               /* the column played: places col*H .. col*H + H - 1 */
        int src = ip;
        for (int r = H - 1; r >= 0; r--) {
            int dst = (src == ip) ? (ip + 1) % 3 : 3 - ip - src;
            ROW = r; BETA = col * H + r; GAMMA = (BETA + H) % D;
            Vp = buf[src]; Vn = buf[dst];
            onebox();
            src = dst;
        }
        WW = buf[src]; PH = buf[ip];
        i64 lo = INT64_MAX, up = INT64_MIN; u64 mn = ~(u64)0, cnt = 0;
        #pragma omp parallel for schedule(dynamic, 1)
        for (int a = -1; a < D; a++) {
            int x[MAXM + 2]; cmp_t c = { INT64_MAX, INT64_MIN, ~(u64)0, 0 };
            if (a < 0) { i64 d = (i64)WW[0] - (i64)PH[0]; c.lo = c.up = d; c.mn = WW[0]; c.cnt = 1; }
            else { x[0] = a; walkC(x, 1, &c); }
            #pragma omp critical
            { if (c.lo < lo) lo = c.lo; if (c.up > up) up = c.up; if (c.mn < mn) mn = c.mn; cnt += c.cnt; }
        }
        if (cnt != NST) die("the comparison did not meet every state once");
        if (up < 0) die("negative rise");
        u64 cs = 0;
        #pragma omp parallel for reduction(+:cs)
        for (u64 i = 0; i < NST; i++) { WW[i] -= (u32)mn; cs += WW[i]; }
        /* bound = up * 325 / (H * 46 * 2^26), rounded up to 10 decimals */
        u128 num = (u128)(u64)up * 325 * 10000000000ULL, den = (u128)H * 46 * ((u64)1 << 26);
        u64 bd = (u64)((num + den - 1) / den);
        printf("sweep %d %lld %lld %llu %llu     bound %llu.%010llu\n", t, (long long)lo, (long long)up,
               (unsigned long long)mn, (unsigned long long)cs, (unsigned long long)(bd / 10000000000ULL),
               (unsigned long long)(bd % 10000000000ULL));
        fflush(stdout);
        fprintf(stderr, "sweep %d: %.1f s\n", t, now() - t0);
        ip = src;
        if (ck) save(ck, buf[ip], t, col);
    }
    return 0;
}
