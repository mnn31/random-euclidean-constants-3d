# Second program for the buffer rule: bufcert.c and bufcert2.c

Computer-assisted, not peer reviewed. Results: beta_TSP(3) <= 0.9093263 at the first setting (G = 4, B = 3),
beta_TSP(3) <= 0.9066960 at the second (G = 5, B = 3), and with a buffer of four points
(G = 4, B = 4, DM = 6; bufcert2.c, section 4a) beta_TSP(3) <= 0.8968056 (three gap bins) and
beta_TSP(3) <= 0.8940063 (four gap bins).

Written from sections 1 to 6 of ../NOTE.md (the proof text of the buffer rule) without reading the first program.
Of the first
program's files I read only the log of its small-setting test, to learn the parameters of that test and its value.

## 1. Results

| setting | lattice (n, tau) | states | g* <= | first program | float |
|---|---|---|---|---|---|
| a = 1.6, G = 2, B = 2, DM = 3, bins 0.4, 1.2 | 64, 1/80 | 23,616 | 0.9463078 | 0.9462846 | simulation 0.94619 |
| same | 128, 1/160 | 23,616 | 0.9462704 | | |
| a = 1.6, G = 4, B = 3, DM = 5, bins 0.4, 1.2 | 64, 1/80 | 817,496,064 | 0.9093376 | | 0.9092 |
| same | 128, 1/160 | 817,496,064 | **0.9093263** | 0.9093325 | |
| a = 1.6, G = 5, B = 3, DM = 5, bins 0.4, 1.2 | 128, 1/160 | 4,872,656,250 | **0.9066960** | 0.9067011 | simulation 0.90657 |
| a = 1.7, G = 4, B = 4, DM = 6, bins 0.4, 1.2 (bufcert2.c) | 128, 1/160 | 80,857,792,512 | 0.8968056 | 0.8968119 | simulation 0.89670 |
| the same, four bins with edges 0.3, 0.8, 1.6 (bufcert2.c) | 128, 1/160 | 533,649,686,528 | **0.8940063** | 0.8940129 | simulation 0.89390 |

- The previous certified value was 0.9236 (columns with blocks of six points), so the first setting gains 0.0143
  and the larger one 0.0169.
- Refining the lattice lowers the bound monotonically (small setting: 0.9464572, 0.9463078, 0.9462704, 0.9462611
  for n = 32, 64, 128, 256), as it must for this scheme. The limit is about 0.94626.
- Run time at G = 4: 105 s (n = 64) and 179 s (n = 128) on 2 threads; memory about 0.3 GB. At G = 5 (n = 128):
  489 s on 2 threads next to other jobs (logs/g5_n128.log).

## 2. What the program does

All floating point work is in rounding mode upward; quantities that need a lower end are kept as intervals.

**Table (section 4 of the proof), by convex order, not by interpolation.**
- g = sqrt(X^2 + Y^2 + Z^2) is convex in each of the variables V, V', V'', V''' and z_1, ..., z_l separately, and
  1-Lipschitz in each z_i.
- A variable U on an interval [p, q] with mean m may be replaced by the two-point variable on {p, q} with the same
  mean: for convex phi, E phi(U) <= phi(p) (q - m)/(q - p) + phi(q) (m - p)/(q - p). Doing this on every cell of a
  lattice, one variable at a time, gives an upper bound of F by a finite sum over lattice points.
- V, V' (uniform on [0, 1]): lattice {0, 1/n, ..., 1} with weights 1/(2n), 1/n, ..., 1/n, 1/(2n). So X takes the
  values (dx n + j) w/n with the convolved weights. The cell borders are lattice points, and nothing is
  interpolated.
- A gap in bin b: lattice step tau/lam; the bin edges are lattice points. The cell [k, k+1] tau/lam has mass
  (e^{-k tau} - e^{-(k+1) tau})/p_b, and its mean sits at the fraction theta = 1/tau - e^{-tau}/(1 - e^{-tau}) of
  the cell (the same for all cells). Both are enclosed by intervals; exp is an alternating Taylor sum with its
  remainder, after halving the argument.
- The unbounded bin is cut at c = Kcut tau/lam: by the Lipschitz property g(z_i) <= g(min(z_i, c)) + (z_i - c)_+,
  so the mass beyond c is put at c and the number E (z_i - c)_+ = P(z_i > c)/lam is added to the entry.
- The law of the sum of the gaps is the convolution of the lattice laws (upper bounds of the weights).
- All weights are upper bounds and g >= 0, so the finite sum, evaluated with upward rounding, is an upper bound
  of F. The weights need not sum to 1 (the program prints their sums: 1 + 2e-11 at most).

**States.** Exactly the discrete states of section 3.3: the nonzero lags of U (B - 1 of them), f = K - c, the
cells of the B + 1 points, and the bins of the last Lmax gaps. The program checks all states of this set, not only
the reachable ones. It verifies that the set is closed under every allowed step and contains the start states.
The count 817,496,064 agrees with the "about 8.2e8" of the proof text.

**Supersolution check in post-decision form.** The proof needs a function h >= 0 and inequality (5.1). The program
stores a table e >= 0 on the post-decision states p (the state after the choice of u, before the new data d),
which are 48 times fewer. Put

    h(s) = min over allowed u of [ Fbar(s, u) + e(p(s, u)) ]        (a real number; h >= 0),
    g*  >= max over p of [ sum_d qbar pbar_b h(p.d) - e(p) ]        (p.d is the state after the data d arrives).

Then for the policy u*(s) = the minimiser in h(s):

    Fbar(s, u*) + sum_d qbar pbar_b h(s'(s, u*, d)) <= Fbar(s, u*) + e(p(s, u*)) + g* = h(s) + g*.

That is the inequality used in the proof of Lemma 5.1 (the lemma needs it only at the policy's choice). The
program computes h from above (upward rounding of Fbar + e), the sum from above, and subtracts the stored e(p)
with upward rounding. e is found by value iteration in floating point; it is used exactly as stored and its
quality does not matter for validity.

**Guards.** The program counts failed interval checks and threads found in a wrong rounding mode, and prints
CERTIFIED only if both counts are 0.

## 3. Checks of the program itself (float, not part of the proof)

- **State machine against an independent one.** small.py (Python, dictionary of reachable states built from the
  proof text) was run with the table of bufcert. Value iteration there gives 0.946307718 (G = 2, B = 2, DM = 3)
  and 0.931500393 (G = 2, B = 3, DM = 4); bufcert gives 0.9463077178 and 0.9315003929. A direct simulation of the
  policy with real coordinates gives 0.94588 and 0.93133 (about 1 standard error below). logs/small_py.out.
- **Table against quadrature.** Six one-gap entries by Gauss-Legendre quadrature (quad_entry.py): the table is
  above each by 1e-6 to 1.3e-5 (n = 128). logs/quad_entry.out.
- **Table against Monte Carlo.** 14 entries with 4e6 samples each (mc_table.py, logs/mc_table.out): 13 within 2
  standard errors; one (single gap in the last bin, offset (3, 3)) had the Monte Carlo value 3.1 standard errors
  ABOVE the table. I checked that entry two ways: quadrature gives 1.9375194 (table 1.9375206), and a run with
  4e7 samples gives 1.937545 +- 0.000042. So it was a fluctuation.

## 4. Rerun

    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o bufcert bufcert.c -lm
    ./bufcert 8 5 2 2 3 1 160 4800 128 60 2 64 192        # small setting, about 10 s
    ./bufcert 8 5 4 3 5 1 160 3840 128 60 2 64 192        # G = 4, about 3 minutes
    ./bufcert 8 5 5 3 5 1 160 3840 128 60 2 64 192        # G = 5, about 8 minutes

Arguments: a as a fraction (8 5), G, B, DM, tau as a fraction (1 160), the cut of the last bin in units of tau,
n, the largest number of sweeps, threads, then the bin edges in units of tau (64 tau = 0.4, 192 tau = 1.2).
The last lines of logs/plan_n128.log:

    failures 0, wrong rounding mode 0
    CERTIFIED: g* <= 0.9093262504

## 4a. Buffer of four: bufcert2.c (table stored for part of the states)

For B = 4 the table e of section 2 is too large (1.7e9 and 8.3e9 post-decision states). bufcert2.c is bufcert.c
with one change:

- e may be ANY function >= 0 on the post-decision states. bufcert2.c takes e(p) = T[g_p . p]. Here g_p is the
  first of the 8 symmetries of the square grid (reflections of the two axes, swap of the axes) that brings the
  cell of the current point of p into the set {i <= j <= (G-1)/2}; it is applied to the cells of all points of p.
  Gap bins and the configuration are not changed. T is stored only for states whose current cell is in that set
  (3 of 16 cells for G = 4, 6 of 25 for G = 5).
- The last pass checks the inequality at EVERY post-decision state (all cells), reading e on both sides through
  the same rule. Symmetry of the problem is not used in the proof.
- Value iteration (only to find a good T) runs on the stored states. With -DEFLOAT, T is kept in single
  precision; the check itself is always done in double precision, rounded up. With BUF_Q16=1 the second table of
  the iteration holds 16-bit increments. BUF_CKPT=file saves T every 5 sweeps, BUF_LOAD=file reads it.

Regression at B = 3 (same arguments as section 4; the old values must come back):

| setting | bufcert.c | bufcert2.c, double | bufcert2.c, -DEFLOAT and BUF_Q16 |
|---|---|---|---|
| G = 4, n = 128 | 0.9093262504 | 0.9093262504 | 0.9093263384 |
| G = 5, n = 128 | 0.9066959991 | 0.9066959991 | 0.9066960832 |

Also equal to bufcert.c to all printed digits (double): B = 4 with G = 2, DM = 6, three bins (0.9253955735); B = 4
with G = 2, DM = 5, four bins (0.9270590988); B = 4 with G = 3, DM = 5, three bins (0.9089943719).
Logs: logs/sym_g4_b3.log, logs/sym_g5_b3.log and the two _float logs.

Checkpoints and guards (current version, bufcert2.c; bufcert2_v1.c had neither):
- A checkpoint is T followed by a trailer with the settings (a, G, B, DM, tau, cut, n, bins, entry size, number
  of entries). A file whose trailer or size does not match the run is refused.
- Guards: a table with an entry that is negative, infinite or not a number is rejected (after loading and before
  the last pass). The last pass counts every state where the checked quantity is infinite or not a number; any
  such state means NOT CERTIFIED. Tested by writing inf, nan and -1 into a checkpoint: all three are refused.

**Buffer of four** (a = 17/10, G = 4, B = 4, DM = 6, three bins with edges 0.4 and 1.2 in units of 1/lam, n = 128):

    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DVITOL=2e-8 -o bufcert2 bufcert2.c -lm
    ./bufcert2 17 10 4 4 6 1 160 3840 128 60 4 64 192

    configurations 80, states 80857792512 (post-decision states 1684537344), start states present: 1
    table T: 315850752 entries of 8 bytes (3 of 16 current cells)
    failures 0, wrong rounding mode 0
    CERTIFIED: g* <= 0.8968055191

18 minutes on 4 threads, 5 GB. Log: logs/b4_run1.log (bufcert2_v1.c); the repeat with the
current version gives the same value (logs/b4_run1_guarded.log). The first program gives 0.8968118921 at this setting. (-DVITOL sets where the value iteration stops; it does not
touch the check.)

**Buffer of four, four bins** (the same setting with four bins, edges 0.3, 0.8 and 1.6 in units of 1/lam):

    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DEFLOAT -DVITOL=1e-6 -DCKEVERY=3 -o bufcert2f bufcert2.c -lm
    BUF_Q16=1 BUF_CKPT=run2.ck ./bufcert2f 17 10 4 4 6 1 160 3840 128 40 4 48 128 256      # value iteration
    BUF_Q16=1 BUF_LOAD=run2.ck ./bufcert2f 17 10 4 4 6 1 160 3840 128 0 4 48 128 256       # the check alone

    configurations 80, states 533649686528 (post-decision states 8338276352), start states present: 1
    table T: 1563426816 entries of 4 bytes (3 of 16 current cells)
    T loaded: increments in [0.8940051, 0.8940063]
    certified pass over all 8338276352 post-decision states
    e in [0, 10.688627]
    failures 0, wrong rounding mode 0, states with a value that is infinite or not a number 0
    CERTIFIED: g* <= 0.8940062054

- Memory 9.2 GB during the iteration (6.25 GB table, 3.1 GB increments). About 150 to 175 s per sweep on 4
  threads; the check alone takes 19 minutes including the table of step lengths.
- History of this run: the first start was lost after 5 sweeps when the machine restarted; the run went on from
  its checkpoint for 25 more sweeps. In single precision the increments stop narrowing at about 1.2e-6, so the
  iteration was stopped there by hand and the check was run from the last checkpoint (sweeps = 0). The check is
  what counts: it reads T, verifies it, and tests every state. Logs: logs/b4_run2_start.log (first start),
  logs/b4_run2_iteration.log, logs/b4_run2.log (the check).
- A table in double precision would gain about 1e-6 at most (the spread of the increments).

## 5. Not done

- No simulation of the policy by this program at the two main settings (the simulated values come with the first
  program).
- A finer lattice (n = 256) can only lower the bound, by about 1e-5.
