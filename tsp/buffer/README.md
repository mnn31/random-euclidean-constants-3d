# beta_TSP(3) <= 0.8940129: columns with a buffer rule

Computer-assisted, not peer reviewed. The text is NOTE.md. It improves the upper bound of ../NOTE.md
(0.9235058, columns with blocks of six points).

The same rule in columns of hexagonal cross-section gives 0.8895613; see ../hex/.

The points of a column of square cross-section are visited by a rule that keeps a buffer of three or four
unvisited points and decides from coarse data (4 x 4 or 5 x 5 cells, three or four classes of height gaps) which one
comes next. The
average step length of the rule is bounded by a finite check over all states. Rules of this kind were introduced
for the planar constant in 2026; section 0 of NOTE.md says what is taken from that work and what is new here.

| setting | first program | second program |
|---|---|---|
| buffer of 3, 4 x 4 cells | 0.9093325 | 0.9093263 |
| buffer of 3, 5 x 5 cells | 0.9067011 | 0.9066960 |
| buffer of 4, 4 x 4 cells, three gap bins | 0.8968119 | 0.8968056 |
| buffer of 4, 4 x 4 cells, four gap bins | **0.8940129** | 0.8940063 |

The two programs were written separately; the second from the proof text alone. The weaker value is stated.

## Files

| file | what it is |
|---|---|
| NOTE.md | statement, prior work, proof (sections 1 to 6), the two programs, results |
| program1/buffer_cert.c | first program (C, OpenMP); iv.h, ivexp.h are the interval headers of ../../mst/interval/ |
| program1/cert_G4.log, cert_G5.log | its logs at the two settings with a buffer of three |
| program1/cert_small.log | its log at a small setting (G = 2, B = 2, DM = 3) |
| program1/buffer_cert_pd.c | first program with the smaller storage of Remark 6.1 of NOTE.md (same headers); current version, with the guard described below |
| program1/buffer_cert_pd_v1.c | its first version, without the guard; kept because it made cert_B4.log |
| program1/cert_B4.log | buffer of four, made by buffer_cert_pd_v1.c (fresh start, no checkpoint read) |
| program1/cert_B4_4bins.log | buffer of four with four gap bins, made by buffer_cert_pd_v1.c (fresh start, no checkpoint read) |
| program1/cert_B4_rerun.log | buffer of four again, made by buffer_cert_pd.c (current version, fresh start): the same value 0.8968118921 |
| program1/cert_B4_4bins_rerun.log | four gap bins again, made by buffer_cert_pd.c (current version, fresh start): the same value 0.8940128994 |
| program1/cert_small_pd.log, selftest_inf.log | made by buffer_cert_pd.c: the small setting, and the test of the guard |
| program2/bufcert.c | second program (C, OpenMP, no other files needed) |
| program2/bufcert2.c | second program with the smaller storage (no other files needed); current version, with guards for tables and checkpoints |
| program2/bufcert2_v1.c | its first version, without the guards; made b4_run1.log and sym_* |
| program2/PROGRAM2.md | write-up of both (bufcert2.c in section 4a) |
| program2/logs/ | logs: small_n64, small_n128 (small setting), plan_n64, plan_n128 (G = 4), g5_n128 (G = 5), b4_run1 (buffer of four, three bins), b4_run1_guarded (the same with the current version), b4_run2_start, b4_run2_iteration and b4_run2 (four bins: first start, value iteration, final check), sym_* (bufcert2_v1.c at the settings with a buffer of three), and float checks |
| program2/small.py, quad_entry.py, mc_table.py | float checks of the second program (not part of the proof) |
| SHA256SUMS | checksums of all files above |

## Rerun

Requirements: gcc with OpenMP. Python 3 with numpy only for the float checks.

First program (arguments: a as a fraction, G, B, DM, lattice step u as a fraction, NT, ZT, sweeps, bin edges in
units of u):

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o bcert buffer_cert.c -lm
    OMP_NUM_THREADS=2 EVAL=20000000 ./bcert 8 5 2 2 3 5 1024 64 2400 40 32 96     # small setting, 10 s
    OMP_NUM_THREADS=4 EVAL=20000000 ./bcert 8 5 4 3 5 5 1024 64 1600 60 32 96     # G = 4: about 2.5 min, 1 GB
    OMP_NUM_THREADS=4 EVAL=20000000 ./bcert 8 5 5 3 5 5 1024 64 1600 60 32 96     # G = 5: about 20 min next to other jobs, 6 GB

EVAL=n adds a direct simulation of the policy on n points (float; not part of the proof). Expected lines:

    CERTIFIED: g* <= 0.9462845248   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)
    CERTIFIED: g* <= 0.9093324900   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)
    CERTIFIED: g* <= 0.9067010880   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)

Second program (arguments are explained in PROGRAM2.md):

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o bufcert bufcert.c -lm
    ./bufcert 8 5 2 2 3 1 160 4800 128 60 2 64 192        # small setting, about 10 s
    ./bufcert 8 5 4 3 5 1 160 3840 128 60 2 64 192        # G = 4, about 3 min on 2 threads, 0.3 GB
    ./bufcert 8 5 5 3 5 1 160 3840 128 60 2 64 192        # G = 5, about 8 min on 2 threads

Expected last lines of the last two runs:

    CERTIFIED: g* <= 0.9093262504
    CERTIFIED: g* <= 0.9066959991

## Rerun, buffer of four

First program (about 21 min on 4 threads, 2.4 GB; CKPT=file would save the table every 5 sweeps):

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o bcert_pd buffer_cert_pd.c -lm
    OMP_NUM_THREADS=2 EVAL=20000000 ./bcert_pd 8 5 2 2 3 5 1024 64 2400 40 32 96      # small setting, 10 s
    OMP_NUM_THREADS=4 EVAL=20000000 ./bcert_pd 17 10 4 4 6 5 1156 64 1600 60 32 96    # buffer of four

    CERTIFIED: g* <= 0.9462842770   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)
    CERTIFIED: g* <= 0.8968118921   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)

Four gap bins (about 60 min on 4 threads, 11.7 GB):

    OMP_NUM_THREADS=4 EVAL=20000000 CKPT=table.ck ./bcert_pd 17 10 4 4 6 5 1156 64 1600 32 24 64 128

    CERTIFIED: g* <= 0.8940128994   (interval failures: 0, wrong rounding mode seen: 0, final sweep done: 1)

Second program (about 18 min on 4 threads, 5 GB):

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DVITOL=2e-8 -o bufcert2 bufcert2.c -lm
    ./bufcert2 8 5 2 2 3 1 160 4800 128 60 2 64 192       # small setting, 5 s
    ./bufcert2 17 10 4 4 6 1 160 3840 128 60 4 64 192     # buffer of four

    CERTIFIED: g* <= 0.9462703502
    CERTIFIED: g* <= 0.8968055191

Four gap bins (9.2 GB; value iteration about 80 min on 4 threads, then the check of all states, 19 min):

    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -DEFLOAT -DVITOL=1e-6 -DCKEVERY=3 -o bufcert2f bufcert2.c -lm
    BUF_Q16=1 BUF_CKPT=run2.ck ./bufcert2f 17 10 4 4 6 1 160 3840 128 40 4 48 128 256
    BUF_Q16=1 BUF_LOAD=run2.ck ./bufcert2f 17 10 4 4 6 1 160 3840 128 0 4 48 128 256

    CERTIFIED: g* <= 0.8940062054

The logged run was stopped by hand after the value iteration had settled and the check was run from its last checkpoint.
Only the check matters for the bound: it reads the table, rejects it if an entry is not a finite number >= 0, and tests every state.

Versions of buffer_cert_pd.c. The first version (buffer_cert_pd_v1.c) would accept a table with an infinite entry,
which can only come from a damaged checkpoint file: the residual at such a state is not a number and was skipped.
cert_B4.log was made by that version from a fresh start (no file read), and its line "e in [0.000000, 9.542065]"
shows a finite table, so the logged value is not affected. The current version (buffer_cert_pd.c) differs in
this: the table must be finite and >= 0 when the final sweep starts and every residual must be finite, otherwise
it prints FAILED, no bound, and exits with code 1; a checkpoint file carries a header with all arguments and is
used only if the header agrees; entries of a file that are not finite numbers >= 0 are set to 0; arguments
outside the sizes of the fixed arrays are refused. Test of the guard (must end with FAILED; selftest_inf.log):

    OMP_NUM_THREADS=1 SELFTEST_INF=1 ./bcert_pd 8 5 2 2 3 5 1024 64 2400 40 32 96

The small-setting values differ from those of buffer_cert.c and bufcert.c in the seventh digit or later, because
the value iterations stop at different points; each is a valid bound.

## Check the files

    sha256sum -c SHA256SUMS

A run counts only if its CERTIFIED line shows no interval failure and no thread in a wrong rounding mode.
