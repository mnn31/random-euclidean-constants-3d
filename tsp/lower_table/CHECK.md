# How to check the value

Needs gcc with OpenMP. Python with numpy only for the float tests. Times are for 4 threads.

## Build

    FL="-O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp"
    gcc $FL pair1/paira.c    -o paira -lm
    gcc $FL pair1/trib.c     -o trib  -lm
    gcc $FL pair2/A2.c       -o A2    -lm
    gcc $FL pair2/B2.c       -o B2    -lm
    gcc $FL pair2/k10/A2k.c  -o A2k   -lm
    gcc $FL pair2/k10/B2k.c  -o B2k   -lm

A2 and B2 read tables with up to 8 radii, A2k and B2k (the same programs with larger arrays, checkpoints and,
in B2k, one more part) up to 10.

## Tables

    sha256sum tables/table_K10.txt     # 74ca8474508fbba05f2867f351479f773b70af6b8921a0c6f213371124a3847c
    sha256sum tables/table_K6.txt      # f9f4b43df7adc4363977782b8e5c0ce8f4c10eac38d9b070b02773f1fd23624b

All programs read the table, test that it is monotone (pair 2 also that it is complete) and stop otherwise.

## Full runs, table with 10 radii (the stated value)

| command | last line | time |
|---|---|---|
| `./paira tables/table_K10.txt 200000` | `A_lo = 0.6613396718` | 41 min |
| `./trib tables/table_K10.txt 3 7 2e-11 ckpt` | `G_lo = 0.0056886342` | 107 min |
| `./A2k tables/table_K10.txt 10000 ckA` | `>= 0.661342296840  (0x1.529b7520c5308p-1)` | 22 min |
| `./B2k tables/table_K10.txt 40 ckB` | `G(f) >= first + second >= 0.0056845135  (0x1.748a4fd6725cap-8)` | 161 min |

Sums: 0.6613396718 + 0.0056886342 = 0.6670283060 (pair 1) and 0.6670268103 (pair 2, exact sum of its two
doubles rounded down, pair2/k10/logs/resum_K10_m40.log). The stated value is the smaller one rounded down:
0.6670. B2k prints one more line, with its third part (boxes cut by c = a + b): 0.0056949367, total
0.6670372335; the stated value does not use it.

Logs: logs/paira_K10_M200000.log, logs/trib_K10_3_7_2e-11.log (one line per unit cell in the .ckpt file; the
exact sum of its 3,384 hexadecimal values is 0.00568863422...), pair2/k10/logs/A2k_K10_m10000.log,
pair2/k10/logs/B2k_K10_m40.log. Compiler, flags and the sha256 of the sources of pair 1: logs/RUN_A1_B1.txt.

## Full runs, table with 6 radii (second row)

| command | last line | time |
|---|---|---|
| `./paira tables/table_K6.txt 200000` | `A_lo = 0.6606178001` | 33 s |
| `./trib tables/table_K6.txt 3 6 3e-11 ckpt` | `G_lo = 0.0054627782` | 27 min |
| `./A2 tables/table_K6.txt 10000` | `>= 0.660620413321  (0x1.523cd6bc903b5p-1)` | 41 s |
| `./B2 tables/table_K6.txt 30` | `G(f) >= 0.005455825421  (0x1.658d8fc07fef9p-8)` | 41 min |

Sums: 0.6660805783 (pair 1) and 0.6660762387 (pair 2). Logs: logs/paira_K6_M200000.log,
logs/trib_K6_3_6_3e-11.log and .ckpt, pair2/logs/A2_K6_m10000.log, pair2/logs/B2_K6_m30.log.

Pair 1 prints with the rounding mode downward (decimals rounded down). Pair 2 prints with the rounding mode
upward: take its hexadecimal value.

## Short runs (minutes)

Made again from this folder, rerun/rerun.log:

| command | value | equal to |
|---|---|---|
| `./paira tables/table_K6.txt 200000` | 0.6606178001 | the full run |
| `./paira tables/table_K10.txt 2000` | 0.6609114366 | |
| `./trib tables/table_K6.txt 3 3 0` | 0.0053414380 | |
| `./trib tables/table_K10.txt 2 2 0` | 0.0053552470 | |
| `./trib tables/table_K10.txt 3 3 0` | 0.0055512135 | |
| `./A2 tables/table_K6.txt 10000` | 0x1.523cd6bc903b5p-1 | the full run |
| `./B2 tables/table_K6.txt 5` | 0.005237333551 | pair2/logs/B2_K6_coarse.log |
| `./A2k tables/table_K10.txt 100 ckA` | 0.661168206126 | |
| `./B2k tables/table_K10.txt 5 ckB` | 0.0052746619 + 0.0001636998 (+ 0.0000821383) | pair2/k10/logs/B2k_K10_m5.ckpt, pair2/k10/README.md section 4 |

The lower bounds of G rise with finer boxes toward the float values (0.005715 for 10 radii, 0.005493 for 6).
The last hexadecimal digits of B2 can differ between runs (the order in which the threads add their parts);
B2k has a fixed order.

## Tests in floats

    python3 pair1/checkA.py tables/table_K2.txt ./paira 400      # logs/checkA_K2_M400.log
    python3 pair1/checkB.py tables/table_K2.txt ./trib 200       # logs/checkB_K2.log
    python3 pair1/checkB.py tables/table_K6.txt ./trib 100       # logs/checkB_K6.log
    python3 pair1/checkB.py tables/table_K10.txt ./trib 60       # logs/checkB_K10.log
    ./trib tables/table_K10.txt 3 4 1e-9                         # logs/trib_K10_3_4_1e-9.log, 4 min
    NOTHM=1 ./trib tables/table_K10.txt 3 4 1e-9                 # logs/trib_K10_nothm_3_4_1e-9.log, 4 min
    NOPART2=1 ./trib tables/table_K2.txt 3 3 0                   # without the second part, logs/trib_K2.log

Tests of pair 2: pair2/README.md, pair2/NOTE_A2B2.md section 4, pair2/k10/README.md.

## What a check of the proof should look at

1. NOTE_LOW.md sections 2 and 3: the inequality for one tour and the passage to the constant.
2. Section 5: why a monotone table allows lower bounds of the volumes in the pair term.
3. Section 6: the shell of a cell or box is that of its upper end; the sign of each third difference decides
   which corner of a box is used; the theorem on unions of three balls (UNION3.md); the second part (the sides inside a
   box).
4. The rounding directions in the programs.
