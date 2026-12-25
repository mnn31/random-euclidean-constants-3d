# Two-move certificate with the triple-overlap bound: beta_MST(3) <= 0.6659218

Computer-assisted, not peer reviewed. The text is NOTE.md. It sharpens one volume bound in the two-move
certificate of ../NOTE.md (section 4b) and ../two_move/; nothing else in that certificate changes.

| | before (../two_move/) | here |
|---|---|---|
| certified gain | 0.0047456897 | 0.0061942472 |
| beta_MST(3) <= | 0.6673703 | **0.6659218** |

The value is certified by two programs written separately from each other; the weaker of the two is stated.

## Files

| file | what it is |
|---|---|
| NOTE.md | statement, the three lemmas with proofs, both programs, results |
| program1/two_move_relC.c | first program (C, OpenMP); iv.h and ivexp.h are the interval headers of ../interval/ |
| program1/relC_64.log, relC_128.log, relC_256.log | its logs at three grids |
| program2/tm_cert3.c | second program (C, OpenMP); iv.h and ugeo.h are the headers of ../two_move/check/ |
| program2/c3_64_32.log, c3_64_64.log | its logs with bound (C) (MODE 3) |
| program2/c2_64_32.log | its log with the weaker inscribed-disc bound (MODE 2) |
| program2/battery.log | its union and min bounds (MODES 0 and 1) at several meshes |
| program2/chkT.py | float check of the MODE 2 bound against the exact triple overlap |
| SHA256SUMS | checksums of all files above |

## Rerun

Requirements: gcc with OpenMP. Times are for 4 cores.

First program:

    cd program1
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o relC two_move_relC.c -lm
    OMP_NUM_THREADS=4 ./relC 64 64 32 32 48 1 64 32          # about 6 min
    OMP_NUM_THREADS=4 ./relC 128 128 64 64 48 2 64 32        # about 10 min
    OMP_NUM_THREADS=4 ./relC 256 256 128 128 64 4 64 32      # about 45 min, the stated value

Expected last lines of the third run (relC_256.log):

      union bound  cap - I0 - Iq                : gain >= 0.0047456897
      min bound    cap - I0 - min(P, Iq)        : gain >= 0.0055763405
      bound (C)    cap - I0 - min(P, Iq - T_lo) : CERTIFIED gain >= 0.0061942472   (iv_fail=0)
      beta_MST(3) <= 0.6721159872 - gain <= 0.6659217399

The first of these lines is the value of ../two_move/rel_256.log, recomputed in the same run.
TEST=4000 ./relC 64 64 32 32 48 1 64 32 runs a float comparison of T_lo with the triple overlap at random points
(not part of the proof).

Second program:

    cd program2
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o tm_cert3 tm_cert3.c -lm
    CQ=32 C2=32 NYS=128 OMP_NUM_THREADS=4 ./tm_cert3 64 32 2 3       # about 1 min
    CQ=32 C2=64 NYS=128 OMP_NUM_THREADS=4 ./tm_cert3 64 64 2 3       # about 10 min
    OMP_NUM_THREADS=4 ./tm_cert3 64 32 2 2                           # about 1 min, inscribed-disc variant

Arguments: NQ N2 DEPTH MODE (MODE 0 union, 1 min, 2 min with one inscribed disc, 3 bound (C)). CQ and C2 set the
box sides 1/CQ and 1/C2 for T_lo, NYS the strip width 1/NYS. Expected line of the second run (c3_64_64.log):

    NQ=64 N2=64 DEPTH=2 MODE=3 (min + T3 strips)  M=128  CERTIFIED gain >= 0.0064479926   beta_3 <= 0.6656679945   ambiguous lens 0  iv_fail 0  negv 0

battery.log holds MODES 0 and 1; its runs marked M256 or D512 were made with the constants M or DINV in the
source changed to those values.

## Check the files

    sha256sum -c SHA256SUMS

A success flag in every log: iv_fail 0 (no interval operation failed), no cell out of range, and no negative
value of Iq_U - T_lo (printed as "negative Iq_U - T_lo 0" by the first program and "negv 0" by the second).
