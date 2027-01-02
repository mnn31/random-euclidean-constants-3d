# An upper bound for the matching constant in space: columns that share boxes in two directions

Manan Gupta, 2 January 2027. Computer-assisted, not peer reviewed.

**Statement.** For the constant C of the least matching of n uniform points in the unit cube
(L_n / n^(2/3) tends to C): **C <= 0.3907596674**. The proof is in `PROOF.md`; it needs the computation of this
folder and the computation of a second program in `program2/`, which was written separately from the
specification `SPEC.md`.

**Credits.** The method is that of the proof note of Yi Yuan Yang for this constant
(github.com/Paul4912/space-matching-bound): the rule inside a column, the moves with four points, the weights,
the prices that cancel, the one-layer map and the integer potential are theirs, and their certified value is
0.3934001066. Ours are the look (request 1720 at teorth/optimizationproblems, which they credit) and the one
new step here: a column shares boxes with the column of the next slab as well, with a second stream of bits and
prices. No code of their repository was used.

## What is in this folder

| file | what it is |
|---|---|
| `PROOF.md` | the proof, self-contained: rule, lemmas, rim, rounding, results of both programs |
| `SPEC.md` | the specification both programs were written for |
| `space_v2.txt` | the layout (24 boxes a layer, whole numbers in units of 1/400) |
| `geometry_check.py`, `geometry_check_out.txt` | exact check of the layout: the two shifts and the tiling |
| `space1.c` | program 1, final build |
| `prices.sh`, `run_small.sh`, `run_full.sh` | the prices and the run commands |
| `xu_check.py` | exact check of the 24 chances and pair costs that program 1 forms in extended precision |
| `logs/` | output of every sweep of the run, of the tests, and of the second program on the table of program 1 |
| `builds/` | the three builds of program 1 that the logged run used |
| `space_yang.txt`, `logs/yang17.txt` | check of program 1 on Yang's geometry (their numbers, our file format) |
| `program2/` | the second program, with its own README, run script, logs and tests |
| `SHA256SUMS` | checksums of the files of this folder |

## How to run

Needs gcc with OpenMP and python3, on x86-64. Everything that enters a bound is whole numbers, and the output
does not depend on the number of threads. (One step uses extended precision: the chance of an odd number of
points in a box. The 24 numbers it gives are printed and checked exactly by `xu_check.py`; on another kind of
processor they could differ in the last unit, and the integers of the logs with them.)

    ./run_small.sh        weight limits 13 and 17, about 20 minutes on 4 cores, under 1 GB of memory
    ./run_full.sh         the whole run to weight limit 24: about 11 hours on 4 cores, 10.4 GB of memory, 5 GB of disk

`run_small.sh` compares its integers with `logs/`. `run_full.sh` writes `out/stage17.txt` ... `out/stage24.txt`;
every line `sweep ... rise in [least, largest]` must be the same as in `logs/`, and the last line is

    BOUND (all moves): largest rise 18003809 units of 2^-24, prices 3929220; C <= (18003809 - 3929220) * 400^3 / (2^24 * 794 * 892 * 194) <= 0.3907587512

A single command, for those who want to see one: `MY=1008309 MX=956301 NCH=80 ./space1 space_v2.txt 13 12 8`
(weight limit 13, 12 sweeps with the one look only, 8 with all moves). The head of `space1.c` lists the
options; `NOPRUNE=1` switches every shortcut off and gives the same integers.

## The result, and what it rests on

| weight limit 24, last sweep | least rise | largest rise | bound |
|---|---|---|---|
| program 1 (this folder), on its own table | 17995685 | 18003809 | 0.3907587512 |
| the second program, on its own table | 17995726 | 18003842 | 0.3907596674 |

The statement is the larger of the two. The two programs made their tables separately with the same schedule,
and sweep by sweep their largest rises differ by at most 219 units in 18 million. The second program was also
applied to the table of program 1 at weight limit 24: largest rise 18004535, bound 0.3907789074, against
18003809 from program 1 on the same table (`logs/check24_p1table_second_program.txt`). On the same table, at weight limits 13 and 17, their largest
rises differ by 233 to 641 units, at most 0.000018 in the bound (`logs/same_table.txt`); this is the difference
between their two ways of bounding the mean distances. `PROOF.md`, section 9, has all numbers.

The table that the bound of program 1 belongs to (the one its last sweep started from) has
sha256 `24156f3f18f7b4ada76331141046eff22651a459c395984dc2d99aee9ae4008f` (3,135,661,840 bytes, format in
`SPEC.md` section 7). It is not in the repository; `run_full.sh` makes it again as `tables/t24.ckpt.prev`.

## The run as it happened

Machine: 4 cores (Intel Xeon, 2.1 GHz), 16 GB, gcc 13.3. Start 1 January 2027 10:40 UTC, end 2 January 03:03
UTC.

- Program 1 was made faster twice during the run, by exact shortcuts only (work that cannot change a minimum is
  left out). `builds/space1_first.c` ran the limits 17 and 20, `builds/space1_second.c` the limit 22 and the
  sweeps 1 to 4 of limit 24, `builds/space1_third.c` the sweeps 5 to 9. `space1.c` is the third build plus an
  option that only prints (`XUPRINT`), with two file names changed in its first comment. The three builds print
  the same integers on every test made: `logs/build_tests.txt`. So a rerun with `space1.c` alone gives the same
  logs.
- In sweep 5 the run was stopped by hand to change the build, and the machine restarted once in sweep 6; both
  times the run went on from its checkpoint. The comment lines in `logs/stage24.txt` say so.
- Time with the final build at weight limit 24: tables of distances 3.5 minutes; a sweep with the one look only
  28 minutes (second build); a sweep with all moves 95 minutes at first and 65 when the table is nearly flat
  (the second build needed 4 hours). Memory 10.4 GB: three tables of 3.1 GB and the index of the sets.
- The last sweep was repeated with the second build from the stored table (4.3 hours): the same integers,
  `logs/check24_second.txt`.

## What is not claimed

Not peer reviewed. The statement is the larger of two bounds, so it holds if at least one of the two programs is
right for its own table; that two programs written separately agree this closely is the evidence for both.
On the one table of weight limit 24 that both were applied to, they give 0.3907587512 and 0.3907789074.
