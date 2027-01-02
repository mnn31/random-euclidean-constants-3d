# A second program for the matching rule in space: bound 0.3907596674 at weight limit 24

Author: Manan Gupta. Computer-assisted, not peer reviewed.

The rule inside a column (oldest point first, carry, the look, the moves
with four points, the weights, the prices that cancel, the one-layer map,
the integer potential) is due to Yi Yuan Yang
(github.com/Paul4912/space-matching-bound). The layout used here adds a
second stream of shared boxes. The statement and its proof are in
`../PROOF.md`; this folder holds only the second of
two programs that do the computation, and its run.
The comments in the sources call the written specification of the rule
`SPEC_SPACE.md` (here `../SPEC.md`); the program was written from that text.

## What the program checks

Input: a layout file (`space_v2.txt`: 24 boxes of one layer of a column,
whole numbers in units of 1/400) and a table phi with one whole number for
every state. A state is a set of ages of waiting points with weight at
most W, together with 6 bits. At W = 24 there are 12,248,679 sets and
783,915,456 states.

The program applies the one-layer map once to the table, with every move
allowed and nothing skipped, and prints the least and the largest rise
over all states, in units of 2^-24. All values are whole numbers and every
rounding goes up. By the proof text, for ANY table the largest rise R
gives

    C <= (R - M) * 400^3 / (2^24 * 794 * 892 * 194),   M = 3929220,

where M is the sum of the four prices (two of 1008309, two of 956301), and
794 x 892 x 194 / 400^3 is the volume of one layer of one column. So the
bound needs one table and one application of the map; how the table was
found does not matter for it.

Result. For the table `s24_8.phi` (3,135,661,840 bytes, sha256 in
`SHA256.txt`) the rise lies in [17995726, 18003842], so

    C <= (18003842 - 3929220) * 400^3 / (2^24 * 794 * 892 * 194) <= 0.3907596674.

The bound belongs to the table that the last sweep STARTED from
(`s24_8.phi`), not to the table written after it (`s24_9.phi`).

The first program, written separately, made its own table in the same way
and got the largest rise 18003809 (0.3907587512). The two programs bound
the mean distances in different ways, so the numbers need not be equal.

## Files

| file | what it is |
|---|---|
| `second_space.rs` | the program (Rust, no outside libraries) |
| `space_v2.txt` | the layout |
| `geometry_check.py`, `geometry_check_out.txt` | a test of the layout with whole numbers that does not use the program |
| `run_all.sh` | the whole run in one script |
| `logs/chain_again_limit20_22.txt` | `run_all.sh` from nothing in an empty folder, stages at limits 20 and 22 (STOP=22) |
| `logs/limit22_24.txt` | the run itself: stages at limits 22 and 24, every sweep |
| `logs/rerun_last_sweep.txt` | the last sweep once more from the saved table |
| `SHA256.txt` | sums of the inputs, the program and the tables |
| `tests/` | a slow plain program for one step (`slow_space.py`, `onebox_tests.sh`, outputs for limits 13 and 17) and a test of the tables of distances (`tab_check.py` with output) |

In `logs/limit22_24.txt` the binary is called `second_space_v5` and the
table of limit 20 `own20_all_n24.phi`; they are the build of
`second_space.rs` and the table `own20.phi` of `run_all.sh` (same sums).

The tables are too large for this folder (3.1 GB at limit 24). They can
be made again with `run_all.sh`; the sums tell whether the same tables
came out.

## Build and run

    rustc -O -C target-cpu=native -C overflow-checks=on -o second_space second_space.rs
    python3 geometry_check.py space_v2.txt
    ./run_all.sh

or, with a table at hand, the one application alone:

    TABFILE=tab24.bin ./second_space space_v2.txt 24 check s24_8.phi

Built with rustc 1.97.0. Overflow checks are switched on; the program
stops if a value leaves its range.

`run_all.sh` does this: at limit 20, from the zero table, 12 sweeps with
the one look only and 6 with all moves; the table is lifted to limit 22
(3 + 2 sweeps); that table is lifted to limit 24 (4 sweeps with the look,
5 with all moves). The sweeps with the look only are a quick start; only
the last sweep with all moves counts.

The five sweeps with all moves at limit 24:

| sweep | started from | rise, least and largest | bound from the largest rise |
|---|---|---|---|
| 5 | s24_4.phi | [16424569, 18060652] | 0.3923369074 |
| 6 | s24_5.phi | [17794148, 18046894] | 0.3919549382 |
| 7 | s24_6.phi | [17969525, 18029284] | 0.3914660244 |
| 8 | s24_7.phi | [17992672, 18013230] | 0.3910203104 |
| 9 | s24_8.phi | [17995726, 18003842] | 0.3907596674 |

## Time and memory

Measured on 4 cores of a 2.1 GHz Xeon with AVX-512.

- One application with all moves at limit 24: 2.1 to 2.3 hours.
- Whole run: about 14 hours (limit 20: 1 hour; limit 22: 1 hour; limit 24:
  4 x 12 minutes and 5 x 2.2 hours).
- Memory at limit 24: 6.3 GB at the peak (two tables of 3.14 GB).
- Disk: 20 GB (the six tables of limit 22, three of limit 24 and the saved
  work of a sweep).
- The tables of distances take 5 minutes and are kept in a file of 6.5 MB.

## Tests that were made

- The layout: `geometry_check.py` (shifts of the two streams, area of the
  cell, no overlap under the lattice). The program makes the same test
  itself at every start.
- The last sweep was run a second time from the saved table `s24_8.phi`,
  with a build made afresh from this source and the tables of distances
  computed afresh: the same rise interval, and the table written after it
  is the same file bit for bit (`logs/rerun_last_sweep.txt`).
- `run_all.sh` was run again from nothing in an empty folder up to limit
  22 (2 hours): all 23 sweeps print the numbers of the first run, and the
  tables `own20.phi` and `s22_5.phi` have the sums of `SHA256.txt`
  (`logs/chain_again_limit20_22.txt`). The stage at limit 24 was not run a
  second time as a whole; its last sweep was, see above.
- A build without CPU-specific options makes the same tables of distances
  bit for bit and gives the same rises on the tables of limits 13 and 17.
- One step for every box against a slow plain program on random sets, and
  the tables of distances against random samples, at limits 13 and 17.
- On its own tables at limits 13 and 17 the program gives the largest
  rises 18609515 and 18254188; the first program has 18609536 and 18254167
  on its own tables.
- Both programs on the same tables, limits 13 and 17, both ways: the
  largest rises are 233, 641, 284 and 279 units apart (at most 35 parts in
  a million). They are not equal to the unit because the two programs
  bound the mean distances in different ways; each number is a valid
  bound for its table.
