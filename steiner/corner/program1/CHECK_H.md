# Program 1 of the second release (rej3h.c): the run, the sums, reruns and tests

The proof is NOTE.md, sections 6 and 9 (bounds A, B, C, D of 9.3 and 9.4). This file records what was run.
Tests with floats or Monte Carlo are not part of the proof.

## 1. The run that gives s >= 0.0113499

Record: h/run/RUN.txt. Output of the program: h/run/rej_h.log. Block file: h/run/rej_h.txt.gz.

| | |
|---|---|
| source | rej3h.c, version rej3h-3, sha256 dd7e02eeba7afac6269748ba692f02a5e4cf5e5a8aa46bc9dbfeb3e209c3250c, compiled with -DNTS=64 (64 slices in a triple term) |
| main term | logs/finer/main_2048_128.txt.gz of the first release, unpacked (called m2048_128.txt): cells 1/2048, blocks 1/128, sha256 of the unpacked file c7c163635a4fe74bf74dd0126742c5bfb7902b1c399a3a1bc85b5215f2ccb184 |
| run line | `REJ_SKIP=skip.txt REJ_CKPT=rej_h.ckpt OMP_NUM_THREADS=4 ./rej3h m2048_128.txt 4096 1e-9 0.01 0.015 0.001 0.05 2 rej_h.txt` |
| meaning | subcells 1/4096; stopping tolerance 1e-9, relative 0.01; boxes below the size 0.015 are split only for the gain test; smallest radial width 0.001; triple terms computed in boxes above the size 0.05 and inherited below; sub-box depth 2 |
| class list | h/run/skip.txt, sha256 529fcfc44a841afce326a308f5e0ddc84c2e8d59a958f1fdf8b3bdd00bd50a33 |
| time | 4 h 31 min on 4 threads, in one piece (the checkpoint was not read back) |
| boxes | 7,797,122,596 |
| output | rej_h.txt, sha256 10849b4ce1c6af7fc1f16c34a7583ff0c17a516abef2d7d3c2f267829c4fcd37 (the unpacked h/run/rej_h.txt.gz) |

Lines of the program: main 0.0087565, 0.0033597, 0.0037492; rejection on the computed entries 0.0026589,
0.0010159, 0.0005327; net 0.0059364, 0.0021982, 0.0032151; s >= 0.0113499.

## 2. Sums and counts

- combine.py (exact rational sums, printed rounded down) on the main file and rej_h.txt:
  s >= 0.0113499 (h/run/combine_main2048_rej_h.log). Run again from this folder: the same four lines.
- h/rerun/count_entries.py, a second exact sum written for this folder (h/rerun/count_entries.log):
  s = 0.0113499414; net by class 0.0059364585, 0.0021982856, 0.0032151974; rejection on the computed entries
  0.0042075818.
- Class entries (a block and a class) with a positive main term: 20,451 in 6,817 blocks. Computed: 15,880.
  Left out: 4,571, every one of them by the class list (no entry is inf for another reason; no block of the
  main file is without a line). Main term of the entries left out: 0.0003125025.

## 3. The class list, and why leaving entries out is valid

- The list was made before the run by h/run/mkskip.py from the main file and the rejection file of the first
  release (logs/finer/rej_1024_128_f4096.txt.gz) with the factor 1.3: a class entry is left out where the first
  release has a rejection bound of at least 1.3 times the main term. 2,472 blocks are in the list, 380 of them
  with no class to compute. Made again from this folder: the same file, byte for byte.
- An entry that is left out gets the rejection entry inf, and combine.py counts it 0.
- This is valid for any list. By NOTE.md 6.8 the saving is at least the sum over blocks and classes of
  max(0, main - rejection), and every term of that sum is >= 0. Replacing a term by 0 can only lower the sum.
  The list decides where work is spent, nothing else.
- The entries left out count 0 in the first release as well (last line of h/run/entrycmp.log).

## 4. Reruns from this folder

Built from program1/rej3h.c with the build line of README.md (gcc 13.3.0, x86-64).

- **Small setting.** `./rej3h logs/m512_64.txt 512 1e-6 0.03 0.03125 0.002 0.05 1 small.txt`: s >= 0.0070425,
  71,508,316 boxes, 5 minutes on 4 threads (h/rerun/small_m512_64_nf512_tol1e-6.log, block file in the .txt.gz).
  combine.py on logs/m512_64.txt and that block file gives the same value. The tolerance 1e-6 is coarse; the
  first release has 0.0089845 on this main file with 1e-8 and one hour.
- **18 blocks of the full run.** 14 blocks taken at random among those computed in all classes and 4 among
  those computed in part (h/rerun/sample18.txt; the class list h/rerun/skip_sample18.txt leaves out everything
  else). Run line of the full setting, 72 seconds: the 18 block lines (46 class entries) are identical, digit
  for digit, to the lines of these blocks in h/run/rej_h.txt.gz (h/rerun/sample18_lines.txt, sample18.log).
  The line s of sample18.log is the sum over these 18 blocks only.
- Memory: 4.9 MB resident in the sample run.

## 5. Tests (float, not part of the proof)

- h/check/entrycmp.py, two rejection files entry by entry (h/run/entrycmp.log; run again from this folder with
  the same output): all 15,880 entries that both releases have are below the entry of the first release;
  new / old between 0.066 and 0.972, median 0.788; rejection on these entries 0.0042076 against 0.0053745.
- h/check/blockcmp.py, whole blocks against a Monte Carlo value of the formula with exact volumes
  (h/run/blockcmp.log): 14 blocks of side 1/64 taken at random among the 1,042 computed in full; bound / formula
  between 1.10 and 2.19 by class, never below 1.
- h/check/boxtest.py with h/check/mkprobe.py, point tests of the box routines: at random points of block x box,
  with exact volumes at the point, every row that holds at the point is possible on the box, a box that says
  "extra void for sure" is right at the point, the void volume at the point is at least the bound with its
  growth term (with the triple term of the box and with the one of an enclosing box), and the extra void of the
  box is at least the one at the point. Recorded run: 7,981 boxes with 6 points each, 27,315 row tests,
  13,735 flag tests, 49,834 volume tests, 13,735 tests of the extra void, no violation; volume / bound at least
  1.000015.
- h/check/boxint.py, the bound of a whole box against a Monte Carlo value of the integral that it bounds.
  Recorded run: 3,000 boxes, 635 positive class integrals, bound / integral at least 1.005 for the depths 0, 2
  and 3; the bound did not grow with the depth beyond rounding.

## 6. Not done

- The full run was made once. The reruns of section 4 repeat 18 of its 6,817 blocks.
- The tests boxtest.py, boxint.py and blockcmp.py were not run again for this folder; their numbers above are
  those of the recorded runs.
- No run with another compiler or machine.
