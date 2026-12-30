# Tests of program 1 for G (O1.c)

Floats and simulations; they prove nothing and are not part of the proof. Made before the full runs.

Table: table_K20_ov.txt. Build: see ../run_o1.sh. Commands from the folder G_program1; O1 = the built program.

## 1. The formula of SPEC.md section 4 against a Monte Carlo from section 3

`O1 P TABLE m i j k` gives H at the midpoint of a box by the formula. `python3 mc_point.py TABLE a b c N` draws Poisson
points and applies the definition (lens, nearest outer point, types, classes, table). The two share no formula.

| triangle (a, b, c) | family | formula | Monte Carlo | samples |
|---|---|---|---|---|
| 21/80, 23/80, 25/80 | M | 0.1886705 | 0.188503 +- 0.00023 | 400,000 |
| 11/80, 29/80, 31/80 | M | 0.1389038 | 0.138851 +- 0.00020 | 400,000 |
| 17/80, 41/80, 53/80 | M | 0.0213718 | 0.0214383 +- 0.000077 | 400,000 |
| 17/80, 41/80, 53/80 | E | 0.0213398 | 0.0214059 +- 0.000077 | 400,000 |
| 137/320, 201/320, 233/320 | M | 0.0096598 | 0.009657 +- 0.000031 | 1,000,000 |
| 69/160, 101/160, 117/160 | M | 0.0091205 | 0.009152 +- 0.000047 | 400,000 |
| 29/40, 33/40, 37/40 | M | 0.00091386 | 0.00091692 +- 0.0000040 | 4,000,000 |
| 9/40, 37/40, 39/40 | M | 0.00074475 | 0.00075101 +- 0.0000054 | 2,000,000 |
| 41/40, 49/40, 59/40 (c > rho_K) | M | 6.39e-08 | 5.3e-08 +- 5.2e-08 | 400,000 |

All within 1.2 standard errors.

## 2. Parts of the formula that the table above could miss

- **The lens.** At (9/40, 37/40, 39/40) the Monte Carlo value of E[gt 1{lens has a point}] is 2.784e-06 +- 0.15e-06.
  The formula gives 0.0007475791 - 0.0007447530 = 2.826e-06 (program with DAMAGE=1, which forgets the lens, minus the
  right program). Agreement. (The lens costs little everywhere: a triangle with positive credit has no near outer points.)
- **Products of cells (two or three outer points).** At (29/40, 33/40, 37/40) the program with DAMAGE=2 (no products)
  gives 0.00087959; the Monte Carlo value 0.00091692 +- 0.0000040 is 9 standard errors away from it and 0.8 from the
  right value 0.00091386.
- **Type at x.** DAMAGE=3 (type-1 class at x replaced by the type-2 class) moves the values of section 1 by 1.6 to 3
  per cent (0.0089715 for 0.0091205; 0.19478 for 0.18867): far outside the Monte Carlo errors.

## 3. The box bound holds at points of the box

`python3 box_check.py O1 TABLE 4 3 i j k ...`: for ten boxes of side 1/80, at the midpoints of the 27 sub-boxes (those with a <= b <= c),
H(point) >= bound + Q * mu(point) was checked with the point values of section 1's formula: no failure; the smallest
slack is 0.3 per cent of H (boxes (34,50,58), (20,20,20), (30,30,30), (25,25,40), (20,40,40), (10,60,65), (40,45,80),
(60,60,100), (5,30,33), (50,55,60)).

## 4. Whole term in float, and the loss of the box rule

| what | value |
|---|---|
| simulation (sim/ovl.py, CR=Q1, 1,000,000 points): G | about 0.00955 (noise 0.0003) |
| midpoint rule, boxes of side 1/20, 1/40, 1/80 (`O1 F`) | 0.0087075, 0.0091631, 0.0093588 (the steps halve: limit about 0.00955) |
| certified-style run, side 1/20 (test, 3000 boxes) | 0.0049384 |
| certified-style run, side 1/40 (test, 24001 boxes) | 0.0068443 |
| sample of every 1000th box, side 1/160 (`O1 S`): bound / midpoint value | 0.935 |
| sample of every 8000th box, side 1/320: bound / midpoint value | 0.967 |

(The midpoint rule leaves out the boxes cut by c = a + b, as the bound does, so it is a little low on coarse boxes.)

## 5. Program mechanics

- Stop and restart: side 1/40, killed after 45 s with 18 of 70 groups saved, started again: same bits as the run in one
  piece (0x1.c08cd3a275972p-8).
- A changed digit in one checkpoint line: the line is dropped and the group computed again, same bits.
- Address and undefined-behaviour sanitizers (gcc -fsanitize=address,undefined): box mode, point mode and a full run at
  side 1/20: no finding (only memory not freed at exit).

## 6. Not tested here

- The proof of the inequality is in PROOF.md, not here.
- That the volume of the union of three balls does not fall when the sides grow is a theorem (PROOF.md section 9, (R1)); it
  was not tested by numbers here.
