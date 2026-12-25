# Check of the rejection program (rej3s.c) against the point process

Date: 2026-12-25. Scripts and logs: check/. Paths are relative to this folder (program1/).

Question: does the program put every point in the right role in every frame? A wrong role (for example v and a
swapped in one frame) can make the bound too small without any visible sign. Three tests, none of which uses the
program's formulas:

1. **Totals.** Simulation of the point process, counting the main term and the rejection term directly, per frame
   and per class, against the certified numbers.
2. **Points.** At 1920 real conflicts taken from a simulation, the program's density is compared with the density
   that follows from the rule's own definition (nearest neighbours and empty regions only).
3. **Wrong versions.** 16 deliberately wrong copies of the program. Do tests 1 and 2 notice them?

**Result: no error found.** All 12 frame and class entries, all 36 region tests and all 3608 point values are on
the right side. 15 of the 16 wrong versions are noticed by a test; the 16th errs only upwards (too large a bound).

## 1. Totals against simulation

Simulation (check/sim_frames.py): 16 samples of 2,000,000 uniform points on a torus of volume 2,000,000. Edges,
classes E1, E2, E3 and gains are computed from the rule's text. For every proposed corner c the script counts the
proposed corners c' that share an edge with it and have a larger gain, sorted by the shared edge and direction
(the four frames) and by kind (IN, OUT, CUT). Errors are standard errors over the 16 samples.

### Main term E[sum of g(c)]

| | E1 | E2 | E3 |
|---|---|---|---|
| simulation, all corners | 0.0088865 +- 0.0000031 | 0.0034233 +- 0.0000024 | 0.0038134 +- 0.0000023 |
| simulation, blocks that the program evaluates | 0.0088734 | 0.0034182 | 0.0038073 |
| certified lower bound, cells 1/512 | 0.0083830 | 0.0031909 | 0.0035851 |
| certified lower bound, cells 1/1024 | 0.0086299 | 0.0033023 | 0.0036935 |

The certified numbers are below the simulation in every class (ratio 0.93 to 0.97), as a lower bound must be.

### Rejection term E[sum over c of g(c) #{c' : g(c') > g(c)}], by frame and class

Certified numbers: blocks 1/64, without and with the triple term. Simulation: the same blocks.

| frame | class | simulation | certified, no triple | ratio | certified, triple | ratio |
|---|---|---|---|---|---|---|
| v to a | E1 | 0.0007285 +- 0.0000012 | 0.0013234 | 1.82 | 0.0011805 | 1.62 |
| v to a | E2 | 0.0001135 +- 0.0000005 | 0.0003077 | 2.71 | 0.0002877 | 2.54 |
| v to a | E3 | 0.0000937 +- 0.0000004 | 0.0002531 | 2.70 | 0.0002104 | 2.25 |
| a to v | E1 | 0.0005461 +- 0.0000010 | 0.0010475 | 1.92 | 0.0009958 | 1.82 |
| a to v | E2 | 0.0004737 +- 0.0000010 | 0.0010114 | 2.13 | 0.0009764 | 2.06 |
| a to v | E3 | 0.0001032 +- 0.0000004 | 0.0002969 | 2.88 | 0.0002485 | 2.41 |
| v to b | E1 | 0.0007966 +- 0.0000015 | 0.0013002 | 1.63 | 0.0012703 | 1.59 |
| v to b | E2 | 0.0001873 +- 0.0000007 | 0.0004200 | 2.24 | 0.0003799 | 2.03 |
| v to b | E3 | 0 | 0 | | 0 | |
| b to v | E1 | 0.0004020 +- 0.0000008 | 0.0007121 | 1.77 | 0.0007009 | 1.74 |
| b to v | E2 | 0.0001184 +- 0.0000006 | 0.0002969 | 2.51 | 0.0002725 | 2.30 |
| b to v | E3 | 0.0001463 +- 0.0000004 | 0.0003450 | 2.36 | 0.0003450 | 2.36 |
| all | | 0.0037094 | 0.0073149 | 1.97 | 0.0068686 | 1.85 |

No entry is below the simulation. The certified bound is about twice the true term. That is the price of the
bound (the gain comparison is replaced by a weight, and the partner discs are dropped); it is not an error.

- **By kind.** The simulation's split into IN, OUT and CUT is in check/logs/sim16_tables.txt. Every cell that
  the case table of the note marks as impossible is exactly 0 in the simulation.
- **By region.** The (x, rho) plane is cut into 4 x 4 regions. Per region and class: certified main <= simulated
  main, and certified rejection >= simulated rejection. 36 tests with data, 0 violations (same file).
- **Cell centres only.** With REJ_THIN=1 the program evaluates each cell at its centre. That is no bound, but it
  shows how much of the factor 2 comes from the cell width: ratios 1.35 to 2.15 on blocks 1/32. So most of the
  factor is in the method, not in the cells.

## 2. Points against the rule

Totals are one-sided: a term that is too small in one place can hide behind slack elsewhere. So the density is
also checked point by point.

- check/sim_points.py takes real conflicts (c, c') from a simulation: up to 120 per frame, class and kind, 1920
  in all. Each is moved to the nearest grid point of the program.
- check/mkprobe.py adds a probe to a copy of the program. The probe calls the program's own box routine at that
  single point and prints its three class values.
- check/truth.py computes the same quantity from the rule: the density of "c is a proposed corner of class Ej
  and c' is a proposed corner" at that configuration. It writes the event as a Boolean function of "this ball or
  lens is empty" (nearest neighbour and proposer conditions only), expands it by inclusion and exclusion, and
  integrates over the scale. Volumes of unions come from common random sample points. It knows nothing about
  frames, kinds or case tables.

The program's value must be at least the rule's value (it is an upper bound at a point).

| frame | class | pairs | program gives 0 | program below the rule | smallest ratio | median ratio |
|---|---|---|---|---|---|---|
| v to a | E1 | 599 | 0 | 0 | 0.992 | 1.021 |
| v to a | E2 | 443 | 0 | 0 | 1.001 | 1.151 |
| v to a | E3 | 214 | 0 | 0 | 1.002 | 1.042 |
| a to v | E1 | 388 | 0 | 0 | 0.991 | 1.016 |
| a to v | E2 | 600 | 0 | 0 | 0.996 | 1.330 |
| a to v | E3 | 195 | 0 | 0 | 1.000 | 1.041 |
| v to b | E1 | 360 | 0 | 0 | 0.991 | 1.016 |
| v to b | E2 | 210 | 0 | 0 | 0.996 | 1.034 |
| b to v | E1 | 240 | 0 | 0 | 0.993 | 1.006 |
| b to v | E2 | 239 | 0 | 0 | 0.996 | 1.038 |
| b to v | E3 | 120 | 0 | 0 | 1.055 | 1.298 |

- 3608 pairs (point, class) where the rule gives a positive density. The program is never 0 there and never
  below the rule beyond the noise of the comparison.
- "Below the rule" means below 0.99 of the rule's value after up to three looks (100,000, then 1,000,000, then
  8,000,000 sample points). The rule's value is a Monte Carlo number: at the points with the lowest ratios,
  four more runs of 4,000,000 points each give ratios 0.998 to 1.13 with a relative error of 0.05 % to 4 %
  (check/logs/pointwise_noise.txt). Ratios of 0.99 are inside that noise.
- The median ratio is 1.02 to 1.33: at a point, the program's density is close to the true one.

**What this test does not cover:** the gain weight (which gain table a frame uses). That part is covered by the
totals of section 1 only.

## 3. Deliberately wrong versions

check/mutate.py writes 16 wrong copies of rej3s.c, each with one change. Each is run like the correct
program (totals at cell centres on blocks 1/16, and the probe at the 1920 points).

- "Totals" = number of the 12 frame and class entries that fall below the simulation (correct program: 0).
- "Points" = pairs where the program gives 0 although the rule is positive, and pairs below 0.9 of the rule in a
  single look of 100,000 sample points. The correct program has 0 and 5 in this quick mode (the 5 are noise and
  disappear in the full comparison of section 2).

| | change | totals | points: zero | points: low | noticed |
|---|---|---|---|---|---|
| | correct program | 0 | 0 | 5 | |
| m00 | frame v to a: distances to v and a swapped | 0 | 0 | 83 | yes (points) |
| m01 | frame v to a: a and b swapped | 1 | 306 | 76 | yes |
| m02 | frame a to v: v and a swapped | 1 | 212 | 80 | yes |
| m03 | frame a to v: a and b swapped | 2 | 598 | 156 | yes |
| m04 | frame v to b: v and b swapped | 1 | 366 | 3 | yes |
| m05 | frame v to b: v and a swapped | 0 | 150 | 118 | yes (points) |
| m06 | frame b to v: v and a swapped | 0 | 0 | 33 | yes (points) |
| m07 | frame b to v: v and b swapped | 1 | 120 | 247 | yes |
| m08 | frame a to v: third point placed as seen from v | 0 | 259 | 5 | yes (points) |
| m09 | frame b to v: third point placed as seen from v | 0 | 193 | 5 | yes (points) |
| m10 | frames v to b, b to v: the other gain table | 4 | 127 | 3 | yes |
| m11 | frames v to a, a to v: the other gain table | 0 | 0 | 5 | no (see below) |
| m12 | OUT row at v placed in the frames with apex a and b | 0 | 0 | 295 | yes (points) |
| m13 | E3 OUT row at b placed in frame v to b | 1 | 120 | 5 | yes |
| m14 | E2 OUT row at a placed in frame v to a | 0 | 0 | 193 | yes (points) |
| m15 | E3 IN rows taken in frames v to b, b to v | 2 | 409 | 5 | yes |

Honest reading:

- **The totals alone notice only 8 of 16.** A swap of two roles in one frame often moves weight around without
  lowering the sum (m00, m05, m06). This is why the point test was added.
- **The point test notices 15 of 16**, every swap of roles among them.
- **m11 is not noticed by any "too small" test.** It makes the bound larger (entries 5 to 10 times the simulation
  instead of 1.4 to 2), so it is an error on the safe side. An error in the gain table in the other direction is
  noticed by the totals (m10).

## 4. Rerun

    python3 check/sim_frames.py 2000000 SEED sim_SEED.npz            # 16 seeds, about 6 minutes each
    python3 check/agg.py R.txt sim_*.npz                             # R.txt = block file written by rej3s
    python3 check/cmp_frames.py label R.log R.txt sim_*.npz
    python3 check/sim_points.py 400000 77 120 > points.txt
    python3 check/truth.py snap points.txt probes.txt probe_main.txt
    python3 check/mkprobe.py rej3s.c probe.c                    # compile like rej3s.c, with -DNTS=16
    PROBE_FILE=probes.txt REJ_THIN=1 ./probe probe_main.txt 2048 1e-8 0.03 0.03125 0.002 > probe.out
    python3 check/truth.py cmp probes.txt probe.out 100000 cache.txt
    python3 check/mutate.py rej3s.c wrong/                      # the 16 wrong versions

Needs numpy. The probe points used here are in check/logs/probes.txt.
