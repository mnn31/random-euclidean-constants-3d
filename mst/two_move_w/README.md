# Rule W for the second searched point: beta_MST(3) <= 0.6621691

Computer-assisted, not peer reviewed. The rule is in NOTE.md. It changes one choice in the two-move search of
../NOTE.md (section 4b) and ../two_move_c/: the second point is the leftmost point of the right half of B(0) u B(q)
to the right of q, not only of the part of B(q) outside B(0). PROOF_D.md gives the second-order cell bounds that
the two finer programs use.

| | before (../two_move_c/) | rule W, first-order cells | rule W, second-order cells |
|---|---|---|---|
| certified gain | 0.0061942472 | 0.0087082454 | 0.0099469842 |
| beta_MST(3) <= | 0.6659218 | 0.6634078 | **0.6621691** |

beta_MST(3) <= 0.6721159872 - Gain_W (../NOTE.md, section 4). The stated gain 0.0099469842 is the weaker of two
separately written second-order programs: program 2 gives 0.0099518730 (cell side 3/128), program 4 gives
0.0099469842 (h = 1/32). Program 4 was written from NOTE.md and PROOF_D.md only, without opening program 2. The
first release of this folder stated the first-order value 0.6634078 of program 1.

## Files

| file | what it is |
|---|---|
| NOTE.md | the rule, proofs, cell bounds, values |
| PROOF_D.md | the lemmas behind the second-order cells of programs 2 and 4 |
| program1/ | tm_certW.c (C, OpenMP), headers, self-test, logs, CHECK.md (values, rerun, tests with deliberate errors) |
| program2/ | c2nd.c (C, OpenMP), header, tests, logs/, CHECK.md; c2nd_v1.c is the version that made the two finest runs |
| program3/ | two_move_W.c with headers and logs: a third, coarser program (gain >= 0.0078173); not used for the stated value |
| program4/ | c2w.c (C, OpenMP), its own interval header, tests with 25 deliberate errors (run_tests.sh, logs/), CHECK.md; the program of the stated value |
| SHA256SUMS | checksums |

Comments in the sources call the proof texts PROOF_W.md (here NOTE.md) and PROOF_C.md (here ../two_move_c/NOTE.md).

## Rerun of the stated value

    cd program4
    gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp -o c2w c2w.c -lm
    NPJ=32 NT3S=12 NT3Y=20 LTOL=3e-14 ./c2w 1 5 3          # 30 to 60 min on 4 cores; logs/h32.log

    cd ../program2
    gcc -O2 -fopenmp -ffp-contract=off -o c2nd c2nd.c -lm
    H=3/128 RULE=W CK=ckW43.txt ./c2nd 43                   # 43 min on 4 cores, about 4 GB; logs/runW43.txt

The first-order value of program 1:

    cd ../program1
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o tm_certW tm_certW.c -lm
    RULE=W CQ=32 C2=64 NYS=128 ./tm_certW 128 128 2 3        # 77 min on 4 threads
