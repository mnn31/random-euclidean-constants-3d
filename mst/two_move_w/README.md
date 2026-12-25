# Rule W for the second searched point: beta_MST(3) <= 0.6634078

Computer-assisted, not peer reviewed. The text is NOTE.md. It changes one choice in the two-move search of ../NOTE.md
(section 4b) and ../two_move_c/: the second point is the leftmost point of the right half of B(0) u B(q) to the right
of q, not only of the part of B(q) outside B(0).

| | before (../two_move_c/) | here |
|---|---|---|
| certified gain | 0.0061942472 | 0.0087082454 |
| beta_MST(3) <= | 0.6659218 | **0.6634078** |

Two programs were written separately; the weaker value is stated (program 1: 0.0087082454, program 2: 0.0099518730).

## Files

| file | what it is |
|---|---|
| NOTE.md | the rule, proofs, cell bounds, values |
| PROOF_D.md | the lemmas behind the second-order cells of program 2 |
| program1/ | tm_certW.c (C, OpenMP), headers, self-test, logs, CHECK.md (values, rerun, tests with deliberate errors) |
| program2/ | c2nd.c (C, OpenMP), header, tests, logs/, CHECK.md; c2nd_v1.c is the version that made the two finest runs |
| program3/ | two_move_W.c with headers and logs: a third, coarser program (gain >= 0.0078173); not used for the stated value |
| SHA256SUMS | checksums |

Comments in the sources call the proof texts PROOF_W.md (here NOTE.md) and PROOF_C.md (here ../two_move_c/NOTE.md).

## Rerun of the stated value

    cd program1
    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o tm_certW tm_certW.c -lm
    RULE=W CQ=32 C2=64 NYS=128 ./tm_certW 128 128 2 3        # 77 min on 4 threads

    cd ../program2
    gcc -O2 -fopenmp -ffp-contract=off -o c2nd c2nd.c -lm
    RULE=W ./c2nd 32                                         # about 15 min on 4 cores
