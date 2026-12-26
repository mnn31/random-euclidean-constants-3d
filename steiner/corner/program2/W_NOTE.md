# W_NOTE.md: where the comments of corner_rej2w.c point to

The comments of corner_rej2w.c cite "W_NOTE.md". That text is now part of the proof note of this folder
(../NOTE.md, section 9). The source file is kept byte for byte as it was run, so its comments still use the old
name. The references are:

| in the comments | in ../NOTE.md |
|---|---|
| W_NOTE.md, the identity \|U u D0\| = \|U\| + \|D0\| - \|D0 n U1\| - \|D0 n U2\| + \|D0 n U1 n U2\| | 9.2, Lemma 1 |
| W_NOTE.md: the ball D0 = B(q + s d, s), s = L_lo r0 | 9.5, steps 1 to 3 |
| the coordinates (o_u, o_w) of o - q ("W_NOTE.md, section 3" in the comment) | 9.5, step 4 |
| W_NOTE.md, (W1) | 9.5, IN rows |
| W_NOTE.md, (W2) | 9.5, OUT rows |
| (W3) | 9.5, CUT rows |
| W_NOTE.md, section 4: lower bound of a triple intersection of balls | 9.6 |
| the float self-test of W | CHECK_W.md, section 4 |

The head comment of corner_rej2w.c was not brought up to date either:

- Its build and run lines name corner_rej2. The lines for this file are in ../README.md ("Rerun").
- The sentence "It bounds s >= ..." stands at the end of the line on the options; it belongs to the paragraph
  above it.
- Options that the comment does not list: INH=0 (a triple term for every box; the default takes the triple terms
  of the IN rows from the parent box where that is enough), FMASK and KMASK (frames and classes to compute; any
  value other than 15 makes the run "NOT A CERTIFICATE"), SELFN, SELFWS, SELFRD, SELFINH (float self-test,
  CHECK_W.md section 4).
- NB must be even and N and NF multiples of NB; the program does not test this (../README.md).
