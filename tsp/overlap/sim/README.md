# sim/ (float only, not part of the proof)

ovl.py: simulation on a torus (numpy, scipy). It fitted the table (linear programme on one sample, value read on
another sample) and gives the float sizes quoted in PROOF.md section 11: first two terms 0.66039, total with the
lens rule and the class rule of PROOF.md section 6 (`CR=Q1`, column M2 of the script) 0.66994, with true classes
0.67090, with the family E and the same class rule 0.66956 (one million points, sample noise about 0.0003).

    CR=Q1 python3 ovl.py 1000000 K20 ../table_K20_ov.txt          # columns M2 and E2 of the output
