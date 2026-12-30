"""Summary of the simulation runs of sim2d.py (one JSON line per run).  usage: ana.py sim2d_all.out"""
import json, sys, numpy as np
R = [json.loads(l) for l in open(sys.argv[1])]
def ms(v): v = np.array(v); return v.mean(), v.std(ddof=1)/np.sqrt(len(v))
print("%d runs of %d points" % (len(R), R[0]['n']))
for k, name in (('m0', 'integral of g'), ('m1', 'integral of m_1'), ('m2', 'integral of m_2'), ('m3', 'integral of m_3'), ('blossoms', 'blossoms, exact potentials')):
    print("%-48s %.7f +- %.7f" % ((name,) + ms([r[k] for r in R])))
print("%-48s %.7f +- %.7f" % (("g - m_1",) + ms([r['m0'] - r['m1'] for r in R])))
print("%-48s %.7f +- %.7f" % (("m_2 - m_3",) + ms([r['m2'] - r['m3'] for r in R])))
print("%-48s %.7f +- %.7f" % (("1/4 + g - m_1 + m_2 - m_3",) + ms([0.25 + r['m0'] - r['m1'] + r['m2'] - r['m3'] for r in R])))
print("%-48s %.7f +- %.7f" % (("mean of the exact y, with E r/2 = 1/4",) + ms([r['Ey'] - r['Er2'] + 0.25 for r in R])))
print("violations of Lemma 6.1 (integrated): %d; points in two clusters: %d; largest |y - layer formula|: %.1e" %
      (sum(r['lemma6_violations'] for r in R), sum(r['points_in_two_clusters'] for r in R), max(r['y_minus_layer'] for r in R)))
