#!/usr/bin/env python3
"""test_sum.py: sum.py must refuse damaged copies of run/full.txt and run/J.txt, and run_fineC.sh must make a cut line again.
Uses the kept files run/full.txt and run/J.txt as they are (they are not changed) and temporary copies."""
import subprocess, sys, os, tempfile, stat
here = os.path.dirname(os.path.abspath(__file__))
F = open(os.path.join(here, 'run', 'full.txt'), newline='').read().splitlines(keepends=True); J = open(os.path.join(here, 'run', 'J.txt'), newline='').read()
def idx(start): return [i for i, l in enumerate(F) if l.startswith(start)][0]
def run(lines, jtext):
    d = tempfile.mkdtemp(); a = os.path.join(d, 'full.txt'); b = os.path.join(d, 'J.txt')
    open(a, 'w', newline='').write(''.join(lines)); open(b, 'w', newline='').write(jtext)
    r = subprocess.run([sys.executable, os.path.join(here, 'sum.py'), a, b], capture_output=True, text=True)
    os.unlink(a); os.unlink(b); os.rmdir(d); return r.returncode, r.stdout + r.stderr
def cut(start, upto):
    i = idx(start); l = F[i]; return F[:i] + [l[:l.index(upto) + len(upto)] + '\n'] + F[i + 1:]
iA = idx('A_hi slice 40 41 128 '); iB = idx('B_lo slice 80 81 256 ')
cases = [('the kept files', F, J, True),
         ('A line of slice 40 cut to value=0.000', cut('A_hi slice 40 41 128 ', 'value=0.000'), J, False),
         ('B line cut to one digit and a point after value=', F[:iB] + [F[iB][:F[iB].index('value=') + 8] + '\n'] + F[iB + 1:], J, False),
         ('B line cut inside its value and joined with the next', F[:iB] + [F[iB][:F[iB].index('value=') + 10] + F[iB + 1]] + F[iB + 2:], J, False),
         ('A line cut inside time= and joined with the next', F[:iA] + [F[iA][:-3] + F[iA + 1]] + F[iA + 2:], J, False),
         ('last line without its line end', F[:-1] + [F[-1][:-1]], J, False),
         ('value= replaced by nan', F[:iA] + [F[iA].replace('value=0', 'value=nan0', 1)] + F[iA + 1:], J, False),
         ('the J line cut inside its value', F, J[:J.index('value=') + 12] + '\n', False),
         ('the J line without time=', F, J[:J.index(' time=')] + '\n', False),
         ('a note of a failed command between the lines', F[:5] + ['FAILED: ./c113a up3 1 2 128 36 3 2 4\n'] + F[5:], J, True)]
bad = 0
for name, lines, jt, good in cases:
    rc, out = run(lines, jt); ok = (rc == 0 and 'lower bound of beta: 0.2774882978' in out) if good else (rc != 0 and 'lower bound' not in out)
    print('%-56s %s%s' % (name, 'accepted, 0.2774882978' if rc == 0 and 'lower bound of beta: 0.2774882978' in out else ('accepted' if rc == 0 else 'refused'), '' if ok else '   <-- WRONG')); bad += not ok
# the run script: a file with one whole line and one cut line; a stand-in for the program prints a whole line
d = tempfile.mkdtemp(); fake = os.path.join(d, 'fake.sh'); out = os.path.join(d, 'o')
open(fake, 'w').write('#!/bin/bash\necho "C_hi slice $2 $3 $4 HDEN=$5 GROW=3 M=2 MX=4 cells=1 boxes=1 unions=1 retries=0 value=1.5e-05 time=0.1 (cells 0.0, pairs 0.0)"\n')
os.chmod(fake, os.stat(fake).st_mode | stat.S_IEXEC)
open(out + '.txt', 'w').write('C_hi slice 63 64 128 HDEN=48 GROW=3 M=2 MX=4 cells=1 boxes=1 unions=1 retries=0 value=1.5e-05 time=0.1 (cells 0.0, pairs 0.0)\nC_hi slice 62 63 128 HDEN=48 GROW=3 M=2 MX=4 cells=1 boxes=1 unions=1 retries=0 value=1.5')
subprocess.run(['bash', os.path.join(here, 'run_fineC.sh'), fake, out, '48'], capture_output=True)
L = open(out + '.txt').read().split('\n'); n63 = sum(1 for l in L if l.startswith('C_hi slice 63 64 128 ')); n62 = [l for l in L if l.startswith('C_hi slice 62 63 128 ')]
ok = n63 == 1 and len(n62) == 2 and n62[0].endswith('value=1.5') and n62[1].endswith('pairs 0.0)') and len([l for l in L if l]) == 65
print('%-56s %s' % ('run_fineC.sh on a file that ends inside a line', 'whole line kept once, cut line closed and made again, 64 slices' if ok else 'WRONG')); bad += not ok
rc = subprocess.run([sys.executable, os.path.join(here, 'sum.py'), out + '.txt'], capture_output=True, text=True).returncode
print('%-56s %s' % ('sum.py on that file (the cut line is still in it)', 'refused' if rc != 0 else 'accepted   <-- WRONG')); bad += rc == 0
for f in os.listdir(d): os.unlink(os.path.join(d, f))
os.rmdir(d)
print('test_sum: %d wrong' % bad); sys.exit(1 if bad else 0)
