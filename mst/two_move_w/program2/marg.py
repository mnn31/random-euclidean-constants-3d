# Margin test for c2nd.c: writes c2m.c, a copy in which every fixed rounding margin of the plain double code
# (the literals between 1e-16 and 1e-12, 63 places) is multiplied by MSC.  Build twice and compare:
#   python3 marg.py
#   gcc -O2 -fopenmp -ffp-contract=off -DMSC=1.0 -o c2m1 c2m.c -lm
#   gcc -O2 -fopenmp -ffp-contract=off -DMSC=1000.0 -o c2m1000 c2m.c -lm
#   ./c2m1 16; ./c2m1000 16; RULE=W ./c2m1 16; RULE=W ./c2m1000 16
# If margins a thousand times larger move the result only in the tenth digit, rounding errors a thousand times
# smaller than the margins cannot matter.
import re
out = []; n = 0
for line in open('c2nd.c').read().split('\n'):
    if 'TAU73' in line and 'static const' in line:      # tails of the incomplete gamma function: not rounding margins
        out.append(line); continue
    new, k = re.subn(r'(?<![\w.])(\d+(?:\.\d+)?e-1[2-6])(?!\d)', r'(\1*MSC)', line); n += k; out.append(new)
open('c2m.c', 'w').write('\n'.join(out)); print(n, 'margins scaled')
