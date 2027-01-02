#!/bin/bash
# one step for every box: the fast program against the slow plain one, on random sets
export TABFILE=tab24.bin NCH=24 THREADS=1
W=$1; PHI=$2; N=$3
for b in $(seq 0 23); do
  ./second_space space_v2.txt $W onebox $PHI $b ob_${W}_$b.tmp > /dev/null
  python3 slow_space.py space_v2.txt $W tab24.bin consts.txt onebox $PHI $b ob_${W}_$b.tmp $N | tail -1
  rm -f ob_${W}_$b.tmp
done
echo END
