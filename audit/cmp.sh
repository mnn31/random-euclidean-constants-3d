#!/bin/bash
# build each C certificate twice (-O2 as in the README, and -O0) and run both at a small grid
# S: a copy of the release folder in which every printf format %.Nf / %.Ne / %.Ng is changed to %.17g:
#   cp -r release src; find src -name "*.c" | xargs sed -i -E 's/%\.[0-9]+[fge]/%.17g/g'
S=${S:-$PWD/src}; O=${O:-$PWD/out}; B=${B:-$PWD/bin}; mkdir -p $O $B
COM="-frounding-math -ffp-contract=off -fno-fast-math"
job(){ n=$1; d=$2; src=$3; inc=$4; omp=$5; shift 5; args="$*"
  for opt in O2 O0; do ( cd $S/$d && gcc -$opt $omp $COM $inc -o $B/$n.$opt $src -lm && \
    eval OMP_NUM_THREADS=1 $B/$n.$opt $args 2>&1 | grep -v -i "time\|wall\|[0-9]s)" > $O/$n.$opt.txt ); done
  if cmp -s $O/$n.O2.txt $O/$n.O0.txt; then echo "$n: identical ($(wc -l < $O/$n.O2.txt) lines)"; else echo "$n: DIFFER"; diff $O/$n.O2.txt $O/$n.O0.txt | head -6; fi; }
job test_exp mst/interval test_exp.c "" ""
job d3cert_lower mst/interval d3cert.c "" -fopenmp lower 12 256
job d3cert_upper mst/interval d3cert.c "" -fopenmp upper 10 64 128 12
job lower3 mst/lower2 lower3.c -I../interval -fopenmp 100 100 128 40 40 0.875
job s2 mst/lower2 s2.c -I../interval -fopenmp 30 30 50 30 16 64
job two_move_rel mst/two_move two_move_rel.c -I../interval -fopenmp 32 32 16 16 32
job l3chk mst/lower2/check l3chk.c "" -fopenmp 200 200 256 32 32 64 4096
job s2chk mst/lower2/check s2chk.c "" -fopenmp 40 40 80 80 32 256
job tm_cert mst/two_move/check tm_cert.c "" -fopenmp 32 32 2 0
job r1cert3 steiner/interval r1cert3.c "" -fopenmp 16 16 16
job rej_final steiner/ball rej_final.c "" "" 32 16 0.0500001 5 0 4 0 2
job mm3cert matching/program2 mm3cert.c "" -fopenmp 10 2000
job tsp3_cert tsp/program2/blocks tsp3_cert.c "" -fopenmp 155 100 5 8 6 8 "'3/20,2/5,4/5,8/5'"
job tsp5_cert tsp/program2/blocks tsp5_cert.c "" -fopenmp 5 8 5 4 8 6 8 0.02 "'3/10,1'"
