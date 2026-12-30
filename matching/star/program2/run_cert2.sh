#!/bin/bash
# Runs the parts of one term that are not yet in its result file (one line for each part, so a stopped run goes on).
#   ./run_cert2.sh i1 KX NSUB
#   ./run_cert2.sh i2 KX SX KS NU [PROCESSES]
#   ./run_cert2.sh c2 KX SX KS NU [PROCESSES]
#   ./run_cert2.sh i3 KX R NU NV M [PROCESSES]
#   ./run_cert2.sh jj KS KT NU [PROCESSES]
# Then:  ./cert2 sum run/I1_*.txt run/I2_*.txt run/C2_*.txt run/I3_*.txt run/J_*.txt   (one file for each term)
cd "$(dirname "$0")" || exit 1
[ -x ./cert2 ] && [ ./cert2 -nt cert2.c ] || gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -o cert2 cert2.c -lm || exit 1
mkdir -p run
mode=$1; shift
ncell(){ awk -v k="$1" 'BEGIN{v=0.32*2^k; n=int(v); if(n<v) n++; print n}'; }
case $mode in
  i1) f=run/I1_k$1_nsub$2.txt; ./cert2 i1 "$1" "$2" > "$f.tmp" && mv "$f.tmp" "$f"; tail -1 "$f"; exit;;
  i2) f=run/I2_k$1_sx$2_ks$3_nu$4.txt; n=$(ncell "$1"); args="i2 $1 $2 $3 $4"; tag="PART I2 sx$2_ks$3_nu$4 $1"; P=${5:-4};;
  c2) f=run/C2_k$1_sx$2_ks$3_nu$4.txt; n=$(ncell "$1"); args="c2 $1 $2 $3 $4"; tag="PART C2 sx$2_ks$3_nu$4 $1"; P=${5:-4};;
  i3) f=run/I3_k$1_r$2_nu$3_nv$4_M$5.txt; n=$(ncell "$1"); args="i3 $1 $2 $3 $4 $5"; tag="PART I3 r$2_nu$3_nv$4_M$5 $1"; P=${6:-4};;
  jj) f=run/J_ks$1_kt$2_nu$3.txt; n=$(( (1<<$1) + (1<<($1-1)) + (1<<($1-1)) )); args="jj $1 $2 $3"; tag="PART J ks$1_kt$2_nu$3 0"; P=${4:-4};;
  *) echo "mode?"; exit 1;;
esac
touch "$f"
# a line that is not whole (a run stopped in the middle of writing) is dropped, so that its part is run again
grep -E '^PART .* incons [0-9]+$' "$f" > "$f.tmp"; mv "$f.tmp" "$f"
for ((j=n-1;j>=0;j--)); do grep -q "^$tag $j " "$f" || echo "$j"; done |
  xargs -P "$P" -I{} sh -c "./cert2 $args {} \$(( {} + 1 )) >> $f" || echo "WARNING: at least one part ended with an error; the sum refuses any part line that does not end in: incons 0"
echo "$mode: $(grep -c '^PART' "$f") of $n parts in $f"
