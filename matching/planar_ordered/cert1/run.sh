#!/bin/bash
# run.sh TAG HDEN3 HDEN2 N1 HDEN1 [NSLICES=64]: all slices of width 1/(2 NSLICES); one line per term and slice in run/TAG.txt; can be restarted
# (a term counts as done only on a whole line: value= and time= present)
TAG=$1; H3=$2; H2=$3; N1=$4; H1=$5; NS=${6:-64}; XD=$((2*NS)); mkdir -p run; F=run/$TAG.txt; touch $F
for ((j=NS-1;j>=0;j--)); do
  for term in up3 lo2 up1 w; do
    case $term in up3) key="C_hi slice $j $((j+1)) $XD "; cmd="./c113a up3 $j $((j+1)) $XD $H3 3 2 4";;
                  lo2) key="B_lo slice $j $((j+1)) $XD "; cmd="./c113a lo2 $j $((j+1)) $XD $H2 3 1 4";;
                  up1) key="A_hi slice $j $((j+1)) $XD "; cmd="./c113a up1 $j $((j+1)) $XD $N1 $H1 3";;
                  w)   key="W_lo slice $j $((j+1)) $XD "; cmd="./c113a w $j $((j+1)) $XD 1024";; esac
    [ -s $F ] && [ -n "$(tail -c1 $F)" ] && echo >> $F            # never join a cut line with the next one
    grep -Eq "^${key}.* value=[-0-9.e+]+ time=[0-9.]+( \(.*\))?\$" $F || { $cmd > run/.tmp_$TAG 2> run/.err_$TAG && cat run/.tmp_$TAG >> $F || { echo "FAILED: $cmd" >> $F; cat run/.err_$TAG >> $F; }; }
  done
done
echo done > run/$TAG.done
