#!/bin/bash
# unpack.sh: unpacks the lines of the two programs for K (lines_K1.tar.xz into ord1/run/, lines_K2.tar.xz into
# ord2/out*/) and checks every unpacked file against LINES.sha256. Needs tar with xz.
set -eo pipefail; cd "$(dirname "$0")"
n=0
for a in lines_K1.tar.xz lines_K2.tar.xz; do if [ -f $a ]; then tar -xJf $a; n=$((n+1)); fi; done
if [ $n -eq 0 ]; then echo "no archive of lines in this folder"; exit 0; fi
sha256sum --quiet -c LINES.sha256
echo "lines of the runs for K: unpacked, $(wc -l < LINES.sha256) files, all as in LINES.sha256"
