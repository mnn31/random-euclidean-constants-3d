#!/bin/sh
# Build and run the second program.   sh run2.sh TABLE PLAN WORKDIR
# WORKDIR gets the binary, the progress file (progress.txt, read again after a stop) and the output (out.txt).
# The head of out.txt has the sums of the sources, of the table and of the plan.
set -e
TABLE=$1; PLAN=$2; W=$3; HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$W"
gcc -O2 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp "$HERE/ovl2.c" -o "$W/ovl2" -lm
{ echo "# sha256 of the sources, the table and the plan:"; (cd "$HERE" && sha256sum ovl2.c geom.h iv.h ivx.h); sha256sum "$TABLE" "$PLAN" | sed -e 's|  .*/|  |'; echo "# gcc: $(gcc --version | head -1)"; } >> "$W/out.txt"
"$W/ovl2" "$TABLE" RUN 1 "$PLAN" "$W/progress.txt" >> "$W/out.txt" 2>&1
