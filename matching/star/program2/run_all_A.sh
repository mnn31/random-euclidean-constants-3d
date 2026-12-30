#!/bin/bash
# Level A: every term once, in a row (each step goes on where it stopped). About 1.5 hours on 4 processors.
cd "$(dirname "$0")" || exit 1
./run_cert2.sh i1 8 1024
./run_cert2.sh i3 8 4 32 32 64 4
./run_cert2.sh i2 8 128 14 0 4
./run_cert2.sh c2 8 8 10 128 4
./run_cert2.sh jj 9 12 16 4
./cert2 sum run/I1_k8_nsub1024.txt run/I2_k8_sx128_ks14_nu0.txt run/C2_k8_sx8_ks10_nu128.txt run/I3_k8_r4_nu32_nv32_M64.txt run/J_ks9_kt12_nu16.txt | tee run/SUM_A.txt
