#!/bin/bash
# Tests of c2w and its deliberate errors.  usage: run_tests.sh path/to/c2w  [HK=3]
# Every line "MUT n" must end with TEST FAILED, every line "MUT 0" with TEST PASSED.
B=${1:-./c2w}; HK=${2:-3}
one(){ # MUT TEST extra-env...
  m=$1; t=$2; shift 2
  r=$(env "$@" MUT=$m TEST=$t $B 1 $HK 2 2>/dev/null | grep -E "^TEST" | tr '\n' ' ')
  echo "MUT $m | $* | $r"
}
echo "== no error: all tests, h = 1/2^$HK"
one 0 1 NTEST=3000
one 0 1 NTEST=3000 NEAR=1
one 0 2 NTEST=20000
one 0 3 XD=3
one 0 4 NTEST=4000000
one 0 5 NTEST=1
echo "== deliberate errors, each with the test that must catch it"
one 1 1 NTEST=1500 NEAR=1
one 2 1 NTEST=1500 NEAR=1
for m in 3 4 5 6 7 8 9 10 11 14 15 16 17 23; do one $m 1 NTEST=1500; done
for m in 12 13; do one $m 2 NTEST=20000; done
for m in 18 19 20 24 25; do one $m 3 XD=3; done
one 21 5 NTEST=1
one 22 4 NTEST=4000000
