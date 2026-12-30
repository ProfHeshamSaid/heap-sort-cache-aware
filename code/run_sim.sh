#!/bin/bash
# Cachegrind on the SAME binary that is timed (b2, -march=x86-64-v2). L1d 48 KiB/12-way.
# "LL" is set first to the 2 MiB L2 of the test machine, then to 32 MiB as a stand-in for a larger last level.
cd "$(dirname "$0")"; mkdir -p cg
job() { a=$1; d=$2; n=$3; ll=$4; w=$5; f=cg/$a.$d.$n.$ll.txt
  valgrind --tool=cachegrind --cache-sim=yes --branch-sim=yes --D1=49152,12,64 --I1=32768,8,64 --LL=$ll,$w,64 --cachegrind-out-file=/dev/null ./b2 one $a $d $n 1 > /dev/null 2> $f; }
export -f job
{ for a in NONE BHS-M BHS-P BHS-F BHS-C PHS HS-C HS-BU HS-4 WHS STD LOC-S LOC-R; do
  for c in "random 1000000" "random 100000" "random 30000" "ascending 30000" "ascending 1000000"; do echo $a $c 2097152 16; done
  echo $a random 1000000 33554432 16; done; } | taskset -c 0,1 xargs -P 2 -L 1 bash -c 'job "$@"' _
