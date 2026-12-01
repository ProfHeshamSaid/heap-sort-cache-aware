#!/bin/bash
set -e
cd "$(dirname "$0")"
ORIG=5,10,50,100,150,200,250,300,350,400,450,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000,15000,20000,25000,30000,35000,40000,45000,50000
BIG=100000,1000000,4000000
echo "start counts $(date)"
taskset -c 1 ./bench_c count $ORIG,$BIG 5 > results/counts_int.csv
taskset -c 1 ./bench_sc count 1000,10000,100000,1000000 3 > results/counts_str.csv
echo "start time int $(date)"
SZ=1000,3000,10000,30000,100000,300000,1000000,3000000
taskset -c 2 ./bench_t time all all $SZ 7 > results/time_int.csv
taskset -c 2 ./bench_t time all random 10000000 5 > results/time_int_1e7.csv
echo "start time str $(date)"
taskset -c 2 ./bench_s time all random 1000,3000,10000,30000,100000,300000,1000000 7 > results/time_str.csv
echo "start mem $(date)"
echo "algo,dist,n,rss_before_kb,rss_after_kb" > results/mem.csv
for n in 1000000 10000000; do for a in BHS-M BHS-P BHS-F HS-C HS-BU STD; do
  ./bench_t one $a random $n 1 >> results/mem.csv; done; done
echo "start cachegrind $(date)"
echo "algo,n,out" > results/cg_index.csv
for n in 100000 1000000; do for a in NONE BHS-M BHS-P BHS-F HS-C HS-BU STD; do
  valgrind --tool=cachegrind --cache-sim=yes --D1=49152,12,64 --I1=32768,8,64 --LL=2097152,16,64 --cachegrind-out-file=results/cg_${a}_${n}.out ./bench_v one $a random $n 1 > /dev/null 2> results/cg_${a}_${n}.txt
done; done
echo "done $(date)"
