#!/bin/bash
# timing campaign: randomised blocks, one core, nothing else running
cd "$(dirname "$0")"; T="taskset -c 2"
S=1000,3000,10000,30000,100000,300000,1000000
date > res/sort.log
$T ./b2 lat > res/lat.csv
$T ./b2 pair all random $S 30 > res/time_random_s1.csv
$T ./b2 pair all ascending,descending,fewunique,nearlysorted,allequal $S 30 > res/time_other.csv
$T ./b2s pair BHS-M,BHS-P,BHS-F,BHS-C,PHS,HS-C,HS-BU,HS-4,WHS,STD random $S 30 > res/time_str.csv
$T ./b2 pair all random 3000000 15 > res/time_random_3e6.csv
$T ./b2 pair BHS-M,BHS-P,BHS-F,BHS-C,PHS,HS-C,HS-BU,HS-4,WHS,STD random 10000000 10 > res/time_random_1e7.csv
$T ./b2 pair all random 1000000 30 > res/time_random_s2.csv
date >> res/sort.log; echo done >> res/sort.log
