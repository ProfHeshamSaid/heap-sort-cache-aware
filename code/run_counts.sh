#!/bin/bash
cd "$(dirname "$0")"
taskset -c 0,1 ./b2c count BHS-M,BHS-P,BHS-F,BHS-C,PHS,HS-C,HS-BU,HS-4,WHS,STD all 100,300,1000,3000,10000,30000,100000,300000,1000000,3000000 5 > res/counts_int.csv
taskset -c 0,1 ./b2sc count BHS-F,PHS,HS-C,HS-BU,HS-4,WHS,STD random 1000,10000,100000,1000000 5 > res/counts_str.csv
echo done > res/counts.done
