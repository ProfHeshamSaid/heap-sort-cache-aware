#!/bin/bash
cd "$(dirname "$0")"
taskset -c 1 ./topk_c count vec 10000,100000,1000000 10,100,1000,10000 3 > results/topk_count_vec.csv
taskset -c 1 ./topk_c count logit 32000,128256 10,50,100,1000 3 > results/topk_count_logit.csv
taskset -c 2 ./topk_t time vec 10000,100000,1000000 10,100,1000,10000 7 > results/topk_time_vec.csv
taskset -c 2 ./topk_t time logit 32000,128256 10,50,100,1000 7 > results/topk_time_logit.csv
echo done > results/topk.done
