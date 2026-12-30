#!/bin/bash
cd "$(dirname "$0")"; T="taskset -c 2"; G=../dl
$T ./t2 time vec 10000,100000,1000000 10,100,1000,10000 30 > res/topk_vec.csv
$T ./t2 time logit 32000,128256 10,50,100,1000 30 > res/topk_logit.csv
$T ./t2 time file:$G/glove_scores.f32:1183514:30 0 10,100,1000,10000 30 > res/topk_glove.csv
$T ./t2 time file:$G/gpt2_logits.f32:50257:30 0 10,50,100,1000 30 > res/topk_gpt2.csv
taskset -c 1 ./t2c count vec 10000,100000,1000000 10,100,1000,10000 5 > res/topkc_vec.csv &
taskset -c 0 ./t2c count logit 32000,128256 10,50,100,1000 5 > res/topkc_logit.csv &
taskset -c 3 ./t2c count file:$G/glove_scores.f32:1183514:30 0 10,100,1000,10000 30 > res/topkc_glove.csv &
$T ./t2c count file:$G/gpt2_logits.f32:50257:30 0 10,50,100,1000 30 > res/topkc_gpt2.csv
wait; echo done > res/topk.done
