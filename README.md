# Comparisons Are Not Enough: code and data

Code, raw measurements and figures for the article
"Comparisons Are Not Enough: Cache-Aware Evaluation of Binomial and Binary Heaps for Sorting and Top-k Selection" by Hesham Abusaimeh.
All measurements were made in December 2026 on one virtual machine (Intel Xeon 2.10 GHz, 4 vCPUs, GCC 13.3.0).

## Contents

- `code/sorts.hpp`, `sorts_ext.hpp`: the sorting algorithms. Compile with `-DCOUNT` for operation counters and `-DSTRKEY` for string keys.
- `code/bench2.cpp`: driver for paired timing (`pair`), counting (`count`), single runs for Cachegrind (`one`) and memory latency (`lat`).
- `code/verify_theorems.cpp`: checks the best, worst and average comparison counts of Section V, including exhaustive enumeration for n <= 9.
- `code/topk2.cpp`, `build_topk.sh`: top-k selection, built against a FAISS v1.16.1 source checkout.
- `code/real_vec.py`, `real_logits.py`: derive the score files from the GloVe Twitter vectors (glove-twitter-100) and from GPT-2 small with texts of the Brown corpus. The inputs must be downloaded from their publishers.
- `code/run_*.sh`: the experiment scripts. Results are written to `code/res/`, the directory published here as `data/`.
- `code/cg2.py`, `stats.py`, `tables.py`, `figs.py`: summaries, paired bootstrap intervals, tables and figures.
- `data/`: raw results. `data/cg/` holds the Cachegrind outputs.
- `figures/`: the figures of the article.

## Reproduce

    cd code
    ./build.sh && ./verify_theorems
    mkdir -p res
    ./run_sort.sh && ./run_sim.sh && ./run_counts.sh
    python3 cg2.py > res/cg_summary.csv
    ./build_topk.sh /path/to/faiss-1.16.1 && ./run_topk2.sh
    python3 figs.py res ../figures && python3 tables.py res

The timing scripts pin the benchmark to core 2. Nothing else should run at the same time.

## Data columns

`time_*.csv`: algorithm, distribution, n, repetition, position within the randomised block, total, construction and extraction time in seconds. Rows with the same distribution, n and repetition form one block and share one input.
`counts_*.csv`: key comparisons (`cmp`), links and other counters. `topk_*.csv`: selection times. `topkc_*.csv`: comparisons and heap entries.
During parts of session 1, simulations, counting runs and the preparation of figures used other cores of the machine. `time_random_s2.csv` was recorded with nothing else running.

## Licence

Code: MIT (see `LICENSE`). Data and figures: CC BY 4.0.
