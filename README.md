# Comparisons Are Not Enough: Cache-Aware Evaluation of Binomial and Binary Heaps

Source code, benchmark scripts and raw measurements for the article
"Comparisons Are Not Enough: Cache-Aware Evaluation of Binomial and Binary Heaps
for Sorting and AI Top-k Retrieval" (H. Abusaimeh, submitted to IEEE Access).

## Contents

| Folder | What it holds |
|---|---|
| `code/` | C++17 implementations of binomial heap sort (BHS) and binary heap sort, the top-k selection benchmark, run scripts and plotting scripts |
| `data/` | Raw CSV measurements used for every table and figure in the paper |
| `figures/` | The figures as they appear in the paper |

## Building

    cd code
    g++ -O2 -march=native -std=c++17 -o bench_t bench.cpp              # timing
    g++ -O2 -std=c++17 -DCOUNT -o bench_c bench.cpp                     # comparison counts
    g++ -O2 -march=native -std=c++17 -DSTRKEY -o bench_s bench.cpp      # string keys, timing
    g++ -O2 -std=c++17 -DSTRKEY -DCOUNT -o bench_sc bench.cpp           # string keys, counts
    g++ -O2 -march=x86-64-v2 -std=c++17 -o bench_v bench.cpp            # portable build for Cachegrind
    g++ -O2 -march=native -std=c++17 -o topk_t topk.cpp                 # top-k timing
    g++ -O2 -std=c++17 -DCOUNT -o topk_c topk.cpp                       # top-k counts

## Running

    mkdir -p results
    ./run_all.sh      # sorting experiments (counts, timing, memory, Cachegrind)
    ./run_topk.sh     # top-k retrieval experiments

Figures: `python3 plots.py results <outdir>`, `python3 fig_heap.py`, `python3 fig_topk.py`.
Cache summary: `python3 cg_parse.py results`. Python scripts need numpy, pandas and matplotlib;
the Cachegrind runs need Valgrind.

## Data files

- `counts_int.csv`, `counts_str.csv`: key comparisons per algorithm, distribution and size
- `time_int*.csv`, `time_str*.csv`: wall-clock times (and summaries)
- `mem.csv`: resident memory before and after sorting
- `cg_index.csv`, `cg_summary.csv`: Cachegrind cache-miss results
- `control_PF.csv`: control experiment for the P/F variants
- `topk_*.csv`: top-k retrieval counts and times for vector and logit workloads

## License

Code: MIT License. Data and figures: CC BY 4.0.
