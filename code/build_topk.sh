#!/bin/bash
# builds the top-k benchmark against a FAISS v1.16.1 source checkout ($1)
F=$1; SRC="$F/faiss/utils/Heap.cpp $F/faiss/utils/partitioning.cpp $F/faiss/utils/simd_levels.cpp $F/faiss/utils/simd_impl/partitioning_avx2.cpp $F/faiss/impl/result_handler/ResultHandler.cpp $F/faiss/impl/result_handler/avx2.cpp $F/faiss/impl/FaissException.cpp $F/faiss/impl/AuxIndexStructures.cpp $F/faiss/impl/IDSelector.cpp"
g++ -std=c++17 -O2 -march=x86-64-v3 -I$F -DWITH_FAISS -DFINTEGER=int -DCOMPILE_SIMD_AVX2 -o t2 topk2.cpp $SRC
g++ -std=c++17 -O2 -DCOUNT -o t2c topk2.cpp
