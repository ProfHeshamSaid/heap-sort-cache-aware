#!/bin/bash
# timing build (also used by Cachegrind), counting builds, and the check of the theorems
O="-std=c++17 -O2 -march=x86-64-v2"
g++ $O -o b2 bench2.cpp
g++ $O -DCOUNT -o b2c bench2.cpp
g++ $O -DSTRKEY -o b2s bench2.cpp
g++ $O -DSTRKEY -DCOUNT -o b2sc bench2.cpp
g++ $O -DCOUNT -o verify_theorems verify_theorems.cpp
