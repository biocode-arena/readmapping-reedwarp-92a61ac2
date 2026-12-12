#!/bin/sh
set -eu
cd "$(dirname "$0")"
exec g++ -std=c++17 -march=native -O3 -DNDEBUG -fopenmp -pthread -Wall -Wextra main.cpp -o reedwarp -l:libz.so.1
