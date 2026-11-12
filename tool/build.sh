#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
g++ -O3 -DNDEBUG -std=c++17 -fopenmp -march=native \
    "$script_dir/proalign.cpp" -o "$script_dir/proalign"
