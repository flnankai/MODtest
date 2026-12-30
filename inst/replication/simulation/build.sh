#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
gcc -O3 -ffast-math -fPIC -shared -o helmert.so helmert.c -lm
cd regression_tests
g++ -O3 -std=c++17 -fPIC -shared edge.cpp -o libedge.so
g++ -std=c++17 -O3 -march=native -fno-math-errno -shared -fPIC mwm.cpp -o mwm.so
g++ -O3 -std=c++17 -fPIC -shared -march=native -ffp-contract=fast -o cluster.so cluster.cpp
if [ "${1:-}" = "--optimized" ]; then
    lib=$(python3 -B -c "import scipy,glob,os;print(glob.glob(os.path.dirname(scipy.__file__)+'/../scipy.libs/*openblas*.so')[0])")
    g++ -O3 -march=native -ffast-math -mprefer-vector-width=512 -fPIC -shared precise.cpp "$lib" -o precise.so
fi
