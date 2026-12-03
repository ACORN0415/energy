#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
toolkit=${CUDA_HOME:-/usr/local/cuda}
lib=${CUDA_LIBDIR:-"$toolkit/lib64"}
"$toolkit/bin/nvcc" -O3 -L"$lib" -arch="${CUDA_ARCH:-sm_86}" --fmad=false -o gpu-permutations gpu-permutations.cu
Rscript --vanilla gpu-input.R
for n in 256 512 1024; do
    ./gpu-permutations "gpu-$n-input.bin" "gpu-$n.csv" "gpu-$n-output.bin"
done
Rscript --vanilla gpu-check.R
