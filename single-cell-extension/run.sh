#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
data="$(realpath -m "${1:?input directory}")"
out="$(realpath -m "${2:-results}")"
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
bash download.sh "$data"
(cd "$data"; sha256sum -c "$(realpath "$OLDPWD/provenance/input-sha256.txt")")
python analyse.py "$data" "$out"
python cluster_check.py "$data" "$out"
python summarize.py "$out"
python figure5.py "$out"
