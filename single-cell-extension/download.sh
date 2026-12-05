#!/usr/bin/env bash
set -euo pipefail
dir="${1:?specify input directory}"
mkdir -p "$dir"
base='https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/305/E-MTAB-12305/Files'
for sample in T1 T2 T3 T4; do
  (
  for suffix in features.tsv.gz barcodes.tsv.gz matrix.mtx.gz; do
    name="${sample}${suffix}"
    if ! gzip -t "$dir/$name" 2>/dev/null; then
      for attempt in {1..12}; do
        curl -fLsS --max-time 90 -C - -o "$dir/$name" "$base/$name" || true
        if gzip -t "$dir/$name" 2>/dev/null; then break; fi
      done
    fi
    gzip -t "$dir/$name"
  done
  ) &
done
rc=0
for job in $(jobs -p); do wait "$job" || rc=1; done
exit "$rc"
