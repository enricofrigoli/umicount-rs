#!/usr/bin/env bash
# Regenerate tests/data/expected with Python umite: every option set in
# tests/data/combos.tsv, on the name-sorted and on the unsorted fixture BAMs.
# Needs umite's `umicount` on PATH (e.g. pip install "umite @ git+https://github.com/enricofrigoli/umite.git@<commit>").
# usage: scripts/umite_reference.sh [output_dir]   (default tests/data/expected)
set -euo pipefail
cd "$(dirname "$0")/.."
data=tests/data
out=${1:-$data/expected}
command -v umicount > /dev/null || { echo "umicount (umite) is not on PATH" >&2; exit 1; }
while IFS=$'\t' read -r name opts; do
    [[ -z "$name" || "$name" == \#* ]] && continue
    for order in sorted unsorted; do
        d=$out/$name/$order
        rm -rf "${d:?}"
        mkdir -p "$d"
        # shellcheck disable=SC2086
        umicount $opts -c 2 -g $data/annotation.gtf -d "$d" -l "$d/umicount.log" \
            -f $data/$order/cellA.bam $data/$order/cellB.bam $data/$order/cellC.bam 2> /dev/null
        # keep only the per-cell summaries, without timestamps: the rest of the
        # log is per-read warnings and paths
        grep -o '\[INFO\] cell.*' "$d/umicount.log" | sort > "$d/summary.txt"
        rm "$d/umicount.log"
    done
done < $data/combos.tsv
