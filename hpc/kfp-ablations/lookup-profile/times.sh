#!/usr/bin/env bash
# A table of each sample's lookup cost from run.sh's <sample>_pfam_lookup.{time,err,summary.json}:
# sample, CPU-h, wall h, peak RSS GB, alignments, reads called, ambiguous, then bundle-query's stage line.
#   ./times.sh [OUT]    (OUT=results)
set -euo pipefail
OUT=${1:-results}
printf 'sample\tcpu_h\twall_h\tpeak_gb\talignments\treads_called\treads_ambiguous\tstages\n'
for t in "$OUT"/*_pfam_lookup.time; do
    s=$(basename "$t" _pfam_lookup.time) j=$OUT/${s}_pfam_lookup.summary.json
    awk -F': ' -v s="$s" '
        /User time|System time/ { cpu += $2 }
        /Elapsed \(wall clock\)/ { n = split($2, x, ":"); w = 0; for (i = 1; i <= n; i++) w = w * 60 + x[i] }
        /Maximum resident set size/ { rss = $2 }
        END { printf "%s\t%.3f\t%.3f\t%.1f", s, cpu / 3600, w / 3600, rss / 1048576 }' "$t"
    python3 -c 'import json, sys; j = json.load(open(sys.argv[1])); print("\t%s\t%s\t%s" % (j["alignments"], j["reads_called"], j.get("reads_ambiguous")), end="")' "$j"
    printf '\t%s\n' "$(grep -m1 '^read ' "$OUT/${s}_pfam_lookup.err" || true)"
done
