#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-misses
#SBATCH --output=%x.%j.log
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --export=ALL
# Is it safe to keep pairs with a Pfam anchor but no lookup hit out of kap map's DIAMOND search (and assemble them per
# family instead)? lookup_misses.py over each sample of an arm's results: anchored, hit and missed pairs, and each
# class's best map-line identity. A missed pair at >= 97% is one the lookup lost; one under 90% a relative the
# reference lacks. Zymo samples with a ../lookup-expect bench also get the share of right-placed bench mates the rule
# would drop. See ../asm-vs-msa/README.md for the background.
#   RESULTS=<raw-reads>/hpc/pfam-arms/results/kfpfam_top sbatch run.sh
#   RESULTS   the arm's results: <sample>/function-summary/pfam/<sample>_pfam_{alignments.parquet,
#             lookup.reads.parquet,map.r1.tsv.gz,map.r2.tsv.gz}
#   SAMPLES   the samples to run (space-separated; default: every sample with all four files)
# Read, in results/ (tar it home):
#   <sample>.json       counts and shares (missed_share_of_anchored, missed_mapped_at_97, bench_right_dropped_by_rule)
#   <sample>.bins.tsv   pairs per class (hit, missed, other) and identity bin (none, <70, 70-90, 90-97, >=97)
#   summary.tsv         one row per sample from the JSONs
source ../common.sh
: "${RESULTS:?the arm results directory}"
E=$(realpath ../lookup-expect/results 2>/dev/null || true)
PY=$REPO/.venv/bin/python M=$WF/pfam-anchor/lookup/lookup_misses.py
mkdir -p results
if [[ -z ${SAMPLES:-} ]]; then
    SAMPLES=$(for d in "$RESULTS"/*/function-summary/pfam; do
        s=$(basename "$(dirname "$(dirname "$d")")") p=$d/${s}_pfam
        [[ -s ${p}_alignments.parquet && -s ${p}_lookup.reads.parquet && -s ${p}_map.r1.tsv.gz && -s ${p}_map.r2.tsv.gz ]] &&
            echo "$s"
    done || true)
fi
[[ -n $SAMPLES ]] || { echo "no sample in $RESULTS has alignments, lookup reads and map lines" >&2; exit 1; }
for s in $SAMPLES; do
    [[ -s results/$s.json ]] && continue
    p=$RESULTS/$s/function-summary/pfam/${s}_pfam
    bench=()
    [[ -n $E && -s $E/$s.expected.parquet ]] && bench=(--expected "$E/$s.expected.parquet")
    echo "$(date +%T) $s" >&2
    $PY "$M" run --alignments "${p}_alignments.parquet" --lookup-reads "${p}_lookup.reads.parquet" \
        --map "${p}_map.r1.tsv.gz" "${p}_map.r2.tsv.gz" ${bench[@]+"${bench[@]}"} --out "results/$s.tmp" &&
        mv "results/$s.tmp.bins.tsv" "results/$s.bins.tsv" && mv "results/$s.tmp.json" "results/$s.json"
done
$PY - results <<'EOF'
import json, sys
from pathlib import Path
keys = ["anchored_pairs", "hit_pairs", "missed_pairs", "missed_share_of_anchored", "mapped_pairs",
        "missed_share_of_mapped", "missed_mapped_at_97", "missed_mapped_under_90", "bench_right_dropped_by_rule"]
rows = ["sample\t" + "\t".join(keys)]
for f in sorted(Path(sys.argv[1]).glob("*.json")):
    j = json.loads(f.read_text())
    rows.append(f.stem + "\t" + "\t".join(str(j.get(k, "")) for k in keys))
Path(sys.argv[1], "summary.tsv").write_text("\n".join(rows) + "\n")
EOF
column -t results/summary.tsv >&2
echo finished
