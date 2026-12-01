#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-gather
#SBATCH --output=%x.%j.log
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --export=ALL
# Are the reference's proteins confirmed by the mapping: run.sh's DIAMOND lines (--top 10) shared between each mate's
# hits by an EM over the reference's proteins (mapref.py gather). Every sample with results/<RUN>/r1.tsv and r2.tsv.
#   RESULTS=<raw-reads>/pfam-arms/results/kfpfam_top sbatch gather.sh
#   RESULTS  the arm's results: <RUN>/function-summary/pfam/<RUN>_pfam_lookup.reads.parquet (the lookup's calls)
#   FLOOR=0.4
# Read results/<RUN>/map.gather.json, and results/gather.tsv (every sample).
source ../common.sh
: "${RESULTS:?the pfam-arms results directory}"
PY=$REPO/.venv/bin/python MAPREF=$WF/pfam-anchor/lookup/mapref.py
for d in results/*; do
    r=$(basename "$d")
    [[ -s $d/r1.tsv && -s $d/r2.tsv ]] || continue
    [[ -s $d/map.gather.json ]] || $PY "$MAPREF" gather --reads "$RESULTS/$r/function-summary/pfam/${r}_pfam_lookup.reads.parquet" \
        --ref "$d/ref.faa" --diamond "$d/r1.tsv" "$d/r2.tsv" --floor "${FLOOR:-0.4}" --out "$d/map"
done
$PY -c '
import json, sys, polars as pl
rows = [{"run": p.split("/")[-2], **json.load(open(p))} for p in sys.argv[1:]]
pl.DataFrame(rows).write_csv("results/gather.tsv", separator="\t", float_precision=4)
' results/*/map.gather.json
column -t results/gather.tsv
