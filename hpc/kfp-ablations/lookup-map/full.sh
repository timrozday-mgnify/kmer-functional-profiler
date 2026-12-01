#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-map-full
#SBATCH --output=%x.%j.log
#SBATCH --time=3-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --export=ALL
# DIAMOND's measured cost on every read pair of a library, not run.sh's first 2 M scaled up: the same reference
# (results/<RUN>/ref.dmnd, from run.sh), the same options, the whole FASTQs (../reads/, common.sh's fetch_reads).
#   RUN=ERR2935805 sbatch full.sh        one job a library; every library run.sh has done:
#   for d in results/*/ref.dmnd; do r=$(basename "$(dirname "$d")"); RUN=$r sbatch -J "kfp-lookup-map-full-$r" full.sh; done
#   DIAMOND_ARGS='--sensitive -F 15 --top 10'  KEEP=1 keeps the hits (tens of GB a library; deleted by default)
# Read results/<RUN>/full.time (/usr/bin/time -v, both mates: CPU-s, wall, peak RSS) and results/<RUN>/full.json
# (pairs, lines written, CPU-h, wall h, peak RSS GB); results/full.tsv gathers every library's full.json.
source ../common.sh
: "${RUN:?the library ENA run}"
out=results/$RUN && o=$(realpath "$out")
[[ -s $out/ref.dmnd ]] || { echo "no $out/ref.dmnd: run.sh first" >&2; exit 1; }
[[ -s $out/full.json ]] && { cat "$out/full.json"; exit 0; }
fetch_reads "$RUN"
reads=$(realpath ../reads)
sif=$(realpath ../images)/diamond-2.2.8.sif
t=${SLURM_CPUS_PER_TASK:-16}
: > "$out/full.time"
for m in 1 2; do
    # shellcheck disable=SC2086  # DIAMOND_ARGS is several options
    /usr/bin/time -v -a -o "$out/full.time" singularity exec --bind "$o" --bind "$reads" "$sif" \
        diamond blastx --db "$o/ref.dmnd" --query "$reads/${RUN}_$m.fastq.gz" --threads "$t" \
        ${DIAMOND_ARGS:---sensitive -F 15 --top 10} \
        --outfmt 6 qseqid sseqid pident length bitscore btop --out "$o/full.r$m.tsv"
done
lines=$(cat "$out"/full.r[12].tsv | wc -l)
pairs=$(( $(gzip -dc "$reads/${RUN}_1.fastq.gz" | wc -l) / 4 ))
[[ ${KEEP:-0} == 1 ]] || rm -f "$out"/full.r[12].tsv
awk -v run="$RUN" -v pairs="$pairs" -v lines="$lines" '
    /User time/ || /System time/ { cpu += $NF }
    /Elapsed/ { n = split($NF, a, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + a[i]; wall += s }
    /Maximum resident/ { if ($NF > rss) rss = $NF }
    END { printf "{\"run\": \"%s\", \"pairs\": %d, \"lines\": %d, \"cpu_h\": %.2f, \"wall_h\": %.2f, \"peak_rss_gb\": %.1f, \"cpu_h_per_m_pairs\": %.3f}\n",
        run, pairs, lines, cpu / 3600, wall / 3600, rss / 1048576, cpu / 3600 / (pairs / 1e6) }' "$out/full.time" > "$out/full.json"
cat "$out/full.json"
$REPO/.venv/bin/python -c '
import json, sys, polars as pl
pl.DataFrame([json.load(open(p)) for p in sys.argv[1:]]).write_csv("results/full.tsv", separator="\t")
' results/*/full.json
