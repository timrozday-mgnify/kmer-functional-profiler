#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-targets
#SBATCH --output=%x.%j.log
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --export=ALL
# kap map's inputs for targeted.sh, every sample in one scan of the release (~1 TB): from each sample's lookup calls
# with the tie-break and classes (bundle-query from ac56995 on: reads.parquet's `proteins`, PREFIX.classes.parquet
# beside it), results/<sample>/targeted/{pairs.tsv, reps.faa, full.faa, targets.json}:
#   pairs.tsv   each called pair's targets: its reads' candidates and their equivalents
#   reps.faa    the lookup's reference (every candidate); full.faa the same with the equivalents
#   RELEASE=<MGnify release dir or https prefix> READS='../lookup-profile/results/*_pfam_lookup.reads.parquet' sbatch targets.sh
#   FLOOR=0.4
# Re-running reuses results/targets.parquet: delete it after adding samples.
source ../common.sh
: "${RELEASE:?the MGnify release: a directory or https prefix holding mgy_protein_sequences.parquet}" "${READS:?a quoted glob}"
mkdir -p results && tmp=$(mktemp -d results/targets.XXXX)
[[ -s results/targets.parquet ]] && mv results/targets.parquet "$tmp/"
# shellcheck disable=SC2086  # READS is a glob
$REPO/.venv/bin/python "$WF/pfam-anchor/lookup/mapref.py" targets --reads $READS --release "$RELEASE" \
    --out-dir "$tmp" --floor "${FLOOR:-0.4}" --threads "${SLURM_CPUS_PER_TASK:-16}"
# into results/<sample>/targeted, beside run.sh's reads
for d in "$tmp"/*/; do
    s=$(basename "$d") && mkdir -p "results/$s" && rm -rf "results/$s/targeted" && mv "$d" "results/$s/targeted"
done
mv "$tmp/targets.parquet" results/targets.parquet 2>/dev/null
rm -rf "$tmp"
