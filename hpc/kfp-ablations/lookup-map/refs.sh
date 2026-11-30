#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-refs
#SBATCH --output=%x.%j.log
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --export=ALL
# Each sample's reference for run.sh: the MGnify proteins its lookup called (best call per read, at or over FLOOR),
# from the release's own mgy_protein_sequences.parquet, every sample's in one scan of it (~1 TB, ids spread over
# every row group). Writes results/called.parquet and results/<sample>/ref.{faa,json}; then run.sh per sample.
#   RELEASE=<MGnify release dir, or its https prefix> READS='<results>/*/function-summary/pfam/*_pfam_lookup.reads.parquet' sbatch refs.sh
#   FLOOR=0.4
# Re-running reuses results/called.parquet: delete it after adding samples.
source ../common.sh
: "${RELEASE:?the MGnify release: a directory or https prefix holding mgy_protein_sequences.parquet}" "${READS:?a quoted glob}"
# shellcheck disable=SC2086  # READS is a glob
$REPO/.venv/bin/python "$WF/pfam-anchor/lookup/mapref.py" refs --reads $READS --release "$RELEASE" \
    --out-dir results --floor "${FLOOR:-0.4}" --threads "${SLURM_CPUS_PER_TASK:-16}"
