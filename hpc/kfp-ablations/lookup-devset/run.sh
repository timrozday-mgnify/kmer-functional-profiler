#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-devset
#SBATCH --output=%x.%j.log
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --export=ALL
# A development set of the lookup for the laptop (workflows/pfam-anchor/lookup/devset.py): a sub-bundle of the
# families the Zymo truth and the reads touch, under BUDGET_GB of rows; every alignment of those families in each
# sample (not only the called ones), the full run's calls on them, each alignment's Zymo gene by DIAMOND, and
# lookup-truth's truth. bundle.py profile on the sub-bundle gives the full bundle's calls for those families.
#   RESULTS=<raw-reads>/hpc/pfam-arms/results/kfpfam_top sbatch run.sh
#   RESULTS     the arm's results: <sample>/function-summary/pfam/<sample>_pfam_{lookup.reads,alignments}.parquet
#   BUNDLE=../lookup-index/results/bundle   TRUTH=../lookup-truth/results (lookup-truth run first)
#   BUDGET_GB=20  MAX_FAMILY_GB=2   rows.bin's size, and the largest family taken (PF00005 is far over)
#   LARGEST=5   the largest truth families under MAX_FAMILY_GB, taken first (time and ties); then by reads a byte
#   SAMPLES='ERR2984773 ...'   the six Zymo runs by default: with truth
#   EXTRA='ERR5866877 ...'     other samples (no truth): alignments and the full run's calls only
#   WORK=<raw-reads work dir>  optional: the PFAM_LOOKUP tasks' logs (bundle-query's stage timers)
# Writes results/devset/ (sizes in results/devset/sizes.txt) and, last, results/lookup-devset.tar.
# Re-submitting skips what is there; rm -r results/devset for other families.
source ../common.sh
: "${RESULTS:?the results directory of the arm}"
BUNDLE=$(realpath "${BUNDLE:-../lookup-index/results/bundle}") TRUTH=$(realpath "${TRUTH:-../lookup-truth/results}")
PY=$REPO/.venv/bin/python L=$(realpath "$WF/pfam-anchor/lookup")
declare -A BUNDLE_OF=([ERR2984773]=std [SRR12324253]=std [SRR12829160]=std [ERR2935805]=std
    [SRR23926920]=d6331 [SRR32629731]=d6331)
SAMPLES=${SAMPLES:-${!BUNDLE_OF[*]}} EXTRA=${EXTRA:-}
dsif=$(realpath ../images)/diamond-2.2.8.sif
t=${SLURM_CPUS_PER_TASK:-16}
for b in std d6331; do
    for f in truth/$b.domains.parquet truth/$b.reads.parquet genes/$b.faa genes/$b.dmnd; do
        [[ -s $TRUTH/$f ]] || { echo "no $TRUTH/$f: run lookup-truth first" >&2; exit 1; }
    done
done
[[ -s $dsif ]] || singularity pull "$dsif" docker://quay.io/biocontainers/diamond:2.2.8--he361c42_0
mkdir -p results/devset/{samples,truth,genes} && out=$(realpath results/devset)
aln() { echo "$RESULTS/$1/function-summary/pfam/$1_pfam_alignments.parquet"; }
calls() { echo "$RESULTS/$1/function-summary/pfam/$1_pfam_lookup.reads.parquet"; }
for s in $SAMPLES $EXTRA; do [[ -s $(aln "$s") ]] || { echo "no $(aln "$s")" >&2; exit 1; }; done

# 1. the families, then the sub-bundle
if [[ ! -s $out/families.txt ]]; then
    as=() && for s in $SAMPLES $EXTRA; do as+=("$(aln "$s")"); done
    $PY "$L/devset.py" pick --bundle-families "$BUNDLE/families.tsv" --truth "$TRUTH"/truth/{std,d6331}.domains.parquet \
        --alignments "${as[@]}" --budget-gb "${BUDGET_GB:-20}" --max-family-gb "${MAX_FAMILY_GB:-2}" --largest "${LARGEST:-5}" --out "$out/families"
fi
[[ -s $out/bundle/manifest.json ]] || { rm -rf "$out/bundle"
    $PY "$L/bundle.py" subset --bundle "$BUNDLE" --families "$out/families.txt" --out "$out/bundle"; }

# 2. each sample's alignments of those families and the full run's calls on them; the Zymo runs' alignments to
# their genes, every alignment (lookup-truth's are the called reads only), as lookup-truth: no masking
for s in $SAMPLES $EXTRA; do
    o=$out/samples/$s
    [[ -s $o.alignments.parquet ]] || $PY "$L/devset.py" alignments --alignments "$(aln "$s")" --reads "$(calls "$s")" \
        --families "$out/families.txt" --out "$o"
    if [[ " $SAMPLES " == *" $s "* && ! -s $o.A.tsv ]]; then
        b=${BUNDLE_OF[$s]:?$s is not a Zymo run: put it in EXTRA}
        singularity exec --bind "$out" --bind "$TRUTH" "$dsif" diamond blastp --db "$TRUTH/genes/$b.dmnd" \
            --query "$o.residues.faa" --threads "$t" --fast --masking 0 --max-target-seqs 25 \
            --outfmt 6 qseqid sseqid pident length qstart qend qlen bitscore --out "$o.A.tsv.tmp"
        mv "$o.A.tsv.tmp" "$o.A.tsv"
    fi
    rm -f "$o.residues.faa"  # devset.py alignments writes it again from the parquet
done

# 3. lookup-truth's truth and scores (the full bundle's, to compare with), and the lookup tasks' logs
cp -u "$TRUTH"/truth/{std,d6331}.{domains,reads}.parquet "$out/truth/"
cp -u "$TRUTH"/genes/*.faa "$out/genes/"
cp -u "$TRUTH"/*.summary.tsv "$TRUTH"/*.domains.parquet "$out/truth/" 2>/dev/null || true
if [[ -n ${WORK:-} ]]; then
    mkdir -p "$out/logs"
    grep -l 'bundle.py profile' "$WORK"/*/*/.command.sh 2>/dev/null | while read -r f; do
        d=$(dirname "$f") n=$(basename "$(dirname "$d")")_$(basename "$d")
        for x in .command.sh .command.err .command.log .command.trace; do [[ -s $d/$x ]] && cp -u "$d/$x" "$out/logs/$n$x"; done
    done
fi

# 4. sizes, then one tar (parquet is compressed already)
{ du -sh "$out"/* "$out"/bundle/* "$out"/samples | sort -k2; cat "$out/bundle/manifest.json" | head -20; } > "$out/sizes.txt"
cat "$out/sizes.txt"
tar -cf results/lookup-devset.tar -C results devset
echo "finished: $(du -sh results/lookup-devset.tar | cut -f1) in $(realpath results/lookup-devset.tar)"
