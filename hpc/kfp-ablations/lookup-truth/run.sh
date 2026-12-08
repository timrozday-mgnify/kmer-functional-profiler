#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-truth
#SBATCH --output=%x.%j.log
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --export=ALL
# The lookup's recall and precision on the Zymo mocks against each known gene's closest MGnify protein
# (workflows/pfam-anchor/lookup/zymo_truth.py). The truth: the Zymo genes' Pfam domains (pyhmmer at GA, the kfpfam
# image), each looked up whole in the bundle with K and SECOND far above the reads' and every exact tie kept.
# Then every read the lookup called, to its gene by DIAMOND, scored against its gene domain's closest proteins.
#   RESULTS=<raw-reads>/hpc/pfam-arms/results/kfpfam_top KFPFAM_SIF=<raw-reads>/hpc/pfam-arms/kfpfam/kfpfam-filter.sif sbatch run.sh
# Three jobs, submitted by the first: this one (genes, their domains), the truth lookup as an array of PARTS parts a
# bundle (bundle.py profile --part; one process has most threads idle, as a family holds few domains), then the
# score job (the parts merged, DIAMOND, the summary) once the array has ended.
#   RESULTS     the arm's results: <sample>/function-summary/pfam/<sample>_pfam_{lookup.reads,alignments}.parquet
#   KFPFAM_SIF  kfpfam's image (pyhmmer)
#   REFS=../lookup-zymo/refs   B9's references: std/genes/*.faa and d6331/genes/*.faa
#   BUNDLE=../lookup-index/results/bundle   (its hmm/Pfam-A.hmm is what the genes are searched with)
#   LOOKUP_SIF  the lookup's image, with LOOKUP_CAND (kfp pfam-anchor, 2026-11-30 or later); ../images/kfp-lookup by default
#   K=20000  SECOND=20000  the truth's search, against the reads' 2,000 and 1,000
#   PARTS=32  PART_CPUS=4  PART_MEM=32G  PART_TIME=12:00:00   each array task's share and request
#   SAMPLES='ERR2984773 ...' (the six Zymo runs by default)
#   LOOKUP=<dir> OUT=results-<name>  `sbatch run.sh score` on lookup-profile's calls in LOOKUP (the truth as built)
#   mapscore: kap map against the same truth, on the reads lookup-zymo sampled (ZYMO=../lookup-zymo/results, its
#   <sample>.maphits.parquet), after score; OUT as score's. Writes OUT/map_truth.tsv and OUT/map_truth_bins.tsv (zymo_truth.py's docstring)
# Read, in results/:
#   summary.tsv              every sample: recall_1, recall_10 (and _any: a read's candidates), read_right,
#                            precision (distinct proteins called), precision_reads, precision_gene_reads,
#                            truth_proteins and truth_called (zymo_truth.py's docstring)
#   <sample>.domains.parquet per gene domain: reads, reads right, its closest protein's similarity
#   truth/<bundle>.reads.parquet  each gene domain's closest proteins
# Re-submitting skips the steps and parts whose output is there; a part that failed (its log, kfp-lookup-truth.part.*)
# runs again. PARTS must stay the same until truth/<bundle>.reads.parquet is written.
source ../common.sh
: "${RESULTS:?the arm's results directory}" "${KFPFAM_SIF:?kfpfam's image, kfpfam-filter.sif}"
REFS=$(realpath "${REFS:-../lookup-zymo/refs}") BUNDLE=$(realpath "${BUNDLE:-../lookup-index/results/bundle}")
HMM=$BUNDLE/hmm/Pfam-A.hmm
[[ -s $HMM && -d $REFS/std/genes && -d $REFS/d6331/genes ]] || { echo "no $HMM, or no $REFS/{std,d6331}/genes" >&2; exit 1; }
LOOKUP_SIF=${LOOKUP_SIF:-$(sif kfp-lookup)}
MODE=${1:-setup}
PY=$REPO/.venv/bin/python L=$(realpath "$WF/pfam-anchor/lookup")
declare -A BUNDLE_OF=([ERR2984773]=std [SRR12324253]=std [SRR12829160]=std [ERR2935805]=std
    [SRR23926920]=d6331 [SRR32629731]=d6331)
SAMPLES=${SAMPLES:-${!BUNDLE_OF[*]}}
BS=(std d6331) N=${PARTS:-32}
dsif=$(realpath ../images)/diamond-2.2.8.sif
t=${SLURM_CPUS_PER_TASK:-16}
mkdir -p results/genes results/truth/parts && out=$(realpath results)
d() { singularity exec --bind "$out" "$dsif" diamond "$@"; }

case $MODE in
setup)
    singularity exec "$LOOKUP_SIF" grep -q LOOKUP_CAND /usr/local/bin/lookup ||
        { echo "$LOOKUP_SIF predates LOOKUP_CAND (the tie-break's candidates): rebuild the kfp-lookup image" >&2; exit 1; }
    [[ -s $dsif ]] || singularity pull "$dsif" docker://quay.io/biocontainers/diamond:2.2.8--he361c42_0
    rm -f results/truth/*.queries.bin results/truth/*.calls.tsv  # an unsplit run's, cancelled
    for b in "${BS[@]}"; do
        g=results/genes/$b.faa
        if [[ ! -s $g ]]; then  # named genome|gene, as lookup-zymo names them
            for f in "$REFS"/$b/genes/*.faa; do
                awk -v g="$(basename "$f" .faa)" '/^>/ { split(substr($0, 2), w, " "); print ">" g "|" w[1]; next }
                    { gsub(/\*$/, ""); print }' "$f"
            done > "$g.tmp" && mv "$g.tmp" "$g"
        fi
        [[ -s results/genes/$b.dmnd ]] || d makedb --in "$out/genes/$b.faa" --db "$out/genes/$b" --threads "$t"
        [[ -s results/truth/$b.domains.parquet ]] || singularity exec --bind "$L" --bind "$out" --bind "$BUNDLE" \
            "$KFPFAM_SIF" python3 "$L/zymo_truth.py" domains --faa "$out/genes/$b.faa" --hmm "$HMM" \
            --out "$out/truth/$b.domains.parquet" --threads "$t"
    done
    dep=()
    if [[ ! -s results/truth/std.reads.parquet || ! -s results/truth/d6331.reads.parquet ]]; then
        a=$(sbatch --parsable --array=1-$((${#BS[@]} * N)) --cpus-per-task="${PART_CPUS:-4}" --mem="${PART_MEM:-32G}" \
            --time="${PART_TIME:-12:00:00}" --job-name=kfp-lookup-truth.part --output=%x.%A_%a.log run.sh part)
        dep=(--dependency=afterany:$a)  # afterany: score says which parts are missing
        echo "truth parts: array $a"
    fi
    echo "score: $(sbatch --parsable "${dep[@]}" run.sh score)"
    ;;
part)  # task i: bundle (i-1)/N, part (i-1)%N+1
    i=${SLURM_ARRAY_TASK_ID:?an array task}
    b=${BS[(i - 1) / N]} p=$(((i - 1) % N + 1))
    o=results/truth/parts/$b.$p
    [[ -s results/truth/$b.reads.parquet || -s $o.reads.parquet ]] && exit 0
    # LOOKUP_CAND=0: every exact tie is a candidate, so the truth is each domain's whole tied set
    SINGULARITYENV_LOOKUP_CAND=0 APPTAINERENV_LOOKUP_CAND=0 \
        singularity exec --bind "$out" --bind "$BUNDLE" "$LOOKUP_SIF" \
        python3 /opt/lookup/bundle.py profile --bundle "$BUNDLE" --hmm "$HMM" --parquet "$out/truth/$b.domains.parquet" \
        --out "$out/truth/parts/$b.$p" --k "${K:-20000}" --second "${SECOND:-20000}" --margin 0 --threads "$t" \
        --part "$p/$N"
    ;;
score)
    for b in "${BS[@]}"; do
        [[ -s results/truth/$b.reads.parquet ]] && continue
        ps=() miss=()
        for p in $(seq "$N"); do
            f=results/truth/parts/$b.$p.reads.parquet
            if [[ -s $f ]]; then ps+=("$out/truth/parts/$b.$p.reads.parquet"); else miss+=("$p"); fi
        done
        [[ ${#miss[@]} == 0 ]] || { echo "$b: parts ${miss[*]} of $N missing (their kfp-lookup-truth.part logs); sbatch run.sh again" >&2; exit 1; }
        singularity exec --bind "$out" --bind "$BUNDLE" "$LOOKUP_SIF" python3 /opt/lookup/bundle.py merge \
            --bundle "$BUNDLE" --parts "${ps[@]}" --out "$out/truth/$b"
    done
    # LOOKUP=<lookup-profile's OUT>: score its calls (<sample>_pfam_lookup.reads.parquet, .classes.parquet beside)
    # in place of the arm's, into OUT (results-<name>: the truth stays in results/)
    O=${OUT:-results} && mkdir -p "$O" && o2=$(realpath "$O")
    for s in $SAMPLES; do
        b=${BUNDLE_OF[$s]:?$s is not a Zymo run}
        p=$RESULTS/$s/function-summary/pfam/$s
        lk=${LOOKUP:+$LOOKUP/${s}_pfam_lookup.reads.parquet} && lk=${lk:-${p}_pfam_lookup.reads.parquet}
        [[ -s $O/$s.calls.parquet ]] || $PY "$L/zymo_truth.py" reads --reads "$lk" \
            --alignments "${p}_pfam_alignments.parquet" --out "$O/$s"
        # every called read to its gene: no masking, as a read is a short window of a gene
        [[ -s $O/$s.A.tsv ]] || singularity exec --bind "$out" --bind "$o2" "$dsif" diamond blastp \
            --db "$out/genes/$b.dmnd" --query "$o2/$s.reads.faa" --threads "$t" \
            --fast --masking 0 --max-target-seqs 25 --outfmt 6 qseqid sseqid pident length qstart qend qlen bitscore \
            --out "$o2/$s.A.tsv"
        $PY "$L/zymo_truth.py" score --calls "$O/$s.calls.parquet" --read-hits "$O/$s.A.tsv" \
            --truth "results/truth/$b.reads.parquet" --name "$s" --out "$O/$s" --classes "${lk%.reads.parquet}.classes.parquet"
    done
    { head -1 -q "$O"/*.summary.tsv | head -1; tail -q -n +2 "$O"/*.summary.tsv; } > "$O/summary.tsv"
    echo finished
    ;;
mapscore)  # kap map held to the same truth, on lookup-zymo's sampled reads: `OUT=results-<name> sbatch run.sh mapscore`
    O=${OUT:-results} Z=$(realpath "${ZYMO:-../lookup-zymo/results}")
    for s in $SAMPLES; do
        b=${BUNDLE_OF[$s]:?$s is not a Zymo run}
        [[ -s $O/$s.calls.parquet && -s $O/$s.A.tsv ]] || { echo "$s: no $O/$s.calls.parquet or .A.tsv: run.sh score first" >&2; exit 1; }
        [[ -s $Z/$s.maphits.parquet ]] || { echo "$s: no $Z/$s.maphits.parquet: run lookup-zymo with the map first" >&2; exit 1; }
        $PY "$L/zymo_truth.py" mapscore --calls "$O/$s.calls.parquet" --read-hits "$O/$s.A.tsv" \
            --truth "results/truth/$b.reads.parquet" --maphits "$Z/$s.maphits.parquet" --name "$s" --out "$O/$s" \
            --classes "$RESULTS/$s/function-summary/pfam/${s}_pfam_lookup.classes.parquet" \
            --lookup-reads "$RESULTS/$s/function-summary/pfam/${s}_pfam_lookup.reads.parquet"
    done
    for t in map_truth map_truth_bins; do
        { head -1 -q "$O"/*."$t".tsv | head -1; tail -q -n +2 "$O"/*."$t".tsv; } > "$O/$t.tsv"
    done
    echo finished
    ;;
*) echo "run.sh [setup|part|score|mapscore]" >&2; exit 1 ;;
esac
