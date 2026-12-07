#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-zymo
#SBATCH --output=%x.%j.log
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --export=ALL
# The MGnify lookup's calls on the Zymo mocks' reads against their source genes (workflows/pfam-anchor/lookup/
# zymo_lookup.py): of N reads a sample, is the protein called the one the read's gene scores best against, among
# the proteins the sample's reads were called to. DIAMOND three times: reads -> the standard's genes, those genes ->
# the called proteins (truth), and -> the sampled calls (how close a wrong call is).
#   RESULTS=<raw-reads>/hpc/pfam-arms/results/kfpfam_top REFS=<B9 truth>/refs sbatch run.sh
#   RESULTS   the arm's results: <sample>/function-summary/pfam/<sample>_pfam_{lookup.reads,alignments}.parquet,
#             and the map's (--pfam_map) <sample>_pfam_map.{r1,r2}.tsv.gz and .ref.faa where they are there
#   REFS      B9's references: std/genes/*.faa and d6331/genes/*.faa (nar-review-response data/B9/truth/refs)
#   N=20000  SEED=0  FLOOR=0.4  SAMPLES='ERR2984773 ...' (the six Zymo runs by default)
#   the called proteins: ../lookup-map/results/<sample>/ref.faa (lookup-map's refs.sh, from the release), else
#   STORE='../release-tiers/results-standard/members.bucket*.parquet'
# Read, in results/:
#   summary.tsv               every sample: reads, has_gene, right, cluster_like, ratio, by ties and similarity
#   <sample>.calls.parquet    each sampled read: call, similarity, ties, gene, right, ratio, cluster_like
#   map_summary.tsv           the map (kap map) on the same reads, each mate by its best hit, and the lookup, both
#                             against the gene's best proteins in the map's reference: mapped, right, right_mapped,
#                             right_any, cluster_like, ratio; <sample>.map.parquet per read, method and mate
# Re-running skips the steps whose output is there.
source ../common.sh
: "${RESULTS:?the arm's results directory}" "${REFS:?B9's truth refs, with std/ and d6331/}"
PY=$REPO/.venv/bin/python L=$WF/pfam-anchor/lookup
declare -A BUNDLE=([ERR2984773]=std [SRR12324253]=std [SRR12829160]=std [ERR2935805]=std
    [SRR23926920]=d6331 [SRR32629731]=d6331)
SAMPLES=${SAMPLES:-${!BUNDLE[*]}}
sif=$(realpath ../images)/diamond-2.2.8.sif
[[ -s $sif ]] || singularity pull "$sif" docker://quay.io/biocontainers/diamond:2.2.8--he361c42_0
t=${SLURM_CPUS_PER_TASK:-16}
mkdir -p results/genes && out=$(realpath results)
d() { singularity exec --bind "$out" "$sif" diamond "$@"; }
FMT=(--outfmt 6 qseqid sseqid pident length qstart qend qlen)

# The standard's genes, one file a bundle, named genome|gene (gene names repeat across genomes)
for b in std d6331; do
    g=results/genes/$b.faa
    [[ -s $g ]] && continue
    for f in "$REFS"/$b/genes/*.faa; do
        awk -v g="$(basename "$f" .faa)" '/^>/ { split(substr($0, 2), w, " "); print ">" g "|" w[1]; next }
            { gsub(/\*$/, ""); print }' "$f"
    done > "$g.tmp" && mv "$g.tmp" "$g"
    d makedb --in "$out/genes/$b.faa" --db "$out/genes/$b" --threads "$t"
done

for s in $SAMPLES; do
    b=${BUNDLE[$s]:?$s is not a Zymo run}
    p=$RESULTS/$s/function-summary/pfam/${s}
    o=results/$s && mkdir -p "$o" && O=$out/$s
    [[ -s $o.sample.parquet ]] || $PY "$L/zymo_lookup.py" sample --reads "${p}_pfam_lookup.reads.parquet" \
        --alignments "${p}_pfam_alignments.parquet" --n "${N:-20000}" --seed "${SEED:-0}" --floor "${FLOOR:-0.4}" \
        --out "$o"
    # every protein the sample's reads were called to (mapref.py's reference), the truth's candidates
    m=../lookup-map/results/$s/ref.faa
    if [[ ! -s $o/ref.faa && -s $m ]]; then
        cp "$m" "$o/ref.faa"  # not a link: DIAMOND's container binds results/ only
    elif [[ ! -s $o/ref.faa ]]; then
        STORE=${STORE:-../release-tiers/results-standard/members.bucket*.parquet}
        compgen -G "$STORE" >/dev/null || { echo "no $m (lookup-map/refs.sh) and no $STORE" >&2; exit 1; }
        $PY "$L/mapref.py" ref --reads "${p}_pfam_lookup.reads.parquet" --store $STORE \
            --floor "${FLOOR:-0.4}" --out "$o/ref.faa" > "$o/ref.json"
    fi
    # reads -> genes: no masking, as a read is a short window of a gene
    [[ -s $o/A.tsv ]] || d blastp --db "$out/genes/$b.dmnd" --query "$out/$s.reads.faa" --threads "$t" \
        --sensitive --masking 0 --max-target-seqs 25 "${FMT[@]}" bitscore --out "$O/A.tsv"
    [[ -s $o.genes.faa ]] || $PY "$L/zymo_lookup.py" pick --sample "$o.sample.parquet" --read-hits "$o/A.tsv" \
        --genes "results/genes/$b.faa" --ref "$o/ref.faa" --out "$o"
    for x in ref calls; do
        q=$o/$x && [[ $x == calls ]] && q=$o.calls
        [[ -s $q.dmnd ]] || d makedb --in "$(realpath "$q.faa")" --db "$(realpath "$q")" --threads "$t"
    done
    # genes -> the called set (truth: the best of 25); genes -> the sampled calls, every pair (-k 0)
    [[ -s $o/B.tsv ]] || d blastp --db "$O/ref.dmnd" --query "$out/$s.genes.faa" --threads "$t" --sensitive \
        --max-target-seqs 25 "${FMT[@]}" sstart send slen bitscore --out "$O/B.tsv"
    [[ -s $o/C.tsv ]] || d blastp --db "$out/$s.calls.dmnd" --query "$out/$s.genes.faa" --threads "$t" --sensitive \
        --max-target-seqs 0 "${FMT[@]}" sstart send slen bitscore --out "$O/C.tsv"
    $PY "$L/zymo_lookup.py" measure --sample "$o.sample.parquet" --read-hits "$o/A.tsv" --gene-hits "$o/B.tsv" \
        --call-hits "$o/C.tsv" --name "$s" --out "$o"

    # The map, where the run has one: each sampled read's mates by their best hit in the map's reference. Truth there
    # is the gene's best in that reference (Bmap), which holds the called proteins' group members too
    mp=${p}_pfam_map && maps=("$mp".r[12].tsv.gz)
    [[ -s ${maps[0]} && -s $mp.ref.faa ]] || { echo "$s: no map ($mp.r1.tsv.gz, .ref.faa)" >&2; continue; }
    # copied into results/ (DIAMOND's container binds it only), less proteins with a NUL or no residue letter: the
    # release holds some, makedb refuses them, and PFAM_MAP drops them too (a record is two lines, >id and sequence)
    if [[ ! -s $o/map_ref.faa ]]; then
        tr '\000' '#' < "$mp.ref.faa" | paste - - | grep -v -e '#' -e $'\t[^A-Za-z]*$' | tr '\t' '\n' > "$o/map_ref.faa.tmp"
        mv "$o/map_ref.faa.tmp" "$o/map_ref.faa"
    fi
    [[ -s $o.maphits.parquet ]] || $PY "$L/zymo_lookup.py" maphits --sample "$o.sample.parquet" --map "${maps[@]}" \
        --ref "$o/map_ref.faa" --out "$o"
    [[ -s $o/map_ref.dmnd ]] || d makedb --in "$O/map_ref.faa" --db "$O/map_ref" --threads "$t"
    [[ -s $o.maphits.dmnd ]] || d makedb --in "$out/$s.maphits.faa" --db "$out/$s.maphits" --threads "$t"
    [[ -s $o/Bmap.tsv ]] || d blastp --db "$O/map_ref.dmnd" --query "$out/$s.genes.faa" --threads "$t" --sensitive \
        --max-target-seqs 25 "${FMT[@]}" sstart send slen bitscore --out "$O/Bmap.tsv"
    [[ -s $o/Cmap.tsv ]] || d blastp --db "$out/$s.maphits.dmnd" --query "$out/$s.genes.faa" --threads "$t" \
        --sensitive --max-target-seqs 0 "${FMT[@]}" sstart send slen bitscore --out "$O/Cmap.tsv"
    $PY "$L/zymo_lookup.py" mapmeasure --sample "$o.sample.parquet" --maphits "$o.maphits.parquet" \
        --read-hits "$o/A.tsv" --gene-hits "$o/Bmap.tsv" --map-hits "$o/Cmap.tsv" --call-hits "$o/C.tsv" \
        --name "$s" --out "$o"
done
{ head -1 -q results/*.summary.tsv | head -1; tail -q -n +2 results/*.summary.tsv; } > results/summary.tsv
if compgen -G 'results/*.map_summary.tsv' > /dev/null; then
    { head -1 -q results/*.map_summary.tsv | head -1; tail -q -n +2 results/*.map_summary.tsv; } > results/map_summary.tsv
fi
echo finished
