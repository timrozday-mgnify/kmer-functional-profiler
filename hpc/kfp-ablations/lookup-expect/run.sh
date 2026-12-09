#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-expect
#SBATCH --output=%x.%j.log
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=256G
#SBATCH --export=ALL
# Where each sampled Zymo read should map, from the standard's genomes and gene annotation, and kap map's picks held
# to it: the gather's test bench (workflows/pfam-anchor/lookup/zymo_expect.py). The standard mock's four runs only:
# the archive annotates its bacteria, not the gut mock's. Then map_gather.py, an EM over the sample's every map line
# (not the sampled pairs alone), its calls for the sampled pairs scored beside the bench's own methods.
#   ZYMO_ZIP=<path>/ZymoBIOMICS.STD.refseq.v3.zip RESULTS=<raw-reads>/hpc/pfam-arms/results/kfpfam_top sbatch run.sh
#   ZYMO_ZIP  ZymoBIOMICS.STD.refseq.v3.zip (genomes and Prokka GFF; v2 has no annotation)
#   RESULTS   the arm's results: <sample>/function-summary/pfam/<sample>_pfam_map.{r1,r2}.tsv.gz and
#             <sample>_pfam_lookup.{reads,classes}.parquet
#   ZYMO=../lookup-zymo/results   its <sample>.sample.parquet (the sampled reads) and <sample>/map_ref.faa
#   CALLS='NAME=<path>/{s}.calls.parquet ...'   a gather's calls (pair, mate, protein) to score too, {s} the sample
#   GATHER=1  SCALES='0.25 0.5'  WEIGHTS='1 3 10'  ITERS=100   map_gather.py's grid (GATHER=0: none; ITERS='25 100 400'
#             each method's calls at each count, gather_<method>_it<N>); --mem is for it: about
#             50 bytes a map line at the peak (a 50M-pair run at 10 lines a mate is 1G lines, 50 GB)
#   SAMPLES='ERR2984773 SRR12324253 SRR12829160 ERR2935805'
# Reads ../reads/<sample>_{1,2}.fastq.gz (fetched from ENA once, common.sh). Read, in results/:
#   expect.tsv                  every sample and method: right, wrong_place, tied, below_tie, not_hit,
#                               no_clean_line, ceiling_tied, ceiling_hit (zymo_expect.py's docstring)
#   <sample>.expected.parquet   each mate's expected proteins and where on them it should land
#   <sample>.lines.parquet      the sampled pairs' every map line
#   <sample>.gather_*.parquet   map_gather.py's calls for the sampled pairs; <sample>.gather.json its sizes
# Re-running skips the steps whose output is there; score always runs.
source ../common.sh
: "${ZYMO_ZIP:?ZymoBIOMICS.STD.refseq.v3.zip}" "${RESULTS:?the arm results directory}"
ZYMO=$(realpath "${ZYMO:-../lookup-zymo/results}")
SAMPLES=${SAMPLES:-ERR2984773 SRR12324253 SRR12829160 ERR2935805}
PY=$REPO/.venv/bin/python X=$WF/pfam-anchor/lookup/zymo_expect.py G=$WF/pfam-anchor/lookup/map_gather.py
t=${SLURM_CPUS_PER_TASK:-16}
img=$(realpath ../images)
dsif=$img/diamond-2.2.8.sif msif=$img/minimap2-2.28.sif
[[ -s $dsif ]] || singularity pull "$dsif" docker://quay.io/biocontainers/diamond:2.2.8--he361c42_0
[[ -s $msif ]] || singularity pull "$msif" docker://quay.io/biocontainers/minimap2:2.28--he4a0461_0
mkdir -p results && out=$(realpath results)
d() { singularity exec --bind "$out,$ZYMO" "$dsif" diamond "$@"; }

[[ -s results/genes/genes.tsv ]] || $PY "$X" genes --zip "$ZYMO_ZIP" --out results/genes
for s in $SAMPLES; do
    p=$RESULTS/$s/function-summary/pfam/${s}_pfam
    o=results/$s && mkdir -p "$o"
    [[ -s $ZYMO/$s.sample.parquet && -s $ZYMO/$s/map_ref.faa ]] ||
        { echo "$s: no $ZYMO/$s.sample.parquet or map_ref.faa (lookup-zymo run.sh)" >&2; continue; }
    fetch_reads "$s"
    [[ -s $o.lines.parquet ]] || $PY "$X" extract --sample "$ZYMO/$s.sample.parquet" \
        --fastq ../reads/"${s}"_1.fastq.gz ../reads/"${s}"_2.fastq.gz --map "$p"_map.r1.tsv.gz "$p"_map.r2.tsv.gz \
        --out "$o"
    if [[ ! -s $o.sam ]]; then
        singularity exec --bind "$out" "$msif" minimap2 -t "$t" -ax sr --secondary=no \
            "$out/genes/genomes.fa" "$out/$s.expect_1.fq" "$out/$s.expect_2.fq" > "$o.sam.tmp"
        mv "$o.sam.tmp" "$o.sam"
    fi
    [[ -s $o/map_ref.dmnd ]] || d makedb --in "$ZYMO/$s/map_ref.faa" --db "$out/$s/map_ref" --threads "$t"
    # genes -> the map's reference: every protein within 1% of a gene's best, so its ties within 1 bit
    [[ -s $o/G.tsv ]] || d blastp --db "$out/$s/map_ref.dmnd" --query "$out/genes/genes.faa" --threads "$t" \
        --sensitive --top 1 --outfmt 6 qseqid sseqid bitscore pident qstart qend sstart send length qlen slen \
        --out "$out/$s/G.tsv"
    [[ -s $o.expected.parquet ]] || $PY "$X" expect --sam "$o.sam" --genes results/genes/genes.tsv \
        --gene-hits "$o/G.tsv" --out "$o"
    if [[ ${GATHER:-1} == 1 && ! -s $o.gather.json ]]; then
        # shellcheck disable=SC2086  # the lists are words
        $PY "$G" run --map "$p"_map.r1.tsv.gz "$p"_map.r2.tsv.gz --pairs "$o.lines.parquet" \
            --lookup-reads "$p"_lookup.reads.parquet --classes "$p"_lookup.classes.parquet --out "$o" \
            --scale ${SCALES:-0.25 0.5} --prior-weight ${WEIGHTS:-1 3 10} --iters ${ITERS:-100}
    fi
    calls=()
    for c in ${CALLS:-}; do calls+=("${c//"{s}"/$s}"); done
    for f in "$o".gather_*.parquet; do
        [[ -e $f ]] || continue
        n=${f#"$o".gather_} && calls+=("${n%.parquet}=$f")
    done
    $PY "$X" score --expected "$o.expected.parquet" --lines "$o.lines.parquet" \
        --lookup-reads "$p"_lookup.reads.parquet --classes "$p"_lookup.classes.parquet --name "$s" --out "$o" \
        ${calls[@]+--calls "${calls[@]}"}
done
{ head -1 -q results/*.expect.tsv | head -1; tail -q -n +2 results/*.expect.tsv; } > results/expect.tsv
echo finished
