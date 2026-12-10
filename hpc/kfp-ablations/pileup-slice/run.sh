#!/usr/bin/env bash
#SBATCH --job-name=kfp-pileup-slice
#SBATCH --output=%x.%j.log
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --export=ALL
# A full-depth slice of one Zymo run's kap map output, small enough for pileup development on a laptop, and the
# whole-sample gather (map_gather.py: em_flat, the pair-joint em_joint, the coverage-weighted em_cover and the start-uniformity em_uniform) for the slice's and the bench's pairs.
#   RESULTS=<raw-reads>/hpc/pfam-arms/results/kfpfam_top sbatch run.sh
#   RESULTS   the arm's results: <sample>/function-summary/pfam/<sample>_pfam_{map.r1,map.r2}.tsv.gz, _lookup.*
#   SAMPLE=ERR2984773   GENES=40 (genes a genome, drawn at random, seed 1)
# Needs ../lookup-expect run for the sample first (results/genes/genes.tsv, results/<sample>/G.tsv, the bench).
# Slice: the genes' proteins (each within 1 bit of the gene's best in G.tsv), every read pair with a map line on one
# of them, and all those pairs' map lines (their lines on other proteins too, which the weights need) and reads
# (ENA's: fastp trims no 5' bases, so DIAMOND's read positions hold). Read, in results/<sample>/ (tar it home):
#   genes.tsv           the genes drawn and their proteins (G.tsv's columns)
#   slice.r{1,2}.tsv.gz, slice_{1,2}.fq.gz    the slice's map lines and reads
#   full.gather_em_{flat,joint,cover,uniform}_s0.25.parquet  the gather's calls (pair, mate, protein), slice and bench pairs
#   full.expect.tsv     the bench (zymo_expect.py score) with those gathers, over every map line of the sample
#   full.gather.json    sizes, iterations; em_cover and em_uniform: proteins with 10+ called mates and those down-weighted below 0.5
# ZYMO=../lookup-zymo/results: its <sample>/map_ref.faa, the map's reference (em_cover's and em_uniform's protein lengths)
source ../common.sh
: "${RESULTS:?the arm results directory}"
s=${SAMPLE:-ERR2984773} n=${GENES:-40}
E=$(realpath ../lookup-expect/results) Z=$(realpath "${ZYMO:-../lookup-zymo/results}")
PY=$REPO/.venv/bin/python X=$WF/pfam-anchor/lookup/zymo_expect.py G=$WF/pfam-anchor/lookup/map_gather.py
p=$RESULTS/$s/function-summary/pfam/${s}_pfam
o=results/$s && mkdir -p "$o"
[[ -s $E/$s/G.tsv && -s $E/$s.lines.parquet ]] || { echo "$s: run ../lookup-expect first" >&2; exit 1; }
[[ -s $Z/$s/map_ref.faa ]] || { echo "$s: no $Z/$s/map_ref.faa (lookup-zymo run.sh)" >&2; exit 1; }
fetch_reads "$s"

[[ -s $o/proteins.txt ]] || $PY - "$E/$s/G.tsv" "$n" "$o" <<'EOF'
import sys
import polars as pl
hits, n, o = sys.argv[1], int(sys.argv[2]), sys.argv[3]
cols = ["gene", "protein", "bits", "pident", "qs", "qe", "ss", "se", "length", "qlen", "slen"]
g = pl.read_csv(hits, separator="\t", has_header=False, new_columns=cols,
                schema_overrides={"protein": pl.Int64, "bits": pl.Float64, "pident": pl.Float64})
g = g.filter(pl.col("bits") >= pl.col("bits").max().over("gene") - 1.0)
drawn = (g.select("gene").unique().sort("gene")
         .with_columns(genome=pl.col("gene").str.split("|").list.first())
         .filter(pl.int_range(pl.len()).shuffle(seed=1).over("genome") < n))
g = g.join(drawn, on="gene").drop("genome")
g.write_csv(f"{o}/genes.tsv", separator="\t")
g.select("protein").unique().sort("protein").write_csv(f"{o}/proteins.txt", include_header=False)
print(f"{drawn.height} genes, {g['protein'].n_unique()} proteins", file=sys.stderr)
EOF
# a map line's read is its pair (the mate's /1 or /2, if any, dropped)
if [[ ! -s $o/ids.txt ]]; then
    for r in r1 r2; do
        zcat "${p}_map.$r.tsv.gz" |
            awk -F '\t' 'NR==FNR{w[$1];next} ($2 in w){q=$1; sub(/\/[12]$/,"",q); print q}' "$o/proteins.txt" -
    done | sort -u > "$o/ids.tmp" && mv "$o/ids.tmp" "$o/ids.txt"
fi
for r in r1 r2; do
    [[ -s $o/slice.$r.tsv.gz ]] && continue
    zcat "${p}_map.$r.tsv.gz" | awk -F '\t' 'NR==FNR{k[$1];next} {q=$1; sub(/\/[12]$/,"",q)} q in k' "$o/ids.txt" - |
        gzip > "$o/slice.$r.tmp.gz" && mv "$o/slice.$r.tmp.gz" "$o/slice.$r.tsv.gz"
done
for i in 1 2; do
    [[ -s $o/slice_$i.fq.gz ]] && continue
    zcat ../reads/"${s}"_$i.fastq.gz |
        awk 'NR==FNR{k[$1];next} FNR%4==1{q=substr($1,2); sub(/\/[12]$/,"",q); keep=(q in k)} keep' "$o/ids.txt" - |
        gzip > "$o/slice_$i.tmp.gz" && mv "$o/slice_$i.tmp.gz" "$o/slice_$i.fq.gz"
done
echo "$(wc -l < "$o/ids.txt") pairs, $(zcat "$o/slice.r1.tsv.gz" "$o/slice.r2.tsv.gz" | wc -l) map lines" >&2

# the gather over every line of the sample; calls kept for the slice's pairs and the bench's
[[ -s $o/pairs.parquet ]] || $PY - "$o/ids.txt" "$E/$s.lines.parquet" "$o/pairs.parquet" <<'EOF'
import sys
import polars as pl
ids = pl.read_csv(sys.argv[1], has_header=False, new_columns=["pair"], schema={"pair": pl.String})
bench = pl.read_parquet(sys.argv[2], columns=["pair"])
pl.concat([ids, bench]).unique().write_parquet(sys.argv[3])
EOF
[[ -s $o/full.gather.json ]] || $PY "$G" run --map "$p"_map.r1.tsv.gz "$p"_map.r2.tsv.gz --pairs "$o/pairs.parquet" \
    --lookup-reads "$p"_lookup.reads.parquet --classes "$p"_lookup.classes.parquet --out "$o/full" \
    --scale 0.25 --prior-weight --iters 400 --joint --ref-faa "$Z/$s/map_ref.faa"
$PY "$X" score --expected "$E/$s.expected.parquet" --lines "$E/$s.lines.parquet" \
    --lookup-reads "$p"_lookup.reads.parquet --classes "$p"_lookup.classes.parquet --name "$s" --out "$o/full" \
    --calls em_flat="$o/full.gather_em_flat_s0.25.parquet" em_joint="$o/full.gather_em_joint_s0.25.parquet" \
    em_cover="$o/full.gather_em_cover_s0.25.parquet" \
    em_uniform="$o/full.gather_em_uniform_s0.25.parquet"
echo finished
