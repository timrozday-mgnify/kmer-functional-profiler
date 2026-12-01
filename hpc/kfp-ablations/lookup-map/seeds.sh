#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-seeds
#SBATCH --output=%x.%j.log
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --export=ALL
# The plan's option 3 (a per-sample spaced-seed index, a two-seed diagonal filter, seed_align: crates/core's seedmap)
# timed a seed shape at a time against run.sh's DIAMOND on the same reads (its first 2 M pairs) and reference.
#   RUN=ERR2935805 sbatch seeds.sh        one job a library; every library run.sh has done:
#   for d in results/*/r1.tsv; do r=$(basename "$(dirname "$d")"); RUN=$r sbatch -J "kfp-lookup-seeds-$r" seeds.sh; done
#   SHAPES='10110001 110100011,110010101 11111 111111'  (Golomb, the two 5-of-9 rulers, contiguous k5 and k6)
#   MAXOCC=2000  a key with more positions is not used (keys_masked says how many); MAXCAND=64  CHAIN_K=3
#   ../images/kfp-seedmap.tar (crates/core/Dockerfile.seedmap)
# Read results/<RUN>/seeds.tsv (and results/seeds.tsv, every library): a row a shape, DIAMOND's first, with CPU-h,
# wall h, peak RSS GB (/usr/bin/time -v, both mates), index GB and build s, keys masked, mates aligned, the share of
# DIAMOND's mates the shape aligns and of those with DIAMOND's best protein among its hits (mapref.py compare).
source ../common.sh
: "${RUN:?the library ENA run}"
out=results/$RUN && o=$(realpath "$out")
[[ -s $out/r1.tsv && -s $out/r2.tsv && -s $out/reads_1.fastq.gz ]] || { echo "no run.sh output in $out" >&2; exit 1; }
PY=$REPO/.venv/bin/python MAPREF=$WF/pfam-anchor/lookup/mapref.py
sif=$(sif kfp-seedmap)
t=${SLURM_CPUS_PER_TASK:-16}
for s in ${SHAPES:-10110001 110100011,110010101 11111 111111}; do
    n=seeds.${s//,/_}
    [[ -s $out/$n.compare.json ]] && continue
    : > "$out/$n.time"
    SINGULARITYENV_RAYON_NUM_THREADS=$t APPTAINERENV_RAYON_NUM_THREADS=$t \
        SINGULARITYENV_MAXOCC=${MAXOCC:-2000} SINGULARITYENV_MAXCAND=${MAXCAND:-64} SINGULARITYENV_CHAIN_K=${CHAIN_K:-3} \
        /usr/bin/time -v -o "$out/$n.time" singularity exec --bind "$o" "$sif" \
        seedmap "$o/ref.faa" "$s" "$o/$n" "$o/reads_1.fastq.gz" "$o/reads_2.fastq.gz"
    $PY "$MAPREF" compare --diamond "$out/r1.tsv" "$out/r2.tsv" --other "$out/$n.r1.tsv" "$out/$n.r2.tsv" \
        --name "$s" --out "$out/$n"
    [[ ${KEEP:-0} == 1 ]] || rm -f "$out/$n".r[12].tsv
done
# a row a mapper: DIAMOND's from run.sh's diamond.time, the shapes' from their time, JSON and compare
$PY - "$RUN" "$out" <<'PY'
import glob, json, re, sys
import polars as pl
run, out = sys.argv[1], sys.argv[2]
def time(p):
    t = open(p).read()
    cpu = sum(float(x) for x in re.findall(r"(?:User|System) time \(seconds\): ([\d.]+)", t))
    wall = 0.0
    for x in re.findall(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", t):
        s = 0.0
        for v in x.split(":"):
            s = s * 60 + float(v)
        wall += s
    rss = max(int(x) for x in re.findall(r"Maximum resident set size \(kbytes\): (\d+)", t))
    return {"cpu_h": cpu / 3600, "wall_h": wall / 3600, "peak_rss_gb": rss / 2**20}
s = json.load(open(f"{out}/map.summary.json"))
rows = [{"run": run, "mapper": "diamond", **time(f"{out}/diamond.time"), "mates_aligned": s["mates_aligned"],
         "of_diamond_aligned": 1.0, "of_diamond_best_protein": 1.0}]
for c in sorted(glob.glob(f"{out}/seeds.*.compare.json")):
    p = c.removesuffix(".compare.json")
    j, m = json.load(open(f"{p}.json")), json.load(open(c))
    rows.append({"run": run, "mapper": m["name"], **time(f"{p}.time"), "index_gb": j["index_bytes"] / 2**30,
                 "index_s": j["index_s"], "keys_masked": j["keys_masked"], "mates_aligned": j["mates_aligned"],
                 "of_diamond_aligned": m["of_diamond_aligned"], "of_diamond_best_protein": m["of_diamond_best_protein"],
                 "other_only_mates": m["other_only_mates"]})
pl.DataFrame(rows, infer_schema_length=None).write_csv(f"{out}/seeds.tsv", separator="\t", float_precision=4)
PY
column -t "$out/seeds.tsv"
{ head -1 -q results/*/seeds.tsv | head -1; tail -q -n +2 results/*/seeds.tsv; } > results/seeds.tsv
