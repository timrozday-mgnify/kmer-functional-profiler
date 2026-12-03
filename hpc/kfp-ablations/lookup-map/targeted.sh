#!/usr/bin/env bash
#SBATCH --job-name=kfp-lookup-targeted
#SBATCH --output=%x.%j.log
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --export=ALL
# kap map, measured on a library's first PAIRS read pairs (docs/pfam-anchor-plan.md, "kap map: reads the lookup already
# assigned, and reps then members"). Four mappers, every one written in kfp-pileup call's columns:
#   diamond_full  DIAMOND against full.faa (the lookup's candidates and their equivalents): the baseline
#   diamond_reps  DIAMOND against reps.faa (the candidates alone)
#   two_tier      diamond_reps, then each mate against its hits and their equivalents (seedmap pairs mode), in
#                 the frames DIAMOND aligned it in; DIAMOND's lines kept for mates tier 2 does not align
#   kap           pairs the lookup called by seedmap pairs mode against their own targets, no search; the other
#                 mates (pairs not called, and called mates that align to none of their targets) by DIAMOND
#                 against reps.faa, then tier 2 as two_tier
#   RUN=ERR2935805 sbatch targeted.sh        after targets.sh; one job a library:
#   for d in results/*/targeted/pairs.tsv; do r=$(basename "$(dirname "$(dirname "$d")")"); RUN=$r sbatch -J "kfp-lookup-targeted-$r" targeted.sh; done
#   PAIRS=2000000 (reuses run.sh's reads)  FLOOR=0.4  DIAMOND_ARGS='--sensitive -F 15 --top 10'
#   ../images/kfp-seedmap.tar (crates/core/Dockerfile.seedmap, from the commit that added pairs mode)
# Read results/<RUN>/targeted/:
#   targeted.tsv   a row a mapper: CPU-h, wall h, peak RSS GB (/usr/bin/time -v, every step), mates aligned, the share
#                  of diamond_full's mates it aligns, of those with diamond_full's top line among its hits
#                  (best_protein), and tie-aware (mapref.py compare, TIE 1 bit): with one of its tied best
#                  proteins among diamond_full's tied best (best_tied), and diamond_full's score of its best pick
#                  over diamond_full's best (pick_score: median, share >= .95)
#   covered.json   of the mates the lookup called, and the other mates of called pairs: the share with one of
#                  diamond_full's tied best proteins among the pair's targets (what skipping the search can lose)
# Tier 2's outputs are t2_* (from 2026-12-03: tier-1 frames, tier-1 lines kept); a directory from the first version
# reruns only seedmap's steps and the comparisons, not DIAMOND.
#   targets.json   pairs, targets a pair, the two references' sizes
#   <mapper>.r{1,2}.tsv the lines (call's columns, then pident length for seedmap's)
source ../common.sh
: "${RUN:?the library ENA run}"
out=results/$RUN/targeted && o=$(realpath "$out")
[[ -s $out/pairs.tsv ]] || { echo "no $out/pairs.tsv: targets.sh first" >&2; exit 1; }
PY=$REPO/.venv/bin/python MAPREF=$WF/pfam-anchor/lookup/mapref.py
fetch_pairs "results/$RUN/reads" "${PAIRS:-2000000}" "$RUN"
r=$(realpath "results/$RUN") && q1=$r/reads_1.fastq.gz q2=$r/reads_2.fastq.gz
lookup=$($PY -c 'import json, sys; print(json.load(open(sys.argv[1]))["lookup"])' "$out/targets.json")
classes=${lookup%.reads.parquet}.classes.parquet
[[ -s $classes ]] || { echo "no $classes: the lookup predates the classes (rebuild kfp-lookup, rerun lookup-profile)" >&2; exit 1; }
dsif=$(realpath ../images)/diamond-2.2.8.sif
[[ -s $dsif ]] || singularity pull "$dsif" docker://quay.io/biocontainers/diamond:2.2.8--he361c42_0
ssif=$(sif kfp-seedmap)
t=${SLURM_CPUS_PER_TASK:-16}
x=(singularity exec --bind "$r" --bind "$(dirname "$(realpath "$classes")")")  # /usr/bin/time runs no function
for db in full reps; do
    [[ -s $out/$db.dmnd ]] || "${x[@]}" "$dsif" diamond makedb --in "$o/$db.faa" --db "$o/$db" --threads "$t"
done
# diamond NAME DB READS_1 READS_2: lines in call's columns, timed into NAME.time
diamond() {
    local name=$1 db=$2 m
    [[ -s $out/$name.time ]] && return
    : > "$out/$name.time.tmp"
    for m in 1 2; do
        # shellcheck disable=SC2086  # DIAMOND_ARGS is several options
        /usr/bin/time -v -a -o "$out/$name.time.tmp" "${x[@]}" "$dsif" diamond blastx --db "$o/$db.dmnd" \
            --query "${@:2+m:1}" --threads "$t" ${DIAMOND_ARGS:---sensitive -F 15 --top 10} \
            --outfmt 6 qseqid sseqid bitscore qstart qend sstart send qframe btop pident length \
            --out "$o/$name.r$m.tsv"
    done
    mv "$out/$name.time.tmp" "$out/$name.time"
}
# seedmap_pairs NAME PAIRS READS_1 READS_2: seedmap's pairs mode against full.faa, timed into NAME.time
seedmap_pairs() {
    local name=$1
    [[ -s $out/$name.time ]] && return
    SINGULARITYENV_RAYON_NUM_THREADS=$t APPTAINERENV_RAYON_NUM_THREADS=$t \
        /usr/bin/time -v -o "$out/$name.time.tmp" "${x[@]}" "$ssif" seedmap "$o/full.faa" "pairs=$o/$2" "$o/$name" "$3" "$4"
    mv "$out/$name.time.tmp" "$out/$name.time"
}
diamond diamond_full full "$q1" "$q2"
diamond diamond_reps reps "$q1" "$q2"
# two_tier: every mate DIAMOND aligned to a candidate, against that candidate's equivalents in its tier-1 frames
[[ -s $out/t2_all.pairs.tsv ]] || $PY "$MAPREF" tier2 --lines "$out"/diamond_reps.r[12].tsv --classes "$classes" \
    --out "$out/t2_all.pairs.tsv"
seedmap_pairs t2_all t2_all.pairs.tsv "$q1" "$q2"
# kap: the called pairs with no search; the rest by DIAMOND, then tier 2. called.rest.r*.fastq (the rest) are deleted
# at the end: seedmap's called step runs again to remake them when tier 2 has not run on them
[[ -s $out/t2_rest.time || -s $out/called.rest.r1.fastq ]] || rm -f "$out/called.time"
seedmap_pairs called pairs.tsv "$q1" "$q2"
diamond rest_reps reps "$o/called.rest.r1.fastq" "$o/called.rest.r2.fastq"
[[ -s $out/t2_rest.pairs.tsv ]] || $PY "$MAPREF" tier2 --lines "$out"/rest_reps.r[12].tsv --classes "$classes" \
    --out "$out/t2_rest.pairs.tsv"
seedmap_pairs t2_rest t2_rest.pairs.tsv "$o/called.rest.r1.fastq" "$o/called.rest.r2.fastq"
rm -f "$out"/*.rest.r[12].fastq
# tier 2's lines, then tier 1's for the mates tier 2 does not align (a mate's lines stay together, as call reads them)
fallback() { awk -F'\t' 'NR == FNR { seen[$1]; print; next } !($1 in seen)' "$1" "$2"; }
for m in 1 2; do
    fallback "$out/t2_all.r$m.tsv" "$out/diamond_reps.r$m.tsv" > "$out/two_tier.r$m.tsv"
    { cat "$out/called.r$m.tsv"; fallback "$out/t2_rest.r$m.tsv" "$out/rest_reps.r$m.tsv"; } > "$out/kap.r$m.tsv"
done
rm -f "$out"/tier2_*  # the first version's tier 2
$PY "$MAPREF" covered --reads "$lookup" --pairs "$out/pairs.tsv" --full "$out"/diamond_full.r[12].tsv \
    --floor "${FLOOR:-0.4}" --out "$out/targeted"
for n in diamond_reps two_tier kap called; do
    $PY "$MAPREF" compare --diamond "$out"/diamond_full.r[12].tsv --other "$out/$n.r1.tsv" "$out/$n.r2.tsv" \
        --name "$n" --out "$out/$n"
done
$PY - "$RUN" "$out" <<'PY'
import json, re, sys
import polars as pl
run, out = sys.argv[1], sys.argv[2]
def time(*names):
    cpu = wall = rss = 0.0
    for n in names:
        t = open(f"{out}/{n}.time").read()
        cpu += sum(float(x) for x in re.findall(r"(?:User|System) time \(seconds\): ([\d.]+)", t))
        for x in re.findall(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", t):
            s = 0.0
            for v in x.split(":"):
                s = s * 60 + float(v)
            wall += s
        rss = max([rss] + [int(x) / 2**20 for x in re.findall(r"Maximum resident set size \(kbytes\): (\d+)", t)])
    return {"cpu_h": cpu / 3600, "wall_h": wall / 3600, "peak_rss_gb": rss}
steps = {"diamond_full": ["diamond_full"], "diamond_reps": ["diamond_reps"],
         "two_tier": ["diamond_reps", "t2_all"], "kap": ["called", "rest_reps", "t2_rest"],
         "called": ["called"]}
rows = []
for n, s in steps.items():
    c = json.load(open(f"{out}/{n}.compare.json")) if n != "diamond_full" else None
    full_mates = json.load(open(f"{out}/kap.compare.json"))["diamond_mates"]
    rows.append({"run": run, "mapper": n, **time(*s),
                 "mates_aligned": c["other_mates"] if c else full_mates,
                 "of_full_aligned": c["of_diamond_aligned"] if c else 1.0,
                 "of_full_best_protein": c["of_diamond_best_protein"] if c else 1.0,
                 "of_full_best_tied": c["of_diamond_best_tied"] if c else 1.0,
                 "pick_score_median": c["pick_score_median"] if c else 1.0,
                 "pick_score_95": c["pick_score_95"] if c else 1.0,
                 "other_only_mates": c["other_only_mates"] if c else 0})
pl.DataFrame(rows, infer_schema_length=None).write_csv(f"{out}/targeted.tsv", separator="\t", float_precision=4)
PY
column -t "$out/targeted.tsv"
cat "$out/targeted.covered.json" "$out/targets.json"
{ head -1 -q results/*/targeted/targeted.tsv | head -1; tail -q -n +2 results/*/targeted/targeted.tsv; } > results/targeted.tsv
