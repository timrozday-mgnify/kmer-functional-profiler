#!/usr/bin/env bash
#SBATCH --job-name=kfp-error-model-zymo
#SBATCH --output=%x.%j.log
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --export=ALL
# The sequencing-error work of ../asm-vs-msa (README, "Sequencing error") on real reads: a Zymo mock against its own
# proteins, where each species is one strain (but D6331's five E. coli), so an extra haplotype or a called SNV is false.
# Per run, up to PER of the mock's proteins per depth bin (<3, 3-8, 8-20, 20-50, >=50x; pick.py), kfp-pileup call on
# them, then ../asm-vs-msa/methods.py under each arm of ARMS (EH, see its docstring) and tally.py. It checks:
#   1. the error model estimate() fits from the library with no reference against the error rate the truth gives
#      (every read base against its column's majority, per Q char): model.tsv, e_read + e_mol against against_majority
#   2. false calls by depth: P(real) >= 0.5 and >= 0.9, the Poisson test, >= 3 molecules; and whether the P >= 0.5
#      calls' expected false (sum of 1 - P) matches them (summary.tsv, group one-strain)
#   3. extra haplotypes per route and arm (asm_extra, msa_extra), the error copies of a one-strain gene; for asm also
#      asm_hap, its paths that DIAMOND puts on the target and that overlap its main path (asm_extra counts every
#      path of a component: other genes' and fragments too), asm_reassigned and asm_fragment
#   RUN=ERR2984773 sbatch run.sh
#   for r in ERR2984773 SRR12324253 SRR12829160 ERR2935805 SRR23926920 SRR32629731; do RUN=$r sbatch -J kfp-error-model-$r run.sh; done
#   PER=40  SEED=1  DIVMAX=0.03
#   ARMS='none mol mol,bq,test,emix,model,post mol,bq,test,emix,model,post,div mol,bq,test,emix,model,post,polish mol,bq,test,emix,model,post,polish,link'
#   the asm route's tip and parsimony rules (../asm-vs-msa README, "Real reads"), into the same results/:
#   ARMS='mol,bq,test,emix,model,post mol,bq,test,emix,model,post,tips mol,bq,test,emix,model,post,tips,uniq'
#   ARMS='mol,bq,test,emix,model,post,ends mol,bq,test,emix,model,post,tips,ends'
#   An arm whose results/<RUN>/<arm>/out0.msa.tsv exists is only re-tallied; remove that directory to rerun it.
#   BUNDLE=std|d6331   only for a run not among the six
# Needs ../lookup-map/results/<RUN>/reads_{1,2}.fastq.gz (lookup-map run.sh) and ../lookup-truth/results/genes/<b>.faa
# and .dmnd (lookup-truth setup). Takes ../zymo-snv/results/<RUN>/genes.r{1,2}.tsv if zymo-snv has run, else runs
# the same DIAMOND (--sensitive -F 15 --top 10, kfp-pileup call's fields).
# Read, in results/ (tar it home, with the per-site and haplotype files:
#   tar czf error-model-zymo.tgz results/*.tsv results/*/*.txt results/*/work/targets.tsv results/*/*/out0.* \
#       results/*/*/err0.json results/*/*/summary.tsv results/*/*/model.tsv results/*/work/call0/consensus.fna *.log)
#   summary.tsv   run, arm, depth bin, group (one-strain, or D6331's ecoli): targets, components, extra haplotypes,
#                 covered columns, calls by rule, expected false of the P >= 0.5 calls, and those calls by cause
#                 (high alt frequency: consensus error; divergent molecules: another gene's reads; the rest), and with polish or
#                 link the molecules link put in another haplotype and the consensus columns polish changed
#   model.tsv     run, arm, Q char: e_read, the truth's rate (against_majority, and _close without divergent
#                 molecules), bases, e_mol
#   <RUN>/<arm>/  out0.{asm,msa,snv,cov}.tsv, err0.json (the fitted model); <RUN>/pick.txt, <RUN>/<arm>.txt logs
source ../common.sh
: "${RUN:?a Zymo run, e.g. ERR2984773}"
case $RUN in
ERR2984773 | SRR12324253 | SRR12829160 | ERR2935805) b=std ;;
SRR23926920 | SRR32629731) b=d6331 ;;
*) b= ;;
esac
b=${BUNDLE:-$b}
[[ -n $b ]] || { echo "$RUN is not one of the six Zymo runs: set BUNDLE=std or d6331" >&2; exit 1; }
here=$(pwd) PY=$(cd "$REPO" && pwd)/.venv/bin/python METHODS=$(realpath ../asm-vs-msa/methods.py)
map=$(realpath ../lookup-map/results/"$RUN") genes=$(realpath ../lookup-truth/results/genes)
for f in "$map/reads_1.fastq.gz" "$map/reads_2.fastq.gz" "$genes/$b.faa"; do
    [[ -s $f ]] || { echo "no $f: run lookup-map (RUN=$RUN) and lookup-truth (setup) first" >&2; exit 1; }
done
out=results/$RUN && mkdir -p "$out" && out=$(realpath "$out") && work=$out/work && mkdir -p "$work"
t=${SLURM_CPUS_PER_TASK:-8}
# minimap2 for methods.py: the one on PATH, else a container behind a wrapper
if ! command -v minimap2 >/dev/null; then
    sif=$(realpath ../images)/minimap2-2.28.sif
    [[ -s $sif ]] || singularity pull "$sif" docker://quay.io/biocontainers/minimap2:2.28--he4a0461_0
    mkdir -p "$out/bin" && printf '#!/bin/sh\nexec singularity exec --bind %s "%s" minimap2 "$@"\n' "$work" "$sif" > "$out/bin/minimap2"
    chmod +x "$out/bin/minimap2" && export PATH=$out/bin:$PATH
fi
dsif=$(realpath ../images)/diamond-2.2.8.sif
[[ -s $dsif ]] || singularity pull "$dsif" docker://quay.io/biocontainers/diamond:2.2.8--he361c42_0
# DIAMOND lines against the mock's proteins: zymo-snv's, else made here
lines=../zymo-snv/results/$RUN
if [[ -s $lines/genes.r2.tsv ]]; then
    lines=$(realpath "$lines")
else
    lines=$out
    if [[ ! -s $lines/genes.r2.tsv ]]; then
        [[ -s $genes/$b.dmnd ]] || { echo "no $genes/$b.dmnd: run lookup-truth (setup) first" >&2; exit 1; }
        for m in 1 2; do
            singularity exec --bind "$out" --bind "$map" --bind "$genes" "$dsif" diamond blastx --db "$genes/$b.dmnd" \
                --query "$map/reads_$m.fastq.gz" --threads "$t" --sensitive -F 15 --top 10 \
                --outfmt 6 qseqid sseqid bitscore qstart qend sstart send qframe btop --out "$out/genes.r$m.tsv.tmp"
            mv "$out/genes.r$m.tsv.tmp" "$out/genes.r$m.tsv"
        done
    fi
fi
if [[ ! -s $work/targets.tsv ]]; then
    $PY pick.py "$lines/genes.r1.tsv" "$lines/genes.r2.tsv" "$map/reads_1.fastq.gz" "$map/reads_2.fastq.gz" \
        "$genes/$b.faa" "$work" "${PER:-40}" "${SEED:-1}" | tee "$out/pick.txt"
fi
[[ -s $work/call0/consensus.fna ]] ||
    "$REPO/.venv/bin/kfp-pileup" call "$work/ref" "$work/call0" "$work/d0.r1.tsv" "$work/d0.r2.tsv" \
        --reads "$work/d0_1.fq" --reads "$work/d0_2.fq" --threads "$t" > "$out/call.txt" 2>&1
tm=() && /usr/bin/time -v true 2>/dev/null && tm=(/usr/bin/time -v)  # GNU time: peak memory in <arm>.txt
for eh in ${ARMS:-none mol mol,bq,test,emix,model,post mol,bq,test,emix,model,post,div mol,bq,test,emix,model,post,polish mol,bq,test,emix,model,post,polish,link}; do
    arm=${eh//,/+}
    [[ $eh == none ]] && eh=
    if [[ ! -s $out/$arm/out0.msa.tsv ]]; then
        echo "$(date +%T) $RUN $arm" >&2
        rm -f "$work"/out0.* "$work"/err0.json
        (cd "$work" && EH=$eh ${tm[@]+"${tm[@]}"} $PY "$METHODS" "$work" 0) > "$out/$arm.txt" 2>&1
        rm -rf "$out/$arm" && mkdir -p "$out/$arm" && mv "$work"/out0.* "$out/$arm/"
        [[ ! -s $work/err0.json ]] || mv "$work/err0.json" "$out/$arm/"
    fi
    # the asm paths against the mock's proteins: tally.py counts a path as a haplotype of a target
    # only where its best protein is that target and it overlaps the target's main path
    a=$out/$arm/out0.asm
    if [[ -s $a.tsv && ! -s $a.p2g.tsv ]]; then
        awk -F'\t' '{print ">"NR-1"\n"$5}' "$a.tsv" > "$a.fa"
        singularity exec --bind "$out" --bind "$genes" "$dsif" diamond blastx --db "$genes/$b.dmnd" --query "$a.fa" \
            --threads "$t" --sensitive -k 5 --outfmt 6 qseqid sseqid pident length qstart qend sstart send bitscore \
            --out "$a.p2g.tsv.tmp" && mv "$a.p2g.tsv.tmp" "$a.p2g.tsv"
    fi
done
# every arm of this run, ARMS or not, so the tables below share one set of columns
for d in "$out"/*/; do
    arm=$(basename "$d")
    [[ $arm == work || $arm == bin || ! -s $d/out0.msa.tsv ]] || $PY "$here/tally.py" "$work/targets.tsv" "$d" "$RUN" "$arm" "$b"
done
# every run's tables so far, rebuilt (a rerun replaces rows instead of adding them)
for t in summary model; do
    fs=(results/*/*/$t.tsv) && [[ -s ${fs[0]} ]] || continue
    { head -n 1 "${fs[0]}" && tail -q -n +2 "${fs[@]}"; } > results/$t.tsv
done
column -t results/summary.tsv >&2
[[ ! -s results/model.tsv ]] || column -t results/model.tsv >&2
echo finished
