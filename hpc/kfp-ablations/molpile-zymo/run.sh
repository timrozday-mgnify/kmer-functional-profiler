#!/usr/bin/env bash
#SBATCH --job-name=kfp-molpile-zymo
#SBATCH --output=%x.%j.log
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --export=ALL
# molpile (crates/core/src/bin/molpile.rs: ../asm-vs-msa/methods.py's msa route, molecules to P(real), in Rust) on
# the Zymo runs, in five parts:
#   parity  error-model-zymo's 200 targets (its call0 consensus and reads), molpile on one thread under ARMS (the
#           methods.py arms they match: base = mol,bq,test,emix,model,post), tallied as error-model-zymo tallies
#           methods.py, and per site against methods.py's P(real) where error-model-zymo ran that arm
#   full    every mock protein with >= 20 mates (pick.py PER=all): kfp-pileup call, minimap2 -ax sr, sort by target,
#           molpile --polish --link on all threads with the error model fitted on all targets
#   frac    the error model fitted on FRACS of the full run's targets (by name hash), then the calls with it: model
#           and P >= 0.5 calls against the all-targets fit, and the seconds of each pass
#   asm     methods.py's local assemblies (ROUTES=asm, EH=mol) on the full pick, one thread, timed per component (the
#           deep targets' cost, which the 200-target sample under-weights)
#   compete error-model-zymo's 200 targets and reads again, mapped (as pairs, secondaries kept) to their own consensus
#           plus every other target the full run called, so a relative's read can go to its own gene; molpile under
#           CARMS, tallied on the 200 (compete+<arm>, beside molpile+<arm>), and compete.txt (compare.py ambig): reads
#           that left for a competitor, and how close each read's best other target is. Needs the full part's call.
# Each step under /usr/bin/time -v.
#   RUN=ERR2984773 sbatch run.sh
#   for r in ERR2984773 SRR12324253 SRR12829160 ERR2935805 SRR23926920 SRR32629731; do RUN=$r sbatch -J kfp-molpile-$r run.sh; done
#   ARMS='base div polish polish,link'  FRACS='0.01 0.03 0.1 0.3'  PARTS='parity full frac asm compete'  CARMS='base polish,link'
# Needs ../images/kfp-molpile.tar (crates/core/Dockerfile.molpile), error-model-zymo run for RUN (its work/, and
# its genes.r{1,2}.tsv or zymo-snv's), ../lookup-map/results/<RUN>/reads_{1,2}.fastq.gz and
# ../lookup-truth/results/genes/<b>.faa. A step whose output exists is not rerun; remove it to rerun.
# Read, in results/ (tar it home:
#   tar czf molpile-zymo.tgz results/*.tsv results/*/*.txt results/*/*/*.txt results/*/*/out0.json \
#       results/*/*/out0.model.tsv results/*/*/summary.tsv results/*/full/f*.json results/*/full/f*.model.tsv *.log)
#   summary.tsv   tally.py's table for molpile's arms (beside error-model-zymo's results/summary.tsv for methods.py's)
#   times.tsv     run, step, wall s, CPU s, peak RSS MB
#   <RUN>/parity.txt   per arm, molpile against methods.py: sites, P >= 0.5 and test agreement, the two models
#   <RUN>/frac.txt     per fraction: model targets, seconds, e_mol and worst e_read ratio to the full fit, calls
#   <RUN>/asm.txt      assembly seconds by component size (pairs), and the slowest components
#   <RUN>/compete.txt  reads whose primary is a competitor; per read, its primary AS against its best other target's
source ../common.sh
: "${RUN:?a Zymo run, e.g. ERR2984773}"
case $RUN in
ERR2984773 | SRR12324253 | SRR12829160 | ERR2935805) b=std ;;
SRR23926920 | SRR32629731) b=d6331 ;;
*) b= ;;
esac
b=${BUNDLE:-$b}
[[ -n $b ]] || { echo "$RUN is not one of the six Zymo runs: set BUNDLE=std or d6331" >&2; exit 1; }
here=$(pwd) PY=$(cd "$REPO" && pwd)/.venv/bin/python sif=$(sif kfp-molpile) top=$(realpath ..)
emz=$(realpath ../error-model-zymo/results/"$RUN")
map=$(realpath ../lookup-map/results/"$RUN") genes=$(realpath ../lookup-truth/results/genes)
[[ -s $emz/work/call0/consensus.fna ]] || { echo "no $emz/work/call0: run error-model-zymo (RUN=$RUN) first" >&2; exit 1; }
out=results/$RUN && mkdir -p "$out" && out=$(realpath "$out")
t=${SLURM_CPUS_PER_TASK:-16} tmp=${TMPDIR:-$out}
mp() { singularity exec --bind "$top" --bind "$tmp" "$sif" "$@"; }
# timed STEP CMD...: CMD under /usr/bin/time -v (in the container), its report in $out/STEP.time.txt
timed() {
    local s=$1 && shift
    mp /usr/bin/time -v -o "$out/$s.time.txt" "$@"
}
# CONS R1 R2 SAM STEP [OPTS]: the reads mapped (minimap2 -ax sr OPTS), records sorted by target (molpile reads a
# target at a time)
mapsort() {
    # shellcheck disable=SC2086
    timed "$5.map" minimap2 -ax sr ${6:-} -t "$t" "$1" "$2" "$3" -o "$4.unsorted"
    mp awk '!/^@/{exit} {print}' "$4.unsorted" > "$4.tmp"
    timed "$5.sort" bash -c "grep -v '^@' '$4.unsorted' | LC_ALL=C sort -s -t\$'\t' -k3,3 -S 40% --parallel=$t -T '$tmp' >> '$4.tmp'"
    mv "$4.tmp" "$4" && rm "$4.unsorted"
}
flags() { case $1 in base) ;; div) echo --div 0.03 ;; polish) echo --polish ;; polish,link) echo --polish --link ;; esac; }
methods_arm() { case $1 in base) echo mol+bq+test+emix+model+post ;; *) echo "mol+bq+test+emix+model+post+${1//,/+}" ;; esac; }
parts=${PARTS:-parity full frac asm compete}
fw=$out/full

if [[ $parts == *parity* ]]; then
    w=$emz/work
    [[ -s $out/parity.sam ]] || mapsort "$w/call0/consensus.fna" "$w/d0_1.fq" "$w/d0_2.fq" "$out/parity.sam" parity
    : > "$out/parity.txt"
    for arm in ${ARMS:-base div polish polish,link}; do
        d=$out/molpile+${arm//,/+}
        if [[ ! -s $d/out0.snv.tsv ]]; then
            echo "$(date +%T) $RUN parity $arm" >&2
            mkdir -p "$d"
            # shellcheck disable=SC2046
            timed "parity.${arm//,/+}" molpile "$w/call0/consensus.fna" "$out/parity.sam" "$d/out0" --threads 1 $(flags "$arm")
        fi
        $PY ../error-model-zymo/tally.py "$w/targets.tsv" "$d" "$RUN" "molpile+${arm//,/+}" "$b"
        m=$emz/$(methods_arm "$arm")
        if [[ -s $m/out0.snv.tsv ]]; then
            { echo "== $arm (methods.py: $(basename "$m"))" && $PY "$here/compare.py" parity "$m" "$d"; } >> "$out/parity.txt"
        fi
    done
fi

if [[ $parts == *full* || $parts == *frac* || $parts == *asm* ]]; then
    fw=$out/full && mkdir -p "$fw"
    lines=../zymo-snv/results/$RUN
    [[ -s $lines/genes.r2.tsv ]] || lines=$emz
    if [[ ! -s $fw/targets.tsv ]]; then
        $PY ../error-model-zymo/pick.py "$lines/genes.r1.tsv" "$lines/genes.r2.tsv" "$map/reads_1.fastq.gz" \
            "$map/reads_2.fastq.gz" "$genes/$b.faa" "$fw" 1000000000 1 > "$out/full.pick.txt"
    fi
    if [[ ! -s $fw/call0/consensus.fna ]]; then
        echo "$(date +%T) $RUN call" >&2
        tm=() && /usr/bin/time -v true 2>/dev/null && tm=(/usr/bin/time -v -o "$out/full.call.time.txt")
        ${tm[@]+"${tm[@]}"} "$REPO/.venv/bin/kfp-pileup" call "$fw/ref" "$fw/call0" \
            "$fw/d0.r1.tsv" "$fw/d0.r2.tsv" --reads "$fw/d0_1.fq" --reads "$fw/d0_2.fq" --threads "$t" > "$out/full.call.txt" 2>&1
    fi
    [[ $parts == *full* || $parts == *frac* ]] || fw_only=1
    [[ -n ${fw_only:-} || -s $fw/all.sam ]] || mapsort "$fw/call0/consensus.fna" "$fw/d0_1.fq" "$fw/d0_2.fq" "$fw/all.sam" full
    if [[ -z ${fw_only:-} && ! -s $fw/out0.snv.tsv ]]; then
        echo "$(date +%T) $RUN full" >&2
        timed full.molpile molpile "$fw/call0/consensus.fna" "$fw/all.sam" "$fw/out0" --threads "$t" --polish --link
    fi
fi

if [[ $parts == *asm* ]]; then
    if [[ ! -s $fw/out0.asmtime.tsv ]]; then
        echo "$(date +%T) $RUN asm" >&2
        tm=() && /usr/bin/time -v true 2>/dev/null && tm=(/usr/bin/time -v -o "$out/full.asm.time.txt")
        (cd "$fw" && ROUTES=asm EH=mol ${tm[@]+"${tm[@]}"} $PY "$(realpath "$here/../asm-vs-msa/methods.py")" "$fw" 0) \
            > "$out/full.asm.txt" 2>&1
    fi
    $PY "$here/compare.py" asmtime "$fw/out0.asmtime.tsv" > "$out/asm.txt"
fi

if [[ $parts == *frac* ]]; then
    for f in ${FRACS:-0.01 0.03 0.1 0.3}; do
        [[ -s $fw/f$f.snv.tsv ]] && continue
        echo "$(date +%T) $RUN frac $f" >&2
        timed "frac.$f" molpile "$fw/call0/consensus.fna" "$fw/all.sam" "$fw/f$f" --threads "$t" --polish --link --frac "$f"
    done
    $PY "$here/compare.py" frac "$fw/out0" $(for f in ${FRACS:-0.01 0.03 0.1 0.3}; do echo "$fw/f$f"; done) > "$out/frac.txt"
fi

if [[ $parts == *compete* ]]; then
    w=$emz/work cw=$out/compete && mkdir -p "$cw"
    [[ -s $fw/call0/consensus.fna ]] || { echo "compete needs the full part's call ($fw/call0)" >&2; exit 1; }
    if [[ ! -s $cw/refs.fna ]]; then
        # the 200 keep error-model-zymo's consensus; every other full-run target is a competitor
        awk 'NR==FNR{if(FNR>1)own[">"$1]=1; next} /^>/{keep=!($1 in own)} keep' "$w/targets.tsv" \
            "$fw/call0/consensus.fna" > "$cw/others.fna"
        cat "$w/call0/consensus.fna" "$cw/others.fna" > "$cw/refs.fna.tmp" && mv "$cw/refs.fna.tmp" "$cw/refs.fna"
    fi
    [[ -s $cw/all.sam ]] || mapsort "$cw/refs.fna" "$w/d0_1.fq" "$w/d0_2.fq" "$cw/all.sam" compete "--secondary=yes -N 5"
    [[ -s $out/compete.txt ]] || $PY "$here/compare.py" ambig "$cw/all.sam" "$w/targets.tsv" > "$out/compete.txt"
    for arm in ${CARMS:-base polish,link}; do
        d=$out/compete+${arm//,/+}
        if [[ ! -s $d/out0.snv.tsv ]]; then
            echo "$(date +%T) $RUN compete $arm" >&2
            mkdir -p "$d"
            # shellcheck disable=SC2046
            timed "compete.${arm//,/+}" molpile "$cw/refs.fna" "$cw/all.sam" "$d/out0" --threads "$t" $(flags "$arm")
        fi
        $PY ../error-model-zymo/tally.py "$w/targets.tsv" "$d" "$RUN" "compete+${arm//,/+}" "$b"
    done
fi

# the full run tallied (after asm, whose haplotypes it counts too)
[[ ! -s ${fw:-}/out0.snv.tsv ]] || $PY ../error-model-zymo/tally.py "$fw/targets.tsv" "$fw" "$RUN" full+polish+link "$b"
# every run's tables so far, rebuilt
$PY "$here/compare.py" times results > results/times.tsv
fs=(results/*/*/summary.tsv) && [[ -s ${fs[0]} ]] && { head -n 1 "${fs[0]}" && tail -q -n +2 "${fs[@]}"; } > results/summary.tsv
column -t results/times.tsv >&2
echo finished
