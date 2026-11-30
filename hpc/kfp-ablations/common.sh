# Sourced by each <run>/run.sh, which must be submitted from its own directory:
#   cd <runs>/kfp-ablations/<run> && sbatch run.sh
set -euo pipefail
REPO=../../../kmer-functional-profiler  # <runs>/../kmer-functional-profiler
WF=$REPO/workflows
[[ -f run.sh && -f ../site.config ]] || { echo "submit from the run's directory: cd <run> && sbatch run.sh" >&2; exit 1; }
[[ -x $REPO/.venv/bin/kmer-functional-profiler ]] || { echo "no venv in $REPO: run $WF/setup.sh first" >&2; exit 1; }
command -v nextflow >/dev/null || { echo "nextflow not on PATH" >&2; exit 1; }
# 26.04.1 resumes a task whose script changed only by a parameter, so a run of other settings gives this one's results
# (25.10.4, 26.10.0 and 26.10.2 don't)
if [[ $(nextflow -version) == *"version 26.04."* ]]; then
    echo "Nextflow 26.04 reuses tasks of other parameters on -resume: set NXF_VER=26.10.2 or 25.10.4" >&2
    exit 1
fi
export NXF_OPTS='-Xms1g -Xmx4g'
SUBSET=../../mgnify-proteins-subset/results/lin100-dense  # members.parquet, pfam.parquet at 1 in 100

# fmh <ablation config name, or '' for none> [nextflow options]
fmh() {
    local which=$1
    shift
    local cfg=()
    [[ -n $which ]] && cfg=(-c "$WF/fmh-benchmark/ablations/$which.config")
    nextflow run "$WF/fmh-benchmark" -c ../site.config ${cfg[@]+"${cfg[@]}"} --outdir results -resume "$@"
}

# fetch_reads RUN: an ENA run's two FASTQ files into ../reads/ (md5-checked, once, shared by
# every run directory); prints nothing. fetch_pairs OUT PAIRS RUN...: the first PAIRS read
# pairs of those runs, in order, as OUT_1.fastq.gz and OUT_2.fastq.gz (once).
# fetch URL CURL-ARGS...: curl until it works. curl's own --retry skips a 403, which ENA returns when many jobs
# download at once, so every error is retried here, waiting 1, 2, 4 ... 30 minutes plus up to 2 minutes at
# random, so jobs that failed together don't come back together. About 2.5 hours in all, then it gives up.
fetch() {
    local url=$1 i w
    shift
    for i in 1 2 3 4 5 6 7 8; do
        curl -fsSL "$@" "$url" && return 0
        w=$((60 * 2 ** (i - 1))) && ((w > 1800)) && w=1800
        w=$((w + RANDOM % 120))
        echo "$(date +%T) download failed (try $i of 8), again in ${w}s: $url" >&2
        sleep "$w"
    done
    return 1
}
fetch_reads() {
    local run=$1 report urls md5s f i
    [[ -f ../reads/$run.ok ]] && return
    mkdir -p ../reads
    report=$(fetch "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv") ||
        { echo "$run: no file report from ENA" >&2; return 1; }
    read -r _ urls md5s <<< "$(tail -n 1 <<< "$report")"
    [[ -n $urls ]] || { echo "$run: no FASTQ at ENA" >&2; return 1; }
    IFS=';' read -r -a urls <<< "$urls"
    IFS=';' read -r -a md5s <<< "$md5s"
    for i in "${!urls[@]}"; do
        f=../reads/$(basename "${urls[i]}")
        # a file from an earlier, interrupted job: kept if whole, resumed (-C -) if not
        [[ -s $f ]] && [[ $(md5sum < "$f" | cut -d ' ' -f 1) == "${md5s[i]}" ]] && continue
        (cd ../reads && fetch "https://${urls[i]}" -C - -O) || return 1
        [[ $(md5sum < "$f" | cut -d ' ' -f 1) == "${md5s[i]}" ]] ||
            { echo "$f: md5 is not ENA's, removed" >&2; rm -f "$f"; return 1; }
    done
    touch ../reads/$run.ok
}
fetch_pairs() {
    local out=$1 pairs=$2 run m
    shift 2
    [[ -s ${out}_1.fastq.gz && -s ${out}_2.fastq.gz ]] && return
    for run in "$@"; do fetch_reads "$run"; done
    for m in 1 2; do
        # head stops reading early, so the pipe's earlier stages die of SIGPIPE: no pipefail
        (set +o pipefail; for run in "$@"; do gzip -dc "../reads/${run}_$m.fastq.gz"; done |
            head -n $((4 * pairs)) | gzip -1 > "${out}_$m.fastq.gz.tmp")
        mv "${out}_$m.fastq.gz.tmp" "${out}_$m.fastq.gz"
    done
}

# sif NAME: prints the path of ../images/NAME.sif, converted first from NAME.tar (`docker save`, made where
# Docker is) if it is missing or the tar is newer.
sif() {
    local at
    at=$(realpath ../images)/$1
    if [[ -s $at.tar && ( ! -s $at.sif || $at.tar -nt $at.sif ) ]]; then
        singularity build --force "$at.sif" "docker-archive://$at.tar" >&2
    fi
    [[ -s $at.sif ]] || { echo "no $at.sif or $at.tar" >&2; return 1; }
    echo "$at.sif"
}
