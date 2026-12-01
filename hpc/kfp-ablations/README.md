# kfp-ablations: the phase-7 ablation runs on Slurm

One directory per run of `workflows/fmh-benchmark/README.md`, "Ablations". Every path is
relative, for this layout:

```
<base>/kmer-functional-profiler/                 the repo, after workflows/setup.sh
<base>/kmer-functional-profiler_runs/            <runs>
    singularity_cache/
    mgnify-proteins-subset/results/lin100-dense/  members.parquet, pfam.parquet (1 in 100)
    kfp-ablations/                               this directory
        site.config  common.sh                   shared by every run
        fmh-benchmark-data/                      shared storeDir, created by 00-dbs
        images/                                  kfpfam-filter.tar, kfp-lookup.tar and kfp-seedmap.tar, copied from where Docker is (not in git)
        <run>/run.sh                             results/, work/ and the head job's log land here
```

Submit each run from its own directory (`run.sh` checks this):

```bash
cd kfp-ablations/00-dbs && sbatch run.sh     # first, alone: Zenodo inputs, Pfam, hostile, host, decoy
cd kfp-ablations/pfam-annotate && sbatch run.sh  # then: the genomes' Pfam annotations, stored once for every fmh run
# when it has finished, all at once:
for r in floor-novaseq floor-miseq floor-perfect floor-1.65M floor-26.4M index reads-novaseq reads-miseq host; do
    (cd kfp-ablations/$r && sbatch run.sh)
done
# when floor-novaseq has finished:
cd kfp-ablations/floor-query-cost && sbatch run.sh
# Pfam-A re-annotation with hits below GA, 1 in 100 representatives first (plan, phase 6):
cd kfp-ablations/pfam-reannotate && sbatch run.sh
# every MGnify protein against Pfam or KOfam (workflows/hmm-annotate), 1 in 1,000 with the check
# first; its header says what it reads:
cd kfp-ablations/hmm-annotate && PFAM=38.2 sbatch run.sh   # then PFAM=39.0
# when the whole release is annotated (SAMPLE=1, Pfam and KOfam), the lookup bundle from it:
cd kfp-ablations/lookup-index && HMM=... sbatch run.sh
# then profile Pfam alignments that exist already (the B11 arms'), without re-running the pipeline:
cd kfp-ablations/lookup-profile && HMM=... PARQUETS='...' ./run.sh
# the lookup's calls on the Zymo mocks against the reads' source genes (B9's refs); its header says what it reads:
cd kfp-ablations/lookup-zymo && RESULTS=... REFS=... sbatch run.sh
# lookup-map's DIAMOND hits gathered by an EM over the reference (each protein confirmed by its reads?):
cd kfp-ablations/lookup-map && RESULTS=... sbatch gather.sh
# DIAMOND measured on every pair of each library (run.sh times the first 2 M): one job a library, its header has the loop
cd kfp-ablations/lookup-map && RUN=... sbatch full.sh
# option 3 (crates/core's seedmap: spaced-seed index, two-seed filter, seed_align) timed per shape against DIAMOND:
cd kfp-ablations/lookup-map && RUN=... sbatch seeds.sh
# its recall and precision against each Zymo gene's closest MGnify protein (whole gene domains looked up as truth,
# an array of parts; this job submits it and the score job):
cd kfp-ablations/lookup-truth && RESULTS=... KFPFAM_SIF=... sbatch run.sh
# MGnify90 residue scan on one very large family (workflows/pfam-anchor/lookup/REPORT.md), any time; its header says what it reads:
cd kfp-ablations/pfam-anchor-large && FAMILY=5 PARQUETS='...' PFAM=... ./run.sh submit
# clusters with a Pfam hit (plan, phase 6), any time:
cd kfp-ablations/pfam-coverage && sbatch run.sh
# release tiers (plan, phase 7, step 21), then their query cost when tiers-novaseq has finished:
cd kfp-ablations/tiers-novaseq && sbatch run.sh
cd kfp-ablations/tiers-query-cost && sbatch run.sh
# standard tier at ~120 GB and frame mode on the release tiers (plan, phase 7, step 28), all at once:
for r in standard-novaseq frames-novaseq frames-miseq; do (cd kfp-ablations/$r && sbatch run.sh); done
# then, each when its NovaSeq run has finished:
cd kfp-ablations/standard-query-cost && sbatch run.sh
cd kfp-ablations/frames-query-cost && sbatch run.sh   # four frame modes, one after another
# query memory as Slurm counts it, release tiers in place, a ladder of limits (plan, phase 6,
# step 40), when release-tiers has finished:
cd kfp-ablations/query-memory && sbatch run.sh
# then the same cells with tier 1 read by hash range and unit columns in unit order (step 40
# (c)-(d)); KEEP=1 for the arm that leaves the pages read in the page cache:
cd kfp-ablations/query-walk && sbatch run.sh
# EM convergence fix (plan, phase 7, step 29), once tiers-novaseq's indexes exist:
cd kfp-ablations/em-query-cost && sbatch run.sh
# EM convergence from 5 starts on two deep soil metagenomes (step 30), as em-query-cost:
cd kfp-ablations/em-starts-soil && sbatch run.sh
# aai survival model (plan, phase 7, step 25), independent of the rest; no 00-dbs needed:
cd kfp-ablations/aai-model && sbatch run.sh
# aai under the step-34 model against nearest-member identity (plan, phase 7, step 34), once
# floor-novaseq and floor-1.65M have finished: their published profiles rescored, arms
# '+step34', '+step34_nounion', '+step34_ends1' (no index rebuilt, no query rerun):
cd kfp-ablations/aai-rescore && sbatch run.sh
# the three release tiers at full scale (slim, standard, large), independent of the rest;
# reads the whole release (RELEASE=<local mirror> to use one), ~1 TB of buckets in results-*/:
cd kfp-ablations/release-tiers && sbatch run.sh
# abundance under divergence (plan, phase 7, step 35): finished runs' indexes queried again
# with the shipped coverage_zi, its interval and coverage_mix (no index rebuilt); after floor-novaseq,
# floor-1.65M and tiers-novaseq respectively:
for r in abundance-novaseq abundance-1.65M abundance-tiers; do (cd kfp-ablations/$r && sbatch run.sh); done
# unknown fraction (plan, phase 7, steps 14, 36 and 38): slim and standard built on the subset
# and without the units 10/30/50% of the genomes hit, queried with --summary; after 00-dbs:
cd kfp-ablations/unknown-novaseq && sbatch run.sh
# step 40: unknown-novaseq again (resubmit: -resume keeps DIAMOND), holding out sampled genomes only;
# promiscuity cut on the large tier, then its query cost (40/100/200 M pairs) when it has finished:
cd kfp-ablations/promiscuity-novaseq && sbatch run.sh
cd kfp-ablations/promiscuity-query-cost && sbatch run.sh
# step 41: the two controls again with whole fits (no block-wise), alongside promiscuity-query-cost:
cd kfp-ablations/whole-fit-query-cost && sbatch run.sh
# step 43: max_groups 16 on slim and standard (and the large tier under the new zero-inflated step
# cap), after 00-dbs and before release-tiers; the step cap's cost (1,000/3,000/10,000), after
# promiscuity-novaseq:
cd kfp-ablations/g16-novaseq && sbatch run.sh
cd kfp-ablations/zi-iter-query-cost && sbatch run.sh   # three caps, one after another
# step 45: the zero-inflated fit warm-started from the plain EM against the old start, on the
# three release tiers at 10 M and 100 M pairs, when release-tiers has finished:
cd kfp-ablations/zi-warm-query-cost && sbatch run.sh
# phases 13-14 (workflows/spike-benchmark, workflows/pileup), independent of the runs above,
# all at once: the pileups and aai with truth on the three tiers' sampling, the nucleotide
# mode against KMA with k and t_base tuning (CARD), then, once release-tiers has finished,
# the follow-up's cost and the aai check on real reads against the full standard tier (with
# steps 6b-6c: frameshift-aware DIAMOND, the consensus, variants by freebayes, bcftools csq,
# Floria and inStrain, and DIAMOND's time without -F on the 10 M sample):
for r in spike-protein spike-nucleotide; do (cd kfp-ablations/$r && sbatch run.sh); done
cd kfp-ablations/pileup-cost && sbatch run.sh
# presence-fdr's targets on hadza10M (needs pileup-cost's reads), then what routing drops
# against them:
cd kfp-ablations/pileup-fdr && sbatch run.sh
cd kfp-ablations/route-dropped && BASE=../pileup-fdr/results/hadza10M OUT=results-fdr sbatch run.sh
# query --background-share at full-index scale (spikes of the standard tier's own units in
# hadza10M, plus unspiked and reversed-null samples; needs pileup-cost's reads):
cd kfp-ablations/presence-calibration && sbatch run.sh
# tree index, phase 0 (docs/tree-index-plan.md): trees on a 1-in-5,000 cluster sample,
# whole-release streaming counts, and the gate against today's standard tier:
cd kfp-ablations/tree-index-phase0 && sbatch run.sh
# tree index on the 1-in-100 subset, built in parts: the slim, standard and large tiers (plus
# base, no layer, and the previous standard and large), each benchmarked on BLOSUM62 strains
# at 100-70% identity, aligned (results/bench.tsv; Pfam precision from the subset's table):
cd kfp-ablations/tree-index-build && sbatch run.sh
# the tiers on a family-complete slice (every unit of 40 Pfam families; needs release-tiers'
# buckets and pfam.parquet): read precision by unit where near units are present:
cd kfp-ablations/tree-index-slice && sbatch run.sh
# tier 1 and tier 2 on a real sample (hadza10M) through tiers already built (BUILT=, default
# tree-index-build's results), tier 2 at two memory budgets that must agree; when
# tree-index-build has finished:
cd kfp-ablations/tree-index-reads && sbatch run.sh
# the protein layer's k at the subset's size (k 8, 7, 6 and k 8 with twice the keys; large at
# k 8 and 7): tree-index-build lost recall below ~85% at k 8:
cd kfp-ablations/tree-index-layer-k && sbatch run.sh
# tier 1 as fewer representatives sensitive to wider AAI: layer-only, key budgets per wide
# cluster (30% shared 5-mers), layer k 4-5, at release chance scale, against full-leaf large:
cd kfp-ablations/tree-index-wide && sbatch run.sh
# the whole release (release-tiers' 256 buckets), partitioned per bucket, merged out of core;
# standard by default (TIERS=): then tree-index-reads again with BUILT=../tree-index-release/results
cd kfp-ablations/tree-index-release && sbatch run.sh
```

`../reads/` (beside `kfp-ablations/`'s runs, i.e. `kfp-ablations/reads/`) holds ENA runs
downloaded by `common.sh`'s `fetch_reads`, shared by the runs that need them.

The ablation configs are read from the repo (`workflows/fmh-benchmark/ablations/`), so a
`git pull` there changes them. Re-submitting a run resumes it (`-resume`). Head jobs ask for
7 days; lower `--time` in `run.sh` if your partition caps it.
