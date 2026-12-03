# From raw-read Pfam hits to MGnify90 units

Plan, 2026-11-06 (the user's request): assign a read to MGnify90 units through the HMM alignments the read and the units share. The method settled on 2026-11-08 is anchor residues (the read's most informative HMM columns), then column identity on the units kept (Progress log); it started as k-mers keyed by HMM column. Includes a local test case for development. Partly tested: phase 1b ran on 2026-11-06 with windows of real proteins, and phase 0's test case was built on 2026-11-08, with simulated reads and DIAMOND's best hits, and phases 1–3 passed their gates the same day, with anchor residues replacing seeds after phase 2 (Progress log). Still to do: full Pfam-A and kfpfam's recruited read hits, the unanchored route alongside (phase 4), and HPC scale.

## Verdict

Worth a short local test before building anything. The sizing favours it, and there are three known limits:

- **The search space falls sharply.** A read's Pfam hit picks a family and its HMM columns, so a k-mer only has to be unique among the residues at those columns. On the test case, 6-mers keyed by column have 1.82 units per key.
- **Short k-mers become possible.** Even k = 4 has only 2.65 units per key, so k-mers short enough to survive divergence may stay selective.
- **Reach is the first limit.** Only units with a Pfam hit can be reached: 33.5% of the release's units at GA. A read must also fall inside a domain: GA domains of the 40 test families cover 43% of the residues of proteins with a hit, though domains from other families will raise this.
- **Resolution is the second limit.** Even an error-free 40-column window is unique to one unit only 59% of the time (p90 8 units, p99 147). Many reads will tie across units, however good the k-mers are, so ties must be kept and resolved downstream.
- **Alignment agreement looks fine so far.** Column identity is only as good as the two HMM alignments. In phase 1b, 99% of a 40-column fragment's residues landed on the same column as in the full protein's alignment, and calls barely changed. Fragments had no sequencing errors or real ORF calling, so phase 1 still has to confirm this.
- **Brute-force AAI is probably enough for most families.** Comparing a read against every unit of its family should cost less than the Pfam search itself, even at release, so k-mers may only be needed for the largest families (phase 1b).

## The method

**Common template.** An HMM match column is a shared coordinate. A CIGAR maps residues of a read or protein onto those columns, so a read and a unit can be compared column by column with no read-to-unit alignment.

```text
Build   protein domains (family, hmm_from, ali_from, cigar) + sequences
          -> (family, column, k-mer) -> units

Query   read -> six-frame ORFs -> Pfam hits with alignments
          -> (family, column, k-mer) of each hit -> candidate units
          -> column score per candidate -> best units, ties kept
```

**K-mers.** A k-mer is k residues at consecutive match columns, keyed by its first column. Inserted residues are skipped and a deleted column breaks the k-mer. Matches are exact against the key, with no neighbourhood list. Seeds need not be consecutive: any set of columns can form a key, and phase 1b tests which sets work best.

**Column sampling.** Keys are positions, so the index can keep every s-th column, with no hash sampling. A query uses all of its columns, so any run of k + s − 1 matching columns is guaranteed a seed.

**Score.** Candidates are compared by plain identity over all the read's columns, so a unit missing some of them loses (phase 1; identity over shared columns only, phase 1b's choice, favoured partial domains). A rarity likelihood ratio from the HMM's emissions is the likely tie-break (phase 1b). Reads keep every family they hit, as in [recall-first pileup](kmer-functional-profiler-plan.md): candidates are not cut by a presence call, and related families are not collapsed.

## What is measured so far

Local test case below, 2026-11-06. The 40 HMMs against the mini-slice took 24 s on 4 threads.

| Measure | Value |
| --- | --- |
| Proteins, units | 294,822, 55,433 |
| Proteins and units with a GA domain from the 40 families | 183,652, 49,673 |
| GA domains, and all domains reported at `-E 10` | 200,134, 307,698 |
| Mean HMM columns per GA domain | 102 |
| Share of residues in GA domains, proteins with a hit | 43% |
| Median units per family, median HMM length | 1,043, 138 |
| Units with a GA domain whose representative has none | 6,145 (12%) |

Column k-mers, GA domains, every column (s = 1), each unit's members merged:

| k | (key, unit) postings | Keys | Units per key | Share of postings from representatives alone |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 5,277,454 | 1,994,113 | 2.65 | 0.82 |
| 6 | 5,205,113 | 2,852,280 | 1.82 | 0.80 |
| 8 | 5,111,374 | 3,258,683 | 1.57 | 0.78 |

Expected chance of at least one seed, calculated with independent column matches. Real conservation is not independent, which is why the test case has real relatives as well as simulated strains.

| Aligned columns, k | 95% | 90% | 80% | 70% | 60% |
| --- | ---: | ---: | ---: | ---: | ---: |
| 30, k 4 | 1.00 | 1.00 | 1.00 | 0.97 | 0.86 |
| 30, k 6 | 1.00 | 1.00 | 0.93 | 0.72 | 0.43 |
| 30, k 8 | 1.00 | 0.96 | 0.73 | 0.40 | 0.16 |
| 40, k 4 | 1.00 | 1.00 | 1.00 | 0.99 | 0.93 |
| 40, k 6 | 1.00 | 1.00 | 0.97 | 0.83 | 0.54 |
| 40, k 8 | 1.00 | 0.99 | 0.84 | 0.51 | 0.22 |

Rough release size, assuming the 105 postings per unit seen here hold for all 556 M units with a GA hit: 5.8×10¹⁰ postings at k 6, s 1, and about 1.9×10¹⁰ at s 3. Singletons and short domains make this uncertain; the 1-in-100 `pfam-reannotate` run replaces it (phase 5).

## Local test case

Everything runs on the laptop, one job at a time, on capped threads, in about 30 minutes in total.

| Piece | Source | Notes |
| --- | --- | --- |
| Reference proteins | `data/mini-slice/members.parquet` | Family-complete, so near units are present. Git-ignored; comes from `results-hpc/tree-index-slice` through `slice.py mini` |
| Families | `results-hpc/tree-index-slice/results/families.tsv` | 40 families, cut from `~/Downloads/Pfam-A.hmm.gz` (Pfam 38.2) |
| Reference alignments | `hmmsearch`, then `workflows/pfam-reannotate/reannotate.py parse` | 24 s; the same hits format as the HPC run |
| Simulated strains | `spike.py simulate`, as in `tree-index/build.nf` | 2,000 strains, 100–70% identity, 150 bp pairs, flanks, per-pair coding truth (`reads.parquet`) |
| Real relatives | `recall.py holdout` | Proteins held out by identity to their nearest relative, removed from the reference. Real conservation, which uniform simulation lacks |
| Read ORFs | Six-frame translation, split at stops, at least 25 aa | Follows kfpfam's `measure/real_orfs.py`; 25 aa kept .998 of GA recall there |
| Read hits | `hmmsearch --notextw -E 10 --domE 1000000 -Z 1000000 --domZ 1000000` | The 40 HMMs for iteration; full Pfam-A once, for wrong-family calls |
| Null | The same reads reversed | Sets the read-level bar, as in the tree-index benchmarks |
| Baseline | DIAMOND read to all members | DIAMOND from the biocontainer through Docker. The tree index is not a baseline: it is the route for reads with no Pfam hit ("Two routes" below) |

Two local limits carry over from the tree-index work:

- **Chance hits scale with the database.** The mini-slice holds 295 k proteins rather than 5.7 B, so precision is optimistic. Local results rank methods; HPC sets the bars.
- **Families are preselected.** Reads from these families against these HMMs say nothing about reads with no family. Full Pfam-A on the reads, and the reversed reads, cover part of that.

A unit test fixture also exists: `tests/data/mini_reannotate` and `tests/data/mini_fmh/Pfam-mini.hmm` (6 HMMs, 84 proteins).

## Metrics

Reuse the tree-index definitions (`recall.py reads`): a pair is *called* when its best score clears the reversed-read bar, and *right* when any tied best is the source's unit. Report by identity bin, per strain with intervals.

Each read's outcome is split, so a failure can be traced to one stage:

1. **Hit:** the read has a hit on any family of its source protein.
2. **Candidate:** the source unit is among the candidates, given a hit.
3. **Right:** the source unit is among the tied best, given a candidate.
4. **Overall:** read recall and read precision by unit, plus median tied units per call.

Stratify by the pair's coding share and by whether the source position lies in a domain. Also report postings, query time per read and peak memory.

## Phases

Each phase records its outcome in this plan's Progress log, and only local work is planned before phase 5.

### Phase 0: test case

`workflows/pfam-anchor/prepare.py`, with its steps as subcommands:

1. Cut the 40 HMMs, annotate the mini-slice, and write `domains.parquet`.
2. Produce strains and held-out proteins, reads, and reversed reads, reusing `spike.py` and `recall.py`.
3. Translate reads and search them. Add `orf_id` to read, mate, frame and start mappings, since `reannotate.py parse` needs integer names. Alternatively, kfpfam's `recruit/pairs.py` writes the alignments with string ORF names (see "Read hits from kfpfam").
4. Run DIAMOND once for the method-independent best identity of each read.

**Done when:** one command rebuilds the case, and `hit` recall by identity bin is reported.

*Done 2026-11-08 (`workflows/pfam-anchor/prepare.py all`); see Progress log. Full Pfam-A on the reads is not run yet: it is only needed for wrong-family calls (phase 3).*

### Phase 1: oracle, no k-mers

`anchor.py oracle`: every read hit against every domain of that family, by column score. This is exhaustive, but fine at this size.

1. Rank units for each read and report `right` given a hit.
2. Report the same reads through DIAMOND, restricted to those units, to isolate alignment disagreement.
3. For pairs where both methods align the read to the same protein, report how often the two alignments place residues differently.

**Gate:** given a hit on the source family, oracle `right` is within 0.05 of DIAMOND's at each identity from 100% to 80%, on both simulated strains and real relatives. If not, the shared template is losing the information, and k-mers can't recover it. Stop, or fix the alignment step first.

*Passed 2026-11-08 (`workflows/pfam-anchor/anchor.py oracle`), with identity over the read's columns; see Progress log. The oracle ties more units than DIAMOND, so its credit is lower.*

### Phase 1b: brute-force AAI, HMM weights and discriminating columns

Added 2026-11-06 at the user's request. Runs on the same families and needs no index.

1. **Is AAI against every possible match feasible?** Measure comparisons per second, and from the release's family sizes work out the cost per read hit. If it is cheap enough, k-mers may only be needed for the largest families.
2. **Can AAI be weighted per column from the HMM?** Compare plain identity with:
   - conservation weights (information content from the HMM's match emissions);
   - the inverse, favouring variable columns;
   - rarity, where a match on a residue that is rare at that column counts for more (from HMM emissions or from the units);
   - a likelihood ratio that also penalises mismatches;
   - BLOSUM62, as the alignment-free reference.
3. **Which residues and columns discriminate?** For each column, measure how well it separates units (entropy across units) and how often it survives between a unit and its nearest relative (retention). The best seed columns need both. Report these by HMM conservation and by amino acid.
4. **Which combinations discriminate?** Measure how much columns overlap in the information they give, how that varies with distance along the model, and how many columns it takes to single out a unit.
5. **Which seed shape narrows candidates best?** A seed is a set of columns, not necessarily adjacent, compared on recall against candidates per read:
   - contiguous k-mers, as the baseline;
   - fixed spaced patterns;
   - the top k columns in a window, ranked by entropy, conservation, retention or entropy per unit of retention lost;
   - columns chosen greedily, each adding the most new information per unit of retention lost;
   - random columns, as a control.

**Tests:** reads are windows of real proteins held out of the reference: members of a known unit (truth: their own unit) and whole held-out units (truth: the nearest remaining unit). Column statistics come from the reference only. Windows use the full protein's alignment; a subset is re-aligned as fragments to measure how much that matters.

**Outcome:** picks the score for phase 1's oracle and the seed shapes for phase 2's sweep.

*Done 2026-11-06 (`workflows/pfam-anchor/columns.py`); see Progress log. Plain identity stays the score, with the likelihood ratio to test as a tie-break. Conservation weights are dropped. Phase 2 keeps contiguous k 5, 6 and 8, spaced `1101011` and `11010010011`, and greedy columns in 12-column windows at k 3, 4 and 5.*

### Phase 2: column seeds

`anchor.py build` and `anchor.py query`, in Python and NumPy.

1. Index: per family, sorted `(seed, residues, unit)`. A plain Parquet table per family is enough here.
2. Sweep the seed shapes that phase 1b kept, with s of 1, 2 and 4, and a minimum of 1 or 2 shared seeds per unit. Compare each with brute-force AAI on time and memory, and find the family size above which seeds pay for themselves.
3. Add one reduced-alphabet arm (Murphy-10, from `tree-index/alphabets.py`), since low-identity seeds are the likely weak point.
4. Score candidates by column, with phase 1's score (identity over the read's columns).

**Gate:** an arm keeps at least 95% of the oracle's right calls, with median candidates per read at most 1% of the family's units for reads from known units, and at most 10% for reads from novel units. Phase 1b found no seed near 1% for novel units (.834 kept at best), so the first version of this gate could not pass. It only has to pass in families too large for brute force.

*Passed in large families 2026-11-08 (`workflows/pfam-anchor/anchor.py seeds`); see Progress log. Superseded the same day: anchor residues keep more at the same share and pass over all families (Progress log), so phase 3 uses them instead of seeds. The seed code stays for the very largest families, where a sublinear first step may still pay.*

### Phase 3: comparison

Anchor residues, then column identity on the units kept, against DIAMOND. The same reads, the same metrics and full Pfam-A read hits. The first stage takes the 16 highest-entropy columns the read covers and keeps the top 0.5–1% of units by matches there (Progress log, "Anchor residues as the first check"). Report both settings, and the rarity tie-break on the second stage.

**Gate:** recall within 0.05 of DIAMOND's on reads with a hit, and at least 10× faster than DIAMOND for the unit-assignment step. Report the Pfam-search cost separately, since kfpfam is working on reducing it. Also report what share of DIAMOND's right calls have no Pfam hit, since these reads are beyond this method's reach.

*Passed 2026-11-08 on the 40 families (`anchor.py query`, then `anchor.py compare`); see Progress log. The speed margin is provisional: DIAMOND ran as an x86_64 image under emulation on the laptop. Full Pfam-A read hits and kfpfam's recruited hits are not in it yet.*

### Phase 4: coverage and fallbacks

Each of these is measured separately, only if phases 1–3 pass:

- **Weak hits:** reference and read domains below GA, with `pfam-reannotate`'s reversed arm setting the bar. Do they add right calls beyond the wrong ones? On the read side, kfpfam's recruitment already gives each weak hit a reversed-read q-value and a status (see "Read hits from kfpfam").
- **Representatives or members:** representatives alone give 80% of k 6 postings but lose 12% of units with a domain. Do they lose right calls? This decides whether the all-representatives run is enough for the reference.
- **Extending past the domain:** the anchor gives a diagonal into the protein, so reads overhanging a domain could be extended through the sequence store, with sequences held outside the index as in the tree-index design.
- **Both routes:** every read goes through the tree index, and reads with a hit also through the anchored route ("Two routes"). Measure how often the two agree, and reconcile a read called by both, without double counting, before the pileup.

### Phase 5: HPC scale

Nextflow workflow (Slurm, Singularity, `test` profile on the fixture), run by the user:

1. Build from the 1-in-100 `pfam-reannotate` output, to replace the release size estimate.
2. Run on `tree-index-slice` (4.2 M proteins), which has real near-unit density.
3. Measure the largest families, which set worst-case query cost.
4. Write an index format and port lookups to Rust only after this, with kfpfam's optimisations (see "Speed: what carries over from kfpfam").

### Phase 6: benchmark (requested 2026-11-09)

What the user wants from the benchmarks: what is missed below 100% recall and why, recall as close to 100% as can be expected, a breakdown of computational cost, and rigorous recall and precision broken down by coverage depth and AAI, on real metagenomes and synthetic reads.

1. **Reads.**
   - **Synthetic:** today's strains and held-out relatives, with depth spread on purpose. Use a grid of depth bins (e.g. 0.5, 1, 2, 5, 10, 30×) crossed with the AAI bins (100, 98, 95, 90, 85, 80, 70%), so that every cell holds enough units for a confidence interval.
   - **Real:** synthetic reads spiked into real metagenome backgrounds (spike-benchmark's `spike.py`; e.g. ERR10889147, kfpfam's sample, and one soil and one gut run). The spikes give truth inside real noise and real off-target reads, so precision is measured against real false positives. The unspiked real reads get a pseudo-truth: DIAMOND `--ultra-sensitive` against the full reference, plus hmmsearch on all six-frame ORFs. These are reported as agreement, not as truth.
2. **Recall and precision, by depth × AAI.**
   - **Per read pair:** whether the right unit or group was called.
   - **Per unit:** whether it is present, and whether its abundance is right.
   - **Per variant column:** consensus and variant calls.
   - Each cell gets a Wilson interval. Precision is counted per called unit, both on spikes and on the real background, with its share of the real background's calls that the pseudo-truth doesn't support.
3. **Misses, attributed.** For every true read pair or unit that is missed, record the first stage that lost it:
   - no ORF or frame;
   - no Pfam hit (the unanchored route only);
   - anchors or seeds found no candidate;
   - the right unit was dropped by `keep` or the anchor cut;
   - not confirmed (`min_weight`);
   - tier 1 or tier 2 miss;
   - alignment or seedlines;
   - lost in the EM (to a near-identical unit, the novel class, or a false unit).

   Report this as a waterfall per depth × AAI cell, with example reads for the largest buckets. This is how to find which stage to fix to get close to 100%. The ceiling is set by reads that carry no information: too short, no overlap with the unit, or identical between units. Measure the ceiling, then report recall against it.
4. **Cost.** Per stage: CPU-seconds, wall time and peak RSS (the Nextflow trace, plus per-step timers in the scripts), normalised to core-ms per read pair and per Mbp. Also index build time, size on disk and memory. The largest families get their own rows, because they set the worst case.
5. **Output:** one table per measure (`bench_recall.tsv`, `bench_misses.tsv`, `bench_cost.tsv`) and a short write-up with plots.

## Two routes: anchored and unanchored

Decided 2026-11-08 (the user): this method and the tree index are not competitors. They serve different reads.

- **Reads with a Pfam hit take the anchored route:** anchor residues, then column identity, within the hit's family. The hit already gives the family and the columns, so no k-mer index over the whole reference is needed.
- **Reads with no Pfam hit take the unanchored route:** the kfp tree index (tiers 1 and 2), which searches the whole reference without a template. These are reads outside any domain (about half of coding pairs here, phase 0), in unannotated proteins, or too short or weak to hit.
- **Both hand off in the same format,** a candidate unit list in `kfp-pileup reference`'s format, so the pileup and EM downstream see one stream of calls.

So phase 3 compares the anchored route with DIAMOND only. The tree index enters at phase 4. The user decided both open questions on 2026-11-08:

- **The split:** GA hits and kfpfam's recruited hits both take the anchored route.
- **Every read takes the unanchored route,** whether or not it has a hit. The anchored route is in addition, for reads with a hit. How the two routes' calls are reconciled for the same read is phase 4's question.

## From pseudo-alignment to alignment, and the pileup as the MSA

Added 2026-11-08 at the user's request; measured on the local case (Progress log, "Alignments from the pseudo-alignment").

**Alignment by seed extension.** The two HMM alignments already pair most read residues with the unit's residues. A proper alignment needs only three cheap steps, with the pairs as seeds:

1. **Implied pairs:** the match columns both use. These are 78–86% of the ORF's residues, placed as DIAMOND places them for 98–99%.
2. **Fill between pairs:** along the diagonal where both sides skip the same number of residues (insert states in both). Otherwise, a global DP of the two short stretches. DP is needed in under 2.5% of hits, at under one cell per hit on average.
3. **Extend past the first and last pair:** ungapped, X-drop, to the ORF's ends. This brings the alignment to 95–98% of the ORF, against DIAMOND's 96–98%, and reproduces 96–98% of DIAMOND's pairs at 98–99% agreement.

It costs about 12 µs per hit in Python, against DIAMOND's 15–19 core-ms per read pair (under emulation). So the route's own alignment replaces DIAMOND entirely, not only DIAMOND's choice of unit.

**The pileup needs no extra MSA stage.**

- **Within a unit.** `kfp-pileup call` builds its pileup from DIAMOND's tabular lines: `qseqid sseqid bitscore qstart qend sstart send qframe btop` (`crates/core/src/diamond.rs`). The route can write the same lines from its own alignments, with BTOP from the residue pairs and a BLOSUM62 bit score with DIAMOND's gap costs. `call` then builds pileups, posteriors and the nucleotide pileup unchanged. Routing and DIAMOND drop out of the anchored path. Reads stacked on a target's residues are a star MSA, which is what the pileup already is.
- **Across units of a family.** The HMM's match columns are a shared coordinate, so pileups of different targets line up column by column, as `hmmalign` output does. This gives a family-wide MSA over the domain for free, for comparing variants across related units or moving reads between them. Residues in insert states stay unaligned across units, as in Pfam's alignments. Outside the domain, only each target's own coordinates apply.
- **An extra MSA would add little.** It would only align insert-state residues across units, and the outer parts of proteins with no domain coordinate. Neither is needed for a per-target pileup.

**Limits of the measurement.**

- Strains are substitution-only (`spike.py simulate`), so their reads have no indels against the source. Relatives carry real indels, and their DP rate is the same 1–2%.
- An indel past the domain stops the ungapped extension early. Where X-drop stops before the ORF ends, a banded gapped extension is the fallback; it isn't built or measured.
- Reads with frameshifting errors split into ORFs (DIAMOND's `-F` handles these within one alignment). Each ORF is aligned on its own, and `call` sees them as separate lines of one mate.
- DIAMOND is the reference here, not the truth. Some of the 1–2% disagreement may be DIAMOND's.

**Plan.** As phase 4b: the route writes DIAMOND-format lines per mate for every tied unit's winning protein, plus the handoff's `ref.fa`/`refs.tsv`. Then `kfp-pileup call` runs on them directly. The checks:
- `call` accepts the lines;
- per-target pileups agree with DIAMOND-based ones, column by column;
- `call`'s read posteriors and per-unit identity agree with the DIAMOND path's.

## Confirm, then map every read

Decided 2026-11-08 (the user). The anchored route's job is to **confirm which units are present**, not to place every read. Once units are confirmed, all reads are treated alike:

```text
reads -> Pfam hits -> anchored route -> unit calls -> confirmed units        (confirmation)
                                                    + unanchored route (tree index), for units no Pfam hit reaches
confirmed units -> targets (members) + neighbours                             (the reference)
every read -> aligned to the targets, all plausible alignments kept            (mapping)
           -> gather: read posteriors and EM over sources                     (kfp-pileup call)
           -> pileups, variants, consensus                                    (kfp-pileup call)
```

- **Confirmation.** A unit is confirmed by the weight of anchored calls on it, each pair's weight split over its tied units. Measure its recall and precision against the units present, and which units only the unanchored route can confirm.
- **Mapping is the same for every read.** A read with a Pfam hit gets no special treatment here: it is aligned to the targets like a read with none. Every alignment within `--top` of a read's best is kept, so a read with several plausible targets carries all of them.
- **Gather.** `kfp-pileup call` already resolves multiple alignments: posteriors with one column left out, then its EM over sources (steps 8–9). Nothing new is needed unless measurement says so.
- **The mapper is the open choice:**
  - DIAMOND `blastx` against the targets, as the pileup workflow runs it;
  - the tree index on the confirmed units. Tier 2, the dense index, could be used straight away, since the confirmed reference is small. Or tier 1 could route first and tier 2 align, as for the whole release. Test both against DIAMOND, on reads mapped right, time and memory. The tree index routes and scores but doesn't write alignments, so its arms hand their candidates to the aligner. The anchored route's own alignments (phase 4b) cover only reads with a hit, so they aren't a mapper for every read.
- **This replaces mate rescue.** Phase 4b's missing mates are reads with no hit of their own, and mapping every read covers them.
- **Tier 2 as a pseudo-alignment (measured 2026-11-08).** For reads with no anchor, tier 2's k-mer seeds play the part the HMM columns play in the anchored route.
  1. Dense routing sends a read pair to its candidate leaves.
  2. Exact protein 4-mer seeds between each mate's stop-free frames and a leaf's protein are kept near the best diagonal, and chained increasing in both.
  3. The anchored route's `build_alignment` fills between seeds and extends.

  The result is a full alignment in `call`'s DIAMOND format, so tier 2 is the whole mapper and DIAMOND isn't needed. It agrees with DIAMOND's alignments for 99.7% of residues, and beats DIAMOND end to end on right calls. Today's `_core.pseudo_align` returns only a score: the Rust kernel already finds the diagonal bands, so returning the chain's coordinates is the port.

## Speed: what carries over from kfpfam

Added 2026-11-08 at the user's request. kfpfam's speed work (its `docs/plan.md`, "Speed plan" and Progress log) took a per-read pseudo-alignment from about 108 to 1.4–3 ns per hit. Most of it is about memory layout and batching, not k-mers, so it carries over to anchor residues and column identity. Nothing below is built or measured here.

| kfpfam | Here | Expected effect |
| --- | --- | --- |
| **Join from the model's side.** Reads are batched in blocks, and each model's index is scanned once per block, not once per read. | Sort a block's read hits by family, then pass over each family's column-major matrix once for all of its hits. Per hit, the cost becomes compute rather than memory. | The largest gain at release, where a family's matrix is far bigger than cache |
| **Tiles that fit in L2.** Runs of models of about 65,536 columns; postings fetched once per tile: 7.4 → 1.4 ns per hit. | Tile a large family's units, about 64 K units × the anchor columns in L2, and run every hit in the block against the tile. | The same cache fix, for the anchor stage and the identity stage |
| **u16 indices within a tile.** Index 1.1 → 0.62 GB. | Unit numbers within a tile as u16; residues as u8 already. | About half the memory of the unit lists |
| **NEON `tbl` and SSE4.1, with a scalar oracle.** Identical output, tested against scalar. | Byte compares of 16 units at a time per column (`vceqq_u8`), summed into u8 counters, then the top q. The same scalar-oracle tests. | The anchor stage at about 1 byte per unit per column, at memory bandwidth |
| **Gate masks from SIMD compares.** 26.5 → 23.2 core-s. | The top-q cut as a SIMD compare against a threshold, from a histogram of counts (counts are at most n), not a sort. | No sort in the anchor stage |
| **Fewer read hits: the ORF rule and the `top` frame.** About 0.55× the hits; frames compete over the same bases. | Use kfpfam's `hits.tsv` `top` frame, or set, rather than every frame's hit (already in "Read hits from kfpfam"). | Fewer hits per read; every stage's cost scales with hits |
| **Index-time cuts.** Dropping the longest lists removes 8.6% of hits for ≤ .006 recall. | The anchor columns are per family, so precompute each family's ranked columns. Drop columns with almost no entropy, such as fully conserved ones, at build time. | A smaller matrix for the anchor stage |
| **Binary model file.** Reads in 1.1 s against 224 s as text. | Store per-family matrices in a binary, memory-mapped layout, not Parquet, once the format settles (phase 5). | Start-up, not per-read cost |
| **Parallel build, bounded blocks.** Peak memory 4.4 → 3.8 GB. | Blocks of reads sized so that hits, counters and tiles stay under the laptop's cap. | Memory |

What doesn't carry over: kfpfam's k-mer lists, window diagonals and int8 profile scoring. This method compares residues with residues, not with a profile. The exception is the rarity likelihood-ratio tie-break, which is a per-column table, like kfpfam's int8 profile, and would use the same `tbl` lookups.

Order of work, after phase 3 settles the method: (1) a scalar Rust port of both stages, which must reproduce `anchor.py` exactly; (2) the model-side join and tiles; (3) NEON, then SSE4.1 or AVX2 for the HPC, each tested against scalar.

## Layout and scope

- `workflows/pfam-anchor/`: `prepare.py`, `anchor.py`, `README.md`; Nextflow from phase 5.
- `tests/python/test_pfam_anchor.py`: column mapping with insertions and deletions, k-mer keys, and a read whose source unit must come first on the fixture.
- **Not in kfp's CLI:** this is a development workflow. If it succeeds, its output is a candidate unit list in `kfp-pileup reference`'s format, as tree-index tier 2 hands off.
- **kfpfam provides the read-hit step.** The contract is the `pfam-reannotate` hits schema, with a query id, so a faster filter can replace `hmmsearch` without touching this work. Built in kfpfam on 2026-11-07: see the next section.

## Read hits from kfpfam

Added 2026-11-07. kfpfam (`~/Documents/kfpfam`) now writes read hits with their alignments, and recruits reads too weak for GA to families the sample confirms, keeping sets where a read is ambiguous. The write-up is kfpfam's `docs/recruit.md`, and the measurements are in its `docs/recruit-plan.md`. All of it ran on one gut metagenome (ERR10889147, 1.07 M reads) and on simulated samples.

**What it writes.**

- **The steps.** Six-frame ORFs come from `measure/real_orfs.py`, which also writes each ORF's place in the read. The k-mer filter's candidates (Mode A) go to pyhmmer in `recruit/pairs.py`. `recruit/recruit.py` then recruits, against reversed ORFs as the null.
- **`pairs.tsv`:** every (ORF, family) pair at E ≤ 1000, Z = 20 M, with the strongest domain's alignment. This is the recall-first input: no presence cut.
- **`hits.tsv`:** recruitment's result, one row per (locus, family in its set), with these columns:
  - `status` (`ga`, `one`, `set`, `none`) and `top`, which marks one call per locus;
  - `weight`, P(true) and q from reversed reads;
  - `read_from` and `read_to`, where the alignment lies on the read.

**Matching this plan's hits schema.**

- **Same columns.** `pfam_accession` (integer), `seq_evalue`, `score`, `c_evalue`, `i_evalue`, `hmm_from`, `hmm_to`, `env_from`, `env_to`, `ali_from`, `ali_to`, `cigar` and `above_ga`. The CIGAR uses `reannotate.py`'s convention (M, I residue only, D model only), so `columns.py`'s column mapping reads it unchanged. Checked on 50,000 reads' 16,362 hits: every hit maps consistently, and residues equal the HMM consensus at .48 (GA) and .38 (recruited) of their columns.
- **Differences.**
  - The query is `query`, a string ORF name (`R<read>_<n>`), not an integer `protein_id`.
  - Files are TSV, not Parquet.
  - There is one row per (ORF, family): the strongest domain, with no `domain` or `seq_score` columns.
  - `above_ga` tests the domain score only.
- **HMMs.** Pfam 38.2, from the same file as here (kfpfam's `Pfam-A.hmm.gz` links to `~/Downloads/Pfam-A.hmm.gz`), so HMM columns agree.
- **Thresholds.** Z = 20 M and E ≤ 1000, which is wider than this plan's `-E 10` at Z = 10⁶ (equal to E ≤ 200 at Z = 20 M). On shared pairs, pyhmmer's scores and coordinates are identical to `hmmsearch` on all ORFs. The filter in front loses .003 of GA pairs and .03–.11 of the weak bins.
- **ORFs.** At least 15 aa there, against 25 aa here. Filter on `orf_len` to match.

**What was measured that bears on this plan.**

- **More read hits.** On 1.07 M reads, there are 172,619 loci at GA (0.16 per read) and 108,750 recruited at an estimated 2% per-read FDR, of which 4,179 are sets. That is 0.26 hits per read in all. Phase 1b's brute-force AAI cost scales with hits per read, so its 1–9 core-ms per read becomes about 1.6–15 with recruited hits, plus a little for set members.
- **Weak hits with a bar already exist.** Phase 4's "Weak hits" item needs a reversed-read bar for read hits below GA, and recruitment supplies one per locus.
  - On a simulated sample of MGnify proteins at 100–50% identity, GA loci were .999 right. Recruited loci with one family were .960 right, and sets held the right family .944 of the time.
  - Recruited reads found more domains than GA calls alone from 80% identity down, and more than doubled them at 70% and below.
- **The reversed-read FDR is a lower bound.** On the simulations the true FDR ran 2–4 points above the estimate: .037 at an estimated .020. Two kinds of false hit come from real sequence, which reversed reads don't imitate:
  - ORFs in other frames of real coding DNA;
  - proteins hitting a family they aren't annotated with.

  They come in runs from one region. The unit-level score here is what should remove them, so report phase 3 and 4 precision by `status`.
- **Frames compete.** Placed on the read, 346 of 350 reads with GA calls on two ORFs had both over the same bases in different frames, never within one clan, so one frame was wrong. Only 4 were two genes. Take the `top` frame, or the set, rather than every frame's hit, or wrong frames will seed chance units.
- **Short ORFs rarely hit.** Windows of 10, 15, 20 and 25 aa cut from GA reads got any pair .04, .29, .62 and .85 of the time. In a contig simulation, only 9 of 180 domain-bearing segments at gene boundaries got a pair. This sizes the "Few or weak hits" risk below.
- **Cost of the read-hit step.** Filter plus pyhmmer comes to about 1.2 core-ms per read, and the reversed reads' null costs as much again. The per-read step needs only about 10,000 null reads (2% of 1.07 M gave the same counts within 1.5%), but confirming families from weak evidence needs the whole null. Recruitment itself takes 26 s per 1.07 M reads.

**What changes in the phases.**

- **Phase 0, step 3:** `recruit/pairs.py` in its `all:ACCS.txt` mode can search the reads against the 40 HMMs and write alignments directly, with no `hmmsearch` text parsing and no integer `orf_id`.
- **Phase 3:** take the Pfam-search cost from kfpfam's figures.
- **Phase 4, weak hits:** use `hits.tsv`'s `status`, `q` and `weight` as the weak-hit arm. Report right calls by status, and `pairs.tsv` against `hits.tsv` as recall-first against recruited.

## Risks

| Risk | Effect | Where it shows |
| --- | --- | --- |
| Fragment and full-protein alignments disagree | Wrong columns, lost seeds and identity | Phase 1b: 99% agree, without sequencing errors; phase 1 confirms |
| Reads outside domains | Low reach, whatever the k-mers | `hit` stage, by domain position |
| Few or weak hits on 30–50 aa ORFs | Reads never reach the index; weak hits add chance families | `hit` stage, reversed reads; kfpfam: a pair for .29 of 15 aa and .85 of 25 aa windows; recruitment adds 0.10 hits per read at 2% estimated FDR |
| Wrong-frame and unannotated-family read hits | Chance units seeded from real but wrong sequence; the reversed null misses them | kfpfam simulation: true FDR 2–4 points above the reversed-read estimate; frames over the same read bases compete in `hits.tsv` |
| Ties in conserved columns | Calls span many units | Median tied units; downstream EM or pileup |
| Family and clan cross-talk | Read and unit annotated to related families share no columns | Full Pfam-A arm; phase 3 misses |
| Very large families | Long postings at conserved columns | Phase 5 |
| Pfam version change | Columns change, so the index must be rebuilt | Pin 38.2 for now |
| Uniform simulated mutation | Overstates low-identity seeding or misstates it | Real relatives arm |

## Decisions for the user

1. **Gate thresholds.** The numbers in phases 1–3 are proposals.
2. **Where it lives.** This plan puts the work in this repo, as units are this project's concept, with kfpfam supplying read hits. It could go in kfpfam instead.

## Mapping every read to the lookup's proteins

Added 2026-11-27 at the user's request: after kfpfam and the lookup (`bundle.py profile`, the raw-reads pipeline's `PFAM_LOOKUP`), the MGnify proteins the lookup called become the sample's reference, and every read is aligned to them, so that `kfp-pileup call` can profile sequence variants. This is "Confirm, then map every read" with the lookup as the confirmation. The mapper settled on 2026-11-08 (tier 2 routing, then `seed_align`, then `call`) needs tree-index leaves for its routing. What is missing is a seed index over the called proteins. `seed_align` and `call` are used as they are.

**Reach.** Only proteins with a GA domain are called (33.5% of units). The rest of the reads are flanks and mates of those proteins; reads of proteins with no domain need the unanchored route.

**What sets the seeds.** A reference of R residues gives a read about (query positions) × R / 17^w chance seed hits at weight w: at R = 3×10⁷ and 33 residues, about 36 k at w 4, 2 k at w 5, 130 at w 6. Contiguous k4, fine against kfpfam's profiles, is too noisy here. Chance of at least one seed, independent matches (an upper bound, as conservation clumps):

| Seed (weight) | 33 aa at 70% / 60% / 50% | 50 aa at 70% / 60% / 50% |
| --- | --- | --- |
| contiguous k4 (4) | .98 / .89 / .68 | 1.0 / .97 / .83 |
| kfpfam's Golomb `10110001` (4) | .99 / .92 / .73 | 1.0 / .98 / .88 |
| contiguous k5 (5) | .90 / .68 / .40 | .97 / .84 / .55 |
| two 5-of-9 rulers `110100011`, `110010101` (5) | .98 / .87 / .62 | 1.0 / .97 / .79 |
| contiguous k6 (6) | .76 / .46 / .21 | .89 / .63 / .32 |
| 3-2-3 `11100111` (6) | .81 / .53 / .25 | .93 / .70 / .37 |

Every shape is above .998 at 90% identity, so the choice only matters for reads at 50–70% to their reference.

**Options.**

1. **DIAMOND `blastx`** (`--sensitive -F 15 --top 10`) against the reference, into `call`. Works today and handles frameshifts; only emulated timings exist (15–19 core-ms per pair). The baseline in any case.
2. **A kfp index, then DIAMOND.** Pays only if the index drops most reads before DIAMOND, which DIAMOND's own seeding already does on a small reference. Not pursued.
3. **A per-sample seed index, then `seed_align` (the main arm).** Every position of the called proteins, 2–3 spaced shapes of weight 5–6, a two-seed diagonal filter, then fill, X-drop and BTOP lines for `call`. About R × shapes × 4 bytes (0.25 GB at 3×10⁷ residues): it grows with the sample's complexity, not its reads. New code is the index alone.
4. **kfpfam's join as the sensitive pass.** Each protein as a BLOSUM62 profile, neighbourhood words at T, kfpfam's tiled SIMD join and diagonal scoring, then `seed_align`. The most sensitive at 40–60% and the most reuse, but the index is large (kfpfam has about 400 entries per column) and T needs calibrating against identity, not GA. Only for reads option 3 leaves, if they are many.
5. **A nucleotide second round, for the variants.** Protein alignment hides synonymous sites, the strain signal. `call`'s consensus CDS already goes to bwa-mem2 and freebayes, LoFreq, Floria and inStrain in the pileup workflow (`MAP_CONSENSUS` onwards), so this is reuse, not new work.

**For any of them.** Mate first: a pair the lookup called tries that protein with `seed_align` before the index. A cascade: a strict pass, then the sensitive pass on what is left. Members: index representatives only, then re-score against the cluster's members (the bundle stores them as differences) to choose the variant reference.

**Steps.**

1. **Measure (built 2026-11-27, to run on Codon).** `workflows/pfam-anchor/lookup/mapref.py` (`ref`, `measure`, `check`) and `hpc/kfp-ablations/lookup-map/run.sh`: the representatives the lookup called as the reference (kfp's store), DIAMOND as option 1 on the first 2 M pairs, then R, each mate's identity to its best hit, the share of called pairs whose mates' best hit is the lookup's own protein, DIAMOND's native time, and, per identity bin, which shapes above have a seed in DIAMOND's real alignments (gapless runs of its BTOP). Biased towards what DIAMOND finds, but it uses real conservation.
2. **Choose** from it: the shapes and weight (the smallest weight with seeded share ≥ .99 at the bins that hold most mates), whether option 4 is needed (mates under 60%), how much mate first saves.
3. **Build option 3** in `crates/core` beside `seedalign.rs`, written as `call`'s DIAMOND lines; compare with step 1's DIAMOND lines on the same reads (`call`'s pileups, posteriors and per-unit identity, as phase 4b).

## Variants from the mapped reads (exploration)

Added 2026-12-02 at the user's request. The question: after kap anchor, kap lookup and DIAMOND `--sensitive`, how should reads be stacked on references to call SNVs? It covers:

- which references to stack on;
- how to compare samples whose references differ;
- whether an MSA, the EM and multiple mappings help;
- what to do with reads too far from any called MGnify90 group.

Nothing here is built. The numbers come from lookup-map (run-1 and run-2 calls, before the tie-break, so their reference sets will change) and from the earlier pileup measurements.

**What exists already.** `kfp-pileup call` does most of this from DIAMOND lines:
- read posteriors and the EM over sources (step 8);
- pileups and `variants.tsv`;
- haplotypes per target, with a novel class (step 9);
- reads back-translated to nucleotides and a consensus CDS per unit (step 6b);
- then bwa-mem2 to the consensus, and freebayes, LoFreq, `bcftools csq`, Floria, CliqueSNV and inStrain (step 6c).

On simulated substitution-only strains it got:
- consensus right at .992 of variant columns;
- variant recall .998;
- variant precision .894 (DIAMOND's lines .887). The false 10% is not yet explained.

So the open work is the reference, the coordinates and the divergent reads, not the pileup itself.

**One blocker.** lookup-map writes `qseqid sseqid pident length bitscore btop`. `call` needs `qseqid sseqid bitscore qstart qend sstart send qframe btop` (`crates/core/src/diamond.rs`), so the next DIAMOND run must write those columns.

**How close the reads are** (share of each library's aligned mates, by identity to the mate's best called protein; from the lookup-map table above):

| Samples | ≥ 90% | 70–90% | < 70% | Mates aligning to nothing |
|---|---|---|---|---|
| Zymo (6), human gut | .87–.94 | .05–.10 | .01–.03 | 8–23% |
| Bird gut | .77 | .16 | .06 | 19% |
| Marine | .61 | .20 | .18 | 49% |
| Soil | .43 | .33 | .25 | 32% |
| Freshwater | .28 | .41 | .31 | 46% |

MGnify90 pileups cover most reads where MGnify samples the community well. In soil and freshwater they cover under half of the aligned reads, and the aligned reads are only 54–68% of the mates.

### 1. Which references

- **MGnify90 representatives (the default).** Their accessions are global, so a variant at (representative, position) is already comparable across samples and studies with no translation. Weakness: a 90% group can span several species of a genus, so its "SNVs" mix strain and species differences. A group needs haplotypes (step 9, Floria or CliqueSNV) before its variants mean population variation.
- **Cluster members as extra targets, lifted to the representative.**
  - A member closer to the sample's strain has less reference bias (fewer mismatches, so fewer reads lost at an identity floor).
  - The bundle already stores each member against a representative row (`runs`, `mapping` in `lookup/rs/src/bundle.rs`), but only over the domain rows. A full-length member-to-representative alignment is a cheap pairwise alignment at ≥ 90%.
  - Map to members, report on the representative.
- **The sample's consensus (step 6b, `MAP_CONSENSUS`).** This is the best reference for nucleotide calls, since it removes reference bias. Its columns are in register with the protein: CDS columns 3c..3c+2 are reference column c. So a nucleotide site is (representative, residue, codon position) and lifts like a residue. Alleles are reported as bases at that site, not as ref/alt, because the release has no nucleotide sequence for the representative.
- **Species pangenomes from the MGnify genome catalogues.** For strain tracking in biomes with a catalogue (human gut, marine and a few others) these are better than any protein group: nucleotide, with species known, and comparable with inStrain, MIDAS and metaSNV results. This is kfp-genomes territory (tool scope), not kap. Name it as the strain route; don't rebuild it here.
- **Pfam HMMs, or finer profiles such as weefams.** These are frames for reads with no close group (section 5). A profile column is not a residue, so it gives coordinates but not a reference allele.

### 2. Comparing samples: an index of alignments between references

Variants need a key that does not depend on which reference a sample used. There are three levels, the most general first.

1. **(Pfam accession, HMM match column)** for residues in domains.
   - Every bundle row is a CIGAR against its family's HMM columns, members included through their parents. So every called protein's domain residues already map to columns. The bundle is this index for domains.
   - Reads with a kfpfam hit get columns directly from kap anchor, with no reference at all.
   - Insert-state residues get (column before, offset), as Pfam does. They are not comparable across proteins.
   - Limit: domains only. Most called proteins have flanks and other regions outside any domain.
2. **(MGnify90 representative, position)** for whole proteins. Members and the sample's consensus lift onto it (section 1).
3. **(study group, MSA column)** across representatives.
   - Build per study, from the union of the representatives the samples called. Group representatives that share reads (the components `call` already forms), and align each group's representatives. The domain columns serve as anchors, with DP between them, as in phase 4b's fill between pairs.
   - Groups are small, so this is cheap. It is the only MSA that clearly earns its place (section 3).
   - Output: a liftover table (sequence, position) → (group, column), plus (Pfam, column) where one exists.

**Simpler for a single study: one reference for all samples.** Map every sample to the union of the representatives the study's samples called (two passes: lookup per sample, then map against the union). Within the study, coordinates are then identical and no liftover is needed. Mapping also improves, because every sample sees every competitor. This is what inStrain and metaSNV do. The cost is a larger DIAMOND reference. The libraries so far run 35 M–1.2 G residues each; a union grows less than the sum. The liftover (levels 1–3) is then needed only across studies, or for a results database.

**The result record:**
- coordinate system and key, e.g. `MGYP…:p.123` or `PF00005:col57`;
- codon position for nucleotide sites;
- allele, depth (EM-weighted), frequency;
- the group or haplotype it belongs to.

### 3. Would an MSA help?

- **MSA of the reads: no.** Reads stacked on a representative are a star MSA already (the earlier "pileup as the MSA" section). Their errors come from the wrong source, not wrong columns. A read-level MSA only moves gap placement.
- **What helps instead, at the alignment level:**
  - left-normalise indels (as `bcftools norm` does);
  - discount residues near indels and near alignment ends, the BAQ idea, where local alignments of divergent reads put mismatches;
  - re-map to the sample consensus (`MAP_CONSENSUS`), which is the iteration a "realign after stacking" would give.
- **MSA of the references within a group: yes** (section 2, level 3). Reads split between two near representatives then merge back at shared columns. Without it, each representative's pileup holds part of the depth, and variants at those columns are weaker in both.
- **MSA inside de novo groups: a little** (section 5): only to align insert-state residues, which the HMM leaves unaligned.

### 4. The EM and multiple mappings

**Keep multiple mappings.** Use DIAMOND `--top 10` and `call`'s within-bits filters, with each read's weight split by posterior.
- Evidence that ties are common: in ERR5006025, among the called pairs' mates at ≥ 95% identity, only .25 have the lookup's own protein as their best DIAMOND hit. Near-identical representatives tie.
- With one alignment per read, the depth at shared columns depends on tie-breaking. Random tie-breaking adds noise. A fixed tie-break (the lookup's, needed for reproducible calls) biases depth towards one representative. Neither changes which allele a read carries, so the damage is to frequencies and to coverage per representative.
- At columns that tell representatives apart, reads are not ambiguous anyway. Multiple mappings cost little there.

**The EM helps if its components are small.**
- It moves the shared-region weight of ambiguous reads to the representative their unambiguous reads support. That is the right denominator for allele frequencies.
- The failure is known: a family-sized component, where a novel class pooled every divergent read (EM section above). Tree-index layer groups as components fixed it.

**Where the EM hurts:**
- **A source missing from the reference.** The EM must put reads somewhere, so they land on the nearest group as false SNVs at every column where the two differ. The guards are an identity floor for the SNV pileup and the novel class. The floor should be well above `call`'s 0.7: inStrain uses 0.92 read ANI, and 0.90 matches the MGnify90 definition. Reads below the floor go to section 5, not into the pileup.
- **Low-depth groups lose weight** to their neighbours (the Zymo EM measurements: abundance for low-depth units is not yet trustworthy). Their reads then show as minor variants on the neighbour. With level 3 coordinates this is less harmful, because both are in one group's column space. Report variant frequencies per group, with the representative as an annotation.
- **Downstream callers** (freebayes, LoFreq, inStrain) want one alignment per read with a MAPQ. Multi-mapped reads at MAPQ 0 are dropped. `HANDOFF` already writes each read's best alignment with MAPQ from the posterior, so this needs no new work.

**Verdict:** multiple mappings plus soft EM weights in the pileup, with small components, an identity floor of about 0.9 for SNVs, and frequencies reported per group.

### 5. Reads too far from any called group

These are mates at 70–90% (5–41% of aligned mates) and below 70% (1–31%), plus mates aligning to nothing. Two routes, the cheaper first.

**a. Widen the reference.** Many 70–90% reads belong to MGnify90 groups that exist but weren't called. The nearby clusters (LOOKUP_EXPAND, experimental), or a second lookup pass on reads that miss the floor, bring them in as ordinary references. Measure the effect as the share of mates crossing the 0.9 floor.

**b. De novo groups in the profile frame.**
- Reads with a Pfam hit already have HMM columns from kap anchor. In that frame the layout of every read is known, so building haplotypes is clustering in a fixed coordinate system, not general assembly: no overlap graph, no repeat ambiguity.
- A greedy centroid pass per family:
  1. take the deepest unassigned read;
  2. take its consensus over the columns covered so far;
  3. recruit reads at ≥ 90% identity over at least about 25 shared columns;
  4. update the consensus, so it grows along the columns;
  5. repeat until no read is left.
- Each group's consensus is then a de novo reference: map its reads to it, and call SNVs and step 9 haplotypes within it.
- Groups compare across samples by clustering their consensuses at 90% (as MGnify90 is made), with HMM columns as coordinates.
- **Limits:**
  - domain columns only. Mates outside the domain join only through their pair, and cannot be placed beyond the domain without a gapped extension;
  - insert-state residues need a small within-group alignment;
  - at under about 3× depth a group's consensus is mostly single reads.
- **Benchmark it against PenguiN or PLASS** (protein-guided and protein-level assemblers built for this) on the same family-binned reads. If one of them matches the simple pass, use it.
- Below about 60% identity even the HMM placement is weak (fragment alignment: 78% of 36-column windows hit their family at `-E 10`). Treat those reads as family evidence, not variant evidence.

### 6. A sequencing error model from the same hits

Added 2026-12-02 at the user's request. The pfam mode of `~/Documents/sequencing-error-model` (`docs/pfam_mode_plan.md`) fits a library's error from its kfpfam hits, with no reference genome.

**What it fits.**
- **The stop anchor gives the level and shape.** In-frame stops inside a domain that the rest of the read still places (≥ 35 bits on one side) give the rate per base, ten of the twelve ops, and the shape over Q, position and mate.
- **The locus mixture gives the op mix.** Reads sharing 12 bases each side are taken as one gene of one strain. Each substitution's rate is split as E + b × (1, ω, 0) for synonymous, missense and nonsense, with ω from alleles that recur. This adds `A>G` and `T>C`.

**Status.**
- P2 against seven genomes was a no-go for the combined fit. The stop anchor alone got the total within 15% in all seven, and missed 1–3 cells in four libraries, mostly `T>G`.
- The redesign (stops for the level, locus for the mix) is P2b, with its rule agreed before any data.
- Undosed rates are 2–8 × 10⁻⁴ per base, falling about 25-fold from Q 15–19 to Q ≥ 30.

**What it gives SNV calling.**

1. **Calibrated base qualities, which nothing else provides for a metagenome.**
   - GATK's BQSR needs known variant sites to mask, and a metagenome has none. LoFreq and freebayes take reported Q at face value.
   - The fitted E(op | Q, cycle, mate) recalibrates every base. Written back as qualities into the hand-off BAM, it reaches freebayes, LoFreq and inStrain with no change to them.
   - The coding constraint stands in for BQSR's known sites. This is the plausibly novel part. sequencing-error-model's P5 novelty search is not done, so don't claim it yet.
2. **A precision estimate for any SNV call set, with no truth.**
   - Errors fall on synonymous, missense and nonsense changes in proportion to opportunity. Real variation in working genes has almost no nonsense.
   - So the nonsense calls, scaled by nonsense opportunities against all opportunities, estimate how many calls are errors.
   - It is the stop anchor applied to the calls instead of the reads.
   - It is blind to reads mapped from a relative, whose genes are also intact. The identity floor and haplotypes guard against those (section 4).
3. **Fewer columns for the expensive callers (the speed-up).**
   - With E known per op and Q, each pileup column needs one binomial tail: is the alternative count above what error predicts at this depth and Q mix?
   - Most columns are monomorphic plus error. Only those that pass go on as targets to freebayes and LoFreq (both take a region list), and to Floria and CliqueSNV.
   - `call` could run this test itself on its nucleotide pileup. That would skip `MAP_CONSENSUS`, bwa-mem2 and the BAM for substitutions; indels still need the re-map.
   - It needs `call` to keep counts per (column, allele, Q bin), not only summed weights.
   - This saves caller time, not DIAMOND's (2–158 CPU-h a library), which stays the largest cost.
4. **Haplotypes for the de novo route (section 5b), DADA2-style.**
   - DADA2 learns amplicon error rates from the data, then splits reads into true sequences and errors by an abundance test.
   - The HMM columns make a protein-coding shotgun family look like an amplicon: a fixed frame with known layout.
   - With the fitted E, the greedy pass of section 5b becomes a divisive partition per family. A read starts a new group only when its differences are too many for E to explain, rather than at a fixed 90%.
   - The locus construct (identical flanks) is already a micro-haplotype, and ω is the sample's pN/pS that the SNV report wants anyway.

**Caveats.**
- `A>G` and `T>C` are invisible to stops and come only from the locus mixture. These transitions are also the commonest real SNVs, so they carry the most risk.
- The locus mixture biases E upwards, because ω from recurring alleles is lower than the true ω.
- **The hits may not be reusable as they are.** The stop anchor needs hits below GA (kfpfam Mode A, HMMER E ≤ 1000), on ORFs split around stops. A GA-only hit table loses about half the errors (sequencing-error-model §3.2). Check whether the pipeline's kfpfam output keeps sub-GA hits before calling this free.
- At 2–8 × 10⁻⁴ per base, sequencing error matters for variants under about 5% frequency, or at high depth. Above that, most false SNVs in metagenomes come from reads mapped from relatives, which the error model does not see. The Zymo pileup's 10% false variants were from substitution-only strains, and their cause is not yet diagnosed.
- Yield: about 1.5 M reads fix the total rate to 5%, and about 10 M fix each op to 10%. Most libraries here (9–63 M pairs) are enough.

### 7. Decisions for the user

1. **Reference per study:** the union of the study's called representatives for every sample (recommended), or each sample's own representatives plus a liftover.
2. **Variant key:** (representative, position) as primary; (Pfam, HMM column) where in a domain; a study group column when representatives are merged. Codon position for nucleotide sites.
3. **Mapping:** multiple mappings with soft EM weights. Components are tree-index layer groups or representatives sharing reads, not families.
4. **Identity floor for SNV pileups:** about 0.90. Reads below it go to the widen-then-de-novo route.
5. **MSA:** of the representatives within a group only. No read MSA; re-map to the consensus instead.
6. **De novo route:** build the HMM-column clustering, or start with PenguiN.
7. **Error model:** wait for sequencing-error-model's P2b verdict before relying on it, or use the stop anchor alone now (within 15% in 7 of 7) for the column pre-screen and recalibration, which tolerate that error.

### 8. Measurements to make first

1. **False SNVs on the Zymo mocks.** Each Zymo species is one strain. Against the Zymo genomes' own proteins (lookup-truth's genes), nearly every SNV is false. Against MGnify representatives, true differences are fixed (frequency near 1), so variants at intermediate frequency are false. This sets the baseline false-SNV rate per identity floor (0.7, 0.8, 0.9, 0.95), with and without the EM and multiple mappings. Needs DIAMOND rerun with `call`'s columns on the first 2 M pairs (the lookup-map runs, about 0.2–0.6 CPU-h each).
   - **Built (2026-12-02):** `workflows/pfam-anchor/lookup/snvfalse.py` and `hpc/kfp-ablations/zymo-snv/run.sh`.
   - **Truth:** a residue piled at a reference column is real only where a Zymo gene aligned to that reference (DIAMOND blastp, ≥ 70% identity) carries it. The same rule covers both references, and strains or paralogs of the mock count as real.
   - **Arms:** 4 identity floors × three weightings (best line with a fixed tie-break, every line by score, the EM). Results are binned by alternative frequency, plus `call`'s own thresholds (depth 3, frequency 0.2).
   - **Simplified pileup:** no leave-one-column-out, and amino acids only (no nucleotide sites).
   - **Checked:** a self-check and an end-to-end case on made-up lines only. Not run on Codon.
2. **Recall of known strain variants.** `spike.py simulate` strains at 95–99%, compared with and without the EM, and best-hit versus multiple mappings.
3. **Reach of widening.** The share of mates crossing 0.9 after LOOKUP_EXPAND or a second lookup pass, on soil and freshwater.
4. **Two references against one.** Map one Zymo library to two references that pick different representatives of the same groups. Compare variants after the liftover (levels 2–3) with mapping to the union. This checks that the liftover reproduces the shared-reference result.
5. **The error model's use.** On the Zymo libraries (P2's truth is the same genomes):
   - false SNVs with reported Q against recalibrated Q;
   - the share of columns that pass the binomial pre-screen, and the variants it loses;
   - whether the nonsense-scaled precision estimate matches the truth's.
   First check which kfpfam hits the pipeline keeps (below GA or not).

## Progress log

- **Test case sized (2026-11-06).** The tables under "What is measured so far". Scripts were scratch only, so phase 0 still has to write them into the repo.
- **Phase 1b: brute-force AAI, HMM weights and discriminating columns (2026-11-06, the user's request).** `workflows/pfam-anchor/columns.py`, on the 40 families' GA domains in the mini-slice, 80 s in one thread, 1 GB. 8,764 reads: windows of 40 HMM columns from real proteins, held out of the reference. *Known* (5,478): a non-reference member, truth its own unit. *Novel* (3,286): a unit held out whole, truth the remaining unit nearest over the whole domain.
  - **Limits of this test.** Mid-sized families only (20 k–150 k annotated proteins each; the largest Pfam families are far bigger). The mini-slice has fewer near units than the release. Windows have no sequencing errors and at least 75% occupancy. Each unit is one domain. Novel truth is itself identity over the domain, which favours plain identity as a score, so known reads are the fair comparison of scores.
  - **Brute-force AAI is feasible.** NumPy compares 2.7 GB/s on one thread, or 14.7 ms per 1 M units at 40 columns. Rough release cost, assuming read hits follow domain counts: STATS.md's top 25 families hold 438 M domains (PF00005 62.6 M), and 2.99 B proteins at about 1.75 GA domains each is about 5.2 B. A read hit then lands in a family with about 2–13 M domains, or roughly 0.5–3.6 M units at 3.5–4 domains per unit, costing 7–53 ms. At 0.17 GA hits per read (kfpfam, `ERR10889147`) that is about 1–9 core-ms per read, against 40–70 for `hmmsearch` and 29 for kfpfam's filter, so about 3–25 core-hours per 10 M reads. Worst case is about 250 ms for a hit in PF00005. Weak hits would add to this. SIMD should be several times faster (not measured).
  - **Memory favours the matrix.** One byte per unit and column is about 100 bytes per domain here, so about 60–100 GB for representatives at release (rough), mapped per family and laid out by column so a read touches only its own columns. A k 6 index at every column has about 105 postings per unit, which is larger at any realistic bytes per posting.
  - **Scores.** "Right" is truth among the tied best; "credit" is right divided by ties, so a score can't gain by tying more. Known reads at ≥ 90% identity, difference in credit from plain identity with standard errors over families:

    | Score | Right | Credit | Unique top | Credit difference |
    | --- | ---: | ---: | ---: | ---: |
    | Likelihood ratio, unit frequencies | .827 | .629 | .632 | +.019 ± .003 |
    | Likelihood ratio, HMM emissions | .827 | .628 | .630 | +.018 ± .003 |
    | Rarity, HMM emissions | .826 | .627 | .628 | +.017 ± .003 |
    | BLOSUM62 | .826 | .625 | .623 | +.015 ± .003 |
    | Plain identity | .831 | .610 | .593 | — |
    | Entropy weights | .819 | .610 | .613 | −.000 ± .001 |
    | Inverse conservation weights | .818 | .609 | .614 | −.001 ± .001 |
    | Conservation weights | .817 | .608 | .615 | −.002 ± .002 |

    On novel reads, identity has the highest right (.690, against .595–.646) and credit (.523), with HMM ratio level (−.000 ± .005) and conservation weights worst (−.055 ± .008), though the truth favours identity there. So conservation weighting does not help. Rarity and likelihood ratios help slightly, by breaking ties. Identity is more accurate when it gives a single best unit (.855 against .848), so a ratio as a tie-break after identity is the natural next test.
  - **Resolution per read is limited.** On known reads the true unit is among the tied best for only 83%, with about 5 ties on average. The called unit is close, though: for 93% it is within 2 points of the best whole-domain identity, on all reads of that scenario. Abundance from many reads has to resolve the rest.
  - **Fragment alignments.** The same windows as sequences, re-aligned with `hmmsearch`: 78% hit their source family at `-E 10`, Z = 10⁶ (no null yet), at about 36 columns. Of their residues, 99% are on the same column as in the full protein's alignment, and 88–95% of fragments agree completely, at every identity. Right on known reads is unchanged at .802, and on novel reads .690 becomes .680.
  - **Columns.** Across 6,243 columns with at least 30% occupancy, separating units and surviving divergence pull against each other: entropy against retention, Spearman −.77; entropy against HMM conservation −.68. Median entropy is 2.63 bits and median retention .80 between a unit and its nearest relative.

    | HMM conservation quintile | Conservation (bits) | Entropy across units (bits) | Retention | Entropy per bit of retention lost |
    | ---: | ---: | ---: | ---: | ---: |
    | 1 (least) | 0.19 | 3.16 | .708 | 6.4 |
    | 2 | 0.30 | 2.97 | .712 | 6.1 |
    | 3 | 0.41 | 2.65 | .757 | 6.8 |
    | 4 | 0.68 | 2.14 | .820 | 7.9 |
    | 5 (most) | 1.58 | 1.35 | .889 | 8.1 |

  - **Residues.** Value is a shared residue's rarity at its column, per bit of retention lost. Best: W 14.6 (retained .89), C 9.7 (.81), Y 9.6 (.86), F 8.9 (.83), M 8.1 (.75), P 7.9 (.85), G 7.6 (.85), H 7.6 (.78). Worst: A 5.8, E 5.7, S 5.7, I 5.9, V 5.9. These are averages over columns, and not yet used in any seed.
  - **Combinations.** Adjacent columns are the most redundant: mutual information over the smaller entropy falls steadily from .46 at distance 1 to .41 at 4, .33 at 11 and .23 at 30, with no helical periodicity at 3–4. This also reflects shared ancestry, so it isn't specific to column pairs. Spacing columns out gains about 0.5 bits per pair at most.
  - **Seeds.** Kept is the share of oracle-right reads with the true unit among candidates; share is median candidates as a share of the family; seeds per column sets index size.

    | Seed | Hits needed | Novel: kept | Novel: share | Known: kept | Known: share | Seeds per column |
    | --- | ---: | ---: | ---: | ---: | ---: | ---: |
    | Contiguous k 4 | 1 | .979 | 16.7% | 1.00 | 17.3% | .98 |
    | Contiguous k 5 | 1 | .940 | 7.3% | 1.00 | 7.9% | .97 |
    | Spaced `1101011` (k 5) | 1 | .959 | 7.8% | 1.00 | 8.2% | .95 |
    | Contiguous k 6 | 1 | .903 | 3.2% | 1.00 | 3.9% | .96 |
    | Spaced `11010010011` (k 6) | 1 | .908 | 2.7% | 1.00 | 3.5% | .92 |
    | Contiguous k 8 | 1 | .805 | 0.7% | .999 | 1.3% | .94 |
    | Contiguous k 8 | 2 | .770 | 0.4% | .996 | 1.0% | .94 |
    | Greedy, 12 columns, k 3 | 1 | .960 | 17.7% | .999 | 16.2% | .15 |
    | Greedy, 12 columns, k 4 | 1 | .915 | 6.3% | .996 | 6.5% | .15 |
    | Greedy, 12 columns, k 5 | 1 | .868 | 2.4% | .992 | 2.9% | .15 |
    | Most variable, 12 columns, k 4 | 1 | .827 | 1.1% | .998 | 1.7% | .51 |
    | Most conserved, 12 columns, k 4 | 1 | .965 | 29.0% | 1.00 | 29.3% | .51 |
    | Random, 12 columns, k 4 | 1 | .973 | 15.0% | 1.00 | 14.8% | .91 |

    - **Non-contiguous seeds:** spacing adds about 2 points of recall at the same k and a similar share (.940 to .959 at k 5). Random columns in a window do about as well as fixed spacing.
    - **Choosing columns:** this mainly shrinks the index, not the candidates. Greedy columns use 6–7× fewer seeds than contiguous k-mers, losing about 2–4 points of novel recall at similar shares. Conserved columns alone are poor at narrowing, and variable columns alone miss diverged relatives.
    - **Budgets:** known reads narrow to 1% with .997 kept (most variable, 12 columns, k 4, 2 hits). Novel reads keep at best .77 at 0.5%, .834 at 1%, .898 at 2%, .938 at 5%, .963 at 10% and .983 at 20%.
    - **Family size:** families of at least 1,500 units narrow about twice as far on share (k 6 novel 1.8% against 3.8%), with novel recall about 2 points lower. Whether that continues up to the largest families is unmeasured.
    - **Real fragment alignments:** results are similar: novel k 5 .958 and spaced `1101011` .976, at about 10% share.
  - **Reproducing.** Scratch steps until phase 0: cut the HMMs in `results-hpc/tree-index-slice/results/families.tsv`, run `hmmsearch` with `pfam-reannotate`'s thresholds on `data/mini-slice`, then `reannotate.py parse`, then `columns.py --width 40 --per-family 150`.
- **Read hits from kfpfam (2026-11-07, the user's request).** kfpfam's read-hit step and weak-read recruitment are built (kfpfam `docs/recruit.md`), and summarised in "Read hits from kfpfam" above. That section covers the schema mapping and the measurements that bear on phases 0, 3 and 4. Two of those measurements add risks, now in the table: the reversed-read FDR is 2–4 points optimistic, and wrong frames compete with real ones over the same read bases. Nothing in this plan's phases has run on kfpfam's output yet.
- **Phase 0: test case (2026-11-08, the user's request).** `workflows/pfam-anchor/prepare.py`, steps `annotate`, `reads`, `search`, `diamond` and `report` (`all` runs them in order), into `data/pfam-anchor/`. About 8 minutes in all, peak 2.1 GB (holdout's relative search).
  - **What it builds.**
    - `hits.parquet`: the 40 HMMs on all 294,822 mini-slice proteins, the same counts as the sizing.
    - `holdout/`: 1,686 real relatives held out of the reference (`recall.py holdout`, 250 per bin). The 85–70% bins only filled to 87–132.
    - `domains.parquet`: the reference's hits.
    - `strains/`: 2,000 strains of reference proteins with a GA domain, 100–70%, 11,953 pairs.
    - `relatives/`: the held-out proteins unchanged, 10,146 pairs.
    - Each read set gets `truth.parquet` (source protein; truth unit, the nearest remaining relative's for relatives), ORFs of at least 25 aa with read, mate, strand and start, hits for the reads and for the reads reversed, and DIAMOND's best hit per mate.
    - `spike.py simulate`'s `reads.parquet` now also records each pair's fragment (start from the CDS, length, strand), so a pair can be placed on its source.
  - **Hit recall.** Pairs with a mate overlapping a GA domain of the source by at least 25 residues; *any* is any hit at `-E 10`, Z = 10⁶, on a family of the source:

    | Identity bin | Strains: GA | Strains: any | Relatives: GA | Relatives: any |
    | ---: | ---: | ---: | ---: | ---: |
    | 1.00 | .517 | .805 | .572 | .850 |
    | 0.98 | .550 | .842 | .556 | .841 |
    | 0.95 | .492 | .754 | .511 | .811 |
    | 0.90 | .410 | .707 | .551 | .805 |
    | 0.85 | .407 | .726 | .651 | .866 |
    | 0.80 | .295 | .603 | .517 | .857 |
    | 0.75 | .189 | .538 | .551 | .812 |
    | 0.70 | .172 | .488 | .531 | .817 |
    | 0.60 | | | .491 | .790 |

    - **Relatives keep their hit rate.** Their reads are the held-out protein itself, so the bin is the distance to the reference, not to the HMM. Strains lose hits with identity, as uniform mutation erodes the HMM match.
    - **Reach is low over a whole protein.** Over all pairs, `any` is .32–.58 for strains and .26–.57 for relatives. Pairs outside a domain rarely hit (under .15), and only 29–66% of pairs lie in one. Relatives' sources are drawn from all members, so some have no domain from the 40 families.
    - **The null is quiet.** Reversed reads hit any family for .001 of pairs and none at GA.
  - **DIAMOND.** Best hit per pair against the reference (`blastx --sensitive -k 1`): .98–1.00 of pairs have one, and their median identity follows the bin (strains 100 to 72%, relatives 100 to 77%). This is the method-independent identity for phase 1.
  - **Crash and fix.** The first `reads` run crashed the laptop: `recall.py holdout`'s relative search joined every pool k-mer with all 295 k members at once. It now works through the pool in chunks of 500, and each `prepare.py` step runs under a watchdog that kills its process group above `--max-gb` (6 GB by default). DIAMOND's container is capped the same way, since Colima's VM can take 20 GB.
- **Phase 1: oracle, no k-mers (2026-11-08, the user's request).** `workflows/pfam-anchor/anchor.py oracle`, on phase 0's case: 16 s, 2.9 GB peak.
  - **Method.** Every hit of a read pair, at `-E 10` and in any family, is compared with every reference GA domain of that family. Per hit, each unit takes its best domain, which must share at least 60% of the hit's columns. Per pair and family, matches are summed over the hits, and the units with the best identity are the call, with ties kept.
  - **DIAMOND.** `prepare.py diamond` now keeps every hit within 10% of each mate's best score (`--top 10`), with coordinates and CIGAR. Per unit, DIAMOND's score is the best bitscore summed over the mates, with ties kept. *Restricted* keeps only units with a GA domain in a family the pair hits, which is the oracle's universe. It differs from all units by at most .013.
  - **The score.** Identity over shared columns, phase 1b's choice, failed the gate on strains, 6–15 points below DIAMOND. It favours units whose domain covers only part of the read. For example, a read at 100% scored 46/48 and 47/48 on its own unit, but 48/48 and 38/38 on a partial domain. Identity over all the read's columns fixes this. A unit's missing columns then count against it, much as alignment length raises DIAMOND's bitscore.
  - **Results.** Pairs with a hit on a family of the source:

    | Identity bin | Strains: oracle right | DIAMOND | Oracle credit | DIAMOND credit | Relatives: oracle right | DIAMOND | Oracle credit | DIAMOND credit |
    | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | 1.00 | .950 | .990 | .715 | .843 | .961 | .956 | .714 | .776 |
    | 0.98 | .941 | .968 | .738 | .828 | .974 | .964 | .699 | .789 |
    | 0.95 | .948 | .956 | .708 | .829 | .856 | .796 | .656 | .709 |
    | 0.90 | .942 | .929 | .671 | .789 | .696 | .654 | .520 | .578 |
    | 0.85 | .946 | .935 | .687 | .814 | .634 | .591 | .520 | .556 |
    | 0.80 | .946 | .912 | .676 | .803 | .487 | .487 | .407 | .463 |
    | 0.75 | .931 | .912 | .668 | .791 | .485 | .447 | .427 | .424 |
    | 0.70 | .927 | .894 | .707 | .818 | .310 | .337 | .238 | .330 |
    | 0.60 | | | | | .351 | .312 | .286 | .294 |

    - **The gate passes on `right`.** Strains are at most .040 below DIAMOND (at 100%). Relatives are level with it or above, at every bin.
    - **The oracle ties more.** It averages 2–5 tied units against DIAMOND's 1.1–2.1, since it sees only the domain's columns, not the rest of the read. So its credit is .09–.13 lower on strains and up to .09 lower on relatives. Phase 1b's likelihood-ratio tie-break, or extending past the domain (phase 4), are the ways to recover it.
    - **Candidates are almost complete.** The truth unit qualifies on .96–1.00 of pairs. The pairs lost are those where its domain doesn't cover the read's columns.
    - **Real relatives are the hard case.** Right falls from .96 at 100% to .49 at 80% and .31–.35 below that, for DIAMOND as much as for the oracle. A single read pair rarely separates a novel unit's nearest relative from its neighbours. Reads at GA alone change little (`right_ga` in `oracle.tsv`).
  - **Alignment agreement (step 3).** For 10,427 ORF hits that DIAMOND also aligns to the truth protein, the residue pairs the two HMM alignments imply match DIAMOND's for 97.6–99.2% of residues. In each bin, 80–91% of hits agree completely, with no trend in identity, so the shared template loses little.
  - **Other findings.**
    - Short repeat families, such as PF12661 (22 columns), lose the most. Reads carry several overlapping domain hits, some of only 2–7 columns with scores below zero, and the copies of the repeat in the reference are often below GA.
    - With the shared-column score, 48 of 633 misses at 80% and above (8%) fell only on a reference domain below GA. Phase 4's weak-domain arm covers them.
- **Phase 2: column seeds (2026-11-08, the user's request).** `workflows/pfam-anchor/anchor.py seeds`, on the pairs with a hit on a family of their source: 30 s, 1.8 GB peak.
  - **Method.**
    - **Index:** per family and shape, sorted postings of (seed, residues, unit), merged by unit and held in memory. Smaller s keeps only seeds whose first column is a multiple of s.
    - **Query:** a pair uses every seed of all its hits in the family. A unit is a candidate with at least h distinct matching seeds.
    - **Scoring:** candidates are scored as in the oracle, so *kept* is the share of the oracle's right pairs that stay right, and *share* is candidates over the family's units (median per pair).
    - **Sets:** strains are the known-unit reads, relatives the novel-unit ones. *Large* families have at least 1,500 units: 9 of the 40, the largest 3,090.
  - **Results.** Selected arms; all 48 are in `seeds.tsv`.

    | Arm | s | h | Postings per unit | Strains: kept | Strains: share | Large: kept | Large: share | Relatives: kept | Relatives: share | Large: kept | Large: share |
    | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | k 5 | 1 | 1 | 105 | .996 | 8.0% | .997 | 6.0% | .996 | 11.8% | .995 | 8.8% |
    | k 5 | 2 | 2 | 53 | .971 | 2.0% | .965 | 0.9% | .979 | 2.6% | .981 | 1.5% |
    | k 6 | 1 | 2 | 105 | .968 | 2.1% | .960 | 1.0% | .980 | 2.9% | .982 | 1.6% |
    | k 6 | 4 | 1 | 26 | .947 | 1.9% | .940 | 0.9% | .971 | 2.7% | .969 | 1.6% |
    | k 8 | 1 | 1 | 103 | .925 | 1.0% | .916 | 0.4% | .962 | 1.5% | .961 | 0.7% |
    | `1101011` | 2 | 2 | 51 | .965 | 1.4% | .958 | 0.6% | .978 | 1.9% | .977 | 1.0% |
    | `11010010011` | 1 | 2 | 97 | .965 | 1.1% | .964 | 0.4% | .969 | 1.5% | .967 | 0.7% |
    | Greedy k 4 | 1 | 1 | 15 | .933 | 6.1% | .930 | 5.1% | .983 | 9.7% | .986 | 8.6% |
    | Murphy-10 k 8 | 2 | 2 | 49 | .903 | 1.4% | .883 | 0.4% | .968 | 2.3% | .967 | 1.0% |

    - **The gate passes in large families, not over all of them.** In large families, contiguous k 5 or k 6, and both spaced shapes, keep at least .95 at no more than 1% for strains, with relatives far inside their 10%. Over all families, the best strains arm is just above 1% (`11010010011`, s 1, h 2: .965 at 1.1%). The gate only has to hold where brute force is too slow, so it passes.
    - **Novel reads narrow as well as known ones.** Relatives keep more than strains at a similar share. This differs from phase 1b, where novel windows were the hard case. Here, relatives' reads are the held-out protein itself, so they have no sequencing divergence, while strains are mutated to 70%. Strains at 70–80% are the weak point.
    - **Two shared seeds beat a longer k.** At half the postings, k 5 or `1101011` at s 2 and h 2 keep 4–5 points more on strains than k 8 at h 1 (.965–.971 against .925), for a little more share (1.4–2.0% against 1.0%).
    - **Greedy columns and Murphy-10 don't help.** Greedy seeds are 7× smaller, but at .93 kept on strains they narrow only to 6%. Murphy-10 is worse than the full alphabet at the same k, s and h.
  - **Speed.** Brute force costs about 63 ns per reference domain per hit, so 0.25 ms per hit in the median family here. A seed lookup costs about 0.02 ms per hit, mostly Python overhead.
    - Scoring the candidates costs brute force times their share, so seeds pay off above about 330 domain rows (about 100–150 units).
    - With the chosen arms, unit assignment is 7.5–8× faster than brute force overall, and 12–14× faster in large families. The gain grows with family size, since the share falls (phase 1b). At release-sized families of millions of units, brute force is about 60 ms per million domains per hit, against a lookup plus 1% of that.
  - **Limits.** Families here have at most 3,090 units, so the share at release sizes is extrapolated. The postings are per unit, not per protein. Reads have the simulator's 0.2% sequencing errors, but no real ORF calling.
- **Anchoring ablation (2026-11-08, the user's question).** `anchor.py seeds --unanchored`: the same seeds, read off the same HMM alignments, but keyed by residues only, so a seed matches at any column of its family. Recall (kept) is unchanged to .001 for every arm. Candidate share is unchanged for k ≥ 6 and spaced `11010010011`, and for every arm at h 2. It grows slightly for short seeds at h 1: k 5 s 1, 8.0% to 8.8%; `1101011` s 1, 9.2% to 10.1%. Postings fall by under 0.2%. So within a family, the column in the key adds almost nothing. A 5-residue seed rarely recurs at another column of the same family, so the narrowing comes from restricting to the read's family, and from reading seeds off match columns (insertions dropped). Still unmeasured: a pooled index across families, which would show what the family restriction itself is worth, and short seeds (k ≤ 4) or the largest families, where the column may matter more.
- **Anchor residues as the first check (2026-11-08, the user's suggestion).** `anchor.py anchors`: no k-mers. For each read pair and family, take the n most informative columns the pair covers, and count each unit's matches there (its best domain). Keep the top q of units by that count, with ties at the cut, then score them as in the oracle. Columns are ranked per family by entropy across units, by entropy per bit of retention lost (phase 1b's "efficient"), or at random. 20 s, 1.0 GB. *Kept* and *share* are as in phase 2, over all 40 families.

  | Columns | Keep | Strains: kept | Strains: share | Relatives: kept | Relatives: share |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | Entropy, 8 | 1% | .995 | 2.1% | .969 | 2.0% |
  | Entropy, 16 | 0.5% | .996 | 0.8% | .978 | 0.8% |
  | Entropy, 16 | 1% | .999 | 1.6% | .989 | 1.6% |
  | Entropy, 24 | 0.5% | .996 | 0.7% | .989 | 0.7% |
  | Efficient, 16 | 1% | .991 | 1.9% | .981 | 1.8% |
  | Random, 16 | 1% | .995 | 1.8% | .973 | 1.7% |
  | Seeds `1101011`, s 2, h 2 (phase 2) | | .965 | 1.4% | .978 | 1.9% |
  | Seeds `11010010011`, s 1, h 2 (phase 2) | | .965 | 1.1% | .969 | 1.5% |

  - **Better than seeds at the same share.** Entropy-ranked anchors keep .99–1.00 of strains' right calls at under 1% of the family, where the best seeds keep .965 at 1.1%. This passes phase 2's gate over all 40 families, not only the large ones. Ranking by count adapts to each read, while seeds need exact runs of matching residues.
  - **Entropy beats the retention-adjusted rank.** The efficient rank is no better than random, so retention isn't worth trading for here.
  - **Cost is linear in family size, but small.** The check reads n bytes per unit, laid out column-major. It took 0.02–0.03 ms per hit in NumPy, against 0.3–0.6 ms for brute force, on the three largest families. Part of the gain is one row per unit against every domain. The timing used each unit's first domain, while recall used the best, so the two differ slightly.
  - **Release scale is estimated, not measured.** At 3 M units, 16 bytes per unit is about 48 MB per hit, or a few ms at memory bandwidth. Bitsets per (column, residue) would cut that to 2 bytes per unit. Seeds stay sublinear, so they may still be the first step for the very largest families.
- **Anchor residues chosen for phase 3; kfpfam's optimisations mapped (2026-11-08, the user's request).** Phase 3 takes anchor residues as its first stage, in place of column seeds. "Speed: what carries over from kfpfam" lists which of kfpfam's speed-ups apply: the model-side join, L2 tiles, u16 indices, NEON byte compares with a scalar oracle, and fewer read hits through the `top` frame. Nothing built yet.
- **Tree index as the unanchored route (2026-11-08, the user's decision).** The tree index is no longer a phase 3 baseline. It takes reads with no Pfam hit, and the anchored route takes reads with one; both hand off to `kfp-pileup` in the same format. See "Two routes".
- **Phase 3: the anchored route against DIAMOND (2026-11-08, the user's request).** `workflows/pfam-anchor/anchor.py query`, then `compare`.
  - **The route.** Per read pair and family hit (every hit at `-E 10`), stage 1 keeps the top 1% of units by matches at the read's 16 highest-entropy columns. Stage 2 is column identity over the read's columns on those units. The pair's call is its best units over all its families, with ties kept.
  - **Outputs.** Per read set, `anchored.parquet` holds read, family, matches, columns, identity, tied units, near units (within .02), whether a GA hit carries the call, and the candidates. The handoff is in `kfp-pileup reference`'s format, as tree-index tier 2 writes it: `ref.fa`, `refs.tsv`, `molecule.txt`, `assignments.parquet` (weight split over tied units) and the called reads. The same run on reversed reads gives the null.
  - **The bar.** Reversed reads are called for 9 of 10,146 and 10 of 11,953 pairs (.001) with no score cut, so the bar is 0 matches. Precision against chance hits isn't the limit at this database size (see "Two local limits").
  - **Results.** Right on pairs with a hit on a family of their source, anchored against DIAMOND over all units:

    | Identity bin | Strains: anchored | DIAMOND | Relatives: anchored | DIAMOND |
    | ---: | ---: | ---: | ---: | ---: |
    | 1.00 | .949 | .990 | .961 | .956 |
    | 0.98 | .939 | .968 | .976 | .964 |
    | 0.95 | .948 | .956 | .855 | .796 |
    | 0.90 | .940 | .929 | .694 | .648 |
    | 0.85 | .946 | .935 | .634 | .602 |
    | 0.80 | .942 | .912 | .479 | .474 |
    | 0.75 | .931 | .912 | .466 | .440 |
    | 0.70 | .927 | .894 | .310 | .333 |
    | 0.60 | | | .328 | .306 |

    - **Recall passes.** The largest deficit is .041, for strains at 100%. From 90% down the anchored route matches or beats DIAMOND, except relatives at 70% (−.023). These are within .002 of phase 1's oracle, so the anchor stage loses almost nothing.
    - **Credit is lower,** .67–.74 against .79–.84 for strains, from ties, as in phase 1.
    - **Precision of calls** (right among called pairs) is .92–.95 for strains against DIAMOND's .92–.98. For relatives it is level with DIAMOND, .30–.97 by bin.
    - **Reach is the large gap.** Over all pairs, the anchored route is right for .30–.55 of strains, and DIAMOND for .91–.98. Of DIAMOND's right calls, 42–69% are on pairs with no hit on a family of their source, so beyond this route. That is what the unanchored route is for ("Two routes"). Here it is also inflated by having only 40 families annotated.
  - **Speed.**
    - **Anchored route:** 0.15–0.16 ms per read pair over all pairs, on one thread in NumPy, plus 1.1 s to lay out the 40 families.
    - **DIAMOND:** `blastx --sensitive --top 10` on 4 threads took 45.8 and 48.6 s, so 15.3 and 19.2 core-ms per pair. That is 95–130× slower than the unit-assignment step.
    - **With the Pfam search,** at kfpfam's 0.53 core-ms per read, the route is about 0.7 core-ms per pair, still 20–27× faster.
    - **Caveat:** the DIAMOND image is x86_64 under emulation on Apple silicon, which inflates its time by an unmeasured factor. The ≥ 10× gate holds unless emulation costs more than 2–3× once the Pfam search is included, or about 10× without it. The HPC run (phase 5) settles it natively.
  - **Limits.**
    - Read hits come from `hmmsearch` with the 40 HMMs, not full Pfam-A or kfpfam's recruitment.
    - The reference has 40 families, at most 3,090 units each.
    - The handoff's targets are every member of a called unit: 94,468 proteins for strains and 72,581 for relatives. That is most of the reference at this size, so representatives only, or the members whose domains won, would be the lighter choice for the pileup.
- **Phase 4: the anchored route's coverage arms (2026-11-08, the user's request).** `prepare.py nullref` and `prepare.py recruit`, then `anchor.py query`/`compare` with `--hits` and `--ref`. Each arm takes about 10 s.
  - **Weak hits, read side.**
    - `prepare.py recruit` runs kfpfam's recruitment unchanged on each read set's ORFs. `pairs.py` runs in kfpfam's pyhmmer container against the 40 HMMs, on the ORFs and on them reversed, then `recruit.py run`. It took 12 s for both sets.
    - It kept 3,170 GA loci and 3,410 recruited ones (2 sets) for strains, and 3,015 and 2,386 for relatives. Every confirmed family had a GA read, so no family was confirmed from weak evidence.
  - **Weak hits, reference side.** `prepare.py nullref` searches the reversed mini-slice, as pfam-reannotate's null arm does. It found 1,868 domains, none at GA, against about 108 k real domains below GA. The bar for 5% FDR among weak domains is therefore below every domain at `-E 10`, so `--ref weak` takes all of them. In a family-complete slice, almost all weak domains are real members below GA.
  - **Results.** Weighted over identity bins. *Called* and *right* are over all pairs, *right on hit* over pairs with a hit on a family of their source. DIAMOND's right on those pairs is .942 for strains and .631 for relatives.

    | Read hits / reference | Strains: called | Right | Right on hit | Precision | Relatives: called | Right | Right on hit | Precision | Handoff targets (strains) |
    | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | GA hits only / GA | .228 | .221 | .509 | .968 | .245 | .156 | .397 | .637 | 4,378 |
    | All `hmmsearch` hits / GA (phase 3) | .435 | .408 | .941 | .938 | .405 | .263 | .656 | .650 | 7,704 |
    | Recruited / GA | .437 | .412 | .946 | .942 | .406 | .266 | .661 | .655 | 7,894 |
    | All `hmmsearch` hits / weak | .435 | .416 | .958 | .955 | .405 | .266 | .654 | .658 | 7,632 |
    | All `hmmsearch` hits / representatives | .435 | .316 | .728 | .725 | .405 | .197 | .497 | .486 | 4,250 |
    | Recruited, top only / weak | .437 | .419 | .961 | .958 | .406 | .271 | .662 | .667 | 7,727 |

    - **Weak read hits nearly double the right calls.** With them, strains go from .221 to .408–.419 right over all pairs. By status, strains' recruited calls are .919 precise against .963 for GA calls (DIAMOND .928 and .953 on the same pairs). Relatives' are .660 against .652. So weak hits add right calls far beyond the wrong ones.
    - **Recruitment matches all `hmmsearch` hits on calls, with slightly better precision,** and it settles competing frames. `top` only is identical here, because recruitment made only 2 sets. The reversed reads have no recruitment run of their own, so these arms' null is 0.
    - **Weak reference domains add 1.7 points on strains** (.941 to .958 right on hit) and nothing on relatives.
    - **Representatives alone lose 16–21 points.** 12% of units with a domain have none on the representative (sizing), and members carry the variants reads match. The reference needs members.
    - **The best arm, recruited top with weak reference domains, beats DIAMOND on reads with a hit:** .961 against .942 for strains, .662 against .631 for relatives.
  - **The handoff is trimmed.** Targets are each called unit's winning proteins plus its representative: 7,727 proteins for strains, against 94,468 when every member was a target. Neighbours are up to 5 near units per family by representative, and each assignment sits on its winning protein.
  - **The route is settled:** kfpfam's recruited hits with `top = 1`, reference GA and weak domains of every member, anchor residues, then column identity. The route's code defaults are still `--hits hmmsearch --ref ga`, so that earlier outputs keep their names.
  - **Not done in phase 4.** Extending past the domain. Every read through both routes, with the tree index, which comes next.
- **Alignments from the pseudo-alignment (2026-11-08, the user's question).** `anchor.py align`, on the settled route's hits (kfpfam's recruited top, GA and weak member domains). There are 13,732 ORF hits that DIAMOND also aligns to the truth protein, built in 1.0 s, about 12 µs each.

  | Stage | ORF residues aligned | Placed as DIAMOND places them | DIAMOND's pairs reproduced |
  | --- | ---: | ---: | ---: |
  | Implied by HMM columns | 78–86% | 98.1–99.3% | 79–87% |
  | + filled between pairs | 79–87% | 98.0–99.3% | 80–88% |
  | + ungapped X-drop extension (X = 15) | 95–98% | 97.9–99.3% | 96–98% |
  | DIAMOND (`--sensitive`) | 96–98% | | |

  - Ranges are over identity bins for both read sets, with no trend in identity.
  - DP between pairs was needed for 0–2.4% of hits.
  - See "From pseudo-alignment to alignment, and the pileup as the MSA" for what follows: the route writes `kfp-pileup call`'s DIAMOND lines itself, and the pileup needs no separate MSA.
- **Phase 4b: the route's alignments into `kfp-pileup call` (2026-11-08, the user's request).** `anchor.py lines` writes `call`'s DIAMOND fields from the route's own alignments (`build_alignment`), per mate, for every tied unit's winning protein and the near units' neighbour sequences. `anchor.py pileup` runs DIAMOND on the same handoff as the pileup workflow runs it (`blastx --top 10 -F 15 --sensitive`), and `call` on both sets of lines. `anchor.py pileupcmp` compares them, and `variant_truth` checks strains' variants on their own source protein against the strain's residue.
  - **`call` accepts the lines.** It runs end to end on them, through posteriors, EM, pileups, variants, the nucleotide pileup and the consensus. There are 0 codon mismatches, against 150 with DIAMOND's lines.
    - **Writing them:** 1.3 s for 20,187 strains lines, and 0.9 s for relatives.
    - **`call` on them:** 5.9 and 3.3 s, against 15.6 and 8.6 s on DIAMOND's lines, which have 3–6× more alignments.
    - The coordinate conventions were checked against DIAMOND's own lines: reverse-strand `qstart` is the higher base, and `qframe` = −((L − qstart) mod 3 + 1).
  - **Results, strains.** Relatives are in `pileup_compare*.tsv` and agree in direction. *Right* is a mate's best unit by `call`'s EM posterior being the truth unit. *Variants true* is the share of variants on a strain's own source protein whose alt is the strain's residue.

    | Lines | Mates kept | Same best unit as DIAMOND | Right | Same consensus (depth ≥ 3) | Depth corr. | Abundance corr. | Variants (shared) | Variants true |
    | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | DIAMOND | 8,727 | | .798 | | | | 1,355 | .887 |
    | Anchored, tied and near units | 5,883 | .811 | .794 | .994 | .769 | .882 | 2,329 (745) | .792 |
    | The same, before extension | 5,908 | .793 | .769 | .996 | .758 | .809 | 1,902 (629) | .808 |
    | + 10 competitors per mate | 5,938 | .845 | .751 | .995 | .929 | .902 | 1,083 (773) | .805 |
    | + 30 competitors per mate | 5,948 | .867 | .751 | .995 | .929 | .906 | 1,058 (773) | .805 |

    - **Consensus agrees** on 99.4–99.8% of deep columns in every arm.
    - **Calls are as right as DIAMOND's** with tied and near units only (.794 against .798). The pileup differs, though. Each read's weight sits on its tied winners, so more columns reach `call`'s depth 3. That gives 1.7× the variants, mostly at columns where DIAMOND's depth is under 2.
    - **Extension isn't the problem.** Stopping before it changes variant truth by only .016, and it loses right calls.
    - **Competitors are what DIAMOND's `--top 10` provides:** alignments to every similar target. These are the reference sequences of the call's family with the most matches on the read's implied pairs. With 10 of them, depth and abundance correlate with DIAMOND's at .93 and .90, and the variant count falls to 1,083, 773 of them shared. Right drops to .751, because weight now spreads over near-identical units, much as DIAMOND's does. 30 add nothing over 10.
    - **The gap left is mates.** DIAMOND aligns 8,727 mates; the route aligns only those with their own hit in the call's family, about 5,900. The other mate of a called pair is usually coding sequence of the same protein outside the domain, or a hit too weak for recruitment. It is placed by the pair: the fragment puts it about 100–120 residues from its mate's alignment. A banded local alignment of its ORFs against that window of the called proteins would rescue it. This is phase 4's "extending past the domain", and it is likely why variant truth stays at .805 against .887: fewer correct reads dilute wrong residues less.
  - **Next (superseded the same day).** Not mate rescue: every read is mapped to the confirmed units instead ("Confirm, then map every read").
- **Confirm, then map every read (2026-11-08, the user's decision).** Unit calls from the anchored route confirm units. Every read is then aligned to the confirmed units' targets, with multiple alignments kept and resolved by `kfp-pileup call`'s posteriors and EM before the pileups. The mapper is the open choice: DIAMOND, or the tree index's tier 2 directly, or tier 1 then tier 2. See "Confirm, then map every read".
- **Confirm, then map every read: first measurements (2026-11-08, the user's request).** `anchor.py confirm`, `mapall`, `mapcmp`, `treeindex` and `mapscore`, on the settled route's calls.
  - **Confirmation should be liberal.** Each called pair's weight is split over its tied units, and a unit is confirmed above a total weight.
    - A false unit costs one more target, which the gather sorts out; a missed unit loses every read it has. So the threshold is set by recall.
    - | Weight | Strains: confirmed | Recall | Precision | Pairs whose unit is confirmed | Relatives: recall | Pairs |
      | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
      | 2 | 832 | .462 | .879 | .626 | .325 | .403 |
      | 1 | 1,405 | .680 | .766 | .788 | .483 | .540 |
      | 0.1 | 2,988 | .802 | .424 | .865 | .596 | .642 |
    - Taking 0.1, the confirmed reference has 6,762 targets (3 members per unit) for strains and 6,025 for relatives. Units with no anchored call (288 of 1,582 present for strains) need the unanchored route.
  - **DIAMOND then `call` on every read (weight 0.1).**
    - Strains: .728 of mates mapped and .571 right, against .672 and .546 at weight 1. Variants on strains' own proteins are .890 true, above phase 4b's .805 and level with DIAMOND's .887 there.
    - Mates with no Pfam hit are now mapped: .649 mapped and .527 right.
    - `call`'s `--min-identity 0.7` drops divergent mates: mapped falls from .86 at 100% to .36 at 70%, where DIAMOND on the whole reference keeps .88–.89. At 0.5, .829 mapped and .627 right, but precision falls (.756 against .784) and variant truth too (.846).
  - **The mapper, pair level, before the gather.** All mappers use the same confirmed reference, at the tree index's 1% decoy bar.

    | Mapper | Strains: called | Right | Precision | Right, no Pfam hit | Relatives: right | Precision | Time per set (s) |
    | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | DIAMOND (`--sensitive --top 10 -F 15`, emulated x86) | .939 | .756 | .805 | .688 | .483 | .534 | 5.4–6.5 |
    | Tier 1 (`query.py`, `verify.py`) | .410 | .294 | .718 | .222 | .267 | .571 | 5.4–5.9 |
    | Tier 1, then tier 2 | .890 | .714 | .802 | .647 | .471 | .543 | 12.9–15.1 |
    | Tier 2 alone (`tier2.py --all-leaves`) | .917 | .751 | .820 | .684 | .482 | .552 | 5.9–10.7, plus 3.3 to build |

    - **Use tier 2 straight away; tier 1 adds nothing here.** On a reference this small, tier 2 alone matches DIAMOND's right calls (.751 against .756, .482 against .483) at slightly better precision. Tier 1 first is worse (.714) and slower. Tier 1's sparse keys seed only a share of a strain's reads (.410 called), and tier 2's dense routing already covers every read.
    - `tier2.py --all-leaves`, added for this, makes every leaf a candidate and doesn't read tier 1's output.
    - Tier 1 keeps its place where the reference is the whole release: the unanchored route, before anything is confirmed.
    - **Tier 2 scores, but writes no alignments.** The pileup still needs alignments (`call`'s DIAMOND lines), so tier 2 as the mapper would mean either an aligner after it on its calls, or tier 2 writing BTOP from its two-stage alignment. DIAMOND alone does both in one pass. At this size the two take similar time (DIAMOND emulated), so tier 2 pays only if it writes its alignments.
  - **What limits right calls now is confirmation,** not the mapper: .865 of strain pairs and .642 of relative pairs have their unit confirmed. The unanchored route, the tree index on the whole reference, is what adds the rest.
  - **Next.**
    - Tier 2 writing `call`'s DIAMOND lines from its alignments, so the tree index replaces DIAMOND end to end.
    - The unanchored route's confirmations, alongside the anchored ones.
    - The gather (`call`'s EM) scored on reads mapped by each mapper.
- **Tier 2 as a pseudo-alignment, then a full alignment (2026-11-08, the user's question).** `anchor.py seedalign` and `seedlines`, on the confirmed reference at weight 0.1.
  - **The method.** Per mate and routed protein: exact 4-mer seeds over the mate's stop-free frame stretches; seeds within 8 diagonals of the best-supported one; the longest chain increasing in both sequences (patience sort, with pairs sorted by read position, then protein position descending); then `build_alignment` as in the anchored route.
  - **Against DIAMOND,** on its lines to proteins tier 2 alone routed the pair to (frameshifted lines skipped). Coverage is over DIAMOND's aligned length.

    | Lines | Count | Found | Seeds | + filled | + extended | Precision | Recall |
    | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | Strains, pair with a Pfam hit | 39,112 | 1.000 | 77% | 91% | 99.8% | .998 | .993 |
    | Strains, no Pfam hit | 31,217 | .998 | 69% | 87% | 99.5% | .997 | .987 |
    | Relatives, with a hit | 20,104 | .999 | 86% | 94% | 99.7% | .997 | .989 |
    | Relatives, no hit | 21,293 | .999 | 78% | 88% | 98.6% | .997 | .980 |

    That is about 85 µs per line in Python. It is closer to DIAMOND than the HMM-anchored alignments were (98–99%), since DIAMOND also seeds and extends.
  - **End to end.** `seedlines` writes the lines for every mate against every protein of the pair's routed leaves: 87,698 lines for strains in 8.1 s and 53,133 for relatives in 5.2 s, in Python on one thread. Then `call` runs on them, with 0 codon mismatches.

    | Mapper, then `call` | Strains: mapped | Right | Precision | Right, no Pfam hit | Variants (true) | Relatives: right | Precision |
    | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | DIAMOND | .728 | .571 | .784 | .527 | 6,385 (.890) | .378 | .600 |
    | DIAMOND, `call --min-identity 0.5` | .829 | .627 | .756 | .588 | 10,327 (.846) | .409 | .534 |
    | Tier 2 routing, then seed alignments | .797 | .620 | .778 | .569 | 6,981 (.895) | .405 | .581 |

    - **Tier 2 as the mapper beats DIAMOND on right calls** (.620 against .571, .405 against .378), at nearly its precision and slightly better variant truth.
    - It maps more mates, because a routed protein is always aligned, while DIAMOND's `--sensitive` stops at an e-value of 0.001 on short reads.
    - It matches DIAMOND at `--min-identity 0.5` on right calls, without that arm's loss of precision and variant truth.
  - **The mapper is settled:** tier 2 alone (dense routing), then seed alignments, then `call`. Tier 1 stays for the unanchored route on the whole release.
  - **Next.**
    - Port the seed chain and alignment into `_core.pseudo_align`, returning coordinates and BTOP; it computes the diagonal bands already.
    - The unanchored route's confirmations.
    - Scoring the gather and pileups against the truth across mappers. Done here only through `call`'s best units and variants.
- **Seed alignment ported to Rust (2026-11-08, the user's request).** `crates/core/src/seedalign.rs` (`kfp::seed_align`), exposed as `_core.seed_align`; `anchor.py seedlines --engine rust` (the default) uses it, and `--engine python` keeps the oracle.
  - **What it does.** Each mate's six frames are joined by stops, as `_core.translate_frames` makes them. Per (mate, target): exact k-mer seeds per stop-free stretch, the best diagonal ± 8, the patience-sort chain, then fill (diagonal, else affine global DP at DIAMOND's 11/1) and X-drop extension. The stretch with the longest chain wins. It returns residue ranges, the raw score and BTOP. Pairs sorted by target index each target once, in parallel over threads.
  - **Tests.** 4 Rust unit tests: exact match, substitution and indel BTOP, stretch choice and offset, DP gap placement.
  - **Against the oracle.** 70,314 of 70,335 mate-1 lines are identical across both read sets. The 21 that differ have the same score and place a gap differently on a DP tie: Biopython counts a gap's first residue as the open (−11), DIAMOND's convention as 11 + g.
  - **Speed.** 87,698 strains lines in 0.52 s against 8.1 s in Python, and 53,133 for relatives in 0.35 s against 5.2 s. That is about 6 µs per line on 4 threads, including Python's per-line formatting.
- **The unanchored route's confirmations (2026-11-08, the user's request).** `anchor.py unanchored`: the tree index's standard tier on the whole reference (293,136 proteins).
  - **Build.** `partition.py` makes 8 parts of 13–42 k proteins, then `build.py` builds them one at a time (4.4 GB peak per part, 3–20 s each), then `merge.py` and `store.py`.
  - **Search.** Each read set runs through tier 1 (`query.py --decoy`, `verify.py`, 9 s) and tier 2 routed by tier 1 (43–67 s). The whole run took 3.7 minutes, at a 4.8 GB peak.
  - **Present units:** the units of tier 2's present leaves (`cand_verify_0.01`). `confirm --with-unanchored` adds them to the anchored route's confirmations.

    | Units present, recall (precision) | Anchored (weight 0.1) | Unanchored | Union |
    | --- | ---: | ---: | ---: |
    | Strains (1,582) | .802 (.424) | .836 (.250) | .942 (.257) |
    | Relatives (1,481) | .596 (.311) | .758 (.222) | .860 (.215) |

  - **Every read mapped to the union's targets.** 11,603 targets for strains and 11,759 for relatives, against 6–7 k before. Mates whose best unit by `call`'s EM is the truth unit:

    | Mapper, then `call` | Strains: anchored only | Union | No Pfam hit: anchored only | Union | Relatives: anchored only | Union | No Pfam hit: anchored only | Union |
    | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
    | Tier 2 + seed alignment | .620 | .670 | .570 | .662 | .405 | .550 | .355 | .598 |
    | DIAMOND | .571 | .610 | .527 | .604 | .378 | .518 | .334 | .562 |

    - **The two routes together confirm most present units,** and their targets lift right calls most for reads with no Pfam hit. Precision is the same or a little better (strains .782, relatives .634).
    - **Tier 2 + seed alignment stays ahead of DIAMOND** on the larger reference: 153,437 lines in 0.88 s, plus tier 2 alone in 12 s, against DIAMOND's 8.6 s (emulated).
    - The unanchored route's precision (.22–.25) costs little, because the gather sorts out extra targets.
- **The gather and pileups against the truth (2026-11-08, the user's request).** `anchor.py truthscore`, per `call` arm, on the union reference.
  - **Gather.** Per unit: `call`'s EM pairs (`em_pairs`) and its posterior sum before the EM (`reads`), against the true depth.

    | Strains, tier 2 + seed alignment | Before the EM | After the EM |
    | --- | ---: | ---: |
    | Pairs on true units | .778 | .896 |
    | True units with at least half a pair | .914 | .313 |
    | False units with at least half a pair | ~1,100–1,300 | 139 |
    | Spearman with true depth | .599 | .330 |

    Relatives: .633 against .725 on true units, .799 against .321 of true units kept, Spearman .393 against .246. DIAMOND as the mapper gives the same picture.
    - **`call`'s EM is too sparse at this depth.** It moves pairs onto true units, but drops two thirds of true units below half a pair. Most strains here have a handful of pairs (depth drawn lognormal, μ 0.3, σ 0.6).
    - The posteriors before the EM keep 91% of true units, at about ten times the false units.
    - So abundance from the EM needs work before it can be trusted for low-depth units: a weaker sparsity, a floor, or reporting both stages. That is `kfp-pileup`'s EM (refine steps 8–9), not this route. Not changed here.
  - **Pileups (strains),** on targets that are a strain's own source protein, columns with depth at least 3:
    - **Consensus is the strain's residue** at .992 of covered columns where the strain differs from the reference (2,082 columns with tier 2 + seed alignment), and .9998–1.000 elsewhere.
    - **Variant recall** at those columns is .998, and **variants true** (precision) .894 (DIAMOND .988, .998 and .887).
    - Pileup columns are 0-based, while `variants.tsv`'s `pos` is 1-based.
  - **Truth-scoring caveats.**
    - `truth.tsv`'s own `unit` column is the simulator's target, a protein. The truth unit is in `truth.parquet`.
    - Relatives' "true depth" is the held-out protein's, credited to its nearest remaining relative's unit, which may not be the unit its reads best fit.
- **The EM (2026-11-08, the user's request).** The gather's apparent sparsity was mostly the components I gave `call`, not its EM.
  - **How `call`'s EM works** (`kfp_pileup.refine`, step 8). Each read pair's sources are the units it aligns to, plus its component's novel class: a relative missing from the reference, with divergence in [0.1, 0.5]. Units' divergence is in [0.005, 0.1].
  - **What went wrong.** My handoff set each unit's component to its Pfam family. One novel class then pooled every divergent read in a family of thousands of units, and outbid low-depth units even for reads 95–98% identical to them.
    - Strains, family components: at 95% identity, 65% of reads went to the novel class; at 98%, 25%; at 100%, 11%.
    - Below 90%, 94–100% went novel, which is right, since those strains are more than 10% from any unit.
  - **Arms**, on the union reference, `call` on the same tier 2 seed-alignment lines.

    | Component | Strains ≥ 95%: novel share | Units with ≥ 0.5 EM pairs | Their group | Relatives ≥ 95%: units | Group |
    | --- | ---: | ---: | ---: | ---: | ---: |
    | Pfam family (before) | .11–.65 | .679 | .789 | .627 | .705 |
    | One per unit | .03–.10 | .861 | .960 | .893 | .962 |
    | Tree-index layer group | .04–.15 | .836 | .949 | .885 | .960 |

    - Before the EM, .966 of close units and .984 of their groups hold half a pair. So after the right components the EM loses little, and what it loses at unit level is mostly near-identical units sharing one group's reads. Abundance should be read per group.
    - The cost: more false units with half a pair (strains 139 to 256, relatives 352 to 768). Divergent reads now go to near units rather than one family-wide novel pool. The share of EM pairs on true units falls slightly, from .896 to .871.
  - **Chosen: tree-index layer groups,** which is what tree-index tier 2's own handoff uses. `treeindex` now rewrites the confirmed reference's `refs.tsv` with the groups (`regroup`), keeping the family as `family`. Union reference, tier 2 + seed alignment:
    - true units with half an EM pair .313 to .453, overall;
    - Spearman with true depth .330 to .431 (strains) and .246 to .311 (relatives);
    - read calls and pileups unchanged (.673 and .550 right; consensus .992 at variant columns).
  - **`kfp-pileup` itself is unchanged.** Its EM is fine when components are small groups of near units, as kfp's profile components and tier 2's groups are. A family as the component is outside what it assumes. A check there for very large components could warn about this.
- **Phase 5 started (2026-11-08): outside tools made portable.** `prepare.tool` wraps `hmmsearch`, DIAMOND and kfpfam's pyhmmer for `--runtime docker|singularity|none` (both scripts), mounting the data directory at the same path, with absolute paths throughout. Locally (Docker) it reproduces the earlier DIAMOND mapping exactly. **Still to do:** `workflows/pfam-anchor/main.nf` (one process per stage, `slurm`, `singularity` and `test` profiles), `hpc/kfp-ablations/pfam-anchor/run.sh` for the tree-index slice, the sizing step on pfam-reannotate's 1-in-100 output, and a local `-profile test` run on `tests/data/mini_reannotate` (without recruitment: kfpfam's models don't know the fixture's accessions).

- **Phase 5 workflow (2026-11-09): `workflows/pfam-anchor/main.nf` runs end to end.** It has one process per stage: fixture, annotate, nullref, reads, search, recruit, DIAMOND, report, oracle, anchored, compare, unanchored, confirm, tree, seedlines, mapall and score. The stages share the scripts' data directory and pass a token between them. Profiles: `slurm`, `singularity`/`docker` (which set `--runtime`), `test` (pfam-reannotate's fixture, no recruitment) and `laptop`. `hpc/kfp-ablations/pfam-anchor/run.sh` runs it on the tree-index slice, with recruitment only when `KFPFAM` is set. `-profile test,laptop` passes all 16 tasks locally. Fixes it needed:
  - `confirm` reads the route's own tag;
  - `annotate` takes an unzipped HMM file;
  - the holdout pool and the strain count are capped at what the reference holds;
  - `oracle_calls` is typed, because a set can have no rows.
  **Still to do:** the sizing step on pfam-reannotate's 1-in-100 output, and the user's run on the slice.

- **Phase 6 built (2026-11-09): the benchmark, ready for the HPC.**
  - **`bench.py score`** runs as the workflow's last task. It records the stage each true read pair reached (the plan's waterfall) and writes:
    - `bench_recall.tsv`: recall per depth × AAI cell over pairs and strains with Wilson intervals, recall against DIAMOND-resolvable pairs, and the ceiling;
    - `bench_misses.tsv`: pairs lost at each stage per cell, split by Pfam hit, with example read names;
    - `bench_units.tsv`: unit precision, with false units apart from units the real background supports;
    - `bench_background.tsv`: background pairs mapped, against DIAMOND's best units.
  - **`bench.py cost`** builds `bench_cost.tsv` from the Nextflow trace and the scripts' timers: CPU-s, wall-s, peak RSS, core-ms per pair and per Mbp, and index sizes.
  - **Reads:** `spike.py simulate --depths` draws each strain's depth from the grid 0.5, 1, 2, 5, 10, 30× (now the workflow's default; the lognormal remains without it). `--background` adds real read pairs to the strains set.
  - **HPC:** `hpc/kfp-ablations/pfam-anchor-{gut,hadza,soil}` run the same spikes in ERR10889147, ERR7738575 and SRR12659369 (2 M pairs each), reusing the synthetic run's annotation.
  - **Fixes:**
    - The Nextflow task hash didn't see parameters read inside `prep()`/`anch()`, so a changed `--strains` reused old results. Every process now passes a token made from all parameters.
    - `reads` clears the tier 1 and tier 2 queries, which `unanchored` would otherwise skip for new reads.
    - `oracle` skips background reads.
  - **Check:** `-profile test,laptop`, with `tests/data/reads_*` as the background, passes all 17 tasks from scratch.
  - **Not covered yet:** a per-family cost row (the trace is per task, not per family); the write-up with plots, after the run.

- **MGnify90 residue scan, one very large family at full size (2026-11-25, Codon).** `hpc/kfp-ablations/pfam-anchor-large/run.sh` with `FAMILY=5`: PF00005 (Pfam 39.0) against MGnify 2026_07, 11.5 M representatives, 14.3 M domain rows (12.2 M at GA); 2,176 real read domains from the 11 B11 libraries, each also reversed as a null; exhaustive Smith-Waterman truth over all representatives and 1 in 4, 16 and 64. Write-up: `workflows/pfam-anchor/lookup/REPORT.md`, "One very large family"; outputs in `data/pfam-anchor/lookup/large/`.
  - **Recall:** .989 at 500:200 and **.994 at 2000:1000** (13 misses), against .9991 on the 40-family slice. Flat from 1 in 64 to full size, so the gap comes with this family or its reads, not with family size. Misses are mostly 1–4 score units under the best.
  - **Null:** reversed reads reach at most 93; real reads at least 104. The null maximum grows with family size (80 at 1 in 64).
  - **Cost (x86):** 2.1 ns a row on one core (the M4's 2.5), 27 ms a read domain in this, the largest family; 16 threads 1.9× slower per core (not `--exclusive`, refused there). Index for the family: 1.1 GB at 5 bits.
  - **Decision:** 2000:1000 is the default (`bundle.py profile`, `bundle_check.py`, the HPC timing run).
  - **Fixes to the run script:** builds the scan in the Rust image when there is no cargo, each job in its own local temp directory (two jobs sharing a target directory on `/hps` broke each other's link); `submit` cancels the jobs it queued if a later `sbatch` is refused.
  - **Not measured:** the truth step's runtime (every job wrote one log name), PF00072, Pfam 37.4.

- **MGnify90 residue scan: members second pass (2026-11-25).** The first stage scans representatives only; every member row of the clusters it keeps joins the column and banded stages. Built in the prototype (`lookup scan`, `MEMBERS=1`, after `prep.py member-seqs`) and in the bundle (`bundle.py build --clusters ... --collapse 0`, format 2). Write-up: `workflows/pfam-anchor/lookup/REPORT.md`, "Members second pass".
  - **Simulated reads from members** (own protein left out): source cluster among the called ties **.831, against .638** with representatives only (2000:1000); .905 against .671 at 100% identity.
  - **Real reads:** 18% score higher on a member row; none lower.
  - **Cost:** about 0.8 ms more a read domain, in the column stage.
  - **Size:** members are stored plainly (about 220 GB at release, estimated); as differences (about 30 GB) is the next step.
  - **Checks:** `cargo test`, `test_bundle.py` (members case added). Not yet run: `MEMBERS=1 bundle_check.py` (needs about 1 GB of free disk).
- **Members stored as differences (2026-11-25).** Bundle format 3: a member residue is copied from its representative's row where they agree (paired through shared columns, flanks and inserts by offset), so only runs and literal residues are stored; a CIGAR equal to the parent's is one byte, and the parent row is delta-coded.
  - **Size:** 31.4 bytes a member row against 100.9 for a representative's (slice, first 10 families, 313,732 member rows); about 80 GB at release (estimated), against about 250 GB plain.
  - **Exact:** the same scores as the prototype's `MEMBERS=1` scan on all 994 real reads of those families (`FAMILIES=10 MEMBERS=1 bundle_check.py`). `cargo test` covers a realistic member round trip and a corrupted run.
  - **Not done:** the 40-family check (disk); dropping members' own accessions (5 bytes a row) or diffing CIGARs.
- **Members smaller still (2026-11-25), bundle format 4: 21.1 bytes a member row**, from 31.4. Members no longer store their own accession (a call names the cluster): head 10 -> 5 bytes. A CIGAR that is the representative's cut to the member's columns is 2 bytes: 6.1 -> 4.2. A (copied, literal) pair of under 63 and at most 3 is one byte: runs 9.9 -> 6.7. Still exact on the 994 real reads of the first 10 families; about 53 GB at release (estimated).
- **Full-scale lookup built (2026-11-25), ready for the HPC.** Annotate the proteins, build the index, profile samples; nothing has run at scale yet.
  - **`workflows/hmm-annotate`:** kfpfam's prefilter then HMMER, any HMM collection (thresholds from the HMM file or a table such as KOfam's ko_list). `CHECK` runs 1 in N proteins through full `hmmsearch`. On 19,655 whole proteins and 40 models: 13,293 of 13,318 domains at GA (.9981, worst family .975), no extra domain, 64 bytes a domain row. Not measured: all of Pfam, KOfam, the cost per residue (the 1-in-1,000 run).
  - **`workflows/lookup-index`:** groups of families, rows split by group, one part per group, one bundle. The release's cluster table is sorted by representative, so mgnify-subset's `membership` re-sorts it by protein first. `-profile test` chains it to hmm-annotate's output.
  - **Bundle format 5: labels are numbered within a family.** A protein's several labels are one name, and over the release the distinct KO combinations could pass the 65,535 a row's label holds, which stopped the build. A family past it now keeps its commonest names, and the manifest counts the rows left unlabelled. Calls are unchanged on 4,210 real alignments with two schemes, and scores on the 994 reads of the first 10 families.
  - **kfpfam's filter held positions in 16 bits** and panicked on a protein over 65,535 residues. They are u32 now (kfpfam `prep-any-hmm`): the same pairs, the same time, 2% more memory. HMMER's own limit of 100,000 stays; longer proteins are counted (`too_long`).
  - **Pfam 39.0 (2026-11-25, the user's decision)** for the annotation and the index, to match the B11 alignments; 38.2 is annotated too, to compare with the release's own table (`hmm-annotate --compare_release`, `compare.py`). `hpc/kfp-ablations/lookup-profile` profiles alignments that exist already. Both images were built (amd64) and run emulated on the test data: hmm-annotate, lookup-index and `PFAM_LOOKUP` give the expected output, and the x86 filter's pairs are byte-identical to ARM's on 20,000 ORFs. Nothing has run on Codon yet.
- **hmm-annotate: `--engine hmmsearch`, and kfpfam's top mode (2026-11-25, the user's decisions).** Plain `hmmsearch` is an option for production (HMMER on every model, the same output), and kfpfam's top mode replaces Mode A as the benchmark against it. `seeds.py` builds its spaced-seed index and bars, which were in the B11 scripts only. Numbers in `workflows/hmm-annotate/README.md`; 7,534 Pfam 38.2 models, M4 Pro, native.
  - **Why top isn't 30× on proteins as it is on reads:** 80% of its filter was the band alignment, whose SIMD bound is loose for a band of 16 on whole proteins (kfpfam's `docs/scaling.md` had it). Band 15 and `any`: 344 → 150 CPU-s, no domain lost. The bars are for reads, so 2.2 M pairs reach HMMER for 12,867 that pass. And `hmmsearch` is quick on this CPU: 6.8× slower than top on 50-residue pieces, against about 30× on Codon.
  - **`--kfpfam_mode fast`:** gapped bars per model, 10 bits under the weakest passing domain (14 with the query's length); theta 5, bar 18. Held-out 108,471 proteins: 9.4× `hmmsearch`, 99.8% of domains.
  - **No query length assumed (the user's question).** Length is out of the bars; cost none. Seeds for a stretch of 50, 200 or the whole model have one cost/recall curve on proteins, and the whole model loses recall on 50-residue queries (17 missed at 11 CPU-s, against 6 at 13 and 13 at 9), so 50 stays, as the shortest query they are sensitive for. `fast` on the 50-residue pieces is 32× `hmmsearch` on ARM (top as for reads: 6.8×), 0.08% of pairs missed: worth a B11 arm, not tried on reads.
  - **Tried, not built:**
    - HMMER's Forward filter (F3) from GA − 4 bits: its stage 30 → 21 CPU-s, 5 of 17,629 domains lost;
    - seed thresholds for a stretch of 100 or 200 residues, not 50: the same cost for the same recall; a stricter Viterbi filter (F2): loses 3% or more;
  - **Not measured:** any of it on x86, Pfam 39.0, KOfam.
  - **`--members` built (2026-11-25, the user's request).** `--targets reps --members true`: representatives by either engine, then HMMER alone on their members, for the models the representative passes to within 8 bits. Through the workflow on 49,998 proteins: 12 of 16,143 member domains missed (0.07%) with `hmmsearch` or `top` on representatives, 228 (1.4%, 196 in one cluster) with `fast`. `lookup-index` reads the two sets of ranges.
  - **`--member_filter` built (2026-11-25, the user's decision):** `hmmsearch` on representatives, `fast` on every member, and the representative's hits added to its members' HMMER candidates. 49,998 proteins: no domain of 21,258 missed, 108 CPU-s against 357 (3.3×). `--min_cluster 10` (`hmmsearch` on the representatives of clusters of 10 or more only, `fast` on the rest): 4 missed (0.02%), 51 CPU-s (7×). `fast` alone misses 255 (1.2%), 211 of them of one family (PF14306), in members as in their representative, so propagating its own hits does not help.
  - **nail as an engine (2026-11-25, the user's request):** `--engine nail` and `--member_filter nail`: nail 0.7.1's seeds (`-S 0.01`, as B11's arm) and HMMER on them; `benchmark.sh` runs it too. 49,998 proteins, 7,534 models: 928 of 21,258 domains missed (4.4%, all unseeded pairs, short repeats most), 193 CPU-s against 357 by `hmmsearch` (1.8×; `fast` 8.9×, `top` 1.5×). Chunks are 1 M proteins for every engine (500,000 before), from nail's start-up cost (3-5% of a task there, estimated for 39.0), 55 GB of temporary files a task and about 10 GB of memory (estimates). A sample's member tasks take wider ranges of ids (`--member_width`), so that they are not mostly start-up.
  - **Why whole proteins scale badly (2026-11-25, the user's question).** On 24,000 proteins cut to 50, 100, 200, 400 residues and whole, `fast` goes 8.0 → 22.0 CPU-s (25× → 8.1× `hmmsearch`): hits per residue barely change, the gapped stage 0.7 → 5.0 (rows up to the model's length) and HMMER 3.9 → 12.2, 9.0 of it domain definition, 6.9 on false candidates that pass HMMER's filters. Built: `annotate.py --forward-slack 8` (no domain definition 8 bits under the sequence threshold by Forward), HMMER −22%, no domain lost. Not worth it: 5- and 6-residue seeds (0.54× and 0.34× the hits, 12× and 137× the index, and the 5-mer's join no faster as its lists half fill the lanes), HMMER's MSV first (92 CPU-s), indexes by query length (seed cost is per residue). θ 4 saves 2.2 CPU-s for 20 more pairs of 8,723. Numbers in `workflows/hmm-annotate/README.md`. kfpfam `7a6cce4`: `build`, `tile` and `seeds` no longer leave a short file on a full disk.
  - **Stage by stage, and a window for the gapped stage (2026-11-26, the user's request).** kfpfam branch `gapped-window` (`c69307e`, `docs/scaling.md`): from 50-residue pieces to whole proteins the cost per candidate grows (whole diagonal 163 → 370 ns, gapped bound 0.24 → 1.11 µs, exact 1.4 → 4.6 µs, HMMER 56 → 171 µs, `fast`), counts only 1.2-1.5×; the gate's cost per hit hardly moves. `FILTER_GAPPED_WINDOW=64`: `top`'s filter 85 → 65 CPU-s with no pair lost, `fast`'s 10.6 → 8.8 for 8 more lost of 8,723; narrower windows lose recall fast. Not merged or in the image.
  - **A window for the whole-diagonal stage (2026-11-26, the user's request).** kfpfam `gapped-window`: survivors keep their diagonal's first and last k-mer position; `FILTER_DIAG_WINDOW=8` with `FILTER_GAPPED_WINDOW=64` takes `top` on whole proteins from 86.5 + 41.6 to 41.5 + 37.1 CPU-s (filter + HMMER) with no pair lost of 8,723, as the local score also lets fewer pairs through (29.6 → 20.4 M at the bar). 2.3× `hmmsearch` there, from 1.4×. `fast`: 32 and whole saves 1 CPU-s at no loss. Not merged or in the image.
  - **`top` at 32/8/64 (2026-11-26, the user's decision).** kfpfam `gapped-window` merged into `prep-any-hmm` (`63a4cf6`): the gate's window is an index setting (`FILTER_WINDOW` at `tile`), and hmm-annotate's `top` uses a 32-residue gate, an 8-residue diagonal window and a 64-residue gapped window. 24,000 proteins: filter + HMMER 128 → 69 CPU-s (1.4× → 2.6× `hmmsearch`), 3 of 8,723 pairs lost; 50-residue pieces lose none. `fast` is unchanged. Needs the image rebuilt from `63a4cf6`.
  - **The HPC test of `top` (2026-11-25, the user's request):** `hpc/kfp-ablations/hmm-annotate/benchmark.sh` runs `hmmsearch`, `top`, `fast` and `nail` on the same 1 in 1,000 proteins and `bench.py` compares CPU time, SIMD kernel, CPU and domains missed. The user expects `top` to be faster on Codon than on the laptop (1.5×). Run emulated (AVX2) on the test data; not on Codon yet.
  - **`fast` on real reads:** 400,000 ORFs of ERR10889147, 2,725 pairs at GA: 69× `hmmsearch`, 3 missed (top 14×, 0; r999 39×, 2). Added as the B11 arm `kfpfam_fast` (nar-review-response, not in git).
  - **Nextflow 26.04.1's `-resume` reuses a task whose script changed only by a `params` value** (minimal case; 25.10.4, 26.10.0 and 26.10.2 don't; inputs and `ext.args` are tracked). `hpc/kfp-ablations/common.sh` refuses 26.04.
- 2026-11-26: trimmed-Pfam study for `top` on whole proteins (kfpfam docs/scaling.md, "Models trimmed to 50 columns").
  One 50-column stretch per model: 7.5× `hmmsearch` but 1,360 of 8,723 pairs missed; with hindsight no single stretch keeps
  600 of them (partial domains). A second gapped bar on the whole diagonal (`FILTER_SECOND_GAPPED`, uncommitted): 2.9× for 1
  pair; Viterbi slack and windowed HMMER lossy. Gate (13.6 CPU-s) caps `top` near 13×; measured best without loss about 3×.
- 2026-11-26: evidence concentration per model (kfpfam docs/scaling.md, "How concentrated a model's evidence is"). Nearly
  every true domain has 50 columns that reach the bar, but where varies by protein; seed-chosen regions miss many.
  Regions chosen on half the slice: 50 columns, 1.13 a model, 7.0× `hmmsearch`, 0.8% of held-out pairs missed; 75 columns
  5.1×, 0.37% (`top`: 2.5×, 0.03%).
- 2026-11-26: kfpfam is for reads; MGnify proteins are annotated with `--engine hmmsearch`, and `top` on them stays a benchmark
  of the method. On 309,149 read ORFs the whole-protein windows made the filter 22.3 → 27.4 CPU-s for the same pairs and
  32:12/8/64 only won it back, so kfpfam's filter is 7a6cce4's again (kfpfam 75e543d) and hm-annotate's `top` is the reads'
  settings. Kept: `--forward-slack 8` (reads 4.14 → 3.37 HMMER CPU-s, nothing lost). Short models (weefams) suit the filter.
- 2026-11-26: raw-reads pipeline (`pfam-orf-filter-nail`): KFPFAM_HMMER passes `--forward-slack 8` to hmmer_pairs.py (`kfpfam_forward_slack`); same domtbl on 309,149 read ORFs, HMMER 19% less. nail's path unchanged.
- 2026-11-26: hm-annotate `--profile` (`PROFILE=true` in run.sh): each sampled protein's cost by hmmsearch and by kfpfam
  on the same proteins (`protein_id % sample == 0`), with kfpfam's filter stages per protein from kfpfam 9833cf6's
  `FILTER_PER_ORF` (free on reads when off: 22.5 against 22.3 CPU-s), and recall by protein and true model length;
  `profile_plot.py`. Laptop preview, 24,000 proteins against 7,534 Pfam 38.2 models: kfpfam top 10.9x hmmsearch under 50
  residues, 2.2x at 200-300, even near 1,000-1,600, 0.84x over 1,600; no pair missed. Weefams: hm-annotate takes them
  as a collection (`COLLECTION=weefams`); the raw-reads pipeline's `hpc/pfam-arms` has `weefams_setup.sh` (top's index)
  and the arms `kfpfam_top_weefams` and `current_weefams`.
- 2026-11-27: **mapping every read to the lookup's proteins**, at the user's request: options and seed sizing in the section of that name. Step 1 built: `mapref.py` (`check` passes; `ref` and `measure` checked on the test store with made-up lookup calls and DIAMOND lines) and `hpc/kfp-ablations/lookup-map/run.sh` (`bash -n` only: not run, as DIAMOND isn't on the laptop and the lookup has not run at scale). It needs a sample's lookup calls (`lookup-profile`) and its ENA run.
- 2026-11-27: **lookup query speed** (the user's request, after Codon's 38.1 PFAM_LOOKUP took 1.7–5.7 h a library: decode a
  fixed ~45 min, then 6–9 ms of CPU an alignment). `bundle-query`: a layout pass, representatives decoded in parallel,
  members only for kept clusters; `--margin` (pipeline default 40) for the banded score; the first stage in batches; stage
  timers and rows a read in the log line. Same calls as before at the same settings (heldout bundle with members, a
  synthetic bundle of large families); margin 40 kept every real read's score on the slice with 6.5x fewer banded rows.
  Details: `workflows/pfam-anchor/lookup/REPORT.md`, "Query speed". Pending: margins on PF00005 (pfam-anchor-large), the
  rebuilt kfp-lookup image, and Codon's timings.
- 2026-11-27: `bundle.py profile --part I/N` and `bundle.py merge`: a sample's lookup in runs of families of about equal alignments, merged into the same files as one run (byte-identical on the heldout bundle and the pipeline's fixture). The pipeline's `PFAM_LOOKUP` runs in parts of `pfam_lookup_chunk_size` (250 MB), `PFAM_LOOKUP_MERGE` publishes.
- 2026-11-30: **Mapping, step 1 measured on Codon** (`lookup-map`, the 11 pfam-arms libraries at full depth; four
  failed on ENA downloads before the retry fix, c1d025f, and were run again on 2026-12-01). The reference is every protein the run-1 lookup called
  (`mapref.py refs`, from the release's `mgy_protein_sequences.parquet`, no kfp store); DIAMOND `blastx --sensitive
  -F 15 --top 10` on the first 2 M pairs; mates are those 4 M reads.

  | Run | Set | Proteins | Residues | Mates aligned | ≥ 90% | 70–90% | 50–70% | < 50% | Mates on the lookup's protein | DIAMOND CPU-h / M pairs | RSS | Whole library CPU-h |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|
  | ERR2935805 | zymo | 102 k | 35 M | .80 | .93 | .05 | .01 | .00 | .81 | 0.19 | 2.6 GB | 9 |
  | ERR2984773 | zymo | 140 k | 45 M | .86 | .87 | .10 | .02 | .00 | .54 | 0.50 | 8.8 GB | 4 |
  | SRR32629731 | zymo | 138 k | 47 M | .77 | .91 | .06 | .02 | .00 | .32 | 0.22 | 2.4 GB | 2 |
  | SRR23926920 | zymo | 306 k | 114 M | .88 | .92 | .06 | .02 | .00 | .20 | 0.61 | 8.2 GB | 23 |
  | ERR6785304 | bird gut | 1.64 M | 544 M | .81 | .77 | .16 | .05 | .01 | .44 | 1.47 | 15.8 GB | 108 |
  | ERR5866877 | soil | 3.00 M | 835 M | .68 | .43 | .33 | .20 | .05 | .52 | 2.02 | 15.8 GB | 81 |
  | ERR4334731 | freshwater | 3.92 M | 1,181 M | .54 | .28 | .41 | .25 | .06 | .59 | 1.75 | 14.9 GB | 110 |
  | SRR12324253 | zymo | 229 k | 77 M | .89 | .94 | .05 | .01 | .00 | .32 | 0.60 | 7.4 GB | 31 |
  | SRR12829160 | zymo | 307 k | 103 M | .83 | .88 | .09 | .02 | .00 | .46 | 0.57 | 8.4 GB | 23 |
  | ERR5006025 | human gut | 283 k | 105 M | .92 | .91 | .06 | .02 | .01 | .24 | 1.11 | 15.8 GB | 47 |
  | SRR12479991 | marine | 807 k | 233 M | .51 | .61 | .20 | .14 | .04 | .37 | 6.75 | 37.6 GB | 158 |

  Seeded share of DIAMOND's mates (all bins): two 5-of-9 rulers .971–.999, contiguous k5 .934–.998, k6 .877–.996,
  Golomb `10110001` .985–.9995; the losses are all in the novel samples' 50–70% bins.
  - **The reference recruits far more than the lookup calls.** 51–92% of mates align to the called proteins, against
    16% of reads the lookup itself calls; of the pairs aligned, only 17–57% were called by the lookup.
  - **DIAMOND is affordable as it stands.** 2–158 CPU-h a library, ≤ 16 GB but for marine (37.6 GB on one mate,
    6.75 CPU-h a million pairs from a 233 M-residue reference, 4× freshwater's on a fifth of its residues: not
    explained yet), the same order as the lookup itself
    (14–85 core-h a library in run 1). Option 3 has to beat this by several times to be worth its code.
  - **The reference is 40× the plan's guess in novel samples.** At 1.2 G residues a weight-5 shape gives about 27 k
    chance seeds per 33-residue read frame (the plan assumed 3×10⁷ residues), so option 3 needs weight 6 or more with a
    two-seed diagonal filter there, which loses 10–12% of the freshwater and soil mates at k6. The Zymo references
    (35–114 M residues) suit option 3 as planned.
  - **Mate first helps half the pairs.** For 20–81% of the called pairs' mates (median .52) the best hit is the lookup's
    own protein; ties across near-identical proteins make this an underestimate.
  - Pending: the choice in step 2.
- 2026-11-30: **Lookup accuracy on the Zymo mocks** (`lookup-zymo`, run-1 calls, 20,000 reads a library, each read's
  best call; truth: the read's source gene by DIAMOND at ≥ 95% over ≥ 95% of its residues, then the proteins of the
  sample's called set that gene's whole protein scores best against).

  | Run | Reads with a gene | Right | Right, unique calls (share) | Right, tied calls (share) | Tied: gene's top unique call right |
  |---|---|---|---|---|---|
  | ERR2935805 | .98 | .85 | .99 (.79) | .32 (.21) | .99 |
  | ERR2984773 | .95 | .49 | .95 (.34) | .26 (.66) | .79 |
  | SRR12829160 | .90 | .48 | .94 (.35) | .23 (.65) | .78 |
  | SRR12324253 | .98 | .33 | .90 (.18) | .20 (.82) | .67 |
  | SRR32629731 | .98 | .21 | .80 (.04) | .18 (.96) | .50 |
  | SRR23926920 | .98 | .16 | .74 (.07) | .13 (.93) | .50 |

  - **A unique call is right; a tied one mostly is not.** Unique calls are right .74–.99. Tied reads (21–96% of reads;
    median ties 4–39, highest in the D6331 gut mock) are right .13–.32: the read's window is identical in several
    MGnify proteins, and `bundle.rs` names one by a fixed hash of its id. 87–97% of the wrong tied calls are at
    similarity 1, and their whole-gene bit score is a median .57–.68 of the gene's best, so the protein named is a
    different homologue or strain, not a near-twin.
  - **Other reads resolve most ties.** For tied reads whose gene also has unique reads in the sample, the gene's
    commonest unique call is right .50–.99 (against .13–.35 as named). At 20,000 reads only 4–47% of tied reads have
    such a gene; a whole library has far more. So the fix is a per-sample tie-break by abundance (the tie set written
    out, then an EM over the sample's proteins, in `bundle.py merge`, which sees every read), or the read mapping and
    `kfp-pileup call`'s EM downstream. Not built.
  - **Reads under similarity 1** mostly have no gene in the standard (.12–.94 by bin): reads of other organisms or
    of genes the B9 references lack, not lookup errors.
- 2026-11-30: **Tie-break by abundance, built** (the user's request after the Zymo result above). `bundle-query` keeps
  every read's tied clusters and, once a family's reads are scored, runs an EM over that family's clusters
  (`resolve` in `rs/src/bundle.rs`; reads with the same tied set are one counted term; at most 500 rounds). The
  cluster named is the one with the highest posterior, an exact tie falling back on the old hash order, so a read
  with no tie is unchanged. `bundle.py`'s reads table gains `share` (that posterior) and `proteins` (every protein
  with 0.1 of the read or more, most likely first): clusters that are always tied together keep equal shares, so a
  genuinely ambiguous read lists them all instead of naming one at random. `summary.json` counts `reads_ambiguous`.
  `zymo_lookup.py` reports `right_any` (the truth among the candidates) and `ambiguous` beside `right`. Tests: Rust
  `resolve_breaks_ties_by_abundance`, `test_bundle.py`, `zymo_lookup.py check`.
  - Limits: the EM is per family (a protein with domains in two families is weighed in each apart) and on one
    thread; tie sets are held in memory for a family at a time, about 2× their entries in bytes × 12 (estimated a
    few GB for the largest family of SRR12324253, which had 2.1 B tied entries in all). Pending: the kfp-lookup image
    rebuilt, run 2 of the pipeline's lookup, then `lookup-zymo` again on it.
- 2026-11-30: **Run 2 of the pipeline's lookup on Codon** (kfp 10c7759 + a0104da: parallel and lazy decode, margin
  40, batched first stage, parts of 250 MB of alignments; same bundle, same alignments, no tie-break yet), against
  run 1, all 11 pfam-arms libraries:

  | | Run 1 | Run 2 |
  |---|---|---|
  | CPU-h, all 11 | 327 | 189 (1.5–2.1× less a library) |
  | Wall, a library | 1.7–10.6 h | 0.6–1.7 h (2.0–6.3× less; 1–6 parts in parallel) |
  | Peak RSS | 35–46 GB | 16.5–29.6 GB |
  | Reads called | | the same to 148 reads in 13 M (ERR4334731), 0–7 elsewhere |

  `PFAM_LOOKUP_MERGE` takes 2–42 s. The CPU saving is smaller than the slice's banded-row saving suggested, so
  something else now dominates; the stage timers in each task's `.command.err` say what (not copied yet). The
  parts' request came down from 64 GB to 32 GB (raw-reads pipeline, the same day).
- 2026-11-30: **lookup-index at release, measured** (Codon, 27 Nov, one fresh run; MGnify 2026_07, Pfam 38.1, from
  hm-annotate ENGINE=release). The bundle is 135 GiB: `rows.bin` 142.4 GB for 933 M representative and 2.20 B member
  rows (about 45 bytes a row; the format-4 estimate of 53 GB was for members alone), plus Pfam-A.hmm (2.1 GB). Build:
  514 tasks, 11.3 core-h used (40.3 reserved), 30 min wall; BUILD 400 tasks of 4 CPUs, longest 4.5 min; peak memory
  59.7 GB in the group holding PF00005 alone (64 GB requested), 27.5 GB in the next; MEMBERSHIP 16 min, 23.8 GB; about
  2 TB read and written in the work directory. With the alignment step (hm-annotate release, 734 core-h used), about
  745 core-h a release. `bundle.py verify`: 3 files as built.
- 2026-12-01: **Mapping, step 3 built far enough to time (option 3).** `crates/core/src/bin/seedmap.rs`: a spaced-seed
  index over the sample's reference a shape at a time (positions by key, 4 bytes a window plus 4 × 20^weight), six
  frames a read, a candidate where a frame's seeds lie on one diagonal of one protein a span apart or more (overlapping
  windows are one match), the 64 most seeded candidates a mate to `seed_align` (k 3 chains), DIAMOND's lines at
  E ≤ 0.001 within 10% of the mate's best (`--top 10`); keys with over 2,000 positions are not used. `mapref.py compare`
  scores a mapper's lines against DIAMOND's; `lookup-map/seeds.sh` times each shape against `run.sh`'s DIAMOND on the
  same 2 M pairs (`crates/core/Dockerfile.seedmap`), and `lookup-map/full.sh` times DIAMOND on whole libraries.
  Laptop check (4 threads; 20,000 real proteins, 5.0 M residues; 90,800 simulated pairs from copies at 95, 80 and
  65% identity, back-translated): every shape finds every 95% mate; at 80% / 65% the source protein is a hit for
  Golomb 1.0 / .96 (31 CPU-s, the weight-4 keys' many positions), the two rulers 1.0 / .92 (9 CPU-s), k5 .99 / .75
  (5 CPU-s), k6 .94 / .46 (4 CPU-s). Index 20–276 MB; k6's is mostly its 20^6 key table. DIAMOND was not run here
  (Colima down): Codon compares. Expect weight 4 to be masked whole at 1 G residues (~7,000 positions a key).
- 2026-12-02: **Variants from the mapped reads, explored** at the user's request (section of that name; nothing built).
  - Most reads fit MGnify90 groups in Zymo and gut samples (.87–.94 of aligned mates at ≥ 90%), but under half do in soil and freshwater (.43, .28).
  - The lookup-map DIAMOND lines lack the columns `call` needs (qstart qend sstart send qframe).
  - Proposed:
    - one union reference per study;
    - variants keyed by (representative, position) and (Pfam, HMM column). The bundle's CIGARs already map domain residues to columns;
    - an MSA only of representatives within a group;
    - multiple mappings with soft EM weights over small components;
    - an identity floor of about 0.9;
    - HMM-column clustering for reads below it, benchmarked against PenguiN.
  - Measurements first: false SNVs on Zymo, strain recall on simulated strains.
  - Added the same day: sequencing-error-model's pfam fit (stop anchor plus locus mixture) as calibrated qualities, a truth-free precision estimate from nonsense calls, a binomial pre-screen of pileup columns (the speed-up), and DADA2-style partitioning for the de novo route.
- 2026-12-02: **kap map: reads the lookup already assigned, and reps then members, explored** (user's request; nothing built).
  - **DIAMOND can't take per-read targets.** It has no query-target pair list and no realign of given pairs. Its filters (`--taxonlist`, `--taxon-exclude`, `--seqidlist`, the last for BLAST databases only) apply to the whole database. `--iterate` re-searches only queries with no hit, which suits a single best hit but not `--top 10`.
  - **Workarounds with DIAMOND alone:** runs partitioned by the reads' lookup groups, each with its own small database, then a filter on the output. The per-run cost and the cross-group hits make this worse than aligning the pairs directly.
  - **Pairs whose target is known need no search.** The lookup gives each assigned read its family, protein, candidates and equivalents, and its diagonal through the domain row. A banded alignment of the read's frame to those proteins is microseconds, against DIAMOND's 0.4–3.6 ms a read (0.19–1.75 CPU-h per M pairs). The tie set is at least as complete as DIAMOND's within the domain, because the lookup scans every MGnify protein of the family, not the sample reference.
  - **The ceiling is low.** The lookup assigns about 16% of reads. With mate first (the mate's best hit is the lookup's protein for a median .52 of called pairs), about 25% of reads leave DIAMOND. That is a cut of a quarter at most, not several-fold.
  - **The bigger lever is the reference: reps, then members.**
    - At `LOOKUP_CAND` 0.03 on the devset families, the class representatives are 2.0–5.3 k proteins, against 8.4–46 k with their equivalents (2.6–20×). DIAMOND's cost per pair grows with reference residues (lookup-map table).
    - Tier 1 is DIAMOND against the class representatives. Tier 2 lifts each hit to its class's equivalents and its MGnify90 cluster's members, by a representative-to-member alignment made once and the read rescored on the lifted diagonal. This is targeted alignment again, not a second DIAMOND run.
    - The bundle's members are domain rows only and carry no accession, so full-length members come from the release (`mapref.py refs`).
  - **Risk.** Equivalents are identical over the reads the lookup saw, not over the whole protein. Mates and flanks can tell them apart, which is exactly what tier 2 rescoring is for.
  - **To measure on Codon** (needs the kfp-lookup image rebuilt with the tie-break and classes):
    - for assigned reads, the share whose DIAMOND best hit is among the lookup's candidates and equivalents;
    - DIAMOND's CPU on assigned reads and called pairs' mates against the rest;
    - DIAMOND against class representatives against the full reported set: time, mates aligned, and best hits recovered after tier 2.
- 2026-12-02: **kap map's targeted aligner and its Codon measurement, built** (user's request).
  - **`seedmap REF.faa pairs=PAIRS.tsv OUT READS...`** (`crates/core/src/bin/seedmap.rs`): no index and no search. Both mates of each pair in PAIRS.tsv go to `seed_align` against that pair's targets, in all six frames.
    - The E ≤ 0.001 and within-10% (`--top 10`) filters are the same as the seed mode's.
    - Mates whose pair has no targets, or that align to none of them, go to `OUT.rest.rN.fastq` for DIAMOND.
    - Both modes now write `kfp-pileup call`'s columns (`qseqid sseqid bitscore qstart qend sstart send qframe btop`, then `pident length`), with DIAMOND's blastx coordinates. A test checks them against translation in all six frames. This clears the "one blocker" for these runs.
  - **`mapref.py`**:
    - `targets`: every sample in one scan of the release. It writes `pairs.tsv` (each called pair's candidates and their equivalents), `reps.faa` and `full.faa`.
    - `tier2`: tier 1's hits and their equivalents, as PAIRS.tsv.
    - `covered`: the share of called mates, and of their pairs' other mates, whose best DIAMOND hit against `full.faa` is among the pair's targets.
    - The line readers take both formats.
  - **Scripts:** `lookup-map/targets.sh` then `lookup-map/targeted.sh`. Mappers, all timed:
    - `diamond_full`, against the candidates and their equivalents;
    - `diamond_reps`, against the candidates only;
    - `two_tier`: `diamond_reps`, then tier 2;
    - `kap`: called pairs by pairs mode, then the rest by `diamond_reps` and tier 2.
    `targeted.tsv` gives CPU-h, wall time and RSS, plus the share of `diamond_full`'s mates aligned and of its best proteins recovered.
  - **Checked so far:**
    - devset SRR32629731 (`LOOKUP_CAND` 0.03): 104 k reads called, 92 k pairs, 12.1 targets a pair, 2,303 candidates, 44,931 with equivalents;
    - a dry run of both scripts with stand-ins for DIAMOND, Singularity and `time`.
    - No real DIAMOND run yet.
  - **Needs on Codon:** the kfp-lookup image rebuilt and `lookup-profile` rerun (for `proteins` and `PREFIX.classes.parquet`), and the kfp-seedmap image rebuilt.
- 2026-12-03: **kap map measured on Codon** (`lookup-map/targeted.sh`; 9 of the 11 libraries, with SRR12479991 and SRR23926920 missing; lookup calls from b676875, at most 5 candidates a read; the first 2 M pairs). CPU-h for 2 M pairs, and the share of `diamond_full`'s aligned mates each mapper aligns:

  | Run | Full residues / reps residues | diamond_full | diamond_reps | two_tier | kap | Run-1 reference (lookup-map, ×2) | Aligned: reps / two_tier / kap |
  |---|---|---|---|---|---|---|---|
  | ERR2935805 | 272 M / 74 M | 1.06 | 0.58 | 0.77 | 0.46 | 0.38 | .996 / .960 / .960 |
  | ERR2984773 | 217 M / 82 M | 2.28 | 1.23 | 1.71 | 1.06 | 1.00 | .993 / .965 / .965 |
  | SRR12324253 | 226 M / 114 M | 2.07 | 1.35 | 1.94 | 0.82 | 1.20 | .996 / .976 / .976 |
  | SRR12829160 | 521 M / 162 M | 2.68 | 1.31 | 1.76 | 1.04 | 1.14 | .992 / .963 / .963 |
  | SRR32629731 | 822 M / 98 M | 3.42 | 0.62 | 2.18 | 1.69 | 0.44 | .951 / .906 / .906 |
  | ERR5006025 (human gut) | 1,353 M / 182 M | 11.53 | 2.87 | 4.81 | 3.59 | 2.22 | .985 / .964 / .964 |
  | ERR6785304 (bird gut) | 2,372 M / 971 M | 10.54 | 4.48 | 5.90 | 3.12 | 2.94 | .984 / .945 / .945 |
  | ERR5866877 (soil) | 2,673 M / 1,830 M | 10.05 | 6.83 | 7.40 | 3.96 | 4.04 | .991 / .916 / .916 |
  | ERR4334731 (freshwater) | 3,784 M / 2,630 M | 9.84 | 7.35 | 7.75 | 5.26 | 3.50 | .991 / .898 / .898 |

  - **`kap` is 1.9–3.4× cheaper than `diamond_full`.** Peak RSS is ≤ 16.6 GB throughout. The called pairs' own step (`called`) is 0.02–0.18 CPU-h, so skipping the search is nearly free, as predicted.
  - **Candidates and equivalents inflate the reference.** `full` is 1.4–8.4× `reps` in residues. Against run 1's named-only reference, `diamond_full` costs 2.6–7.8× as much. `kap` costs about the same as run 1 (0.7–1.5×, but 3.8× for SRR32629731), while mapping to the richer reference. Run 1 ran on other nodes with an older reference, so these ratios are rough.
  - **Tier 2 drops mates.**
    - `two_tier` and `kap` align .90–.98 of `diamond_full`'s mates; `diamond_reps` alone aligns .95–.996.
    - The cause is that tier 2 replaces DIAMOND's line on the representative with `seed_align`'s lines on the equivalents. `seed_align` (k 3 chains, all six frames) misses divergent reads, worst in soil and freshwater.
    - Fix: keep tier 1's line, then add the equivalents.
  - **Tier 2 is the costly step where there are many equivalents** (two_tier − reps: 1.6 CPU-h in SRR32629731, 1.9 in ERR5006025, 0.2 in ERR2935805). It aligns all six frames against every equivalent. Fix: use tier 1's frame and diagonal only.
  - **Best-protein recovery is not yet measured fairly.**
    - Recovery of `diamond_full`'s best protein: `kap` .67–.94, `two_tier` .73–.95, `diamond_reps` .46–.96. Of the called mates, .51–.95 have `diamond_full`'s best among the pair's targets (`covered`).
    - All three are blind to ties: `diamond_full`'s top line is one of several equal-scoring equivalents. They need a tie-aware rerun (the other mapper's best score against `diamond_full`'s, and overlap with its set of tied best proteins) from the kept lines.
- 2026-12-03: **kap map tier 2 fixed, to rerun** (1bcf580).
  - Tier 2 aligns each mate only in the frames DIAMOND aligned it in at tier 1: `mapref.py tier2` writes per-mate frame masks and seedmap's pairs mode reads them. Expect about 6× less tier-2 CPU.
  - Mates tier 2 does not align keep their tier-1 DIAMOND lines, so `two_tier` and `kap` should align what `diamond_reps` does.
  - `compare` and `covered` are now tie-aware: a mapper's tied best (within 1 bit) against `diamond_full`'s tied best, and `diamond_full`'s own score of the mapper's pick over its best.
  - `targeted.sh` on an existing directory reruns only seedmap's steps and the comparisons.
- 2026-12-03: **kap map rerun with the tier-2 fixes** (8 libraries complete; ERR5006025, SRR32629731 and SRR12479991 still running). Speed-up is CPU against `diamond_full` on the same 2 M pairs. "Tied" is the share of `diamond_full`'s mates where the mapper's tied best (within 1 bit) meets `diamond_full`'s tied best. "≥ .95" is the share where `diamond_full`'s own score of the mapper's pick is at least .95 of its best.

  | Run | reps: speed-up / tied / ≥ .95 | two_tier | kap | called mates: tied of aligned |
  |---|---|---|---|---|
  | ERR2935805 | 1.83 / .986 / .994 | 1.53 / .986 / .993 | 2.48 / .983 / .991 | .98 |
  | ERR2984773 | 1.84 / .951 / .976 | 1.52 / .933 / .967 | 2.37 / .907 / .952 | .89 |
  | SRR12324253 | 1.53 / .970 / .985 | 1.24 / .930 / .965 | 2.83 / .880 / .935 | .84 |
  | SRR12829160 | 2.05 / .956 / .975 | 1.71 / .938 / .965 | 2.84 / .911 / .951 | .90 |
  | SRR23926920 | 2.79 / .909 / .956 | 1.85 / .876 / .937 | 3.30 / .833 / .910 | .81 |
  | ERR6785304 (bird gut) | 2.36 / .923 / .964 | 1.96 / .924 / .961 | 3.62 / .894 / .948 | .87 |
  | ERR5866877 (soil) | 1.47 / .946 / .976 | 1.40 / .929 / .966 | 2.60 / .875 / .938 | .82 |
  | ERR4334731 (freshwater) | 1.34 / .960 / .984 | 1.29 / .938 / .972 | 1.90 / .898 / .954 | .82 |

  - **The fixes worked.** `two_tier` and `kap` now align what `diamond_reps` does (.984–.996 of `diamond_full`'s mates). Tier 2 costs 0.1–0.9 CPU-h, about half of before.
  - **Tier 2 adds nothing measurable.** Against `diamond_full`'s tied best, `two_tier` is level with or below `diamond_reps` (by up to 4 points). A representative usually ties its best equivalent on the read. Where tier 2 replaces DIAMOND's lines, seedmap's own scores (no composition statistics, X-drop ends) pick a different best. Its higher tie-blind `best_protein` only reflects listing more equivalents.
  - **`kap` is the cheapest (1.9–3.6×) but the least exact:** tied .83–.98, ≥ .95 .91–.99. The loss is in the called pairs. Only .81–.98 of the called mates' picks are among `diamond_full`'s tied best, as the lookup's targets come from the domain alone.
  - **`diamond_reps` (DIAMOND against the lookup's candidates, without equivalents) is the balance:** 1.3–2.8× cheaper, tied .91–.99, ≥ .95 .956–.994.
  - Caveat: `diamond_full` is the reference here, not truth.
- 2026-12-03: **kap map default decided (user): DIAMOND (`blastx --sensitive -F 15 --top 10`) against all group members.** The reference is the lookup's candidates and their equivalents (`mapref.py targets`' `full.faa`). The speed-ups of the cheaper routes (reps alone 1.3–5.5×, `kap` 1.9–3.6×) were judged too small to trade for accuracy. Slides: cost reported as all members against reps.
  - The last two libraries: reps alone agrees least where groups are largest. Aligned / tied / ≥ .95 against all members: ERR5006025 .985 / .891 / .947, SRR32629731 .951 / .792 / .897. This supports the all-members default. SRR12479991 is still running.
