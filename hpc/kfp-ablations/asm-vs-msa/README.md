# Local assembly against the pileup (MSA) route for kap map targets

A laptop trial (2026-12-10) on simulated full-depth reads.

**Question.** Kap map's targets need SNVs, haplotypes, and a way to deal with reads from
relatives that share local homology with a target. Two ways to get them were compared:

- **Assembly:** a small local assembly per target, joined with other targets that share
  reads.
- **Pileup (the current design):** reads piled on the reference columns, then phased.

## Set-up

**Reads (`make_sim.py`).** Zymo v3 genes with 300 nt of genomic flank on each side,
2×150 paired reads, insert size N(350, 50), 0.2% substitution errors, at 8×, 20× and 50×
per gene. Five scenarios:

| Scenario | Cases | What is mixed |
|---|---|---|
| `clonal` | 4 genes | one strain only (the false-positive control) |
| `strain2` | 6 genes | strain A at 70%, strain B at 30%; B has 1% nt substitutions |
| `strain3` | 4 genes | A 60%, B 30%, C 10%; B and C each 1% from A |
| `relative_out` | 2 pairs | an E. coli gene at 60% and its Salmonella ortholog (75–90% aa) at 40%; only the E. coli MGnify ref is in the reference |
| `relative_in` | 2 pairs | the same, with both refs in the reference |

The reference holds each gene's best MGnify90 hit. The reads were mapped with kap map's
DIAMOND settings (`--sensitive -F 15 --top 10`).

**Recruitment (`methods.py`, both routes).** A pair goes to every target either mate has a
line to. Targets sharing at least 20% of the smaller one's pairs are joined into one
component. Each read is put on the coding strand using its line's `qframe`. A mate with no
line takes the strand opposite its partner's.

**Assembly route (`asm`).**
1. A de Bruijn graph per component: k = 31, k-mers seen at least twice.
2. Branches below 8% of the strongest alternative are cut.
3. Haplotypes are paths through the graph, phased by read pairs (read threading). At each
   branch, the path takes the arms that pairs link to its latest branch arm.
4. An EM over the complete paths weights them; paths under 3% are dropped.

**Pileup route (`msa`).**
1. `kfp-pileup call --reads` builds the reference-guided nucleotide consensus for each
   target.
2. minimap2 (`-ax sr`) maps the component's pairs to those consensuses.
3. Variant columns are substitutions with at least 3 alternative reads and frequency of
   at least 0.05.
4. A mixture of K ≤ 4 haplotypes over those columns is fitted, with K chosen by BIC
   (step-9 / CliqueSNV-style phasing).

**Scoring (`score.py`).** Each true source is compared with its best reconstruction by
local alignment. A source counts as *recovered* when at least 90% of its CDS is covered
with at most 2 differences. A reconstruction that matches no source is counted as *false*.

## Results

The pileup route uses `call`'s consensus, which ends where the reference protein ends.
The pileup route's ranges cover four read orders (the first run and three Python hash seeds):
its mixture starts from sampled reads, and recruitment then iterated a set. Assembly gave the
same result on each. `methods.py` now sorts the pairs, so a rerun repeats one order.

| Scenario (sources) | Depth | asm recovered / false | msa recovered / false | asm SNV recall | msa SNV recall |
|---|---|---|---|---|---|
| clonal (4) | 20× | 4 / 0 | 4 / 0 | – | – |
| strain2 (12) | 20× | 9 / 3 | 8–9 / 3–4 | 0.85 | 0.75–0.81 |
| strain2 (12) | 50× | 10 / 0 | 9 / 3–5 | 0.97 | 0.78–0.82 |
| strain3 (12) | 20× | 7 / 8 | 3–4 / 5–6 | 0.64 | 0.34–0.41 |
| strain3 (12) | 50× | 9 / 7 | 2–6 / 3–9 | 0.73 | 0.47–0.65 |
| relative_out (4) | 20×, 50× | 4 / 0 | 2 / 0 | – | – |
| relative_in (4) | 20×, 50× | 4 / 0 | 3 / 1 | – | – |
| any scenario | 8× | 0–3 of 4–12 | 1–6 of 4–12 | – | – |

- **Abundance:** at 50× on `strain2`, assembly's estimates were within 1.1 points of the
  truth.
- **The pileup route never recovers the relative.** In `relative_out` the Salmonella reads,
  at about 80% nt identity, mostly fail to map to the E. coli consensus, so the relative
  vanishes and A is given all the weight. Before that, in `call`'s amino-acid pileup, those
  reads leave 119–129 false mixed-frequency variants (alt frequency 0.1–0.9) on the 2
  targets. The 4 clonal targets have 0–2. `call`'s step 9 flagged 0 novel haplotypes.
- **Assembly separates the relative by itself:** the relative's k-mers form their own
  paths.
- **The reference limits the pileup route:**
  - `strain26`'s reference protein is 224 aa against a 502-aa gene, so the pileup covers
    26% of the CDS; assembly covers 67% (about one insert beyond the reference).
  - `strain310`'s consensus has 129 N columns where the reference diverges and DIAMOND
    does not align, giving about 100 differences. Assembly is reference-free there.
- **Speed:** assembly (pure Python) took 0.2 s for all 18 components at 8×, 0.6 s at 20× and
  1.8 s at 50×. The pileup route's extra steps took 2–20 s, on top of `call`.
- **k:** k = 21 helps at 8× (one or two more sources recovered per scenario) and hurts
  `strain3` at 50×. k should follow depth, as multi-k assemblers do.

## Out-of-reference reads (`exclude.py`)

**The idea (the user's, 2026-12-10).** Pairs from sequences missing from the reference should
be kept out of the DIAMOND mapping to the sample's targets and assembled instead, with their
mates, per Pfam family.

**"Anchored without a lookup hit" selects nothing.** `../lookup-misses` on Codon (11 pfam-arms
samples, `kfpfam_top`): the lookup gives a protein to all but 1–61 anchored pairs per sample
(1–6 per million). It returns its nearest protein however distant. The signal is the identity
of the pair's best clean DIAMOND line to its hit (% of hit pairs):

| sample | biome | hit pairs | none | <70 | 70–90 | 90–97 | ≥97 |
|---|---|---|---|---|---|---|---|
| ERR2935805 | | 12.9 M | 0.2 | 0.3 | 1.3 | 5.8 | 92.5 |
| ERR2984773 | | 3.2 M | 0.8 | 0.2 | 2.3 | 10.5 | 86.2 |
| ERR4334731 | freshwater | 11.9 M | 3.2 | 37.9 | 44.8 | 10.5 | 3.7 |
| ERR5006025 | | 4.0 M | 1.5 | 0.1 | 0.6 | 5.9 | 91.9 |
| ERR5866877 | soil | 6.6 M | 1.4 | 27.8 | 48.0 | 15.7 | 7.2 |
| ERR6785304 | | 10.0 M | 0.3 | 0.2 | 4.4 | 20.7 | 74.2 |
| SRR12324253 | | 27.6 M | 0.5 | 0.1 | 0.7 | 6.0 | 92.7 |
| SRR12479991 | | 2.2 M | 0.6 | 2.4 | 4.8 | 17.9 | 74.2 |
| SRR12829160 | | 15.1 M | 0.4 | 0.2 | 1.8 | 12.8 | 84.8 |
| SRR23926920 | | 16.8 M | 0.5 | 0.0 | 0.6 | 4.7 | 94.2 |
| SRR32629731 | | 2.1 M | 0.3 | 0.0 | 0.4 | 3.4 | 95.9 |

Most samples have 1–5% of hit pairs under 90% or with no clean line. The freshwater and soil
samples have 80–85%: MGnify holds no close relative for most of their genes.

**A per-pair identity cut is a poor classifier.** `exclude.py` drops pairs whose best clean
line is under a cut, and assembles them as one bin. On the simulation (out-of-reference = the
`relative_out` relatives, 75–90% aa to the kept ref):

| depth | cut | pairs out | relatives' pairs caught | other pairs out |
|---|---|---|---|---|
| 20× | 80 | 26 | 12 of 107 | 14 |
| 20× | 90 | 129 | 63 of 107 | 66 |
| 20× | 95 | 346 | 83 of 107 | 263 |
| 50× | 80 | 82 | 30 of 269 | 52 |
| 50× | 90 | 319 | 142 of 269 | 177 |
| 50× | 95 | 892 | 223 of 269 | 669 |

- A 50-aa line's identity scatters widely: the relatives' median is 89.8%, so any cut splits
  them, and the rest still land on the target.
- Genes whose best MGnify hit is itself distant lose their own reads: `strain25`, `strain26`
  and `strain310` lose 8–30% of each strain's pairs at 90.

**Deciding per assembled path works.** Each path from the per-target assembly (`out50`)
translated and aligned to its component's refs:

- the two relatives' paths: 89.2% and 80.9%;
- every other path: 93.6–100%, except `strain26` (all four paths 88.6–90.9% over 132 aa, the
  224-aa ref that is a distant homolog of the 502-aa gene).

So the rule belongs after assembly: a path under about 90% to every ref in its component is
out-of-reference, and the pairs threaded on it leave the target's DIAMOND pileup. When no
path reaches about 97% (as for `strain26`), the reference as a whole is distant, which is
the freshwater/soil case. Those components keep their reads and report the paths instead.

**Earlier result, with the truth as the filter.** Removing exactly the relatives' reads took
their false mixed-frequency variants in `call` from 119–129 to 0 at 20× and 50×. The bin
assembly of those reads gave two paths (0.52, 0.48), each holding one relative's CDS exactly.
That is the ceiling for a perfect rule.

**Caveats.**
- **Recruitment here is too generous.** Reads were recruited by DIAMOND lines along the whole
  gene. A Pfam anchor covers only the domain, so a real family bin reaches the domain plus
  about one insert either side.
- **Real bins mix more.** At the 1–3× typical of these samples a family bin mostly yields
  fragments, and per-path identity needs paths of 80+ aa.

## Reading

**Where assembly wins:**
- **Relatives and local homology.** With assembly, a relative becomes its own haplotype
  rather than a cloud of false SNVs.
- **No reference bias.** Assembly reaches regions the reference protein doesn't cover or
  doesn't align to.
- **Phasing at depth.** Its SNV recall is 0.97 against 0.82 on `strain2` at 50×.

**Where it fails:**
- **Low depth.** At 8× (2–3× for a minor strain) both routes fail, and assembly slightly
  more, because it needs k-mers seen twice. Typical kap map targets are at about 3×, so
  assembly fits well-covered components and flagged ones (shared reads, a mixed pileup),
  not every target.
- **Three-strain phasing.** On `strain3` it still leaves 7–8 false haplotypes: chimeras
  where neighbouring SNVs are further apart than one insert, so no pair links them.

**What a production version would be:** what Haploflow (de Bruijn graph and flow) and
PenguiN (protein-guided nucleotide assembly) do. The prototype is a stand-in for them. The
pileup route's mixture is the CliqueSNV / PredictHaplo / step-9 kind of phasing.

**Suggested shape:**
1. Keep the DIAMOND pileup for low-depth targets.
2. Run local assembly on components above about 10× or with shared reads.
3. Call a path out-of-reference when it is under about 90% to every ref in its component,
   and take its pairs off the target. Per-pair identity cuts and lookup misses don't select
   these reads (Codon run, above).

## Rerun

Takes about 3 minutes on a laptop:

```bash
python make_sim.py V3 REF_FAA DIR 8 20 50   # V3: Zymo v3 g3.fa, genes.tsv, genes_ref.tsv; DIR has ec_se.tsv
# DIAMOND per mate, as kap map runs it, then call:
kfp-pileup call DIR/ref DIR/call<d> DIR/d<d>.r1.tsv DIR/d<d>.r2.tsv --reads DIR/d<d>_1.fq --reads DIR/d<d>_2.fq
python methods.py DIR <d>                    # K=21 for k = 21
python score.py DIR 8 20 50
python exclude.py <d> [CUT]                  # in DIR; CUT defaults to 90
```
