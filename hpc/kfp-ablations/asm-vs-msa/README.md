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

## Sequencing error (`EH` in `methods.py`, `ERRMODEL=qmol` in `make_sim.py`)

Added 2026-12-10, following sequencing-error-model's `docs/pfam_snv_calling.md`. Its rules
applied here: Q indexes a **measured** per-library rate table (never `10^(-Q/10)`); error has a
Q-indexed per-read part and a Q-blind per-molecule part shared by mates and PCR duplicates; the
unit of evidence is the molecule; a disagreement is never settled by Q.

**Reads.** Same cases and seed as above; three error sets at 20× and 50×:

| set | per-read error | per-molecule error | duplicates |
|---|---|---|---|
| `flat` | 0.2% per base, no Q | none | none |
| `qmol` | Q bins q:0+, q:20+, q:30+, q:36+ (low bins commoner late in the read, mate 2 worse) at the seven libraries' median measured rates (6.7e-2, 3.1e-3, 5.6e-4, 1.2e-4) | 2e-4 per base | 10% |
| `stress` | as `qmol` × 4 | 2e-4 per base | 20% |
| `prep` | as `qmol` (mean 1.25e-3) | 1e-3 per base, × 4 within 10 nt of a fragment end (mean about 1.2e-3, half of all error); half of G changes G>T, three quarters of C changes C>T | 20% |

`prep` stands for error made before sequencing (fragmentation, end repair, oxidation,
deamination, early PCR), which Q cannot see: the plan measured a Q-blind floor of about 2e-4 per
base, 65–74% of all errors at Q36. (`ERRMODEL=qmol EMOL=1e-3 ENDS=4 DUP=0.2 OPMIX=1`.)

`methods.py` uses the simulator's table as the "measured" one, so the handling is tested with a
perfect error model, except where `QSCALE` (the Q table times a factor) or `EMOL` (the
per-molecule rate it assumes, 2e-4 by default) misstate it.

**Handling (`EH`, off by default; the defaults reproduce the results above byte for byte).**
- `mol`: duplicates (same oriented 20-base ends) and mates are one molecule; it counts a k-mer
  once (asm) or a column once, dropping columns its reads disagree on (msa).
- `q`: asm drops k-mers holding a q:0+ base. `qt`: a solid k-mer needs one such-free occurrence.
- `btest`: asm keeps a branch arm only when its coverage is past the Poisson tail (1e-5) of
  the errors the branch's coverage would give at the library's mean rate plus `EMOL`; replaces
  the 8% cut.
- `bq`: the same test with per-base Q. Each arm's molecules are counted at the base where the
  arms part, and its null is the branch's molecules times the arm's own mean rate there (as
  DADA2 takes a variant's own qualities). A molecule's rate is its agreeing reads' Q rates
  multiplied, plus `EMOL`: two reads of one molecule cannot lower the Q-blind part.
- `test`: msa takes a column when an allele's molecules pass the Poisson tail (1e-4) of its
  error null, replacing "3 alt reads". `emix`: the mixture uses each observation's own rate.

**Results, assembly** (44 sources over all scenarios; *extra* = near copies of a matched source,
mostly full length with one difference at 4–9% weight; strain2 / strain3 SNV recall):

| set | EH | 20× recovered / false / extra | 20× recall | 50× recovered / false / extra | 50× recall |
|---|---|---|---|---|---|
| flat | none | 28 / 11 / 9 | 0.85 / 0.64 | 31 / 7 / 4 | 0.97 / 0.73 |
| qmol | none | 30 / 8 / 10 | 0.90 / 0.63 | 30 / 11 / 10 | 0.96 / 0.68 |
| qmol | mol | 30 / 7 / 8 | 0.86 / 0.61 | 30 / 11 / 9 | 0.96 / 0.68 |
| qmol | q | 26 / 7 / 9 | 0.58 / 0.44 | 30 / 6 / 7 | 0.96 / 0.65 |
| qmol | qt | 28 / 4 / 7 | 0.87 / 0.54 | 30 / 11 / 9 | 0.96 / 0.70 |
| qmol | btest | 30 / 5 / 5 | 0.87 / 0.60 | 29 / 13 / 5 | 0.96 / 0.62 |
| stress | none | 26 / 12 / 24 | 0.74 / 0.63 | 30 / 9 / 12 | 0.97 / 0.72 |
| stress | mol | 26 / 11 / 23 | 0.80 / 0.59 | 31 / 9 / 15 | 0.97 / 0.72 |
| stress | q | 21 / 16 / 16 | 0.50 / 0.47 | 30 / 9 / 5 | 0.97 / 0.75 |
| stress | qt | 24 / 15 / 20 | 0.66 / 0.59 | 30 / 7 / 8 | 0.97 / 0.75 |
| stress | btest | 26 / 9 / 15 | 0.74 / 0.62 | 30 / 10 / 11 | 0.97 / 0.68 |
| qmol | bq | 30 / 5 / 8 | 0.89 / 0.60 | 29 / 11 / 7 | 0.96 / 0.62 |
| qmol | bq, Q table × 0.33 | 30 / 7 / 8 | 0.89 / 0.60 | 29 / 9 / 9 | 0.96 / 0.52 |
| qmol | bq, Q table × 3 | 30 / 6 / 1 | 0.85 / 0.54 | 30 / 6 / 8 | 0.96 / 0.68 |
| stress | bq | 26 / 12 / 14 | 0.74 / 0.67 | 31 / 8 / 7 | 0.97 / 0.82 |
| stress | mol, bq | 25 / 13 / 14 | 0.75 / 0.67 | 31 / 7 / 5 | 0.97 / 0.78 |
| stress | bq, Q table × 0.33 | 26 / 12 / 15 | 0.74 / 0.67 | 31 / 9 / 11 | 0.97 / 0.79 |
| stress | bq, Q table × 3 | 24 / 14 / 9 | 0.72 / 0.59 | 31 / 7 / 4 | 0.97 / 0.82 |

**Results, assembly with prep error** (clonal extra = extra haplotypes of the 4 clonal genes,
which have no variants, so every one is error):

| EH | assumed `EMOL` | 20× recovered / false / extra | clonal extra | 20× recall | 50× recovered / false / extra | clonal extra | 50× recall |
|---|---|---|---|---|---|---|---|
| none | – | 25 / 22 / 43 | 10 | 0.65 / 0.47 | 28 / 8 / 18 | 3 | 0.97 / 0.54 |
| bq | 0 (Q is all) | 26 / 19 / 43 | 12 | 0.70 / 0.53 | 28 / 8 / 23 | 4 | 0.96 / 0.43 |
| bq | 2e-4 (too low) | 25 / 20 / 42 | 13 | 0.65 / 0.51 | 28 / 11 / 17 | 4 | 0.96 / 0.50 |
| bq | 1.2e-3 (right) | 24 / 12 / 15 | 0 | 0.58 / 0.45 | 29 / 11 / 7 | 1 | 0.96 / 0.62 |
| btest | 1.2e-3 | 25 / 13 / 10 | 0 | 0.60 / 0.43 | 30 / 13 / 4 | 0 | 0.97 / 0.68 |
| mol, bq | 2e-4 | 25 / 13 / 8 | 0 | 0.58 / 0.48 | 29 / 10 / 3 | 0 | 0.97 / 0.63 |
| mol, bq | 1.2e-3 | 25 / 12 / 9 | 0 | 0.48 / 0.53 | 29 / 11 / 4 | 0 | 0.97 / 0.62 |

**Results, pileup:** recovered 21–23 of 44 (`flat`, `qmol`) and 17–21 (`stress`) in every arm;
`mol`, `test` and `emix` move false and extra by 0–3, inside the route's read-order spread. On
`prep`, `mol,test,emix` takes false from 15 to 11 at 20× and strain3 recall from 0.57 to 0.69 at
50×, with the same result whether it assumes `EMOL` 2e-4 or 1.2e-3.

**Reading.**
- **At measured error rates, error is not what limits either route.** `qmol` scores like
  `flat` (whose 0.2% is already about twice its mean rate). The limits stay strain3's chimeras
  (phasing) and the pileup route's reference. This matches the plan's caveat: at 2–8e-4 per
  base, error matters for variants under about 5%, or at depth.
- **What error does to assembly is split off one-error copies** of a real haplotype. An error
  seen in 2 reads passes the solid threshold, and at 20× (about 16 k-mer coverage) 2 is above
  the 8% branch cut, so the EM gives the copy a few percent. Some extras in the strain cases
  are A/B chimeras rather than errors; the clonal cases (the error-only control) have 0–2.
- **Counting molecules changed nothing measurable.** Per-molecule errors are seen by 2
  molecules at most here, which the branch cut already removes at these depths. It stays the
  right unit (the plan's §6.4); it would show at lower depth or higher duplication.
- **Q filtering trades coverage for errors.** `q` loses every k-mer over a low-Q base, which at 20×
  costs recall (0.74→0.50 on `stress`). `qt` keeps coverage and helps at 50× only. Errors at high-Q
  bases recur as well, so Q alone cannot remove the copies.
- **The abundance test (`btest`) is the useful change:** it halves the extra haplotypes at 20×
  with no loss of recovered sources (10→5 on `qmol`, 24→15 on `stress`). At 50× on `qmol` it
  costs 2 more false and strain3 recall (0.68→0.62). At `stress` a variant seen by 2 molecules
  cannot be told from error at all; the test says so instead of guessing.
- **Per-base Q (`bq`) helps where per-read error dominates.** On `stress` at 50× it takes extras
  from 11 (mean rate) to 7 and strain3 recall from 0.68 to 0.82. Elsewhere it matches `btest`.
- **Prep error is where it goes wrong, and Q cannot help.** With half the error made before
  sequencing, assembly makes 43 extra haplotypes at 20×, 10 of them on clonal genes. A test that
  trusts Q (assumed `EMOL` 0 or 2e-4) removes none of them: the copies' bases are high-Q, as a
  damaged molecule is read cleanly. With the right `EMOL`, `bq` takes them to 15 (clonal 0).
- **Counting molecules matters under prep error.** Duplicates are what make a damaged
  molecule look like two observations. `mol,bq` gets to 8 extras even with `EMOL` too low,
  because collapsing duplicates removes the repeat that the floor would otherwise have to
  explain. With prep error both are needed: molecules, and a Q-blind floor in the null.
- **Erring high on the error model is the safer mistake.** The Q table × 0.33 (overconfident)
  gives back part of the gain (`stress` 50×: 7→11 extras); × 3 removes more extras (`qmol`
  20×: 8→1) for some recall at 20× (strain3 0.60→0.54). `EMOL` too low on `prep` loses all
  of it unless duplicates are collapsed.
- **The cost is minor-strain variants at low depth.** At 20× strain2's B (30%, about 6
  molecules per site) loses recall (0.65→0.48–0.60 on `prep`): with a per-base floor of 1.2e-3,
  a variant seen in 1–2 molecules is not distinguishable from damage, and the test says so.
- **Pileup:** the plan's binomial column screen (`test`) is a speed-up (fewer columns for the
  expensive callers); on `flat`, `qmol` and `stress` it neither helps nor hurts accuracy.

**One error model per library (`model`, `sig`).** Both routes now take the error model from
the library rather than from constants, and share it. `estimate()` maps every recruited pair to
call's consensus once and collects, over all targets:
- `e_read` per Q char: a read's disagreement with the rest of its molecule (mates over their
  overlap, duplicates), where the rest agree with the column's majority;
- `e_mol`: molecules whose reads all show a base no other molecule at the column shows
  (columns of >= 4 molecules), as a rate per change (from > to, in the frame of the strand mate
  1 read, which is the damaged strand) times a factor for fragment position (within 10 nt of an
  end or not), each pooled over the other. Each cell has too few events on its own.

It is saved as `err<depth>.json`. The asm branch test (`bq`) and the pileup's column test
(`test`) and mixture (`emix`) all read it through one function, `pchange(Q rate, fragment-end
distance, strand, from, to)`. `EMODEL=path` uses a model from another read set of the same
library.

Recovery of the simulated `prep` model (rates per base):

| | Q `-` / `:` / `B` / `G` | e_mol, pooled | mid G>T / C>T / A>G | end G>T / C>T / A>G |
|---|---|---|---|---|
| simulated | 6.7e-2 / 3.1e-3 / 5.6e-4 / 1.2e-4 | about 1.2e-3 | 6.7e-4 / 8.3e-4 / 3.3e-4 | 2.7e-3 / 3.3e-3 / 1.3e-3 |
| from 50× (236 molecule events) | 6.6e-2 / 2.7e-3 / 4.6e-4 / 1.3e-4 | 1.03e-3 | 5.2e-4 / 7.6e-4 / 2.2e-4 | 1.8e-3 / 2.6e-3 / 7.6e-4 |
| from 8× (45 events) | 5.2e-2 / 2.3e-3 / 2.9e-4 / 1.3e-4 | 1.17e-3 | 6.0e-4 / 9.0e-4 / 6.9e-4 | 1.3e-3 / 1.9e-3 / 1.4e-3 |

The fragment-end factor comes out at 2.5–3 against 4 simulated.

**Results with the estimated model** (`preplo` is `prep` at 8× and 12×; same library, read
again). Asm rows use `mol,bq`; pileup rows use `mol,test,emix`.

| set, depth | route | handling | recovered / false / extra | recall |
|---|---|---|---|---|
| prep 20× | asm | none | 25 / 22 / 43 | 0.65 / 0.47 |
| prep 20× | asm | `EMOL` 1.2e-3 set by hand, or `model`, or `model,sig` | 25 / 12 / 9 | 0.48 / 0.53 |
| prep 20× | asm | `mol` only (8% branch cut) | 25 / 13 / 11 | 0.58 / 0.48 |
| prep 50× | asm | none | 28 / 8 / 18 | 0.97 / 0.54 |
| prep 50× | asm | hand, `model` or `model,sig` | 29 / 11 / 4 | 0.96–0.97 / 0.62 |
| prep 50× | asm | `mol` only | 32 / 5 / 5 | 0.97 / 0.78 |
| preplo 12× | asm | none | 18 / 41 / 31 | 0.44 / 0.40 |
| preplo 12× | asm | hand, `model,sig`, or the 50× model | 19 / 26–27 / 7–9 | 0.61–0.63 / 0.34–0.40 |
| preplo 8× | asm | none | 13 / 32 / 21 | 0.34 / 0.21 |
| preplo 8× | asm | hand, `model,sig`, or the 50× model | 11 / 19–20 / 10–11 | 0.17–0.20 / 0.13–0.14 |
| preplo 8× | pileup | none | 15 / 15 / 2 | 0.49 / 0.25 |
| preplo 8× | pileup | hand, `model`, `model,sig`, or the 50× model | 19 / 12 / 3 | 0.61 / 0.29–0.32 |
| preplo 12× | pileup | none | 18 / 15 / 1 | 0.67 / 0.37 |
| preplo 12× | pileup | hand, `model`, `model,sig`, or the 50× model | 20–21 / 9–10 / 1–2 | 0.79–0.84 / 0.37 |
| prep 20×, 50× | pileup | hand, or `model,sig` | 22 / 11 / 1, 24 / 11 / 4 | 0.85 / 0.43, 0.77 / 0.69 |

**Reading.**
- **The estimated model replaces the hand-set one with no loss.** `model` gives the same calls
  as `EMOL` set to the simulated value, on both routes and at every depth. The error model needs
  no tuning knob, which is the point: a real library's `EMOL` is unknown.
- **The library estimate is good enough even from 8×**, because it pools every target: 45
  molecule events over 18 targets put the pooled `e_mol` within 5% of the simulated value. A
  model estimated from the 50× reads of the same library gives identical calls at 8× and 12×.
  What would fail is estimating per target or per component (about 2–3 events each here). So
  the answer to "estimate once and share" is yes. It should be one artefact per library,
  estimated over all targets and consumed by every step that needs a null.
- **Per-signature `e_mol` (`sig`) changes nothing measurable here.** With molecules counted,
  an error copy is almost always one molecule, and one molecule never passes the test whatever
  the per-base rate (p ≈ the expected count, about 1e-3 against α = 1e-5). Signatures will matter
  where damage recurs at a site: at high depth, at damage hotspots, and for the per-call
  posterior at 1–2× (the plan's §11), where they move a single observation's confidence by the
  4× end factor. They don't recover the minor-strain recall lost at 20×. That loss is set by α
  and depth, not by the model.
- **At low depth the pileup route gains most.** At 8× `mol,test,emix` recovers 19 of 44
  against 15, with fewer false haplotypes (15→12) and strain2 recall 0.49→0.61. Assembly at 8×
  recovers 11–13, and its test trades recall for false haplotypes. At 12× it is the same
  picture (pileup 20–21 recovered, 9–10 false).
- **At 50×, `mol` alone beats `mol,bq` in assembly.** It recovers 32 against 29, with 5 false
  against 11 and strain3 recall 0.78 against 0.62, at nearly the same extras (5 against 4). The
  branch test pays off at 12–20×, where `mol` alone leaves more extras (20×: 11 against 9;
  12×: 16 against 7–9).

**Per-SNV P(real) (`post`, `snv_score.py`).** The pileup route now gives every alt base that
any molecule shows a probability of being real, instead of only pass/fail. These go to
`out<depth>.snv.tsv`, next to the two tests' verdicts.
- **Likelihood:** under error only, each molecule shows the alt with its own `pchange` (its Q,
  fragment position and change). Under real, it shows it with f + (1 − f)·pchange, averaged
  over a spectrum of alt frequencies f. Every molecule at the column counts, including those
  not showing the alt, so evidence adds up across molecules and there is no depth threshold.
- **Priors, all fitted over the library's sites by EM, like the error model:**
  - the frequency spectrum of real variants;
  - the rate of real alt bases per opportunity (covered columns × 3);
  - optionally a per-target rate shrunk to the library's (`p_real_t`), so a strain mix makes its
    weak sites likelier and a clonal target does not.
- **Truth:** `snv_score.py` aligns each source to its target's consensus. An alt base is real
  when a source carries it there. The relative cases and the consensus's N columns are left out,
  leaving 147–148 real alt bases.

At 8× the fitted spectrum puts 90% of its weight at f = 0.22–0.35, which is strain2's 30% strain.

| depth | handling | P ≥ 0.5: calls / false / recall | expected false (Σ 1 − P) | test: calls / false / recall | ≥ 3 molecules |
|---|---|---|---|---|---|
| 8× | `mol,model,sig,post` | 88 / 0 / 0.60 | 1.2 | 84 / 0 / 0.57 | 45 / 0 / 0.31 |
| 12× | same | 118 / 3 / 0.78 | 2.4 | 114 / 3 / 0.75 | 98 / 0 / 0.66 |
| 20× | same | 126 / 1 / 0.84 | 1.8 | 124 / 1 / 0.83 | 115 / 0 / 0.78 |
| 50× | same | 148 / 1 / 0.99 | 0.5 | 147 / 0 / 0.99 | 147 / 0 / 0.99 |
| 8× | `mol,post`, `EMOL` 2e-4 set by hand (too low) | 133 / 36 / 0.66 | 18.8 | 84 / 0 / 0.57 | 45 / 0 / 0.31 |
| 20× | same | 136 / 8 / 0.86 | 3.8 | 126 / 1 / 0.84 | 115 / 0 / 0.78 |
| 20× | `post`, reads not molecules, `EMOL` 2e-4 | 225 / 96 / 0.87 | 4.5 | 187 / 59 / 0.86 | 122 / 1 / 0.82 |
| 50× | same | 368 / 220 / 1.00 | 9.9 | 148 / 1 / 0.99 | 147 / 0 / 0.99 |

Calibration with the estimated model, at 8× and 20×: every site with P ≥ 0.9 is real except one
at 20×. Sites given P = 0.01–0.1 are real 6–15% of the time (mean P 0.02–0.04), and those at
0.1–0.5 are real 27–67% of the time (mean P 0.16–0.27).

**Reading.**
- **With the library's own error model, P(real) is a usable confidence.** At P ≥ 0.5 it calls
  as much as the test or more at every depth (8×: recall 0.60 against 0.57, with no false
  calls), and Σ(1 − P) over the calls predicts their false calls (1.2 / 2.4 / 1.8 / 0.5
  expected against 0 / 3 / 1 / 1). It is calibrated at the top and conservative in the middle,
  under-stating weak real sites about threefold. The spectrum also learns only strain2's 30%
  peak, not strain3's 10% strain. In a sample the middle bins are where a "possible variant"
  flag belongs.
- **A posterior is only as good as its error model, and EM amplifies a wrong one.** With `EMOL`
  too low or reads counted as molecules, error copies look real, the fitted prior and spectrum
  absorb them, and calls go 3–20× past their expected false count (50×, reads: 220 false where
  9.9 were expected). The per-target prior makes it worse (`p_real_t`, 20× `mol,post`: 77
  false). The fixed-α test degrades less (59 at 20× on reads, 0–1 elsewhere) because α
  doesn't learn. So P(real) needs `model` and `mol`, and the test stays useful as a check:
  calls far past their expected false count mean the model is wrong for the library.
- **`sig` again changes nothing measurable.** With and without it the calls are within 1–3 and
  the calibration is the same. The single-molecule observations where it would move P do get
  P < 0.5 either way at these depths.
- **The per-target prior adds 0–2 calls and spreads the middle bins.** Not worth its risk
  under a misspecified model. Use the library prior unless the model has been checked.

**Suggested shape for error handling.**
1. **One error model per library.** Estimate it once from all recruited pairs, from molecule
   concordance (here) or the stop anchor and mate overlap (the plan's §5.5 and §11). Save it next
   to the sample's outputs and pass it to every step that needs a null.
2. **Count molecules everywhere.**
3. **Pileup, the low-depth route:** `test` and `emix` on that model.
   Report each SNV's P(real) (`post`) with the library prior, and check Σ(1 − P) over the
   calls against the test's calls as a guard on the model.
4. **Assembly:** `bq` on that model at 12–20×, and the branch cut with molecules at 50× and
   above. The switch should follow depth, like k does.

**On real reads:** `../error-model-zymo` runs all of this on the six Zymo mocks against their
own proteins, where every extra haplotype and called SNV is false (but D6331's E. coli). It
checks the fitted model against the error rate the truth gives, and false calls against their
expected count, by depth bin.

**Not done.**
- P(real) for the assembly route (per branch arm, from the same likelihood), and calibrating the
  middle bins: a spectrum with a floor at the library's low-frequency end, and the variant
  rate per target only once the model passes the expected-false check.
- The effect-spectrum precision estimate (nonsense calls scaled by opportunity, the plan's §3).
  It needs translated calls and opportunity counts; the strains here carry no nonsense.

## Real reads (error-model-zymo, 2026-12-11)

`../error-model-zymo` ran both routes on six Zymo runs against the mock's own proteins.

**Raw count.** Counted as `asm_extra` (every path of a component after the first), assembly
made about 2,100–2,500 extras over the 1,107 one-strain targets, against 360–580 for the MSA
route. No `EH` arm moved it much: 2,536 with none, about 2,125 with `mol` and up.

**What the extras are.** `asmcls.py` maps each path to the mock's genomes. Four STD runs, arm
`mol,bq,test,emix,model,post`, 1,585 extras:

| extra path is | n | share |
| --- | --- | --- |
| exact copy of another locus (another species' homolog 192, a neighbour within 5 kb 128, a paralog 67, …) | 536 | 34% |
| a real path with a short foreign end, or a mosaic of loci ("chimera") | 469 | 30% |
| an exact piece of the target's own gene, beside the main path | 244 | 15% |
| further from any locus | 169 | 11% |
| 1–3 differences from its locus (an error copy) | 113 | 7% |
| no hit (most in SRR12829160) | 54 | 3% |

**Most extras are real sequence that is counted wrongly.** Only 7% are error copies, which is
why the error arms barely moved the count. The other loci and the fragments are real sequence,
so the fix there is counting, not assembly:
- give each path to its best protein (DIAMOND blastx against the reference proteins);
- count a path as a target's haplotype only if it overlaps the target's main path.

Counted that way:
- 379 extras remain (`asm_hap` in tally.py); the MSA route has 429 over all six runs;
- 926 paths go to the protein they belong to (`asm_reassigned`);
- 220 are fragments.

**The rest are mostly chimeras, from two sources:**
- **Multi-copy families.** The 148 targets with ≥ 2 genomic copies (≥ 90% over ≥ 80%)
  carry 215 of the 455 chimeras: 1.5 per target, against 0.37 on single-copy ones. An example
  is a roughly 1 kb B. subtilis family of 10+ copies, 3–25 differences apart, which yields 8
  mosaic paths at pi 0.09–0.15.
- **Short foreign ends.** Most single-copy "chimeras" match one locus exactly except
  for 12–60 bases at one end (median 23). Those ends come from nearby:
  - on the opposite strand, 196 (fold-backs at hairpins);
  - on the same strand, 189.

  These are junctions that a deep library repeats, so they become solid k-mers. `clean()` drops
  dead-end tips under 2K only below 0.2 of their neighbour's coverage, and these tips are above
  that. They concentrate at ≥ 50× (232 of 526).

**`EH` rules tried:**

| flag | rule | gene simulation (`asm/`) | genome simulation | real reads |
| --- | --- | --- | --- | --- |
| `tips` | a dead-end unitig under 2K goes, whatever its coverage, where a sibling arm continues and its part of the graph keeps another dead end | 8×: strain2 recovered 3 → 5, false 10 → 6, strain3 false 9 → 8; 20× and 50× unchanged | unchanged | Codon: 485 → 434 extra haplotypes (≥ 50×: 284 → 282) |
| `ends` | a path that is a better-covered path but for up to 2K bases at either end goes, before the EM (the tip rule at the path level) | 8×: strain2 false 10 → 8, strain3 9 → 7; 50×: strain2 extra 4 → 3; recovery unchanged | not run | Codon: 485 → 298, with `tips` 307 (offline estimate 277 and 287) |
| `uniq` | after the EM, drop the lowest-pi path no pair is compatible with alone, then rerun the EM | strain3 false 8 → 5 at 20×, but recovered 9 → 6 at 50× (the 10% strain has no pair of its own) | unchanged | Codon, with `tips`: 347; but D6331's E. coli extras (real strains among them) 66 → 49 |
| (removed) | end a path where no pair links it to a branch's arms (phase blocks) | worse: strain2 recovered 9 → 7 at 20×, strain3 unchanged | unchanged | not run |

The guard in `tips` matters. Without it, a region whose ends hang off a cycle loses both ends
and yields no path (strain2 case 8 at 20×).

**Codon runs of `tips`, `uniq` and `ends`** (2026-12-11 and 12-14, all six runs; one-strain targets, `asm_hap`):

| arm | extra haplotypes | ≥ 50× | reassigned | fragments | D6331 E. coli extras |
| --- | --- | --- | --- | --- | --- |
| `mol,bq,test,emix,model,post` | 485 | 284 | 844 | 650 | 66 |
| `…,tips` | 434 | 282 | 832 | 648 | 70 |
| `…,tips,uniq` | 347 | 220 | 760 | 646 | 49 |
| `…,ends` | 298 | 234 | 739 | 631 | 58 |
| `…,tips,ends` | 307 | 236 | 748 | 628 | 63 |

The MSA route has 429 on the same targets. Recall is unchanged: on the four STD runs, 390 targets
have an exact path over ≥ 90% of the CDS, 392 with `tips`, and 383 with `ends`.

**Why `tips` alone did little.** Of the 409 paths that are another path plus a short foreign end, it
removed 97:
- 155 have ends over 31 bases, so their tip unitig is 2K or longer;
- 117 have ends of up to 31 bases, and the other path continues past the junction. They are most
  likely ends of several unitigs, where each last piece has a dead-end sibling.

`ends` makes the same test on whole paths. On Codon it lowers extras on 152 targets (−221 in all)
and raises them on 9 (+26), mostly multi-copy families. One example is an E. coli plasmid gene in
SRR12324253 that goes from 4 to 10: with the near-duplicates gone, more of the family's paths clear
MIN_PI. By run: ERR2935805 90 → 22, ERR2984773 179 → 53, SRR23926920 27 → 21; but SRR12324253
41 → 47, SRR12829160 98 → 103, SRR32629731 50 → 52, where few extras are short-end variants.
By depth: 3–8× 68 → 26, 8–20× 72 → 16, 20–50× 53 → 19, ≥ 50× 284 → 234.

**What is left after `tips` and `ends`** (offline paths, four STD runs, 220 extra haplotypes):
- **Multi-copy targets:** 115, of which 79 are mosaics of the copies;
- **Single-copy targets:** 93: 34 mosaics, 24 divergent, 17 with no hit, 7 error copies;
- **Targets with no exact genomic copy:** 12.

So multi-copy families are now the main source.

**Flagging families: the four-gamete test** (`four_gamete()` in `../error-model-zymo/tally.py`).
Strains of one gene descend clonally: for any two variable sites, the paths show at most three
of the four allele combinations. Mosaics of a family's copies, and chimeras, show all four.

A target with ≥ 4 paths of its own that fails the test is an unresolved family. Report its main
path only, with the flag, not haplotypes. tally.py counts these as `asm_family` (targets) and
`asm_family_hap` (their haplotypes, part of `asm_hap`). Re-tallied on the Codon `ends` paths, all
six runs:

| arm | one-strain extras | family targets | their extras | left | ≥ 50× left | D6331 E. coli left |
| --- | --- | --- | --- | --- | --- | --- |
| `mol,bq,test,emix,model,post` | 485 | 40 | 227 | 258 | 95 | 31 (of 66) |
| `…,ends` | 298 | 29 | 189 | **109** | 62 | 19 (of 58) |

- **Precision.** On the four STD runs, the flagged targets with ≥ 2 genomic copies are 13; 8 are
  single-copy, probably homologs from other species.
- **E. coli.** The flagged E. coli targets have 5–9 paths and up to 1,881 violating site pairs,
  which five strains cannot make. An E. coli target with 4 paths and no violation (0 of 28 pairs)
  is kept.
- **What is left (109).** 57 single extras on two-path targets, 36 on three-path targets (the test
  needs four paths), and 16 on clean targets with four or more paths.

**Genome-context simulation.**
- **Set-up:** `gsim.py` and `truth.py`. Listeria 40×, B. subtilis 15×, S. aureus 6×,
  E. faecalis 2.5×; 0.2% substitutions, insert N(350, 50). DIAMOND against their proteins, then
  pick.py with 25 targets per bin.
- **What it shows:** it reproduces the attribution problem (reassigned paths and fragments) but
  none of the chimeras, because none of its targets were multi-copy and it has no library
  junctions.
- **Result:** with every flag, 72 of 125 targets come back whole. It is a regression check, not a
  model of the real failures.

**Still open:**
- **`ends` as the default.** It is the best single rule so far: 298 extras against the MSA route's
  429, with recall 383 of 390. `tips` adds nothing on top of it.
- **The family flag in the route itself.** It lives in tally.py, after DIAMOND gives each path its
  protein. A production route needs that attribution step anyway, and the flag belongs there.
- **Two- and three-path targets** (93 of the 109 extras left): the four-gamete test cannot judge
  them.
- **Recall.** 50–60 components per run have no path that DIAMOND puts on the target.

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
# sequencing error: ERRMODEL=qmol [ESCALE=4 DUP=0.2] make_sim.py ... 20 50 into a new DIR,
# DIAMOND and call as above, then EH=mol,bq,... [EMOL=..] [QSCALE=..] methods.py DIR <d>
# prep error: ERRMODEL=qmol EMOL=1e-3 ENDS=4 DUP=0.2 OPMIX=1 make_sim.py ... 20 50 (8 12 for preplo)
# real-read paths against the genomes: asmcls.py RUN_DIR ARM GENOMES.fna OUT.tsv (error-model-zymo's results/<RUN>)
# genome context: gsim.py g SEED GENOME.fna:DEPTH ...; DIAMOND per mate as above; ../error-model-zymo/pick.py
#   genes.r1.tsv genes.r2.tsv g_1.fq.gz g_2.fq.gz PROTEINS.faa work 25 1; truth.py work ZYMO_DIR;
#   (cd work && EH=tips ROUTES=asm python ../methods.py . 0); asmcls.py . <arm> GENOMES.fna OUT.tsv
# estimated model: EH=...,model[,sig] methods.py DIR <d> writes DIR/err<d>.json; EMODEL=that.json reuses it
# per-SNV P(real): EH=mol,model,post methods.py DIR <d>, then snv_score.py DIR [-t] <d>
```
