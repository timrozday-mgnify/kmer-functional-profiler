"""Simulated full-depth reads for assembly vs MSA pileup processing, from Zymo v3 genes.

Scenarios (one gene, or ortholog pair, per case; all in one read set per depth):
  clonal    one strain (false-positive control)
  strain2   A 0.7, B 0.3; B = A with 1% nt substitutions in the CDS (no new stops)
  strain3   A 0.6, B 0.3, C 0.1; B and C each 1% from A
  relative  E. coli gene 0.6 + its Salmonella ortholog (75-90% aa) 0.4; the reference holds
            only the E. coli gene's MGnify ref (relative_out) or both refs (relative_in)
Each source is its CDS with 300 nt of real genomic flank either side. Reads 2x150, insert
N(350, 50), 0.2% substitution errors. The reference: each case's MGnify90 ref proteins (the
gene's best hit in genes_ref.tsv).

usage: make_sim.py V REF_FAA OUT DEPTH...
"""

# ruff: noqa: SIM115

import random
import sys
from pathlib import Path

V, REF, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
DEPTHS = [int(d) for d in sys.argv[4:]]
FLANK, RL, INS, SD, ERR = 300, 150, 350, 50, 0.002
CODE = dict(
    zip(
        (a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        strict=True,
    )
)
COMP = str.maketrans("ACGT", "TGCA")
rng = random.Random(7)


def rc(s):
    return s.translate(COMP)[::-1]


def fasta(path):
    out, name = {}, None
    for line in open(path):
        if line[0] == ">":
            name = line[1:].split()[0]
            out[name] = []
        else:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


genome = fasta(V / "g3.fa")
genes = {}
for line in open(V / "genes.tsv"):
    g, contig, s, e, strand = line.split()
    genes[g] = (contig, int(s), int(e), strand)
best = {}
for line in open(V / "genes_ref.tsv"):
    f = line.split()
    if f[0] not in best or float(f[2]) > best[f[0]][1]:
        best[f[0]] = (f[1], float(f[2]), float(f[3]))


def source(g):
    """(CDS, left flank, right flank) on the gene's strand."""
    contig, s, e, strand = genes[g]
    seq = genome[contig]
    cds, left, right = seq[s - 1 : e], seq[max(0, s - 1 - FLANK) : s - 1], seq[e : e + FLANK]
    if strand == "-":
        cds, left, right = rc(cds), rc(right), rc(left)
    return cds, left, right


def translate(s):
    return "".join(CODE.get(s[i : i + 3], "X") for i in range(0, len(s) - 2, 3))


def mutate(cds, rate):
    s = list(cds)
    sites = rng.sample(range(3, len(s) - 3), round(rate * len(s)))
    for i in sites:
        c = i - i % 3
        for _ in range(20):
            b = rng.choice([x for x in "ACGT" if x != cds[i]])
            codon = "".join(s[c : c + 3])
            new = codon[: i - c] + b + codon[i - c + 1 :]
            if CODE.get(new) != "*":
                s[i] = b
                break
    return "".join(s)


def ok(g):
    if g not in best or best[g][2] < 90 or "plasmid" in genes[g][0] or "utg" in genes[g][0]:
        return False
    cds = source(g)[0]
    return 900 <= len(cds) <= 2400 and translate(cds)[:-1].count("*") == 0


pool = [g for g in genes if ok(g) and not g.startswith(("Escherichia", "Salmonella"))]
pick = rng.sample(pool, 14)
cases = []  # (case, scenario, [(source name, seq, abundance)], [ref ids])
for i, g in enumerate(pick):
    cds, left, right = source(g)
    if i < 4:
        scen, haps = "clonal", [(cds, 1.0)]
    elif i < 10:
        scen, haps = "strain2", [(cds, 0.7), (mutate(cds, 0.01), 0.3)]
    else:
        scen, haps = "strain3", [(cds, 0.6), (mutate(cds, 0.01), 0.3), (mutate(cds, 0.01), 0.1)]
    srcs = [(f"{scen}{i}_{'ABC'[k]}", h, a, left, right) for k, (h, a) in enumerate(haps)]
    cases.append((f"{scen}{i}", scen, srcs, [best[g][0]], g))
pairs = []
for line in open(OUT / "ec_se.tsv"):
    q, s, pid, length, ql, sl = line.split()
    pid, length, ql, sl = float(pid), int(length), int(ql), int(sl)
    if (
        75 <= pid <= 90
        and length >= 0.95 * ql
        and 250 <= ql <= 600
        and 0.95 * ql <= sl <= 1.05 * ql
        and q in best
        and s in best
        and best[q][0] != best[s][0]
        and best[q][2] >= 90
    ):
        pairs.append((q, s, pid))
for j, (q, s, pid) in enumerate(rng.sample(pairs, 4)):
    scen = "relative_out" if j < 2 else "relative_in"
    (cq, lq, rq), (cs, ls, rs) = source(q), source(s)
    srcs = [(f"{scen}{j}_A", cq, 0.6, lq, rq), (f"{scen}{j}_R", cs, 0.4, ls, rs)]
    refs = [best[q][0]] + ([best[s][0]] if scen == "relative_in" else [])
    cases.append((f"{scen}{j}", scen, srcs, refs, f"{q},{s},{pid}"))

refs = fasta(REF) if not (OUT / "ref.faa").exists() else None
with open(OUT / "truth.tsv", "w") as t, open(OUT / "sources.fna", "w") as f:
    t.write("case\tscenario\tsource\tabundance\tcds_len\trefs\tgenes\n")
    for case, scen, srcs, rids, g in cases:
        for name, cds, a, _, _ in srcs:
            t.write(f"{case}\t{scen}\t{name}\t{a}\t{len(cds)}\t{','.join(rids)}\t{g}\n")
            f.write(f">{name}\n{cds}\n")
if refs is not None:
    with open(OUT / "ref.faa", "w") as f:
        for rid in dict.fromkeys(r for c in cases for r in c[3]):
            f.write(f">{rid}\n{refs[rid]}\n")


def reads(depth, path1, path2):
    q = "I" * RL
    with open(path1, "w") as f1, open(path2, "w") as f2:
        n = 0
        for _, _, srcs, _, _ in cases:
            for name, cds, a, left, right in srcs:
                full = left + cds + right
                for _ in range(round(depth * a * len(full) / (2 * RL))):
                    ins = max(RL, min(len(full), round(rng.gauss(INS, SD))))
                    st = rng.randrange(0, len(full) - ins + 1)
                    frag = full[st : st + ins]
                    if rng.random() < 0.5:
                        frag = rc(frag)
                    r1, r2 = frag[:RL], rc(frag)[:RL]
                    r1, r2 = (
                        "".join(
                            rng.choice("ACGT".replace(b, "")) if rng.random() < ERR else b
                            for b in r
                        )
                        for r in (r1, r2)
                    )
                    nm = f"{name}:{st}:{n}"
                    f1.write(f"@{nm}\n{r1}\n+\n{q[: len(r1)]}\n")
                    f2.write(f"@{nm}\n{r2}\n+\n{q[: len(r2)]}\n")
                    n += 1
    return n


for d in DEPTHS:
    print(d, reads(d, OUT / f"d{d}_1.fq", OUT / f"d{d}_2.fq"))
