"""Where each Zymo read should map, from the standard's genomes and gene annotation: a test bench
for kap map's pick of a mate's protein (the gather) (hpc/kfp-ablations/lookup-expect).

  zymo_expect.py genes   --zip ZymoBIOMICS.STD.refseq.v3.zip --out DIR
        DIR/genomes.fa (contigs as genome|contig), DIR/genes.faa and DIR/genes.tsv (gene, contig,
        start, end, strand): the eight bacteria's CDS from the archive's GFF (the two yeasts left
        out: their genes have introns)
  zymo_expect.py extract --sample PREFIX.sample.parquet --fastq R1 R2 --map S_pfam_map.r1.tsv.gz
                         [r2] --out PREFIX
        the pairs lookup-zymo sampled: PREFIX.expect_1.fq and _2.fq (named by pair) for minimap2,
        and PREFIX.lines.parquet, their every map line (pair, mate, protein, bits, sstart, send,
        clean)
  zymo_expect.py expect  --sam X.sam --genes DIR/genes.tsv --gene-hits G.tsv --out PREFIX
        PREFIX.expected.parquet: each mate's expected proteins (pair, mate, gene, protein, e1, e2)
  zymo_expect.py score   --expected ... --lines ... --lookup-reads S_pfam_lookup.reads.parquet
                         --classes S_pfam_lookup.classes.parquet --name S --out PREFIX
                         [--calls NAME=calls.parquet ...] [--em-scale 0.25]
        PREFIX.expect.tsv, one row per method
  zymo_expect.py check   the self-check

A mate's expected proteins: minimap2 places it on the genomes (-x sr, MAPQ >= MAPQ), at least half
of it inside one CDS, its gene. G.tsv: DIAMOND blastp of the genes against the map's reference
(qseqid sseqid bitscore pident qstart qend sstart send length qlen slen); the gene's proteins within
TIE bits of its best whose alignment covers at least half the mate's codons are expected, and the
alignment's offset says where on each the mate should land (e1..e2). A class member of an expected
protein (the lookup's equivalence classes) is expected too.

score: every mate with an expected protein, each method's call held to it (shares of those mates):
  right            the call is expected and, for a protein G.tsv aligned, lands on at least half of
                   e1..e2 (a class member counts by class alone)
  wrong_place      the call is expected, but elsewhere on the protein
  tied             an expected protein is among the mate's clean lines within TIE of its best
  below_tie        one is among its clean lines, more than TIE below the best
  not_hit          none of its clean lines is expected
  no_clean_line    the mate has no clean line (zymo_lookup.clean): no call
  ceiling_tied, ceiling_hit: the mates with an expected protein within TIE, or among any clean line
Built in (clean lines only): "DIAMOND" (best bits, then lowest id), "abundance" (within TIE, the
protein the lookup called most in the whole sample: zymo_truth.abundance), "abundance, 4 bits"
(the same within WIDE bits) and "EM" (P(protein |
mate) ~ pi * 2^(scale * bits) over every clean line, pi from the lookup's counts plus one and
re-estimated over these mates). --calls: a gather's own (pair, mate, protein), protein as the map
lines' ids; a sampled mate it leaves out has no call (counted as no_clean_line).
"""

import argparse
import bisect
import gzip
import re
import sys
import tempfile
import zipfile
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zymo_lookup import PAIR, TIE, WIDE, clean  # noqa: E402
from zymo_truth import abundance, class_members  # noqa: E402

MAPQ = 10
BY = ["pair", "mate"]
G_COLS = ["gene", "protein", "bits", "pident", "qs", "qe", "ss", "se", "length", "qlen", "slen"]
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
CATS = ["right", "wrong_place", "tied", "below_tie", "not_hit", "no_clean_line"]


def genes(a: argparse.Namespace) -> None:
    from Bio.Seq import Seq

    a.out.mkdir(parents=True, exist_ok=True)
    z = zipfile.ZipFile(a.zip)
    names = z.namelist()
    rows = []
    with open(a.out / "genomes.fa", "w") as fa, open(a.out / "genes.faa", "w") as faa:
        for fna in sorted(n for n in names if n.endswith("_complete_genome.fna")):
            g = Path(fna).name.removesuffix("_complete_genome.fna")
            seqs, name = {}, None
            for line in z.read(fna).decode().splitlines():
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    seqs[name] = []
                else:
                    seqs[name].append(line.strip())
            seqs = {c: "".join(s) for c, s in seqs.items()}
            for c, s in seqs.items():
                fa.write(f">{g}|{c}\n{s}\n")
            gff = next(n for n in names if n.endswith(f"/{g}_annotation.gff"))
            for line in z.read(gff).decode().splitlines():
                if line.startswith("##FASTA"):
                    break
                f = line.split("\t")
                if line.startswith("#") or len(f) < 9 or f[2] != "CDS":
                    continue
                lo, hi = int(f[3]), int(f[4])
                nt = Seq(seqs[f[0]][lo - 1 : hi])
                nt = nt.reverse_complement() if f[6] == "-" else nt
                attr = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
                gid = f"{g}|{attr['ID']}"
                faa.write(f">{gid}\n{str(nt.translate(table=11)).rstrip('*')}\n")
                rows.append((gid, f"{g}|{f[0]}", lo, hi, f[6]))
    pl.DataFrame(rows, schema=["gene", "contig", "start", "end", "strand"], orient="row").write_csv(
        a.out / "genes.tsv", separator="\t"
    )
    print(f"{len(rows)} CDS", file=sys.stderr)


def extract(a: argparse.Namespace) -> None:
    pairs = {PAIR.match(r).group(1) for r in pl.read_parquet(a.sample)["read"].to_list()}
    for mate, path in enumerate(a.fastq, 1):
        with gzip.open(path, "rt") as f, open(f"{a.out}.expect_{mate}.fq", "w") as out:
            while head := f.readline():
                rec = [head, f.readline(), f.readline(), f.readline()]
                p = PAIR.match(head[1:]).group(1)
                if p in pairs:
                    out.write(f"@{p}\n{rec[1]}+\n{rec[3]}")
    rows = []
    for mate, path in enumerate(a.map, 1):
        with gzip.open(path, "rt") as f:
            for line in f:
                c = line.split("\t")
                p = PAIR.match(c[0]).group(1)
                if p in pairs:
                    rows.append(
                        (p, mate, int(c[1]), float(c[2]), int(c[5]), int(c[6]), clean(c[8]))
                    )
    schema = {"pair": pl.String, "mate": pl.Int8, "protein": pl.Int64, "bits": pl.Float64}
    schema |= {"sstart": pl.Int64, "send": pl.Int64, "clean": pl.Boolean}
    pl.DataFrame(rows, schema=schema, orient="row").write_parquet(f"{a.out}.lines.parquet")
    print(f"{len(pairs)} pairs, {len(rows)} map lines", file=sys.stderr)


def place(sam: Path, gt: pl.DataFrame) -> pl.DataFrame:
    """(pair, mate, gene, p1, p2): each placed mate's gene and its codons there (1-based)."""
    idx = {}
    for (c,), d in gt.sort("start").partition_by("contig", as_dict=True).items():
        idx[c] = (d["start"].to_list(), d.rows())
    rows = []
    with open(sam) as fh:
        sam_lines = fh.readlines()
    for line in sam_lines:
        if line.startswith("@"):
            continue
        f = line.split("\t", 6)
        flag = int(f[1])
        if flag & 0x904 or int(f[4]) < MAPQ:
            continue
        rs = int(f[3])
        re_ = rs - 1 + sum(int(n) for n, op in CIGAR.findall(f[5]) if op in "MDN=X")
        starts, gl = idx.get(f[2], ([], []))  # a contig with no CDS (B. subtilis' plasmid)
        i = bisect.bisect_right(starts, re_)
        # ponytail: looks back 50 genes for one holding the mate; a gene longer than its 50
        # successors' span is missed
        for gene, _, lo, hi, strand in reversed(gl[max(0, i - 50) : i]):
            a, b = max(lo, rs), min(hi, re_)
            if b - a + 1 >= 0.5 * (re_ - rs + 1):
                if strand == "+":
                    p1, p2 = (a - lo) // 3 + 1, (b - lo) // 3 + 1
                else:
                    p1, p2 = (hi - b) // 3 + 1, (hi - a) // 3 + 1
                rows.append((f[0], 1 if flag & 64 else 2, gene, p1, p2))
                break
    return pl.DataFrame(
        rows,
        schema={
            "pair": pl.String,
            "mate": pl.Int8,
            "gene": pl.String,
            "p1": pl.Int64,
            "p2": pl.Int64,
        },
        orient="row",
    )


def expected(rg: pl.DataFrame, g: pl.DataFrame) -> pl.DataFrame:
    g = g.filter(pl.col("bits") >= pl.col("bits").max().over("gene") - TIE)
    ov = pl.min_horizontal("p2", "qe") - pl.max_horizontal("p1", "qs") + 1
    return (
        rg.join(g, on="gene")
        .filter(ov >= 0.5 * (pl.col("p2") - pl.col("p1") + 1))
        .select(
            *BY,
            "gene",
            "protein",
            e1=pl.col("ss") + pl.col("p1") - pl.col("qs"),
            e2=pl.col("ss") + pl.col("p2") - pl.col("qs"),
        )
    )


def expect(a: argparse.Namespace) -> None:
    rg = place(a.sam, pl.read_csv(a.genes, separator="\t"))
    g = pl.read_csv(
        a.gene_hits,
        separator="\t",
        has_header=False,
        new_columns=G_COLS,
        schema_overrides={"protein": pl.Int64, "bits": pl.Float64, "pident": pl.Float64},
    )
    e = expected(rg, g)
    e.write_parquet(f"{a.out}.expected.parquet")
    print(
        f"{rg.height} mates on a gene, {e.select(BY).unique().height} with an expected protein",
        file=sys.stderr,
    )


def em(lines: pl.DataFrame, n: pl.DataFrame, scale: float, iters: int = 50) -> pl.DataFrame:
    """Each mate's top posterior protein, P ~ pi * 2^(scale * bits), pi from n + 1 then
    re-estimated. ponytail: a fixed iteration count, no convergence test."""
    d = lines.group_by(*BY, "protein").agg(pl.col("bits").max())
    d = d.with_columns(like=2.0 ** (scale * (pl.col("bits") - pl.col("bits").max().over(BY))))
    pi = d.select("protein").unique().join(n, on="protein", how="left")
    pi = pi.select("protein", pi=pl.col("n").fill_null(0) + 1.0)
    for _ in range(iters):
        w = d.join(pi, on="protein").with_columns(w=pl.col("like") * pl.col("pi"))
        w = w.with_columns(w=pl.col("w") / pl.col("w").sum().over(BY))
        pi = w.group_by("protein").agg(pi=pl.col("w").sum())
    return w.sort(["w", "bits", "protein"], descending=[True, True, False]).group_by(BY).first()


def builtin(lines: pl.DataFrame, n: pl.DataFrame, scale: float) -> dict[str, pl.DataFrame]:
    c = (
        lines.filter("clean")
        .join(n, on="protein", how="left")
        .with_columns(pl.col("n").fill_null(0))
    )
    t = c.filter(pl.col("bits") >= pl.col("bits").max().over(BY) - TIE)
    w = c.filter(pl.col("bits") >= pl.col("bits").max().over(BY) - WIDE)
    by_n = ["n", "bits", "protein"], [True, True, False]
    return {
        "DIAMOND": t.sort(["bits", "protein"], descending=[True, False]).group_by(BY).first(),
        "abundance": t.sort(by_n[0], descending=by_n[1]).group_by(BY).first(),
        "abundance, 4 bits": w.sort(by_n[0], descending=by_n[1]).group_by(BY).first(),
        "EM": em(c, n, scale),
    }


def categorise(
    e: pl.DataFrame, lines: pl.DataFrame, calls: pl.DataFrame, cm: pl.DataFrame
) -> pl.DataFrame:
    """Each expected mate's category for one method's calls (pair, mate, protein)."""
    if cm.height:  # class members of an expected protein are expected, with no place to check
        widen = e.join(cm, on="protein").select(*BY, "grp").join(cm, on="grp")
        e = pl.concat(
            [
                e.select(*BY, "protein", "e1", "e2"),
                widen.select(*BY, "protein").join(e, on=[*BY, "protein"], how="anti"),
            ],
            how="diagonal",
        )
    e = e.group_by(*BY, "protein").agg(pl.col("e1").min(), pl.col("e2").max())
    c = lines.filter("clean").join(
        e.select(*BY, "protein", hit=pl.lit(True)), on=[*BY, "protein"], how="left"
    )
    c = c.with_columns(pl.col("hit").fill_null(False))
    per = c.group_by(BY).agg(
        tied=(pl.col("hit") & (pl.col("bits") >= pl.col("bits").max() - TIE)).any(),
        hit=pl.col("hit").any(),
    )
    # the call's own line: where it lands (its best line to that protein)
    cl = calls.select(*BY, "protein").join(
        lines.sort("bits", descending=True).group_by(*BY, "protein").first(),
        on=[*BY, "protein"],
        how="left",
    )
    cl = cl.join(e.with_columns(exp=pl.lit(True)), on=[*BY, "protein"], how="left")
    on = pl.min_horizontal("send", "e2") - pl.max_horizontal("sstart", "e1") + 1
    cl = cl.select(
        *BY,
        exp=pl.col("exp").fill_null(False),
        placed=pl.col("e1").is_null() | (on >= 0.5 * (pl.col("e2") - pl.col("e1") + 1)),
    )
    x = e.select(BY).unique().join(per, on=BY, how="left").join(cl, on=BY, how="left")
    cat = (
        pl.when(pl.col("exp") & pl.col("placed"))
        .then(pl.lit("right"))
        .when(pl.col("exp"))
        .then(pl.lit("wrong_place"))
        .when(pl.col("hit").is_null())
        .then(pl.lit("no_clean_line"))
        .when(pl.col("tied"))
        .then(pl.lit("tied"))
        .when(pl.col("hit"))
        .then(pl.lit("below_tie"))
        .otherwise(pl.lit("not_hit"))
    )
    return x.with_columns(cat=cat)


def score(a: argparse.Namespace) -> None:
    e = pl.read_parquet(a.expected)
    lines = pl.read_parquet(a.lines)
    classes = pl.read_parquet(a.classes) if a.classes else None
    cm = (
        class_members(classes)
        if classes is not None and classes.height
        else pl.DataFrame(schema={"grp": pl.Int64, "protein": pl.Int64})
    )
    n = abundance(a.lookup_reads, classes)
    methods = builtin(lines, n, a.em_scale)
    for spec in a.calls or []:
        name, path = spec.split("=", 1)
        methods[name] = pl.read_parquet(path).with_columns(
            pl.col("mate").cast(pl.Int8), pl.col("protein").cast(pl.Int64)
        )
    rows = []
    for name, calls in methods.items():
        x = categorise(e, lines, calls.select(*BY, "protein"), cm)
        r = {"sample": a.name, "method": name, "mates": x.height}
        r |= {k: (x["cat"] == k).mean() for k in CATS}
        r |= {
            "ceiling_tied": x["tied"].fill_null(False).mean(),
            "ceiling_hit": x["hit"].fill_null(False).mean(),
        }
        rows.append(r)
    out = pl.DataFrame(rows)
    out.write_csv(f"{a.out}.expect.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_cols=20, float_precision=3, tbl_width_chars=200):
        print(out)


def check() -> None:
    """One gene, + strand at 101..400 (protein 1..100), its expected protein 10 aligned gene 1..100
    to 11..110; protein 11 at 0.5 bit below, 12 at 3 bits below; 13 is 10's class member."""
    gt = pl.DataFrame(
        {"gene": ["G"], "contig": ["c"], "start": [101], "end": [400], "strand": ["+"]}
    )
    sam = Path(tempfile.mkdtemp()) / "check.sam"
    sam.write_text(
        "\n".join(
            [
                "p1\t65\tc\t131\t60\t60M\t*",  # mate 1: gene 31..90 nt -> codons 11..30
                "p1\t129\tc\t341\t60\t60M\t*",  # mate 2: codons 81..100
                "p2\t65\tc\t131\t5\t60M\t*",  # MAPQ 5: not placed
                "p3\t65\tc\t2000\t60\t60M\t*",  # off the gene
            ]
        )
        + "\n"
    )
    rg = place(sam, gt)
    assert rg.rows() == [("p1", 1, "G", 11, 30), ("p1", 2, "G", 81, 100)], rg.rows()
    g = pl.DataFrame(
        [
            ("G", 10, 200.0, 99.0, 1, 100, 11, 110, 100, 100, 120),
            ("G", 99, 150.0, 80.0, 1, 100, 1, 100, 100, 100, 100),
        ],
        schema=G_COLS,
        orient="row",
    )
    e = expected(rg, g)
    assert e.select(*BY, "protein", "e1", "e2").rows() == [
        ("p1", 1, 10, 21, 40),
        ("p1", 2, 10, 91, 110),
    ], e.rows()
    L = pl.DataFrame(
        [
            ("p1", 1, 10, 40.0, 21, 40, True),
            ("p1", 1, 11, 40.5, 1, 20, True),
            ("p1", 2, 10, 30.0, 1, 20, True),
            ("p1", 2, 12, 33.0, 91, 110, True),
            ("p1", 2, 13, 33.0, 91, 110, False),
        ],
        schema={
            "pair": pl.String,
            "mate": pl.Int8,
            "protein": pl.Int64,
            "bits": pl.Float64,
            "sstart": pl.Int64,
            "send": pl.Int64,
            "clean": pl.Boolean,
        },
        orient="row",
    )
    cm = pl.DataFrame({"grp": [10, 10], "protein": [10, 13]})
    n = pl.DataFrame(
        {"protein": [10, 11, 12], "n": [5, 1, 1]}, schema_overrides={"protein": pl.Int64}
    )
    m = builtin(L, n, 1.0)
    cat = {
        k: dict(categorise(e, L, v.select(*BY, "protein"), cm).select("mate", "cat").rows())
        for k, v in m.items()
    }
    # mate 1: DIAMOND takes 11 (tied with 10, not expected); abundance takes 10 at its place
    # mate 2: 10 is 3 bits below 12; 13 (10's class) only on an unclean line
    assert cat["DIAMOND"] == {1: "tied", 2: "below_tie"}, cat
    assert cat["abundance"] == {1: "right", 2: "below_tie"}, cat
    wrong = pl.DataFrame(
        {"pair": ["p1"], "mate": [2], "protein": [10]},
        schema_overrides={"mate": pl.Int8, "protein": pl.Int64},
    )
    x = categorise(e, L, wrong, cm).filter(pl.col("mate") == 2)
    assert x["cat"].to_list() == ["wrong_place"], (
        x
    )  # 10's line for mate 2 sits at 1..20, not 91..110
    member = wrong.with_columns(protein=pl.lit(13, pl.Int64))
    x = categorise(e, L, member, cm).filter(pl.col("mate") == 2)
    assert x["cat"].to_list() == ["right"], x  # a class member counts by class alone
    print("ok")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("genes")
    p.add_argument("--zip", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p = sub.add_parser("extract")
    p.add_argument("--sample", type=Path, required=True)
    p.add_argument("--fastq", type=Path, nargs=2, required=True)
    p.add_argument("--map", type=Path, nargs="+", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("expect")
    p.add_argument("--sam", type=Path, required=True)
    p.add_argument("--genes", type=Path, required=True)
    p.add_argument("--gene-hits", type=Path, required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("score")
    p.add_argument("--expected", type=Path, required=True)
    p.add_argument("--lines", type=Path, required=True)
    p.add_argument("--lookup-reads", type=Path, required=True)
    p.add_argument("--classes", type=Path)
    p.add_argument("--calls", nargs="*")
    p.add_argument("--em-scale", type=float, default=0.25)
    p.add_argument("--name", required=True)
    p.add_argument("--out", required=True)
    sub.add_parser("check")
    a = ap.parse_args()
    {
        "genes": genes,
        "extract": extract,
        "expect": expect,
        "score": score,
        "check": lambda _: check(),
    }[a.cmd](a)


if __name__ == "__main__":
    main()
