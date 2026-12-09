"""Column-level truth for kap map's alignments on the Zymo bench (zymo_expect.py's): for each
aligned codon of a mate's line, the reference column and residue the genome says it should have,
held to DIAMOND's (what a pileup inherits).

  zymo_columns.py run --sam X.sam --genes DIR/genes.tsv --faa DIR/genes.faa --ref ref.faa
                      --map r1.tsv.gz r2.tsv.gz --expected PREFIX.expected.parquet
                      --calls PREFIX.gather.parquet --out PREFIX
        PREFIX.columns.parquet (one row per aligned codon) and PREFIX.columns.tsv (the summary)
  zymo_columns.py check

A mate's codon c (its middle base, through the SAM CIGAR) lies in its gene (zymo_expect.place's)
at gene residue g; a local BLOSUM62 alignment of the gene to the line's protein takes g to its
true column t (none where the gene's residue is inserted). Lines: "call", the gather's pick (its
best clean line on the called protein), and "expected", the mate's best clean line on an expected
protein (alignment error alone, the protein right). Per codon:
  placed     DIAMOND's column == t; off: another column; no_truth: t undefined (middle base
             clipped or inserted, outside the gene or the gene-protein alignment)
  read_gene  the read's residue == the gene's at g (else a sequencing error, or a strain change
             in the sample)
  gene_ref   the gene's residue == the protein's at t (else a true difference from the
             reference: what a pileup should call)
  read_ref   the read's residue == the protein's at DIAMOND's column (else variant evidence in
             a pileup; with gene_ref true or placement off, false evidence)
"""

import argparse
import gzip
import re
import sys
from pathlib import Path

import polars as pl
from Bio import Align
from Bio.Align import substitution_matrices

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zymo_expect import MAPQ, place  # noqa: E402
from zymo_lookup import clean  # noqa: E402

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
BTOP = re.compile(r"(\d+)|(..)")
MAP_COLS = ["pair", "protein", "bits", "qstart", "qend", "sstart", "send", "qframe", "btop"]
NEAR = 3  # columns: a codon this close to a gap in DIAMOND's alignment is "near_gap"
MIN_GENE_IDENT = 0.3  # gene-protein alignments less identical give no truth (not homologous)


def aligner() -> Align.PairwiseAligner:
    a = Align.PairwiseAligner(mode="local", open_gap_score=-11, extend_gap_score=-1)
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    return a


def gene_cols(al: Align.PairwiseAligner, gene: str, prot: str) -> dict[int, int] | None:
    """Gene residue (0-based) -> protein column (1-based), from the best local alignment;
    None when it is less identical than MIN_GENE_IDENT over its aligned pairs."""
    best = al.align(gene, prot)[0]
    m, same = {}, 0
    for (g0, g1), (p0, _) in zip(*best.aligned, strict=True):
        for i in range(g1 - g0):
            m[g0 + i] = p0 + i + 1
            same += gene[g0 + i] == prot[p0 + i]
    return m if m and same / len(m) >= MIN_GENE_IDENT else None


def read_to_genome(pos: int, cigar: str, length: int, reverse: bool) -> dict[int, int]:
    """Original-read base (0-based) -> genome base (1-based), aligned bases only."""
    m, g, s = {}, pos, 0
    for num, op in CIGAR.findall(cigar):
        n = int(num)
        if op in "M=X":
            for i in range(n):
                m[length - 1 - (s + i) if reverse else s + i] = g + i
            g, s = g + n, s + n
        elif op in "IS":
            s += n
        elif op in "DN":
            g += n
    return m


def walk(qstart: int, qframe: int, sstart: int, btop: str, ref: str):
    """(codon index, its middle base on the read 0-based, column, read residue, gap distance)
    of each aligned codon of a DIAMOND blastx line (clean: no frameshift)."""
    out, gaps, k, col = [], [], 0, sstart
    for num, pair in BTOP.findall(btop):
        if num:
            for _ in range(int(num)):
                out.append((k, col, ref[col - 1]))
                k, col = k + 1, col + 1
        elif pair[0] == "-":  # a reference residue the read lacks
            gaps.append(col)
            col += 1
        elif pair[1] == "-":  # a read residue with no column
            gaps.append(col)
            k += 1
        else:
            out.append((k, col, pair[0]))
            k, col = k + 1, col + 1
    sign = 1 if qframe > 0 else -1
    rows = []
    for k, col, res in out:
        mid = qstart - 1 + sign * (3 * k + 1)
        near = min((abs(col - g) for g in gaps), default=10**6)
        rows.append((k, mid, col, res, near))
    return rows


def read_fasta(path: Path, want: set[str]) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name in want:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif name in want:
                buf.append(line.strip())
    if name in want:
        seqs[name] = "".join(buf)
    return seqs


def sam_records(sam: Path) -> dict[tuple[str, int], tuple[int, str, int, bool]]:
    recs = {}
    with open(sam) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.split("\t", 10)
            flag = int(f[1])
            if flag & 0x904 or int(f[4]) < MAPQ:
                continue
            recs[(f[0], 1 if flag & 64 else 2)] = (int(f[3]), f[5], len(f[9]), bool(flag & 16))
    return recs


def map_lines(paths: list[Path], pairs: set[str]) -> pl.DataFrame:
    rows = []
    for mate, path in enumerate(paths, 1):
        with gzip.open(path, "rt") as f:
            for line in f:
                c = line.split("\t")
                if c[0] in pairs and clean(c[8]):
                    rows.append((c[0], int(c[1]), float(c[2]), *map(int, c[3:8]), c[8], mate))
    schema = dict(
        zip(MAP_COLS, [pl.String, pl.Int64, pl.Float64, *[pl.Int64] * 5, pl.String], strict=True)
    )
    return pl.DataFrame(rows, schema=schema | {"mate": pl.Int8}, orient="row")


def picks(lines: pl.DataFrame, calls: pl.DataFrame, exp: pl.DataFrame) -> pl.DataFrame:
    """Per mate its "call" line and its "expected" line (the best bits, then lowest id)."""
    best = pl.col("bits").rank("ordinal", descending=True).over("pair", "mate") == 1
    srt = lines.sort("bits", "protein", descending=[True, False])
    call = srt.join(calls, on=["pair", "mate", "protein"]).filter(best)
    ex = srt.join(exp.select("pair", "mate", "protein").unique(), on=["pair", "mate", "protein"])
    return pl.concat([call.with_columns(line=pl.lit("call")), ex.filter(best).with_columns(
        line=pl.lit("expected"))])  # fmt: skip


def columns(picked, recs, genes, gene_seq, ref_seq, expected_set) -> pl.DataFrame:
    al, cache, rows = aligner(), {}, []
    for r in picked.iter_rows(named=True):
        key = (r["pair"], r["mate"])
        if key not in recs or key not in genes:
            continue
        gene, lo, hi, strand = genes[key]
        prot = ref_seq[str(r["protein"])]
        if (gene, r["protein"]) not in cache:
            cache[(gene, r["protein"])] = gene_cols(al, gene_seq[gene], prot)
        gmap = cache[(gene, r["protein"])]
        rg = read_to_genome(*recs[key])
        is_exp = (r["pair"], r["mate"], r["protein"]) in expected_set
        for k, mid, col, res, near in walk(r["qstart"], r["qframe"], r["sstart"], r["btop"], prot):
            g = rg.get(mid)
            gi = None
            if g is not None and lo <= g <= hi:
                gi = (g - lo) // 3 if strand == "+" else (hi - g) // 3
            gres = gene_seq[gene][gi] if gi is not None and gi < len(gene_seq[gene]) else None
            t = gmap.get(gi) if gmap and gres is not None else None
            rows.append((
                r["pair"], r["mate"], r["line"], r["protein"], is_exp, r["bits"], k, col, t,
                res, gres, prot[t - 1] if t else None, prot[col - 1], near,
            ))  # fmt: skip
    schema = ["pair", "mate", "line", "protein", "expected", "bits", "codon", "col", "true_col",
              "read_res", "gene_res", "true_ref_res", "ref_res", "near_gap"]  # fmt: skip
    return pl.DataFrame(rows, schema=schema, orient="row", infer_schema_length=None)


def summary(c: pl.DataFrame) -> pl.DataFrame:
    c = c.with_columns(
        status=pl.when(pl.col("true_col").is_null())
        .then(pl.lit("no_truth"))
        .when(pl.col("true_col") == pl.col("col"))
        .then(pl.lit("placed"))
        .otherwise(pl.lit("off")),
        gap=pl.when(pl.col("near_gap") <= NEAR).then(pl.lit("near_gap")).otherwise(pl.lit("far")),
    )
    t = c.filter(pl.col("status") != "no_truth")
    placed = pl.col("status") == "placed"
    agg = [
        pl.len().alias("codons"),
        placed.mean().alias("placed"),
        (pl.col("read_res") != pl.col("gene_res")).filter(placed).mean().alias("read_ne_gene"),
        (pl.col("gene_res") != pl.col("true_ref_res")).filter(placed).mean().alias("gene_ne_ref"),
        (pl.col("read_res") != pl.col("ref_res")).mean().alias("read_ne_ref"),
        # variant evidence a pileup would see that the strain does not carry
        (
            (pl.col("read_res") != pl.col("ref_res"))
            & ((pl.col("gene_res") != pl.col("read_res")) | ~placed)
        )
        .mean()
        .alias("false_evidence"),  # fmt: skip
        (
            (pl.col("gene_res") != pl.col("true_ref_res"))
            & placed
            & (pl.col("read_res") == pl.col("gene_res"))
        )
        .mean()
        .alias("true_evidence"),  # fmt: skip
    ]
    nt = c.group_by("line", "expected").agg(
        (pl.col("status") == "no_truth").mean().alias("no_truth")
    )
    parts = [
        t.group_by("line", "expected").agg(*agg).with_columns(split=pl.lit("all")),
        t.group_by("line", "expected", "gap").agg(*agg).rename({"gap": "split"}),
        t.with_columns(
            split=pl.when(pl.col("bits") < 60).then(pl.lit("bits<60"))
            .when(pl.col("bits") < 90).then(pl.lit("bits60-90")).otherwise(pl.lit("bits>=90"))
        ).group_by("line", "expected", "split").agg(*agg),
    ]  # fmt: skip
    return (
        pl.concat(parts, how="diagonal")
        .join(nt, on=["line", "expected"])
        .sort("line", "expected", "split", descending=[False, True, False])
        .select(
            "line",
            "expected",
            "split",
            "codons",
            "no_truth",
            pl.exclude("line", "expected", "split", "codons", "no_truth").round(4),
        )  # fmt: skip
    )


def run(a: argparse.Namespace) -> None:
    gt = pl.read_csv(a.genes, separator="\t")
    pl_place = place(a.sam, gt).unique(["pair", "mate"])
    coords = {r[0]: r[2:] for r in gt.rows()}
    genes = {(p, m): (g, *coords[g]) for p, m, g, _, _ in pl_place.rows()}
    recs = sam_records(a.sam)
    exp = pl.read_parquet(a.expected)
    calls = pl.read_parquet(a.calls).select("pair", "mate", "protein")
    lines = map_lines(a.map, {p for p, _ in genes})
    picked = picks(lines, calls, exp)
    gene_seq = read_fasta(a.faa, {g for g, *_ in genes.values()})
    ref_seq = read_fasta(a.ref, {str(p) for p in picked["protein"].unique()})
    expected_set = set(exp.select("pair", "mate", "protein").rows())
    c = columns(picked, recs, genes, gene_seq, ref_seq, expected_set)
    c.write_parquet(f"{a.out}.columns.parquet")
    s = summary(c)
    s.write_csv(f"{a.out}.columns.tsv", separator="\t")
    with pl.Config(tbl_rows=-1, tbl_cols=-1, tbl_width_chars=200):
        print(s)


def check() -> None:
    # + strand from read base 1 and column 2: an inserted read residue, then a deleted column
    rows = walk(1, 1, 2, "1A-1", "MKAWG")
    assert [(k, mid, col, res) for k, mid, col, res, _ in rows] == [(0, 1, 2, "K"), (2, 7, 3, "A")]
    rows = walk(1, 1, 2, "1-A1", "MKAWG")
    assert [(k, mid, col, res) for k, mid, col, res, _ in rows] == [(0, 1, 2, "K"), (1, 4, 4, "W")]
    rows = walk(9, -1, 1, "2", "MK")  # frame -: codons from base 9 down
    assert [mid for _, mid, *_ in rows] == [7, 4]
    assert read_to_genome(100, "2S3M1I2M", 8, False) == {2: 100, 3: 101, 4: 102, 6: 103, 7: 104}
    assert read_to_genome(100, "4M", 4, True) == {3: 100, 2: 101, 1: 102, 0: 103}
    m = gene_cols(aligner(), "WMKVLAACHERTYIPW", "WMKVLAAGCHERTYIPW")
    assert m is not None and m[0] == 1 and m[7] == 9 and m[15] == 17, m
    print("ok")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    for name in ("sam", "genes", "faa", "ref", "expected", "calls"):
        r.add_argument(f"--{name}", type=Path, required=True)
    r.add_argument("--map", type=Path, nargs=2, required=True)
    r.add_argument("--out", required=True)
    sub.add_parser("check")
    a = p.parse_args()
    run(a) if a.cmd == "run" else check()


if __name__ == "__main__":
    main()
