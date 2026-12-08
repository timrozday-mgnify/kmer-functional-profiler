"""The lookup's calls on Zymo mock reads against the reads' source genes, at full scale
(hpc/kfp-ablations/lookup-zymo). The slice's zymo.py, with the sample's called proteins in place
of an exhaustive search.

  zymo_lookup.py sample  --reads S_pfam_lookup.reads.parquet --alignments S_pfam_alignments.parquet
                         --n 20000 --out PREFIX            PREFIX.sample.parquet, PREFIX.reads.faa
  zymo_lookup.py pick    --sample PREFIX.sample.parquet --read-hits A.tsv --genes genes.faa
                         --ref ref.faa --out PREFIX        PREFIX.genes.faa, PREFIX.calls.faa
  zymo_lookup.py measure --sample ... --read-hits A.tsv --gene-hits B.tsv --call-hits C.tsv
                         --out PREFIX                      PREFIX.calls.parquet, PREFIX.summary.tsv
  zymo_lookup.py maphits --sample PREFIX.sample.parquet --map S_pfam_map.r1.tsv.gz [r2]
                         --ref S_pfam_map.ref.faa --out PREFIX
                         PREFIX.maphits.parquet, PREFIX.maphits.faa
  zymo_lookup.py mapmeasure --sample ... --maphits ... --read-hits A.tsv --gene-hits Bmap.tsv
                         --map-hits Cmap.tsv --call-hits C.tsv --name S --out PREFIX
                         PREFIX.map.parquet, PREFIX.map_summary.tsv
  zymo_lookup.py check   the self-check

A read is one per sequenced read: the alignment behind its best call at or over the floor, as
bundle.py profile counts reads. Its gene: the standard's genes its residues hit at >= 95% identity
over >= 95% of the residues (A, DIAMOND reads -> genes), ties at the best bit score kept. A gene's
truth: the proteins of the sample's called set (mapref.py ref) its whole protein scores best
against (B, genes -> ref). So a protein no read of the sample was called to cannot be truth: a
gene whose true cluster was never called is scored against the next best, which flatters the
lookup, if at all, only for genes no read found.

measure, per read with a gene:
  right         the call is among a gene's best proteins
  right_any     one of the lookup's candidates (bundle.py's `proteins`) is
  ambiguous     the lookup gave more than one candidate
  ratio         the gene's bit score against the call over its best (C, genes -> the calls)
  cluster_like  the call and a gene at >= 90% identity over >= 80% of both: they would share an
                MGnify90 cluster, or near enough

The map (the raw-reads pipeline's PFAM_MAP, kap map: DIAMOND blastx of every mate against the
sample's map reference) on the same sampled reads: each mate of a sampled read's pair (pair: the
read's first word less /1, /2, _1 or _2, as mapref.py) by its best hit, the hits within TIE bits of
it as its candidates. Its truth: the gene's best proteins in the map's own reference (Bmap, genes ->
S_pfam_map.ref.faa, which holds the lookup's candidates and their groups' members), so a member as
good as the called representative is not marked wrong. mapmeasure scores each mate (a mate with no
hit is wrong: mapped says how many had one; right_mapped is right among those) and the lookup's own
calls against that same truth, so the two read side by side.
"""

import argparse
import gzip
import re
import sys
from pathlib import Path

import polars as pl

A_COLS = ["qid", "gene", "pident", "length", "qstart", "qend", "qlen", "bits"]
B_COLS = [
    "gene",
    "protein",
    "pident",
    "length",
    "qstart",
    "qend",
    "qlen",
    "sstart",
    "send",
    "slen",
    "bits",
]
SIM_BINS = [0.7, 0.9, 0.99999]
PAIR = re.compile(r"^(\S*?)(?:/[12]|_[12])?(?:\s|$)")  # mapref.PAIR: a read's pair id
WIDE = 4.0  # bits: the wider window an abundance tie-break picks from (zymo_expect.py's bench)
TIE = 1.0  # bits: a mate's hits this close to its best are its candidates (mapref.TIE)
SIM_LABELS = ["<.7", ".7-.9", ".9-1", "1"]


def best_calls(reads: Path, floor: float) -> pl.DataFrame:
    """Each read's best call at or over the floor, with its alignment's qid (its row)."""
    return (
        pl.scan_parquet(reads)
        .filter(pl.col("protein").is_not_null() & (pl.col("similarity") >= floor))
        .sort("score", "qid", descending=[True, False])
        .unique("read", keep="first")
        .with_columns(protein=pl.col("protein").str.slice(4).cast(pl.Int64))
        .collect()
    )


def sample(a: argparse.Namespace) -> None:
    c = best_calls(a.reads, a.floor)
    s = c.sample(min(a.n, c.height), seed=a.seed).sort("qid")
    res = (
        pl.scan_parquet(a.alignments)
        .select("residues")
        .with_row_index("qid")
        .filter(pl.col("qid").is_in(s["qid"].implode()))
        .collect()
    )
    s = s.join(res, on="qid")
    s.write_parquet(f"{a.out}.sample.parquet")
    with open(f"{a.out}.reads.faa", "w") as f:
        for q, r in s.select("qid", "residues").iter_rows():
            f.write(f">{q}\n{r}\n")
    print(f"{s.height} of {c.height} called reads", file=sys.stderr)


def tsv(path: Path, cols: list[str]) -> pl.DataFrame:
    return pl.read_csv(
        path,
        separator="\t",
        has_header=False,
        new_columns=cols,
        raise_if_empty=False,
        # floats named: DIAMOND writes 200 and 90.9 alike; inference from the first rows saw ints
        schema_overrides={
            cols[0]: pl.String,
            cols[1]: pl.String,
            "pident": pl.Float64,
            "bits": pl.Float64,
        },
    )


def read_genes(a_tsv: Path) -> pl.DataFrame:
    """qid -> genes: >= 95% identity over >= 95% of its residues, ties at the best score. Streamed:
    a sample's DIAMOND lines run to 100M."""
    a = pl.scan_csv(
        a_tsv,
        separator="\t",
        has_header=False,
        new_columns=A_COLS,
        raise_if_empty=False,
        schema_overrides={"qid": pl.UInt32, "gene": pl.String},
    ).filter(
        (pl.col("pident") >= 95)
        & ((pl.col("qend") - pl.col("qstart") + 1) >= 0.95 * pl.col("qlen"))
    )
    best = a.group_by("qid").agg(top=pl.col("bits").max())
    return (
        a.join(best, on="qid")
        .filter(pl.col("bits") == pl.col("top"))
        .select("qid", "gene")
        .unique()
        .collect(engine="streaming")
    )


def fasta(path: Path, keep: set[str]):
    name, seq = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name in keep:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name in keep:
        yield name, "".join(seq)


def pick(a: argparse.Namespace) -> None:
    s = pl.read_parquet(a.sample)
    g = set(read_genes(a.read_hits)["gene"].to_list())
    calls = set(s["protein"].cast(pl.String).to_list())
    for path, keep, out in ((a.genes, g, "genes"), (a.ref, calls, "calls")):
        n = 0
        with open(f"{a.out}.{out}.faa", "w") as f:
            for name, seq in fasta(path, keep):
                f.write(f">{name}\n{seq}\n")
                n += 1
        print(f"{out}: {n} of {len(keep)}", file=sys.stderr)


def score(s: pl.DataFrame, rg: pl.DataFrame, b: pl.DataFrame, c: pl.DataFrame) -> pl.DataFrame:
    """Per sampled read: gene found, gene in the called set, right, ratio, cluster_like."""
    best = b.filter(pl.col("bits") == pl.col("bits").max().over("gene"))
    best_bits = best.group_by("gene").agg(best_bits=pl.col("bits").first())
    right = (
        rg.join(s.select("qid", "protein"), on="qid")
        .join(best.select("gene", "protein"), on=["gene", "protein"], how="semi")
        .select("qid")
        .unique()
        .with_columns(right=pl.lit(True))
    )
    # the lookup's candidates (bundle.py's `proteins`): right_any if the truth is among them
    if "proteins" in s.columns:
        cand = (
            s.select("qid", protein="proteins")
            .explode("protein", empty_as_null=True)
            .drop_nulls()
            .with_columns(pl.col("protein").str.slice(4).cast(pl.Int64).cast(pl.String))
        )
        right_any = (
            rg.join(cand, on="qid")
            .join(best.select("gene", "protein"), on=["gene", "protein"], how="semi")
            .select("qid")
            .unique()
            .with_columns(right_any=pl.lit(True))
        )
        ambiguous = pl.col("proteins").list.len().fill_null(0) > 1
    else:
        right_any = right.rename({"right": "right_any"})
        ambiguous = pl.lit(False)
    pair = (
        c.with_columns(
            qcov=(pl.col("qend") - pl.col("qstart") + 1) / pl.col("qlen"),
            scov=(pl.col("send") - pl.col("sstart") + 1) / pl.col("slen"),
        )
        .sort("bits", descending=True)
        .unique(["gene", "protein"], keep="first")
    )
    per = (
        rg.join(s.select("qid", "protein"), on="qid")
        .join(best_bits, on="gene", how="left")
        .join(pair, on=["gene", "protein"], how="left")
        .with_columns(
            ratio=pl.min_horizontal(pl.col("bits").fill_null(0) / pl.col("best_bits"), pl.lit(1.0)),
            cluster_like=(
                (pl.col("pident") >= 90) & (pl.col("qcov") >= 0.8) & (pl.col("scov") >= 0.8)
            ).fill_null(False),
        )
        .group_by("qid")
        .agg(
            genes=pl.col("gene").n_unique(),
            gene=pl.col("gene").sort().first(),
            in_ref=pl.col("best_bits").is_not_null().any(),
            ratio=pl.col("ratio").max(),
            cluster_like=pl.col("cluster_like").any(),
        )
    )
    return (
        s.drop("residues")
        .join(per, on="qid", how="left")
        .join(right, on="qid", how="left")
        .join(right_any, on="qid", how="left")
        .with_columns(
            has_gene=pl.col("genes").is_not_null(),
            right_any=pl.col("right_any").fill_null(False),
            ambiguous=ambiguous,
            in_ref=pl.col("in_ref").fill_null(False),
            right=pl.col("right").fill_null(False),
            cluster_like=pl.col("cluster_like").fill_null(False),
            sim_bin=pl.col("similarity").cut(SIM_BINS, labels=SIM_LABELS, left_closed=True),
            tied=pl.when(pl.col("ties") > 1).then(pl.lit("tied")).otherwise(pl.lit("unique")),
        )
    )


def summarise(x: pl.DataFrame, by: list[str]) -> pl.DataFrame:
    g = x.filter("in_ref")
    head = x.group_by(by).agg(
        reads=pl.len(),
        has_gene=pl.col("has_gene").mean(),
        in_ref=pl.col("in_ref").sum(),
        mapped=pl.col("protein").is_not_null().mean(),
    )
    tail = g.group_by(by).agg(
        right=pl.col("right").mean(),
        right_mapped=pl.col("right").filter(pl.col("protein").is_not_null()).mean(),
        right_any=pl.col("right_any").mean(),
        ambiguous=pl.col("ambiguous").mean(),
        cluster_like=pl.col("cluster_like").mean(),
        ratio_ge95=(pl.col("ratio") >= 0.95).mean(),
        ratio_median=pl.col("ratio").median(),
    )
    return head.join(tail, on=by, how="left")


def measure(a: argparse.Namespace) -> None:
    s = pl.read_parquet(a.sample).with_columns(pl.col("protein").cast(pl.String))  # DIAMOND's ids
    x = score(s, read_genes(a.read_hits), tsv(a.gene_hits, B_COLS), tsv(a.call_hits, B_COLS))
    x = x.with_columns(pl.col("sim_bin").cast(pl.String))
    x.write_parquet(f"{a.out}.calls.parquet")
    parts = [
        summarise(x.with_columns(slice=pl.lit("all")), ["slice"]),
        summarise(x.rename({"tied": "slice"}), ["slice"]),
        summarise(x.with_columns(slice="similarity " + pl.col("sim_bin")), ["slice"]),
    ]
    out = (
        pl.concat(parts).with_columns(sample=pl.lit(a.name)).select("sample", pl.exclude("sample"))
    )
    out.write_csv(f"{a.out}.summary.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_rows=20, tbl_cols=20):
        print(out)


def clean(btop: str) -> bool:
    """A DIAMOND line's alignment has no frameshift and no stop codon of the read facing an X of
    the protein. On ERR2984773's sampled mates (2026-12-08), against a genome-window truth, a
    mate's best line with a stop facing X only (5.6% of mates) was right 17% of the time, one
    with a frameshift (2%) 27%, against 61% for lines without a stop: a wrong frame or non-coding
    read aligned across a protein's X residues. A stop facing a real residue (2.5%) was right
    56%, a sequencing error or a nonsense variant the pileup should see, so it stays; so does a
    gene's own stop codon, past the protein's last residue and outside the alignment."""
    pairs = re.sub(r"\d+", "", btop)  # btop: match counts, then (read, protein) residue pairs
    if "/" in pairs or "\\" in pairs:
        return False
    return ("*", "X") not in zip(pairs[::2], pairs[1::2], strict=True)


def map_hits(s: pl.DataFrame, paths: list[Path]) -> pl.DataFrame:
    """Each sampled read's mates in the map's DIAMOND lines (qseqid sseqid bitscore ... pident ...,
    kfp-pileup call's columns): per qid and mate, the best hit, its identity, and every hit within
    TIE bits of it. Streamed: a sample's map runs to hundreds of millions of lines, of which only
    the sampled pairs' are kept. A mate with no hit has no row. protein_clean and proteins_clean:
    the same among the mate's clean lines only (clean()), null where it has none;
    proteins_clean_w4: its clean lines within WIDE bits of their best."""
    keep: dict[str, list[int]] = {}
    for q, r in s.select("qid", "read").iter_rows():
        keep.setdefault(PAIR.match(r).group(1), []).append(q)
    rows = []
    for mate, path in enumerate(paths, 1):
        with gzip.open(path, "rt") as f:
            for line in f:
                c = line.split("\t")
                for q in keep.get(PAIR.match(c[0]).group(1), ()):
                    rows.append((q, mate, c[1], float(c[2]), float(c[9]), clean(c[8])))
    d = pl.DataFrame(
        rows,
        schema={
            "qid": pl.UInt32,
            "mate": pl.Int8,
            "hit": pl.String,
            "bits": pl.Float64,
            "pident": pl.Float64,
            "clean": pl.Boolean,
        },
        orient="row",
    )
    by = ["qid", "mate"]

    def best(x: pl.DataFrame, sfx: str = "", window: float = TIE) -> pl.DataFrame:
        return (
            x.filter(pl.col("bits") >= pl.col("bits").max().over(by) - window)
            .sort("bits", "hit", descending=[True, False])
            .group_by(by, maintain_order=True)
            .agg(
                pl.col("hit").first().alias(f"protein{sfx}"),
                (pl.col("pident").first() / 100).alias(f"similarity{sfx}"),
                pl.col("hit").unique().sort().alias(f"proteins{sfx}"),
            )
        )

    out = best(d).with_columns(ties=pl.col("proteins").list.len())
    c = best(d.filter("clean"), "_clean").drop("similarity_clean")
    w = best(d.filter("clean"), "_clean_w4", WIDE).select(*by, "proteins_clean_w4")
    return out.join(c, on=by, how="left").join(w, on=by, how="left")


def maphits(a: argparse.Namespace) -> None:
    s = pl.read_parquet(a.sample)
    h = map_hits(s, a.map)
    h.write_parquet(f"{a.out}.maphits.parquet")
    keep = set(
        pl.concat([h["proteins"], h["proteins_clean"], h["proteins_clean_w4"]])
        .explode(empty_as_null=True)
        .drop_nulls()
        .to_list()
    )
    n = 0
    with open(f"{a.out}.maphits.faa", "w") as f:
        for name, seq in fasta(a.ref, keep):
            f.write(f">{name}\n{seq}\n")
            n += 1
    mates = h.select("qid", "mate").unique().height
    print(
        f"{mates} of {s.height * len(a.map)} mates hit; {n} of {len(keep)} proteins",
        file=sys.stderr,
    )


def map_rows(s: pl.DataFrame, h: pl.DataFrame, mate: int) -> pl.DataFrame:
    """The sampled reads as score() takes them, a call being this mate's best map hit (null: none),
    its candidates the hits within TIE, as MGYP ids (score() takes bundle.py's `proteins`)."""
    return (
        s.select("qid", "read", "residues")
        .join(h.filter(pl.col("mate") == mate).drop("mate"), on="qid", how="left")
        .with_columns(
            pl.col("proteins").list.eval(pl.lit("MGYP") + pl.element().str.zfill(12)),
        )
    )


def mapmeasure(a: argparse.Namespace) -> None:
    s = pl.read_parquet(a.sample).with_columns(pl.col("protein").cast(pl.String))
    h = pl.read_parquet(a.maphits)
    rg, bmap = read_genes(a.read_hits), tsv(a.gene_hits, B_COLS)
    parts = {"lookup": score(s, rg, bmap, tsv(a.call_hits, B_COLS))}
    cmap = tsv(a.map_hits, B_COLS)
    for m in sorted(h["mate"].unique().to_list()) or [1]:
        parts[f"map mate {m}"] = score(map_rows(s, h, m), rg, bmap, cmap)
    x = pl.concat(
        [p.select(*KEEP).with_columns(method=pl.lit(k)) for k, p in parts.items()],
        how="vertical_relaxed",
    ).with_columns(pl.col("sim_bin").cast(pl.String))
    x.write_parquet(f"{a.out}.map.parquet")
    out = pl.concat(
        [
            summarise(x, ["method"]).with_columns(slice=pl.lit("all")),
            summarise(x, ["method", "tied"]).rename({"tied": "slice"}),
        ],
        how="diagonal",
    )
    out = (
        out.with_columns(sample=pl.lit(a.name))
        .select("sample", "method", "slice", pl.exclude("sample", "method", "slice"))
        .sort("method", "slice")
    )
    out.write_csv(f"{a.out}.map_summary.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_rows=20, tbl_cols=20):
        print(out)


# what mapmeasure keeps of score()'s rows, the lookup's and the map's alike
KEEP = [
    "qid",
    "read",
    "protein",
    "similarity",
    "ties",
    "has_gene",
    "in_ref",
    "gene",
    "genes",
    "right",
    "right_any",
    "ambiguous",
    "ratio",
    "cluster_like",
    "sim_bin",
    "tied",
]


def check() -> None:
    """Three reads: one right, one wrong but in the cluster, one with no gene."""
    s = pl.DataFrame(
        {
            "qid": [0, 1, 2],
            "read": ["r0", "r1", "r2"],
            "similarity": [1.0, 0.95, 0.8],
            "ties": [1, 3, 1],
            "protein": [10, 11, 12],
            "residues": ["A", "B", "C"],
        },
        schema_overrides={"qid": pl.UInt32},
    )
    rg = pl.DataFrame({"qid": [0, 1], "gene": ["g", "g"]}, schema_overrides={"qid": pl.UInt32})
    b = pl.DataFrame(
        [
            ("g", "10", 99, 100, 1, 100, 100, 1, 100, 100, 200.0),
            ("g", "11", 95, 100, 1, 100, 100, 1, 100, 100, 180.0),
        ],
        schema=B_COLS,
        orient="row",
    )
    s = s.with_columns(
        proteins=pl.Series([["MGYP000000000010"], ["MGYP000000000011", "MGYP000000000010"], None])
    )
    x = score(s.with_columns(pl.col("protein").cast(pl.String)), rg, b, b).sort("qid")
    assert x["right_any"].to_list() == [True, True, False]
    assert x["ambiguous"].to_list() == [False, True, False]
    assert x["has_gene"].to_list() == [True, True, False]
    assert x["right"].to_list() == [True, False, False]
    assert x["cluster_like"].to_list() == [True, True, False]
    assert abs(x["ratio"][1] - 0.9) < 1e-9 and x["ratio"][0] == 1.0
    assert x["tied"].to_list() == ["unique", "tied", "unique"]

    # the map: r0's pair (merged read r0; mates r0/1, r0/2) hits the truth with mate 1 and, tied
    # with it, protein 11 too; mate 2 only 11. r1's mates have no hit. Lines of unsampled reads
    # (r9) are left out.
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        paths = []
        for m, lines in (
            (
                1,
                [
                    ("r0/1", "10", 60.0, 99.0),
                    ("r0/1", "11", 59.5, 97.0),
                    ("r9/1", "10", 80.0, 99.0),
                ],
            ),
            (2, [("r0/2", "11", 50.0, 95.0), ("r0/2", "12", 40.0, 80.0)]),
        ):
            p = Path(d) / f"r{m}.tsv.gz"
            with gzip.open(p, "wt") as f:
                for q, h, bits, pid in lines:
                    # r0/1's line to 10 reads a stop codon: not clean, so its clean best is 11
                    bt = "5*X24" if (q, h) == ("r0/1", "10") else "30"
                    f.write(f"{q}\t{h}\t{bits}\t1\t30\t1\t30\t1\t{bt}\t{pid}\t30\n")
            paths.append(p)
        h = map_hits(s, paths).sort("qid", "mate")
    assert h.select("qid", "mate", "protein", "ties").rows() == [
        (0, 1, "10", 2),
        (0, 2, "11", 1),
    ], h
    assert h["proteins"][0].to_list() == ["10", "11"] and abs(h["similarity"][0] - 0.99) < 1e-9
    assert h["protein_clean"].to_list() == ["11", "11"], h
    assert h["proteins_clean"][0].to_list() == ["11"], h
    assert h["proteins_clean_w4"][1].to_list() == ["11"], h  # 12 is 10 bits below
    assert clean("12A-3") and clean("4\\-7") is False and clean("2/A9") is False
    assert clean("7*X2") is False and clean("7X*2")  # a stop in the protein is not the read's
    assert clean("7*Y2") and clean("3*Y4*X1") is False  # only a stop facing X counts
    m1 = score(map_rows(s, h, 1), rg, b, b).sort("qid")
    assert m1["right"].to_list() == [True, False, False]  # r1's mate 1 has no hit: wrong
    assert m1["right_any"].to_list() == [True, False, False]
    assert m1["ambiguous"].to_list() == [True, False, False]
    m2 = score(map_rows(s, h, 2), rg, b, b).sort("qid")
    assert m2["right"].to_list() == [False, False, False] and m2["cluster_like"][0]
    assert abs(m2["ratio"][0] - 0.9) < 1e-9
    t = summarise(m1.with_columns(slice=pl.lit("all")), ["slice"])
    assert t["mapped"][0] == 1 / 3 and t["right"][0] == 0.5 and t["right_mapped"][0] == 1.0, t
    print("ok")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    sp = sub.add_parser("sample")
    sp.add_argument("--reads", type=Path, required=True)
    sp.add_argument("--alignments", type=Path, required=True)
    sp.add_argument("--n", type=int, default=20000)
    sp.add_argument("--seed", type=int, default=0)
    sp.add_argument("--floor", type=float, default=0.4)
    sp.add_argument("--out", required=True)
    pk = sub.add_parser("pick")
    pk.add_argument("--sample", type=Path, required=True)
    pk.add_argument("--read-hits", type=Path, required=True)
    pk.add_argument("--genes", type=Path, required=True)
    pk.add_argument("--ref", type=Path, required=True)
    pk.add_argument("--out", required=True)
    m = sub.add_parser("measure")
    m.add_argument("--sample", type=Path, required=True)
    m.add_argument("--read-hits", type=Path, required=True)
    m.add_argument("--gene-hits", type=Path, required=True)
    m.add_argument("--call-hits", type=Path, required=True)
    m.add_argument("--name", required=True)
    m.add_argument("--out", required=True)
    mh = sub.add_parser("maphits")
    mh.add_argument("--sample", type=Path, required=True)
    mh.add_argument("--map", type=Path, nargs="+", required=True)
    mh.add_argument("--ref", type=Path, required=True)
    mh.add_argument("--out", required=True)
    mm = sub.add_parser("mapmeasure")
    mm.add_argument("--sample", type=Path, required=True)
    mm.add_argument("--maphits", type=Path, required=True)
    mm.add_argument("--read-hits", type=Path, required=True)
    mm.add_argument("--gene-hits", type=Path, required=True)
    mm.add_argument("--map-hits", type=Path, required=True)
    mm.add_argument("--call-hits", type=Path, required=True)
    mm.add_argument("--name", required=True)
    mm.add_argument("--out", required=True)
    sub.add_parser("check")
    a = p.parse_args()
    {
        "sample": sample,
        "pick": pick,
        "measure": measure,
        "maphits": maphits,
        "mapmeasure": mapmeasure,
        "check": lambda _: check(),
    }[a.cmd](a)


if __name__ == "__main__":
    main()
