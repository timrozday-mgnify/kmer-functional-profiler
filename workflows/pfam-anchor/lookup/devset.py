"""A development set of the lookup, small enough for the laptop (hpc/kfp-ablations/lookup-devset).

devset.py pick --bundle-families families.tsv --truth T.domains.parquet... --alignments A.parquet...
               --budget-gb 20 --max-family-gb 2 --out PREFIX
      PREFIX.txt (the families kept) and PREFIX.tsv (every family the truth or the reads touch:
      bytes, reads, truth, kept). The truth's families first, then the others by reads, a
      family over --max-family-gb skipped, until --budget-gb of rows.
devset.py alignments --alignments S_pfam_alignments.parquet [--reads S_pfam_lookup.reads.parquet]
               --families F.txt --out PREFIX
      PREFIX.alignments.parquet: the sample's alignments of those families, sorted by family
      as bundle.py profile numbers them, so its qid is the row; orig_qid is the full run's qid.
      PREFIX.residues.faa: every row's residues, named by qid, for DIAMOND to the genes.
      PREFIX.baseline.reads.parquet: the full run's calls on those rows, by the new qid.
devset.py check
"""

import argparse
import sys
from pathlib import Path

import polars as pl

acc = lambda c: pl.col(c).str.slice(2, 5).cast(pl.UInt32)  # noqa: E731


def choose(t: pl.DataFrame, budget: float, cap: float) -> pl.DataFrame:
    """t: acc, bytes, reads, truth -> with kept, in the order taken."""
    t = t.sort(["truth", "reads", "acc"], descending=[True, True, False])
    kept, total = [], 0
    for b in t["bytes"]:
        k = b <= cap and total + b <= budget
        total += b * k
        kept.append(k)
    return t.with_columns(kept=pl.Series(kept))


def pick(a: argparse.Namespace) -> None:
    fams = pl.read_csv(a.bundle_families, separator="\t", has_header=False).select(
        acc=pl.col("column_1").cast(pl.UInt32), bytes=pl.col("column_6")
    )
    truth = pl.concat([pl.read_parquet(p, columns=["pfam"]) for p in a.truth])
    truth = truth.select(acc=acc("pfam")).unique().with_columns(truth=pl.lit(True))
    reads = (
        pl.concat([pl.scan_parquet(p).select("pfam") for p in a.alignments])
        .group_by(acc=acc("pfam"))
        .agg(reads=pl.len())
        .collect()
    )
    t = (
        reads.join(truth, on="acc", how="full", coalesce=True)
        .join(fams, on="acc", how="inner")  # a family with no rows can't be looked up
        .with_columns(pl.col("reads").fill_null(0), pl.col("truth").fill_null(False))
    )
    t = choose(t, a.budget_gb * 1e9, a.max_family_gb * 1e9)
    t.write_csv(f"{a.out}.tsv", separator="\t")
    k = t.filter("kept")
    Path(f"{a.out}.txt").write_text("".join(f"PF{x:05d}\n" for x in k["acc"].sort()))
    tr = t.filter("truth")
    print(
        f"{k.height} of {t.height} families kept, {float(k['bytes'].sum()) / 1e9:.1f} GB; "
        f"truth families "
        f"{tr['kept'].sum()} of {tr.height}; reads {k['reads'].sum()} of {t['reads'].sum()}; "
        f"over --max-family-gb: {(t['bytes'] > a.max_family_gb * 1e9).sum()}"
    )


def alignments(a: argparse.Namespace) -> None:
    keep = [int(x[2:]) for x in a.families.read_text().split()]
    x = (
        pl.scan_parquet(a.alignments)
        .with_columns(acc=acc("pfam"))
        .sort("acc", maintain_order=True)  # bundle.py profile's qid
        .with_row_index("orig_qid")
        .filter(pl.col("acc").is_in(keep))
        .drop("acc")
        .collect()
    )
    x.write_parquet(f"{a.out}.alignments.parquet")
    x.with_row_index("qid").select(pl.format(">{}\n{}", "qid", "residues")).write_csv(
        f"{a.out}.residues.faa", include_header=False, quote_style="never"
    )
    if a.reads:
        q = x.select("orig_qid").with_row_index("qid")
        r = pl.read_parquet(a.reads).rename({"qid": "orig_qid"})
        r = r.with_columns(pl.col("orig_qid").cast(pl.UInt64)).join(q, on="orig_qid")
        r.select(pl.col("qid").cast(pl.UInt32), pl.exclude("qid")).sort("qid").write_parquet(
            f"{a.out}.baseline.reads.parquet"
        )
    print(f"{x.height} alignments, {x['read'].n_unique()} reads", file=sys.stderr)


def check() -> None:
    t = pl.DataFrame(
        {
            "acc": [1, 2, 3, 4, 5],
            "bytes": [5, 50, 3, 4, 1],
            "reads": [0, 9, 100, 7, 1],
            "truth": [True, True, False, False, False],
        }
    )
    c = choose(t, 10, 20)
    # truth first (2 over the cap), then by reads: 3 fits, 4 doesn't, 5 does
    assert dict(c.select("acc", "kept").iter_rows()) == {
        1: True,
        2: False,
        3: True,
        4: False,
        5: True,
    }
    print("ok")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    k = sub.add_parser("pick")
    k.add_argument("--bundle-families", type=Path, required=True)
    k.add_argument("--truth", type=Path, nargs="+", required=True)
    k.add_argument("--alignments", type=Path, nargs="+", required=True)
    k.add_argument("--budget-gb", type=float, default=20)
    k.add_argument("--max-family-gb", type=float, default=2)
    k.add_argument("--out", required=True)
    al = sub.add_parser("alignments")
    al.add_argument("--alignments", type=Path, required=True)
    al.add_argument("--reads", type=Path)
    al.add_argument("--families", type=Path, required=True)
    al.add_argument("--out", required=True)
    sub.add_parser("check")
    a = p.parse_args()
    {"pick": pick, "alignments": alignments, "check": lambda _: check()}[a.cmd](a)


if __name__ == "__main__":
    main()
