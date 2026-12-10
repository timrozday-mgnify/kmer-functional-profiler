"""What the lookup misses among anchored pairs: is it safe to keep pairs with a Pfam anchor but
no lookup hit out of kap map's DIAMOND search (and send them to a per-family assembly instead)?
(hpc/kfp-ablations/lookup-misses; asm-vs-msa's README for why.)

  lookup_misses.py run --alignments S_pfam_alignments.parquet
                       --lookup-reads S_pfam_lookup.reads.parquet
                       --map S_pfam_map.r1.tsv.gz S_pfam_map.r2.tsv.gz
                       [--expected PREFIX.expected.parquet] --out PREFIX
  lookup_misses.py check

Pairs (a read's /1, /2, _1 or _2 dropped):
  anchored  a domain in the anchor table (above the gathering threshold where it has above_ga)
  hit       a lookup row with a protein
  missed    anchored, not hit: the pairs the rule would keep out of DIAMOND
  other     neither anchored nor hit, with a map line (the reads outside domains, unchanged)
Each pair's best clean map line (bundle.py's UNCLEAN rule; the higher bit score of its two mates)
gives its amino-acid identity, binned: none, <70, 70-90, 90-97, >=97. A missed pair at >= 97% is
in the reference and the lookup lost it (the rule would cost it); one under 90% is a relative the
reference lacks (the rule is right to drop it).

With --expected (zymo_expect.py's, the Zymo bench): a mate is placed right when its best clean line
(top bit score, ties included) is on one of its expected proteins, ignoring zymo_expect's position
and class tests. Per class, the bench mates and the share placed right; and the share of all
right-placed bench mates that the rule would drop (missed), which is what it costs.

PREFIX.json: counts and shares; PREFIX.bins.tsv: pairs per class and identity bin.
"""

import argparse
import json
import sys
import tempfile
from pathlib import Path

import polars as pl
from bundle import UNCLEAN, map_chunks

BINS = [70.0, 90.0, 97.0]
LABELS = ["<70", "70-90", "90-97", ">=97"]


def pair_of(q: pl.Expr) -> pl.Expr:
    return q.str.replace(r"(?:/[12]|_[12])$", "")


def best_lines(paths: list[Path], expected: pl.DataFrame | None):
    """Per mate (pair, mate): best clean bits and the pident of a best line; with expected, whether
    a best line is on an expected protein."""
    out = []
    for mate, path in enumerate(paths, 1):
        for buf in map_chunks(path):
            d = pl.read_csv(
                buf,
                separator="\t",
                has_header=False,
                columns=[0, 1, 2, 8, 9],
                new_columns=["q", "protein", "bits", "btop", "pident"],
                schema_overrides={
                    "q": pl.String,
                    "protein": pl.Int64,
                    "bits": pl.Float32,
                    "btop": pl.String,
                    "pident": pl.Float32,
                },
                infer_schema=False,
                quote_char=None,
            )
            d = d.filter(~pl.col("btop").str.replace_all(r"\d+", "").str.contains(UNCLEAN))
            d = d.with_columns(pair=pair_of(pl.col("q")), mate=pl.lit(mate, pl.Int8)).filter(
                pl.col("bits") == pl.col("bits").max().over("q")
            )
            if expected is not None:
                d = d.join(
                    expected.with_columns(right=pl.lit(True)),
                    on=["pair", "mate", "protein"],
                    how="left",
                ).with_columns(pl.col("right").fill_null(False))
            else:
                d = d.with_columns(right=pl.lit(None, pl.Boolean))
            out.append(
                d.group_by("pair", "mate").agg(
                    pl.col("bits").max(), pl.col("pident").max(), pl.col("right").any()
                )
            )
    if not out:
        return pl.DataFrame(
            schema={
                "pair": pl.String,
                "mate": pl.Int8,
                "bits": pl.Float32,
                "pident": pl.Float32,
                "right": pl.Boolean,
            }
        )
    return pl.concat(out)


def measure(alignments, lookup_reads, maps, expected_path):
    a = pl.scan_parquet(alignments)
    if "above_ga" in a.collect_schema().names():
        a = a.filter("above_ga")
    anchored = a.select(pair=pair_of(pl.col("read"))).unique().collect()
    hit = (
        pl.scan_parquet(lookup_reads)
        .filter(pl.col("protein").is_not_null())
        .select(pair=pair_of(pl.col("read")))
        .unique()
        .collect()
    )
    expected = None
    if expected_path:
        expected = pl.read_parquet(expected_path, columns=["pair", "mate", "protein"]).unique()
    mates = best_lines(maps, expected)
    pairs = mates.group_by("pair").agg(pl.col("pident").sort_by("bits").last())
    cls = (
        pl.concat([anchored, hit, pairs.select("pair")])
        .unique()
        .with_columns(
            a=pl.col("pair").is_in(anchored["pair"].implode()),
            h=pl.col("pair").is_in(hit["pair"].implode()),
        )
        .with_columns(
            cls=pl.when("h")
            .then(pl.lit("hit"))
            .when("a")
            .then(pl.lit("missed"))
            .otherwise(pl.lit("other"))
        )
        .join(pairs, on="pair", how="left")
        .with_columns(
            bin=pl.when(pl.col("pident").is_null())
            .then(pl.lit("none"))
            .otherwise(pl.col("pident").cut(BINS, labels=LABELS, left_closed=True).cast(pl.String))
        )
    )
    bins = cls.group_by("cls", "bin").len().sort("cls", "bin")
    n = dict(cls.group_by("cls").len().iter_rows())
    mapped = cls.filter(pl.col("pident").is_not_null())
    missed = mapped.filter(pl.col("cls") == "missed")
    nm = dict(mapped.group_by("cls").len().iter_rows())
    info = {
        "anchored_pairs": anchored.height,
        "hit_pairs": n.get("hit", 0),
        "missed_pairs": n.get("missed", 0),
        "missed_share_of_anchored": n.get("missed", 0) / max(anchored.height, 1),
        "mapped_pairs": mapped.height,
        "missed_share_of_mapped": nm.get("missed", 0) / max(mapped.height, 1),
        "missed_mapped_at_97": missed.filter(pl.col("pident") >= 97).height,
        "missed_mapped_under_90": missed.filter(pl.col("pident") < 90).height,
    }
    if expected is not None:
        bench = mates.join(expected.select("pair", "mate").unique(), on=["pair", "mate"]).join(
            cls.select("pair", "cls"), on="pair", how="left"
        )
        right = bench.filter("right").height
        info["bench"] = {
            c: {"mates": g.height, "placed_right": g["right"].mean()}
            for (c,), g in bench.group_by("cls")
        }
        info["bench_right_mates"] = right
        info["bench_right_dropped_by_rule"] = bench.filter(
            pl.col("right") & (pl.col("cls") == "missed")
        ).height / max(right, 1)
    return info, bins


def run(a: argparse.Namespace) -> None:
    info, bins = measure(a.alignments, a.lookup_reads, a.map, a.expected)
    bins.write_csv(f"{a.out}.bins.tsv", separator="\t")
    Path(f"{a.out}.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info), file=sys.stderr)


def check() -> None:
    """Pairs: p1 hit (99%), p2 missed at 99% (the lookup lost it), p3 missed at 80% (a relative),
    p4 anchored, no map line; p5 neither (98%, outside domains). p2/1's best line is a frameshift:
    its clean 99% line on protein 9 counts; p1/1 is right on the bench, p2/1 too."""
    import subprocess

    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        pl.DataFrame(
            {
                "read": ["p1", "p2_2", "p3", "p4", "p4_2"],
                "above_ga": [True, True, True, True, False],
            }
        ).write_parquet(d / "a.parquet")
        pl.DataFrame({"read": ["p1", "x"], "protein": ["MGYP1", None]}).write_parquet(
            d / "l.parquet"
        )
        rows = {
            1: [
                ("p1", 1, 80, "50", 99.0),
                ("p2", 7, 90, "10/20", 99.0),
                ("p2", 9, 70, "50", 99.0),
                ("p3", 1, 40, "50", 80.0),
                ("p5", 2, 60, "50", 98.0),
            ],
            2: [("p1/2", 1, 30, "50", 97.5)],
        }
        maps = []
        for m, rs in rows.items():
            f = d / f"r{m}.tsv"
            f.write_text(
                "".join(
                    f"{q}\t{p}\t{b}\t1\t150\t1\t50\t1\t{bt}\t{pi}\t50\n" for q, p, b, bt, pi in rs
                )
            )
            subprocess.run(["gzip", str(f)], check=True)
            maps.append(Path(f"{f}.gz"))
        pl.DataFrame(
            {"pair": ["p1", "p2", "p3"], "mate": [1, 1, 1], "protein": [1, 9, 5]},
            schema_overrides={"mate": pl.Int8, "protein": pl.Int64},
        ).write_parquet(d / "e.parquet")
        info, bins = measure(d / "a.parquet", d / "l.parquet", maps, d / "e.parquet")
    b = {(c, x): n for c, x, n in bins.iter_rows()}
    assert info["anchored_pairs"] == 4 and info["hit_pairs"] == 1, info
    assert info["missed_pairs"] == 3 and info["mapped_pairs"] == 4, info
    assert b == {
        ("hit", ">=97"): 1,
        ("missed", ">=97"): 1,
        ("missed", "70-90"): 1,
        ("missed", "none"): 1,
        ("other", ">=97"): 1,
    }, b
    assert info["missed_mapped_at_97"] == 1 and info["missed_mapped_under_90"] == 1, info
    assert info["bench"]["missed"] == {"mates": 2, "placed_right": 0.5}, info
    assert info["bench_right_mates"] == 2 and info["bench_right_dropped_by_rule"] == 0.5, info
    print("ok")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--alignments", type=Path, required=True)
    r.add_argument("--lookup-reads", type=Path, required=True)
    r.add_argument("--map", type=Path, nargs=2, required=True)
    r.add_argument("--expected", type=Path)
    r.add_argument("--out", required=True)
    sub.add_parser("check")
    a = ap.parse_args()
    run(a) if a.cmd == "run" else check()


if __name__ == "__main__":
    main()
