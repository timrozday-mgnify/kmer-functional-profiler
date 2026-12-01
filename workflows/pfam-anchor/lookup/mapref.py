"""Every read against the proteins the lookup called: the first measurement of the mapper
(docs/pfam-anchor-plan.md, "Mapping every read to the lookup's proteins").

  mapref.py ref     --reads S_pfam_lookup.reads.parquet --store 'members.bucket*.parquet'
                    --out ref.faa [--floor 0.4]
  mapref.py refs    --reads S1_..reads.parquet S2_... --release <MGnify release dir or https prefix>
                    --out-dir DIR [--floor 0.4]
  mapref.py measure --reads S_pfam_lookup.reads.parquet --ref ref.faa
                    --diamond r1.tsv r2.tsv --out PREFIX
  mapref.py gather  --reads S_pfam_lookup.reads.parquet --ref ref.faa
                    --diamond r1.tsv r2.tsv --out PREFIX
  mapref.py compare --diamond r1.tsv r2.tsv --other s.r1.tsv s.r2.tsv --name NAME --out PREFIX
  mapref.py check   the self-check

ref: the representative of every cluster a read was called to (its best call at or over --floor,
as bundle.py profile counts them), from the release's members tables (kfp's store).
refs: the same for several samples from the release itself (mgy_protein_sequences.parquet), in one
scan of it: DIR/called.parquet (every sample's proteins), DIR/<sample>/ref.{faa,json}, the sample
named as the reads file less _pfam_lookup.reads.parquet.

measure reads DIAMOND lines of each mate, ``qseqid sseqid pident length bitscore btop``, and
writes PREFIX.summary.json (reference size, mates and pairs aligned, a pair's lookup protein
against its mates' best hits) and PREFIX.identity.tsv (each mate's best line, by identity bin,
whether the pair has a lookup call, and which seed shapes have a hit in the alignment's runs of
identities: the real counterpart of the plan's iid table).

gather reads every DIAMOND line of each mate (--top 10: every hit within 10% of its best bit
score) and shares each mate between its hits by an EM over the reference's proteins, a hit's
likelihood 2^(its bit score - the mate's best). PREFIX.gather.json: reference proteins that are
some mate's best hit (>= 1, >= 10 mates) and that keep >= 1, >= 10 mates' weight after the EM,
and the mates of pairs the lookup called against the rest, with the EM's weight on the pair's
own lookup protein. Mates are counted apart: a pair is two.

compare: another mapper's lines (seedmap's, the same columns) against DIAMOND's on the same
reads, a mate as its file and name. PREFIX.compare.json: mates each aligns, the share of
DIAMOND's mates the other aligns, and of those whose best protein (DIAMOND's top line) is among
the other's hits, and the other's mates DIAMOND does not align.
"""

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import polars as pl

from kmer_functional_profiler.store import read_units

# the plan's shapes; a seed hits where every 1 lies on an identity within one gapless run
SHAPES = {
    "k4": ["1111"],
    "k5": ["11111"],
    "k6": ["111111"],
    "golomb4_8": ["10110001"],
    "s323": ["11100111"],
    "two5_9": ["110100011", "110010101"],
    "golomb5_12": ["110010000101"],
}
BINS = [0, 40, 50, 60, 70, 80, 90, 95, 100.01]
BTOP = re.compile(r"(\d+)|(..)")


def mate_id(name: str) -> str:
    """A read's pair id: its first word less any /1 or /2, or _1 or _2 (the raw-reads pipeline's
    unmerged mates)."""
    name = name.split()[0]
    return name[:-2] if name[-2:] in ("/1", "/2", "_1", "_2") else name


def runs(btop: str) -> list[str]:
    """An alignment's gapless runs as identity strings ('1' identical, '0' substituted)."""
    out, cur = [], []
    for n, pair in BTOP.findall(btop):
        if n:
            cur.append("1" * int(n))
        elif "-" in pair or "/" in pair or "\\" in pair:  # a gap or a frameshift ends a run
            out.append("".join(cur))
            cur = []
        else:
            cur.append("0")
    out.append("".join(cur))
    return [r for r in out if r]


def seeded(rs: list[str], shapes: list[str]) -> bool:
    for r in rs:
        for s in shapes:
            pos = [i for i, c in enumerate(s) if c == "1"]
            for o in range(len(r) - len(s) + 1):
                if all(r[o + i] == "1" for i in pos):
                    return True
    return False


def called(path: Path, floor: float) -> pl.DataFrame:
    """Each read's best call at or over the floor: read, pair, protein (an int), similarity."""
    x = pl.read_parquet(path, columns=["read", "protein", "score", "similarity"])
    return (
        x.filter(pl.col("protein").is_not_null() & (pl.col("similarity") >= floor))
        .sort("score", descending=True)
        .unique("read", keep="first")
        .with_columns(
            pair=pl.col("read").map_elements(mate_id, return_dtype=pl.String),
            protein=pl.col("protein").str.slice(4).cast(pl.Int64),
        )
    )


def ref(a: argparse.Namespace) -> None:
    c = called(a.reads, a.floor)
    reps = c["protein"].unique().sort().to_list()
    # ponytail: representatives only; members (kfp's fetch, spread by length) once the
    # identity table says reads sit between a representative and its members
    s = read_units(a.store, reps).filter(pl.col("protein_id") == pl.col("cluster_rep"))
    if s.height < len(reps):
        print(
            f"warning: {len(reps) - s.height} of {len(reps)} proteins not in the store",
            file=sys.stderr,
        )
    with open(a.out, "w") as f:
        for pid, seq in s.select("protein_id", "sequence").iter_rows():
            f.write(f">{pid}\n{seq}\n")
    print(
        json.dumps(
            {
                "reads_called": c.height,
                "proteins": len(reps),
                "written": s.height,
                "residues": int(s["sequence"].str.len_bytes().sum()),
            }
        )
    )


def refs(a: argparse.Namespace) -> None:
    import duckdb

    calls = {
        p.name.removesuffix("_pfam_lookup.reads.parquet"): called(p, a.floor)["protein"].unique()
        for p in a.reads
    }
    wanted = pl.DataFrame({"protein_id": pl.concat(list(calls.values())).unique()})  # noqa: F841
    a.out_dir.mkdir(parents=True, exist_ok=True)
    cache = a.out_dir / "called.parquet"
    if not cache.exists():
        con = duckdb.connect()
        con.execute(f"SET threads = {a.threads}")
        con.execute("SET temp_directory = 'duckdb_tmp'")
        if a.release.startswith("http"):
            con.execute("INSTALL httpfs; LOAD httpfs")
        # ponytail: one whole scan of the release (~1 TB), as ids are spread over every row group
        con.execute(
            "COPY (SELECT s.protein_id, s.sequence FROM "
            f"read_parquet('{a.release}/mgy_protein_sequences.parquet') s "
            "SEMI JOIN wanted w ON s.protein_id = w.protein_id) "
            f"TO '{cache}.tmp' (FORMAT parquet, COMPRESSION zstd)"
        )
        Path(f"{cache}.tmp").rename(cache)
    seqs = pl.read_parquet(cache)
    for name, ids in calls.items():
        s = seqs.join(pl.DataFrame({"protein_id": ids}), on="protein_id").sort("protein_id")
        d = a.out_dir / name
        d.mkdir(exist_ok=True)
        with open(d / "ref.faa", "w") as f:
            for pid, seq in s.iter_rows():
                f.write(f">{pid}\n{seq}\n")
        info = {
            "proteins": len(ids),
            "written": s.height,
            "residues": int(s["sequence"].str.len_bytes().sum()),
        }
        (d / "ref.json").write_text(json.dumps(info) + "\n")
        print(name, json.dumps(info))


def best_lines(path: Path, mate: int) -> pl.DataFrame:
    names = ["qseqid", "sseqid", "pident", "length", "bitscore", "btop"]
    d = pl.read_csv(
        path,
        separator="\t",
        has_header=False,
        new_columns=names,
        schema_overrides={"sseqid": pl.Int64, "btop": pl.String},
        raise_if_empty=False,
    )
    if d.is_empty():
        return pl.DataFrame(schema={**d.schema, "mate": pl.Int8, "pair": pl.String})
    return (
        d.sort("bitscore", descending=True)
        .unique("qseqid", keep="first")
        .with_columns(
            mate=pl.lit(mate, pl.Int8),
            pair=pl.col("qseqid").map_elements(mate_id, return_dtype=pl.String),
        )
    )


def measure(a: argparse.Namespace) -> None:
    c = called(a.reads, a.floor)
    lookup = (
        c.sort("score", descending=True)
        .unique("pair", keep="first")
        .select("pair", lookup="protein")
    )
    b = pl.concat([best_lines(p, m) for m, p in enumerate(a.diamond, 1)])
    b = b.join(lookup, on="pair", how="left")
    shape_hits = {k: [] for k in SHAPES}
    for btop in b["btop"]:
        rs = runs(btop)
        for k, v in SHAPES.items():
            shape_hits[k].append(seeded(rs, v))
    b = b.with_columns([pl.Series(f"seed_{k}", v) for k, v in shape_hits.items()]).with_columns(
        bin=pl.col("pident").cut(BINS[1:-1], left_closed=True),
        pair_called=pl.col("lookup").is_not_null(),
        same_protein=pl.col("lookup") == pl.col("sseqid"),
    )
    seeds = [f"seed_{k}" for k in SHAPES]
    table = (
        b.group_by("pair_called", "bin")
        .agg(
            mates=pl.len(),
            same_protein=pl.col("same_protein").mean(),
            **{s: pl.col(s).mean() for s in seeds},
        )
        .sort("pair_called", "bin")
    )
    table.write_csv(f"{a.out}.identity.tsv", separator="\t")
    residues = proteins = 0
    with open(a.ref) as f:
        for line in f:
            if line.startswith(">"):
                proteins += 1
            else:
                residues += len(line.strip())
    called_pairs = set(lookup["pair"])
    aligned_pairs = set(b["pair"])
    summary = {
        "reference_proteins": proteins,
        "reference_residues": residues,
        "mates_aligned": b.height,
        "pairs_aligned": len(aligned_pairs),
        "pairs_called_by_lookup": len(called_pairs),
        "called_pairs_aligned": len(called_pairs & aligned_pairs),
        "aligned_pairs_not_called": len(aligned_pairs - called_pairs),
        "mates_of_called_pairs_on_lookup_protein": float(
            b.filter("pair_called")["same_protein"].mean() or 0
        ),
        "mates_by_identity": {
            k: n for k, n in b["bin"].cast(pl.String).value_counts().sort("bin").iter_rows()
        },
        "seeded_all_mates": {s: float(b[s].mean() or 0) for s in seeds},
    }
    Path(f"{a.out}.summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


def em(mate: np.ndarray, prot: np.ndarray, w: np.ndarray, rounds: int = 500) -> np.ndarray:
    """Each line's share of its mate (lines grouped by mate, 0..M-1; proteins 0..P-1): the mate's
    likelihoods w times the proteins' abundances, abundances re-fitted until no protein moves by
    more than 1e-6 of a mate."""
    m, p = mate.max() + 1, prot.max() + 1
    theta = np.full(p, 1.0 / p)
    for _ in range(rounds):
        x = theta[prot] * w
        r = x / np.bincount(mate, x, m)[mate]
        new = np.bincount(prot, r, p) / m
        done = np.abs(new - theta).max() * m < 1e-6
        theta = new
        if done:
            break
    x = theta[prot] * w
    return x / np.bincount(mate, x, m)[mate]


def gather(a: argparse.Namespace) -> None:
    c = called(a.reads, a.floor)
    lookup = (
        c.sort("score", descending=True)
        .unique("pair", keep="first")
        .select("pair", lookup="protein")
    )
    d = pl.concat(
        [
            pl.read_csv(
                p,
                separator="\t",
                has_header=False,
                new_columns=["qseqid", "sseqid", "bitscore"],
                columns=[0, 1, 4],
                schema_overrides={"sseqid": pl.Int64},
            ).with_columns(mate=pl.lit(m, pl.Int8))
            for m, p in enumerate(a.diamond, 1)
        ]
    )
    # a mate's best line per protein; the mate as its name and file (the two files may share names)
    d = d.group_by("mate", "qseqid", "sseqid").agg(pl.col("bitscore").max())
    d = d.with_columns(
        m=pl.struct("mate", "qseqid").rank("dense") - 1,
        p=pl.col("sseqid").rank("dense") - 1,
        w=(2.0 ** (pl.col("bitscore") - pl.col("bitscore").max().over("mate", "qseqid"))),
    )
    d = d.with_columns(share=pl.Series(em(d["m"].to_numpy(), d["p"].to_numpy(), d["w"].to_numpy())))
    with open(a.ref) as f:
        proteins = sum(line.startswith(">") for line in f)
    best = (
        d.sort("bitscore", "sseqid", descending=[True, False])
        .unique("m", keep="first")
        .group_by("sseqid")
        .len()
    )
    weight = d.group_by("sseqid").agg(pl.col("share").sum())
    d = d.with_columns(pair=pl.col("qseqid").map_elements(mate_id, return_dtype=pl.String)).join(
        lookup, on="pair", how="left"
    )
    mates = d["m"].n_unique()
    on_called = d.filter(pl.col("lookup").is_not_null())
    out = {
        "reference_proteins": proteins,
        "mates_aligned": mates,
        "proteins_hit": weight.height,
        "proteins_best_1": best.height,
        "proteins_best_10": int((best["len"] >= 10).sum()),
        "proteins_em_1": int((weight["share"] >= 1).sum()),
        "proteins_em_10": int((weight["share"] >= 10).sum()),
        "mates_of_called_pairs": on_called["m"].n_unique() / max(mates, 1),
        # of those mates, the EM's weight on the pair's own lookup protein
        "called_mates_em_on_lookup_protein": float(
            on_called.filter(pl.col("sseqid") == pl.col("lookup"))["share"].sum()
        )
        / max(on_called["m"].n_unique(), 1),
    }
    for k in ("best_1", "best_10", "em_1", "em_10"):
        out[f"share_{k}"] = out[f"proteins_{k}"] / max(proteins, 1)
    Path(f"{a.out}.gather.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


def hits(paths: list[Path]) -> pl.DataFrame:
    """Every line's mate (its file, 1-based, and name), protein and bit score."""
    return pl.concat(
        [
            pl.read_csv(
                p,
                separator="\t",
                has_header=False,
                columns=[0, 1, 4],
                new_columns=["qseqid", "sseqid", "bitscore"],
                schema_overrides={"sseqid": pl.String},
                raise_if_empty=False,
            ).with_columns(mate=pl.lit(m, pl.Int8))
            for m, p in enumerate(paths, 1)
        ],
        how="vertical_relaxed",
    )


def compare_lines(d: pl.DataFrame, o: pl.DataFrame) -> dict:
    mate = ["mate", "qseqid"]
    dm, om = d.select(mate).unique(), o.select(mate).unique()
    top = d.sort("bitscore", descending=True).unique(mate, keep="first").select(*mate, "sseqid")
    both = dm.join(om, on=mate, how="semi").height
    same = top.join(o.select(*mate, "sseqid"), on=[*mate, "sseqid"], how="semi").height
    return {
        "diamond_mates": dm.height,
        "other_mates": om.height,
        "of_diamond_aligned": both / max(dm.height, 1),
        "of_diamond_best_protein": same / max(dm.height, 1),
        "other_only_mates": om.join(dm, on=mate, how="anti").height,
    }


def compare(a: argparse.Namespace) -> None:
    out = {"name": a.name, **compare_lines(hits(a.diamond), hits(a.other))}
    Path(f"{a.out}.compare.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


def check() -> None:
    assert mate_id("ERR1.5/1 x") == "ERR1.5" and mate_id("ERR1.5 merged") == "ERR1.5"
    assert mate_id("ERR1.5_2") == "ERR1.5"
    assert runs("4AG3-K2") == ["11110111", "11"]
    assert runs("5\\A3") == ["11111", "111"]  # DIAMOND's frameshift ends the run
    assert seeded(["1101111"], SHAPES["k4"]) and not seeded(["1110111"], SHAPES["k4"])
    g = SHAPES["golomb4_8"]
    assert seeded(["10110001"], g) and not seeded(["1011000"], g)
    # mates 0-2 on protein 0 alone; mate 3 tied between 0 and 1: the EM gives it to 0
    r = em(np.array([0, 1, 2, 3, 3]), np.array([0, 0, 0, 0, 1]), np.ones(5))
    assert r[3] > 0.999 and r[4] < 0.001, r
    # DIAMOND aligns a (best p1, also p2) and b; the other aligns a to p2 only, and c
    d = pl.DataFrame(
        {"qseqid": ["a", "a", "b"], "sseqid": ["p1", "p2", "p3"], "bitscore": [50.0, 46, 40]}
    ).with_columns(mate=pl.lit(1, pl.Int8))
    o = pl.DataFrame({"qseqid": ["a", "c"], "sseqid": ["p2", "p4"], "bitscore": [44.0, 40]})
    c = compare_lines(d, o.with_columns(mate=pl.lit(1, pl.Int8)))
    assert (c["of_diamond_aligned"], c["of_diamond_best_protein"], c["other_only_mates"]) == (
        0.5,
        0.0,
        1,
    ), c
    print("ok")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("ref")
    r.add_argument("--reads", type=Path, required=True)
    r.add_argument("--store", type=Path, nargs="+", required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--floor", type=float, default=0.4)
    rs = sub.add_parser("refs")
    rs.add_argument("--reads", type=Path, nargs="+", required=True)
    rs.add_argument("--release", required=True)
    rs.add_argument("--out-dir", type=Path, required=True)
    rs.add_argument("--floor", type=float, default=0.4)
    rs.add_argument("--threads", type=int, default=8)
    m = sub.add_parser("measure")
    m.add_argument("--reads", type=Path, required=True)
    m.add_argument("--ref", type=Path, required=True)
    m.add_argument("--diamond", type=Path, nargs="+", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--floor", type=float, default=0.4)
    cm = sub.add_parser("compare")
    cm.add_argument("--diamond", type=Path, nargs="+", required=True)
    cm.add_argument("--other", type=Path, nargs="+", required=True)
    cm.add_argument("--name", required=True)
    cm.add_argument("--out", required=True)
    g = sub.add_parser("gather")
    g.add_argument("--reads", type=Path, required=True)
    g.add_argument("--ref", type=Path, required=True)
    g.add_argument("--diamond", type=Path, nargs="+", required=True)
    g.add_argument("--out", required=True)
    g.add_argument("--floor", type=float, default=0.4)
    sub.add_parser("check")
    a = p.parse_args()
    run = {"ref": ref, "refs": refs, "measure": measure, "gather": gather, "compare": compare}
    run.get(a.cmd, lambda _: check())(a)


if __name__ == "__main__":
    main()
