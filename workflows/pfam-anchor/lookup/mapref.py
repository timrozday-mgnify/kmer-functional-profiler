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
import os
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


PAIR = r"^(\S*?)(?:/[12]|_[12])?(?:\s|$)"


def pair_of(e: pl.Expr) -> pl.Expr:
    """A read's pair id: its first word less any /1 or /2, or _1 or _2 (the raw-reads pipeline's
    unmerged mates)."""
    return e.str.extract(PAIR, 1)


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
            pair=pair_of(pl.col("read")),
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


def release_seqs(release: str, ids: pl.Series, cache: Path, threads: int) -> pl.DataFrame:
    """protein_id, sequence of `ids` from the release, cached at `cache`."""
    import duckdb

    if not cache.exists():
        wanted = pl.DataFrame({"protein_id": ids.unique()})  # noqa: F841
        con = duckdb.connect()
        con.execute(f"SET threads = {threads}")
        con.execute("SET preserve_insertion_order = false")
        if mem := os.environ.get("SLURM_MEM_PER_NODE"):  # MB; DuckDB would take 80% of the node's
            con.execute(f"SET memory_limit = '{int(mem) // 2}MB'")
        con.execute("SET temp_directory = 'duckdb_tmp'")
        if release.startswith("http"):
            con.execute("INSTALL httpfs; LOAD httpfs")
        # ponytail: one whole scan of the release (~1 TB), as ids are spread over every row group
        con.execute(
            "COPY (SELECT s.protein_id, s.sequence FROM "
            f"read_parquet('{release}/mgy_protein_sequences.parquet') s "
            "SEMI JOIN wanted w ON s.protein_id = w.protein_id) "
            f"TO '{cache}.tmp' (FORMAT parquet, COMPRESSION zstd)"
        )
        Path(f"{cache}.tmp").rename(cache)
    return pl.read_parquet(cache)


def write_faa(seqs: pl.DataFrame, ids: pl.Series, out: Path) -> dict:
    s = seqs.join(pl.DataFrame({"protein_id": ids.unique()}), on="protein_id").sort("protein_id")
    with open(out, "w") as f:
        for pid, seq in s.iter_rows():
            f.write(f">{pid}\n{seq}\n")
    return {
        "proteins": ids.n_unique(),
        "written": s.height,
        "residues": int(s["sequence"].str.len_bytes().sum()),
    }


def refs(a: argparse.Namespace) -> None:
    calls = {
        p.name.removesuffix("_pfam_lookup.reads.parquet"): called(p, a.floor)["protein"].unique()
        for p in a.reads
    }
    a.out_dir.mkdir(parents=True, exist_ok=True)
    seqs = release_seqs(
        a.release, pl.concat(list(calls.values())), a.out_dir / "called.parquet", a.threads
    )
    for name, ids in calls.items():
        d = a.out_dir / name
        d.mkdir(exist_ok=True)
        info = write_faa(seqs, ids, d / "ref.faa")
        (d / "ref.json").write_text(json.dumps(info) + "\n")
        print(name, json.dumps(info))


def mgy(e: pl.Expr) -> pl.Expr:
    return e.str.slice(4).cast(pl.Int64)


def equivalents(path: Path) -> pl.DataFrame:
    """PREFIX.classes.parquet as protein, equivalent (ints), each protein its own equivalent."""
    c = pl.read_parquet(path).explode("equivalents", empty_as_null=True).drop_nulls()
    c = c.select(protein=mgy(pl.col("protein")), equivalent=mgy(pl.col("equivalents")))
    own = c.select("protein", equivalent="protein").unique()
    return pl.concat([own, c]).unique()


def lookup_targets(reads: Path, floor: float, bucket: int = 0, buckets: int = 1) -> pl.DataFrame:
    """Each read the lookup called at or over the floor: read, pair, mate, protein (each candidate
    as an int); with `buckets`, only the pairs whose hash falls in `bucket`."""
    x = (
        pl.scan_parquet(reads)
        .select("read", "similarity", "proteins")
        .filter(pl.col("proteins").is_not_null() & (pl.col("similarity") >= floor))
        .with_columns(pair=pair_of(pl.col("read")))
    )
    if buckets > 1:
        x = x.filter(pl.col("pair").hash(seed=1) % buckets == bucket)
    return (
        x.explode("proteins", empty_as_null=True)
        .drop_nulls("proteins")
        .select(
            "read",
            "pair",
            mate=pl.when(pl.col("read").str.ends_with("_2")).then(2).otherwise(1).cast(pl.Int8),
            protein=mgy(pl.col("proteins")),
        )
        .unique()
        .collect()
    )


def write_pairs(t: pl.DataFrame, out) -> int:
    """t: pair, protein -> PAIRS.tsv (a path or an open file) for seedmap's pairs mode; the pairs
    written."""
    g = t.group_by("pair").agg(pl.col("protein").unique().sort().cast(pl.String).str.join(","))
    g.sort("pair").write_csv(out, separator="\t", include_header=False)
    return g.height


def classes_of(reads: Path) -> Path:
    return Path(str(reads).removesuffix(".reads.parquet") + ".classes.parquet")


def sample_eq(reads: Path) -> pl.DataFrame:
    c = classes_of(reads)
    if c.exists():
        return equivalents(c)
    return pl.DataFrame(schema={"protein": pl.Int64, "equivalent": pl.Int64})


def sample_ids(reads: Path, floor: float, eq: pl.DataFrame) -> tuple[pl.Series, pl.Series]:
    """The lookup's reference (every candidate) and that with the equivalents."""
    reps = (
        pl.scan_parquet(reads)
        .filter(pl.col("proteins").is_not_null() & (pl.col("similarity") >= floor))
        .select(protein=mgy(pl.col("proteins").explode()))
        .drop_nulls()
        .unique()
        .collect()["protein"]
    )
    full = pl.concat(
        [reps, eq.join(pl.DataFrame({"protein": reps}), on="protein")["equivalent"]]
    ).unique()
    return reps, full


def targets(a: argparse.Namespace) -> None:
    """The targeted mapper's inputs for each sample, from one scan of the release: DIR/<sample>/
    pairs.tsv (each called pair's candidates and their equivalents), reps.faa (the lookup's
    reference: every candidate), full.faa (with their equivalents) and targets.json. A sample's
    pairs are expanded a bucket of them at a time (--buckets): classes reach thousands of
    equivalents."""
    name = lambda p: p.name.removesuffix(".reads.parquet").removesuffix("_pfam_lookup")  # noqa: E731
    ids = {p: sample_ids(p, a.floor, sample_eq(p)) for p in a.reads}
    a.out_dir.mkdir(parents=True, exist_ok=True)
    every = pl.concat([full for _, full in ids.values()]).unique()
    seqs = release_seqs(a.release, every, a.out_dir / "targets.parquet", a.threads)
    for reads, (reps, full) in ids.items():
        d = a.out_dir / name(reads)
        d.mkdir(exist_ok=True)
        eq, called, pairs, rows = sample_eq(reads), 0, 0, 0
        with open(d / "pairs.tsv", "w") as f:
            for b in range(a.buckets):
                t = lookup_targets(reads, a.floor, b, a.buckets)
                called += t["read"].n_unique()
                x = (
                    t.join(eq, on="protein", how="left")
                    .select("pair", protein=pl.coalesce("equivalent", "protein"))
                    .unique()
                )
                del t
                rows += x.height
                pairs += write_pairs(x, f)
        info = {
            "lookup": str(reads),
            "reads_called": called,
            "pairs": pairs,
            "targets_per_pair": rows / max(pairs, 1),
            "reps": write_faa(seqs, reps, d / "reps.faa"),
            "full": write_faa(seqs, full, d / "full.faa"),
        }
        (d / "targets.json").write_text(json.dumps(info, indent=1) + "\n")
        print(name(reads), json.dumps(info), flush=True)


def frame_bit(qframe: pl.Expr) -> pl.Expr:
    """DIAMOND's qframe (1..3, -1..-3) as a bit of seedmap's six_frames numbering (0-2 forward,
    3-5 reverse)."""
    f = pl.when(qframe > 0).then(qframe - 1).otherwise(2 - qframe)
    return (pl.lit(2.0) ** f).cast(pl.Int64)


def tier2(a: argparse.Namespace) -> None:
    """Tier 2's PAIRS.tsv: each pair's proteins hit in tier 1 (DIAMOND against reps.faa, call's
    columns) and their equivalents, then each mate's tier-1 frames as six-bit masks (`m1,m2`): a
    mate is aligned in those frames only, and not at all without a tier-1 line."""
    eq = equivalents(a.classes)
    h = pl.concat(
        [
            pl.read_csv(
                p,
                separator="\t",
                has_header=False,
                columns=[0, 1, 7],
                new_columns=["qseqid", "sseqid", "qframe"],
                schema_overrides={"qseqid": pl.String, "sseqid": pl.Int64, "qframe": pl.Int64},
                raise_if_empty=False,
            ).with_columns(mate=pl.lit(m, pl.Int8))
            for m, p in enumerate(a.lines, 1)
        ]
    ).select(
        pair=pair_of(pl.col("qseqid")),
        protein="sseqid",
        mate="mate",
        bit=frame_bit(pl.col("qframe")),
    )
    masks = (
        h.select("pair", "mate", "bit")
        .unique()
        .group_by("pair")
        .agg(*[pl.col("bit").filter(pl.col("mate") == m).sum().alias(f"m{m}") for m in (1, 2)])
    )
    x = (
        h.join(eq, on="protein", how="left")
        .select("pair", protein=pl.coalesce("equivalent", "protein"))
        .unique()
        .group_by("pair")
        .agg(pl.col("protein").sort().cast(pl.String).str.join(","))
        .join(masks, on="pair")
        .sort("pair")
    )
    x.select("pair", "protein", frames=pl.format("{},{}", "m1", "m2")).write_csv(
        a.out, separator="\t", include_header=False
    )
    print(
        json.dumps(
            {
                "pairs": x.height,
                "targets": int(x["protein"].str.count_matches(",").sum()) + x.height,
            }
        )
    )


TIE = 1.0  # bits: lines this close to a mate's best are its tied best (equivalents score alike)


def tied_best(d: pl.DataFrame) -> pl.DataFrame:
    """mate, qseqid, sseqid of each mate's lines within TIE of its best, and that best (B)."""
    m = ["mate", "qseqid"]
    return d.with_columns(B=pl.col("bitscore").max().over(m)).filter(
        pl.col("bitscore") >= pl.col("B") - TIE
    )


def covered(a: argparse.Namespace) -> None:
    """For the mates the lookup called, and the other mates of called pairs: the share with one of
    their tied best lines (within TIE bits) from DIAMOND against the full reference among the pair's
    targets (PAIRS.tsv). Pairs in hash buckets a pass, keys hashed, on the streaming engine
    (SRR23926920's 17 M pairs of about 20 targets each were killed at 64 GB with string keys)."""
    run = lambda q: q.collect(engine="streaming")  # noqa: E731
    pid = lambda e: pair_of(e).hash(seed=1)  # noqa: E731
    # the mates the lookup called: (pair, mate)
    called_m = run(
        pl.scan_parquet(a.reads)
        .filter(pl.col("proteins").is_not_null() & (pl.col("similarity") >= a.floor))
        .select(
            pair=pid(pl.col("read")),
            mate=pl.when(pl.col("read").str.ends_with("_2")).then(2).otherwise(1).cast(pl.Int8),
        )
        .unique()
    )
    m = ["mate", "qseqid"]
    n = dict.fromkeys(["aligned", "inp", "cm", "cm_ok", "om", "om_ok"], 0)
    for b in range(a.buckets):
        pairs = (
            pl.scan_csv(
                a.pairs,
                separator="\t",
                has_header=False,
                new_columns=[f"c{i}" for i in range(ncols(a.pairs))],
                schema_overrides={"c0": pl.String, "c1": pl.String},
            )
            .select(pair=pl.col("c0").hash(seed=1), sseqid=pl.col("c1"))
            .filter(pl.col("pair") % a.buckets == b)
            .with_columns(pl.col("sseqid").str.split(","))
            .explode("sseqid", empty_as_null=True)
            .select("pair", sseqid=pl.col("sseqid").cast(pl.Int64))
        )
        h = pl.concat(
            [
                pl.scan_csv(
                    f,
                    separator="\t",
                    has_header=False,
                    new_columns=[f"c{i}" for i in range(ncols(f))],
                    schema_overrides={"c0": pl.String, "c1": pl.Int64},
                )
                .select(
                    mate=pl.lit(k, pl.Int8),
                    qseqid=pl.col("c0").hash(seed=1),
                    pair=pid(pl.col("c0")),
                    sseqid=pl.col("c1"),
                    bitscore=pl.col("c4" if ncols(f) == 6 else "c2").cast(pl.Float32),
                )
                .filter(pl.col("pair") % a.buckets == b)
                for k, f in enumerate(a.full, 1)
                if Path(f).stat().st_size
            ]
        )
        best = h.group_by(*m, "pair").agg(B=pl.col("bitscore").max())
        tied = h.join(best.select(*m, "B"), on=m).filter(pl.col("bitscore") >= pl.col("B") - TIE)
        # any of the mate's tied best proteins among its pair's targets
        ok = run(tied.join(pairs, on=["pair", "sseqid"], how="semi").select(m).unique())
        mates = run(best.select(*m, "pair"))
        inp = mates.join(run(pairs.select("pair").unique()), on="pair", how="semi")
        cm = inp.join(called_m, on=["pair", "mate"], how="semi")
        om = inp.join(called_m, on=["pair", "mate"], how="anti")
        n["aligned"] += mates.height
        n["inp"] += inp.height
        n["cm"] += cm.height
        n["om"] += om.height
        n["cm_ok"] += cm.join(ok, on=m, how="semi").height
        n["om_ok"] += om.join(ok, on=m, how="semi").height
    out = {
        "mates_aligned": n["aligned"],
        "mates_of_called_pairs_aligned": n["inp"],
        "called_mates_aligned": n["cm"],
        "called_mates_best_in_targets": n["cm_ok"] / max(n["cm"], 1),
        "other_mates_aligned": n["om"],
        "other_mates_best_in_targets": n["om_ok"] / max(n["om"], 1),
    }
    Path(f"{a.out}.covered.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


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
            pair=pair_of(pl.col("qseqid")),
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
    d = d.with_columns(pair=pair_of(pl.col("qseqid"))).join(lookup, on="pair", how="left")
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


def ncols(path: Path) -> int:
    with open(path) as f:
        line = f.readline()
    return line.count("\t") + 1 if line else 6


def hits(paths: list[Path]) -> pl.DataFrame:
    """Every line's mate (its file, 1-based, and name), protein and bit score; DIAMOND's
    ``qseqid sseqid pident length bitscore btop`` or call's ``qseqid sseqid bitscore ...``."""
    return pl.concat(
        [
            pl.read_csv(
                p,
                separator="\t",
                has_header=False,
                columns=[0, 1, 4 if ncols(p) == 6 else 2],
                new_columns=["qseqid", "sseqid", "bitscore"],
                schema_overrides={"sseqid": pl.String},
                raise_if_empty=False,
            ).with_columns(mate=pl.lit(m, pl.Int8))
            for m, p in enumerate(paths, 1)
        ],
        how="vertical_relaxed",
    )


def compare_counts(
    d: pl.DataFrame | pl.LazyFrame, o: pl.DataFrame | pl.LazyFrame
) -> tuple[dict, pl.Series]:
    """DIAMOND's lines (d) against another mapper's (o), mate, qseqid, sseqid, bitscore each: the
    counts of `compare_lines` and the picks' scores. Per-mate group-bys and joins on the streaming
    engine, no sort or window over every line."""
    m, d, o = ["mate", "qseqid"], d.lazy(), o.lazy()

    def run(q: pl.LazyFrame) -> pl.DataFrame:
        return q.collect(engine="streaming")

    def best(x: pl.LazyFrame) -> pl.LazyFrame:
        return x.group_by(m).agg(B=pl.col("bitscore").max())

    def tied(x: pl.LazyFrame) -> pl.LazyFrame:
        """each mate's lines within TIE of its best (equivalents score alike)"""
        return x.join(best(x), on=m).filter(pl.col("bitscore") >= pl.col("B") - TIE)

    dB, oB = run(best(d)), run(best(o))
    both = dB.join(oB, on=m, how="semi").height
    # DIAMOND's top line (the smallest protein of its best on a tie), among the other's proteins
    top = d.join(dB.lazy(), on=m).filter(pl.col("bitscore") == pl.col("B"))
    top = top.group_by(m).agg(pl.col("sseqid").min())
    same = run(top.join(o.select(*m, "sseqid"), on=[*m, "sseqid"], how="semi")).height
    # tie-aware: DIAMOND's tied best set against the other's tied best picks, and DIAMOND's own
    # score of the other's best pick over DIAMOND's best (0 where DIAMOND has no line for it)
    opick = tied(o).select(*m, "sseqid")
    tie = run(
        opick.join(tied(d).select(*m, "sseqid"), on=[*m, "sseqid"], how="semi").select(m).unique()
    ).height
    pick = run(
        opick.join(d.select(*m, "sseqid", "bitscore"), on=[*m, "sseqid"], how="left")
        .group_by(m)
        .agg(pl.col("bitscore").max().fill_null(0.0))
        .join(dB.lazy(), on=m)
        .select(r=pl.col("bitscore") / pl.col("B"))
    )["r"]
    counts = {
        "diamond_mates": dB.height,
        "other_mates": oB.height,
        "both": both,
        "same": same,
        "tie": tie,
        "other_only_mates": oB.join(dB, on=m, how="anti").height,
    }
    return counts, pick


def summary(parts: list[tuple[dict, pl.Series]]) -> dict:
    """`compare_counts` of each bucket of mates as one comparison."""
    c = {k: sum(p[0][k] for p in parts) for k in parts[0][0]}
    pick = pl.concat([p[1] for p in parts])
    n = max(c["diamond_mates"], 1)
    return {
        "diamond_mates": c["diamond_mates"],
        "other_mates": c["other_mates"],
        "of_diamond_aligned": c["both"] / n,
        "of_diamond_best_protein": c["same"] / n,
        "of_diamond_best_tied": c["tie"] / n,
        "pick_score_median": float(pick.median() or 0),
        "pick_score_95": float((pick >= 0.95).mean() or 0),
        "other_only_mates": c["other_only_mates"],
    }


def compare_lines(d: pl.DataFrame | pl.LazyFrame, o: pl.DataFrame | pl.LazyFrame) -> dict:
    return summary([compare_counts(d, o)])


def lean_hits(paths: list[Path], bucket: int = 0, buckets: int = 1) -> pl.LazyFrame:
    """As `hits`, lazily and small (a library's tier 2 is hundreds of millions of lines; string
    keys crashed Polars on ERR6785304 at 64 GB): the mate's name hashed, the protein an int, only
    the mates whose hash falls in `bucket` of `buckets`."""
    return pl.concat(
        [
            pl.scan_csv(
                p,
                separator="\t",
                has_header=False,
                new_columns=[f"c{i}" for i in range(ncols(p))],
                schema_overrides={"c0": pl.String, "c1": pl.Int64},
            )
            .select(
                mate=pl.lit(m, pl.Int8),
                qseqid=pl.col("c0").hash(seed=1),
                sseqid=pl.col("c1"),
                bitscore=pl.col("c4" if ncols(p) == 6 else "c2").cast(pl.Float32),
            )
            .filter(pl.col("qseqid") % buckets == bucket)
            for m, p in enumerate(paths, 1)
            if Path(p).stat().st_size
        ]
        or [
            pl.LazyFrame(
                schema={
                    "mate": pl.Int8,
                    "qseqid": pl.UInt64,
                    "sseqid": pl.Int64,
                    "bitscore": pl.Float32,
                }
            )
        ],
    )


def compare(a: argparse.Namespace) -> None:
    # a pass a bucket of mates: memory a bucket's lines, each file read once a pass
    parts = [
        compare_counts(lean_hits(a.diamond, b, a.buckets), lean_hits(a.other, b, a.buckets))
        for b in range(a.buckets)
    ]
    out = {"name": a.name, **summary(parts)}
    Path(f"{a.out}.compare.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


def check() -> None:
    names = ["ERR1.5/1 x", "ERR1.5 merged", "ERR1.5_2", "ERR1.5_12", "ERR1.5"]
    got = pl.Series(names).to_frame("r").select(pair_of(pl.col("r")))["r"].to_list()
    assert got == ["ERR1.5", "ERR1.5", "ERR1.5", "ERR1.5_12", "ERR1.5"], got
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
    # a's pick p2 is 4 bits under p1 (not tied); DIAMOND scores it 46/50
    assert c["of_diamond_best_tied"] == 0 and c["pick_score_median"] == 0.92, c
    # p2 at 49.5 ties p1: the other's pick counts
    d2 = d.with_columns(bitscore=pl.Series([50.0, 49.5, 40]))
    c = compare_lines(d2, o.with_columns(mate=pl.lit(1, pl.Int8)))
    assert c["of_diamond_best_tied"] == 0.5 and c["pick_score_95"] == 1.0, c
    # tier 2: a call-format line on protein 1 brings its equivalent 7; protein 3 has none
    import tempfile

    with tempfile.TemporaryDirectory() as t:
        cls, ln, out = Path(t, "c.parquet"), Path(t, "l.tsv"), Path(t, "p.tsv")
        pl.DataFrame(
            {"protein": ["MGYP000000000001"], "equivalents": [["MGYP000000000007"]]}
        ).write_parquet(cls)
        ln.write_text(
            "R.1\t1\t50.0\t1\t90\t1\t30\t1\t30\t100.0\t30\nR.2\t3\t40.0\t90\t1\t1\t30\t-2\t30\t100.0\t30\n"
        )
        tier2(argparse.Namespace(lines=[ln], classes=cls, out=out))
        # R.1 in forward frame 1 (bit 0), R.2 in reverse frame 2 (seedmap's frame 4)
        assert out.read_text() == "R.1\t1,7\t1,0\nR.2\t3\t16,0\n", out.read_text()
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
    cm.add_argument("--buckets", type=int, default=8)
    cm.add_argument("--out", required=True)
    g = sub.add_parser("gather")
    g.add_argument("--reads", type=Path, required=True)
    g.add_argument("--ref", type=Path, required=True)
    g.add_argument("--diamond", type=Path, nargs="+", required=True)
    g.add_argument("--out", required=True)
    g.add_argument("--floor", type=float, default=0.4)
    tg = sub.add_parser("targets")
    tg.add_argument("--reads", type=Path, nargs="+", required=True)
    tg.add_argument("--release", required=True)
    tg.add_argument("--out-dir", type=Path, required=True)
    tg.add_argument("--floor", type=float, default=0.4)
    tg.add_argument("--threads", type=int, default=8)
    tg.add_argument("--buckets", type=int, default=16)
    t2 = sub.add_parser("tier2")
    t2.add_argument("--lines", type=Path, nargs="+", required=True)
    t2.add_argument("--classes", type=Path, required=True)
    t2.add_argument("--out", type=Path, required=True)
    cv = sub.add_parser("covered")
    cv.add_argument("--reads", type=Path, required=True)
    cv.add_argument("--pairs", type=Path, required=True)
    cv.add_argument("--full", type=Path, nargs="+", required=True)
    cv.add_argument("--out", required=True)
    cv.add_argument("--floor", type=float, default=0.4)
    cv.add_argument("--buckets", type=int, default=8)
    sub.add_parser("check")
    a = p.parse_args()
    run = {
        "ref": ref,
        "refs": refs,
        "measure": measure,
        "gather": gather,
        "compare": compare,
        "targets": targets,
        "tier2": tier2,
        "covered": covered,
    }
    run.get(a.cmd, lambda _: check())(a)


if __name__ == "__main__":
    main()
