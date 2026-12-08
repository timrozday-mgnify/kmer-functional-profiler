"""A gather over a whole sample's kap map lines: each mate's protein by an EM over every mate, not
the sampled few alone (hpc/kfp-ablations/lookup-expect, scored by zymo_expect.py score --calls).

  map_gather.py run --map S_pfam_map.r1.tsv.gz [r2] --pairs PREFIX.lines.parquet
                    --lookup-reads S_pfam_lookup.reads.parquet
                    --classes S_pfam_lookup.classes.parquet
                    --out PREFIX [--scale 0.25 0.5] [--prior-weight 1 3 10] [--iters 100]
        PREFIX.gather_<method>.parquet (pair, mate, protein) for the pairs in --pairs (the bench's
        sampled pairs), one file a method, for each scale S and prior weight W:
          em_flat_sS        P(protein | mate) ~ pi * 2^(S * bits), pi started flat, re-estimated
                            over every mate of the sample
          em_lookup_sS_wW   the same with the lookup's counts (plus one) as a prior: pseudo-mates
                            added at every step, W times the sample's mates in all (a start alone
                            fades: the EM converges to em_flat's answer)
          map4_sS           within WIDE (4) bits of the mate's best, the protein em_flat gives
                            most mates: the abundance tie-break with the map's counts, not the
                            lookup's
        On ERR2984773's 20k sampled pairs alone (2026-12-08), em_lookup was 78.6-78.9% right at
        S 0.25-0.5 and W 3-10, against 77.5% for the lookup's tie-break within 4 bits.
        and PREFIX.gather.json: mates, lines, proteins, iterations
  map_gather.py check

Clean lines only (zymo_lookup.clean). A mate is (pair, mate), pair as zymo_lookup.PAIR (the read's
id less /1, /2, _1 or _2), hashed to 64 bits to hold hundreds of millions of lines; a collision
merges two mates, at 1e8 mates about one in 1e11 pairs of them.
"""

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zymo_lookup import WIDE  # noqa: E402
from zymo_truth import abundance  # noqa: E402

CHUNK = 5_000_000  # lines read at a time
# a btop pair (read, protein) with a stop of the read facing X, or a frameshift: zymo_lookup.clean
UNCLEAN = r"[/\\]|^(?:..)*\*X"


def pair_of(q: pl.Expr) -> pl.Expr:
    return q.str.replace(r"(?:/[12]|_[12])$", "")


def lines(paths: list[Path]) -> pl.DataFrame:
    """(h, mate, protein, bits): each mate's clean lines, its best per protein."""
    parts = []
    for mate, path in enumerate(paths, 1):
        z = subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE)
        assert z.stdout is not None
        while True:
            buf = b"".join(z.stdout.readline() for _ in range(CHUNK))
            if not buf:
                break
            d = pl.read_csv(
                buf,
                separator="\t",
                has_header=False,
                columns=[0, 1, 2, 8],
                new_columns=["q", "protein", "bits", "btop"],
                schema_overrides={"q": pl.String, "protein": pl.Int64, "bits": pl.Float32},
                infer_schema=False,
                quote_char=None,
            )
            parts.append(
                d.filter(~pl.col("btop").str.replace_all(r"\d+", "").str.contains(UNCLEAN))
                .select(
                    h=pair_of(pl.col("q")).hash(seed=0),
                    mate=pl.lit(mate, pl.Int8),
                    protein="protein",
                    bits=pl.col("bits").cast(pl.Float32),
                )
                .group_by("h", "mate", "protein")
                .agg(pl.col("bits").max())
            )
        if z.wait():
            raise RuntimeError(f"gzip -dc {path}: exit {z.returncode}")
    # a mate's lines can straddle two chunks
    return pl.concat(parts).group_by("h", "mate", "protein").agg(pl.col("bits").max())


def em(m: np.ndarray, p: np.ndarray, like: np.ndarray, prior: np.ndarray, iters: int):
    """pi over proteins (in mates) and each line's posterior w, with prior pseudo-mates added at
    every step; stops when pi moves under 1e-6 of a mate."""
    nm = int(m.max()) + 1
    pi = np.full(prior.size, nm / prior.size) + prior
    w = like
    for i in range(iters):
        w = like * pi[p]
        w /= np.bincount(m, w, minlength=nm)[m]
        new = np.bincount(p, w, minlength=pi.size) + prior
        if np.abs(new - pi).max() < 1e-6:
            return new, w, i + 1
        pi = new
    return pi, w, iters


def gather(
    x: pl.DataFrame,
    n0: pl.DataFrame,
    scales: list[float],
    weights: list[float],
    iters: int,
    want: pl.DataFrame,
):
    """The methods' calls for the mates in want (h, mate), and run figures."""
    # int32 indices and float32 gaps: a full-depth sample runs to hundreds of millions of lines
    x = x.with_columns(
        m=((pl.col("h").rank("dense") - 1) * 2 + pl.col("mate") - 1).cast(pl.Int32),
        p=(pl.col("protein").rank("dense") - 1).cast(pl.Int32),
    )
    m, p = x["m"].to_numpy(), x["p"].to_numpy()
    m = np.unique(m, return_inverse=True)[1].astype(np.int32)  # mates with no clean line: none
    gap = (x["bits"] - x.select(pl.col("bits").max().over("m"))["bits"]).to_numpy()
    prot = x.select("p", "protein").unique().sort("p")
    nm = int(m.max()) + 1
    look = prot.join(n0, on="protein", how="left")["n"].fill_null(0).to_numpy() + 1.0
    look /= look.sum()
    out, info = {}, {"mates": nm, "lines": x.height, "proteins": prot.height}
    keep = (
        x.select("h", "mate", "protein", "bits", "p")
        .with_row_index("i")
        .join(want, on=["h", "mate"], how="semi")
    )
    idx, kp = keep["i"].to_numpy(), keep["p"].to_numpy()
    order = ["w", "bits", "protein"], [True, True, False]
    for sc in scales:
        like = 2.0 ** (sc * gap.astype(np.float64))
        priors = {f"em_flat_s{sc:g}": np.zeros(prot.height)}
        priors |= {f"em_lookup_s{sc:g}_w{wt:g}": look * wt * nm for wt in weights}
        for name, prior in priors.items():
            pi, w, it = em(m, p, like, prior, iters)
            info[f"{name}_iterations"] = it
            k = keep.with_columns(w=pl.Series(w[idx]))
            out[name] = k.sort(order[0], descending=order[1]).group_by("h", "mate").first()
            if name.startswith("em_flat"):
                k = keep.with_columns(w=pl.Series(pi[kp]))  # the protein's mates, not this one's
                k = k.filter(pl.col("bits") >= pl.col("bits").max().over("h", "mate") - WIDE)
                out[f"map4_s{sc:g}"] = (
                    k.sort(order[0], descending=order[1]).group_by("h", "mate").first()
                )
    return out, info


def run(a: argparse.Namespace) -> None:
    pairs = pl.read_parquet(a.pairs, columns=["pair"]).unique()
    want = pairs.with_columns(h=pl.col("pair").hash(seed=0))
    want = pl.concat([want.with_columns(mate=pl.lit(i, pl.Int8)) for i in (1, 2)])
    classes = pl.read_parquet(a.classes) if a.classes else None
    n0 = abundance(a.lookup_reads, classes)
    x = lines(a.map)
    out, info = gather(x, n0, a.scale, a.prior_weight, a.iters, want.select("h", "mate"))
    for name, c in out.items():
        c.join(want, on=["h", "mate"]).select("pair", "mate", "protein").write_parquet(
            f"{a.out}.gather_{name}.parquet"
        )
    Path(f"{a.out}.gather.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info), file=sys.stderr)


def check() -> None:
    """Two proteins, 1 and 2, tie on every mate but one, where 1 is 10 bits better: the sample
    holds 1 more often, so every tied mate goes to 1. Mate r3/2's only line has a frameshift."""
    rows = {
        1: [
            ("r1/1", 1, 50.0, "30"),
            ("r1/1", 2, 50.0, "30"),
            ("r2/1", 1, 60.0, "30"),
            ("r2/1", 2, 50.0, "30"),
            ("r3/1", 1, 40.0, "30"),
            ("r3/1", 2, 40.0, "30"),
        ],
        2: [("r1/2", 2, 60.0, "30"), ("r1/2", 1, 59.5, "30"), ("r3/2", 2, 60.0, "3/A26")],
    }
    with tempfile.TemporaryDirectory() as d:
        paths = []
        for mate, rs in rows.items():
            f = Path(d) / f"r{mate}.tsv"
            f.write_text(
                "".join(f"{q}\t{p}\t{b}\t1\t30\t1\t30\t1\t{bt}\t99\t30\n" for q, p, b, bt in rs)
            )
            subprocess.run(["gzip", str(f)], check=True)
            paths.append(Path(f"{f}.gz"))
        x = lines(paths)
        assert x.height == 8, x  # r3/2's frameshifted line dropped
        want = pl.DataFrame(
            {"pair": ["r1", "r1", "r2", "r3"], "mate": [1, 2, 1, 1]},
            schema_overrides={"mate": pl.Int8},
        )
        want = want.with_columns(h=pl.col("pair").hash(seed=0))
        n0 = pl.DataFrame({"protein": [2], "n": [100]}, schema_overrides={"protein": pl.Int64})
        out, info = gather(x, n0, [1.0], [1.0], 200, want.select("h", "mate"))
    assert info["mates"] == 4 and info["proteins"] == 2, info

    def calls(name):
        return dict(
            out[name]
            .join(want, on=["h", "mate"])
            .select(pl.concat_str("pair", "mate"), "protein")
            .rows()
        )

    assert calls("em_flat_s1") == {"r11": 1, "r12": 1, "r21": 1, "r31": 1}, calls("em_flat_s1")
    assert calls("map4_s1") == {"r11": 1, "r12": 1, "r21": 1, "r31": 1}, calls("map4_s1")
    # the lookup's 100 calls of 2 outweigh 4 mates: the ties go to 2, r2/1 keeps 1 (1024x likelier)
    assert calls("em_lookup_s1_w1") == {"r11": 2, "r12": 2, "r21": 1, "r31": 2}, calls(
        "em_lookup_s1_w1"
    )
    print("ok")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--map", type=Path, nargs="+", required=True)
    r.add_argument(
        "--pairs", type=Path, required=True, help="zymo_expect.py's PREFIX.lines.parquet"
    )
    r.add_argument("--lookup-reads", type=Path, required=True)
    r.add_argument("--classes", type=Path)
    r.add_argument("--scale", type=float, nargs="+", default=[0.25, 0.5])
    r.add_argument("--iters", type=int, default=100)
    r.add_argument("--prior-weight", type=float, nargs="+", default=[1.0, 3.0, 10.0])
    r.add_argument("--out", required=True)
    sub.add_parser("check")
    a = ap.parse_args()
    run(a) if a.cmd == "run" else check()


if __name__ == "__main__":
    main()
