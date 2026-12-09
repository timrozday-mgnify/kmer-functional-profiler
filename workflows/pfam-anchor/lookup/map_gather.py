"""A gather over a whole sample's kap map lines: each mate's protein by an EM over every mate, not
the sampled few alone (hpc/kfp-ablations/lookup-expect, scored by zymo_expect.py score --calls).

  map_gather.py run --map S_pfam_map.r1.tsv.gz [r2] --pairs PREFIX.lines.parquet
                    --lookup-reads S_pfam_lookup.reads.parquet
                    --classes S_pfam_lookup.classes.parquet
                    --out PREFIX [--scale 0.25 0.5] [--prior-weight 1 3 10] [--iters 100 ...]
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
        On ERR2984773 (2026-12-08): on its 20k sampled pairs alone em_lookup was 78.6-78.9% right
        at S 0.25-0.5 and W 3-10; over all 8.8M pairs em_flat_s0.25 was 81.6%, em_lookup 78.7-80.2%
        and the lookup's tie-break within 4 bits 77.0%.
        With several --iters, each method's calls at each, PREFIX.gather_<method>_it<N>.parquet
        (one EM run a method, its answer taken at each count).
        On ERR2984773's sampled pairs alone, 25 to 2000 iterations were 69.4-69.5% right (em_flat
        s0.25), the log-likelihood flat from 200 (2026-12-09).
        and PREFIX.gather.json: mates, lines, proteins, each method's iterations and log-likelihood
  map_gather.py check

Clean lines only (zymo_lookup.clean), each mate's best per protein. A mate is a query of one map
file: DIAMOND writes a query's lines together, so mates are numbered by runs of the query as the
file streams. About 50 bytes a line at the peak (np.unique over the proteins), 32 in the EM: a 50M-
pair run at 10 lines a mate (1G lines) fits in 64 GB.
"""

import argparse
import itertools
import json
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zymo_lookup import WIDE  # noqa: E402
from zymo_truth import abundance  # noqa: E402

CHUNK = 5_000_000  # lines read at a time
BY = ["pair", "mate"]
# a btop pair (read, protein) with a stop of the read facing X, or a frameshift: zymo_lookup.clean
UNCLEAN = r"[/\\]|^(?:..)*\*X"


def pair_of(q: pl.Expr) -> pl.Expr:
    return q.str.replace(r"(?:/[12]|_[12])$", "")


def chunks(path: Path) -> Iterator[bytes]:
    """CHUNK lines at a time, cut between two queries, never inside one."""
    with subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE) as z:
        assert z.stdout is not None
        carry: list[bytes] = []
        while more := list(itertools.islice(z.stdout, CHUNK)):
            lines = carry + more
            q = lines[-1].split(b"\t", 1)[0] + b"\t"
            k = len(lines)
            while k and lines[k - 1].startswith(q):
                k -= 1
            carry = lines[k:]
            if k:
                yield b"".join(lines[:k])
        if carry:
            yield b"".join(carry)
    if z.returncode:
        raise RuntimeError(f"gzip -dc {path}: exit {z.returncode}")


def lines(paths: list[Path], pairs: pl.Series):
    """m (mate), protein and gap (bits under the mate's best) over every line, and the lines of
    the pairs in pairs: (i, pair, mate, protein, gap), i the line's index."""
    ms, ps, gs, want = [], [], [], []
    nm = n = 0
    for mate, path in enumerate(paths, 1):
        for buf in chunks(path):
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
            d = (
                d.filter(~pl.col("btop").str.replace_all(r"\d+", "").str.contains(UNCLEAN))
                .with_columns(m=(pl.col("q") != pl.col("q").shift()).fill_null(True).cum_sum())
                .group_by("m", "q", "protein")
                .agg(pl.col("bits").cast(pl.Float32).max())
                .with_columns(
                    m=(pl.col("m").cast(pl.Int64) - 1 + nm).cast(pl.Int32),
                    gap=pl.col("bits") - pl.col("bits").max().over("m"),
                )
            )
            if not d.height:
                continue
            want.append(
                d.with_row_index("i", offset=n)
                .filter(pair_of(pl.col("q")).is_in(pairs.implode()))
                .select(
                    pl.col("i").cast(pl.Int64),
                    pair=pair_of(pl.col("q")),
                    mate=pl.lit(mate, pl.Int8),
                    protein="protein",
                    gap="gap",
                )
            )
            ms.append(d["m"].to_numpy())
            ps.append(d["protein"].to_numpy())
            gs.append(d["gap"].to_numpy())
            nm, n = int(d["m"].max()) + 1, n + d.height
    return np.concatenate(ms), np.concatenate(ps), np.concatenate(gs), pl.concat(want)


def em(m, p, like, prior, nm: int, marks: list[int]):
    """At each iteration count in marks: (count, pi over proteins (in mates), each line's
    posterior w (float32, in place of a float64 copy a line), the log-likelihood, the iterations
    run), with prior pseudo-mates added at every step. Stops when pi moves under a thousandth of a
    mate (float32 posteriors summed over millions of mates are not finer); the marks past it get
    that answer. w is one array, rewritten: use it before the next."""
    pi = np.full(prior.size, nm / prior.size) + prior
    w = np.empty_like(like)
    for i in range(1, max(marks) + 1):
        np.multiply(like, pi.astype(np.float32)[p], out=w)
        tot = np.bincount(m, w, minlength=nm)
        tot[tot == 0] = 1  # every line of the mate underflowed: leave it at 0
        ll = float(np.log(tot).sum() - nm * np.log(pi.sum()))
        np.divide(w, tot.astype(np.float32)[m], out=w)
        new = np.bincount(p, w, minlength=pi.size) + prior
        done = np.abs(new - pi).max() < 1e-3
        pi = new
        for k in sorted(marks):
            if k == i or (done and k > i):
                yield k, pi, w, ll, i
        if done:
            return


def gather(m, protein, gap, want, n0, scales, weights, iters):
    """The methods' calls (pair, mate, protein) for the mates in want, and run figures."""
    uniq, p = np.unique(protein, return_inverse=True)
    del protein
    p = p.astype(np.int32)
    nm = int(m[-1]) + 1
    look = (
        pl.DataFrame({"protein": uniq})
        .join(n0, on="protein", how="left", maintain_order="left")["n"]
        .fill_null(0)
        .to_numpy()
        + 1.0
    )
    look /= look.sum()
    info = {"mates": nm, "lines": int(m.size), "proteins": int(uniq.size)}
    idx, kp = want["i"].to_numpy(), p[want["i"].to_numpy()]
    out = {}

    def pick(score):
        k = want.with_columns(w=pl.Series(score))
        k = k.sort(["w", "gap", "protein"], descending=[True, True, False])
        return k.group_by("pair", "mate").first().select("pair", "mate", "protein")

    for sc in scales:
        like = np.exp2(np.float32(sc) * gap)
        priors = {f"em_flat_s{sc:g}": np.zeros(uniq.size)}
        priors |= {f"em_lookup_s{sc:g}_w{wt:g}": look * wt * nm for wt in weights}
        for name, prior in priors.items():
            for k, pi, w, ll, it in em(m, p, like, prior, nm, iters):
                # one mark: the names as they were; several: each mark's calls, _it<k>
                sfx = f"_it{k}" if len(iters) > 1 else ""
                info[f"{name}{sfx}"] = {"iterations": it, "loglik": ll}
                out[f"{name}{sfx}"] = pick(w[idx])
                if name.startswith("em_flat"):
                    # the protein's mates, not this mate's posterior, among lines within WIDE bits
                    out[f"map4_s{sc:g}{sfx}"] = pick(np.where(gap[idx] >= -WIDE, pi[kp], -1.0))
        del like
    return out, info


def run(a: argparse.Namespace) -> None:
    pairs = pl.read_parquet(a.pairs, columns=["pair"])["pair"].unique()
    classes = pl.read_parquet(a.classes) if a.classes else None
    n0 = abundance(a.lookup_reads, classes)
    m, protein, gap, want = lines(a.map, pairs)
    out, info = gather(m, protein, gap, want, n0, a.scale, a.prior_weight, a.iters)
    for name, c in out.items():
        c.write_parquet(f"{a.out}.gather_{name}.parquet")
    Path(f"{a.out}.gather.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info), file=sys.stderr)


def check() -> None:
    """Two proteins, 1 and 2, tie on every mate but one, where 1 is 10 bits better: the sample
    holds 1 more often, so every tied mate goes to 1. Mate r3/2's only line has a frameshift.
    Chunks of 2 lines cut r1/1's lines from r2/1's, never inside a query."""
    global CHUNK
    rows = {
        1: [
            ("r1/1", 1, 50.0, "30"),
            ("r1/1", 2, 50.0, "30"),
            ("r1/1", 2, 20.0, "30"),
            ("r2/1", 1, 60.0, "30"),
            ("r2/1", 2, 50.0, "30"),
            ("r3/1", 1, 40.0, "30"),
            ("r3/1", 2, 40.0, "30"),
        ],
        2: [("r1/2", 2, 60.0, "30"), ("r1/2", 1, 59.5, "30"), ("r3/2", 2, 60.0, "3/A26")],
    }
    CHUNK = 2
    with tempfile.TemporaryDirectory() as d:
        paths = []
        for mate, rs in rows.items():
            f = Path(d) / f"r{mate}.tsv"
            f.write_text(
                "".join(f"{q}\t{p}\t{b}\t1\t30\t1\t30\t1\t{bt}\t99\t30\n" for q, p, b, bt in rs)
            )
            subprocess.run(["gzip", str(f)], check=True)
            paths.append(Path(f"{f}.gz"))
        assert [c.count(b"\n") for c in chunks(paths[0])] == [3, 2, 2]
        m, protein, gap, want = lines(paths, pl.Series(["r1", "r2", "r3"]))
    assert m.size == 8 and sorted(set(m)) == [0, 1, 2, 3], m  # a best per protein, r3/2 dropped
    assert want.height == 8, want
    n0 = pl.DataFrame({"protein": [2], "n": [100]}, schema_overrides={"protein": pl.Int64})
    out, info = gather(m, protein, gap, want, n0, [1.0], [1.0], [200])
    assert info["mates"] == 4 and info["proteins"] == 2, info

    def calls(name):
        return dict(out[name].select(pl.concat_str("pair", "mate"), "protein").rows())

    assert calls("em_flat_s1") == {"r11": 1, "r12": 1, "r21": 1, "r31": 1}, calls("em_flat_s1")
    assert calls("map4_s1") == {"r11": 1, "r12": 1, "r21": 1, "r31": 1}, calls("map4_s1")
    # the lookup's 100 calls of 2 outweigh 4 mates: the ties go to 2, r2/1 keeps 1 (1024x likelier)
    assert calls("em_lookup_s1_w1") == {"r11": 2, "r12": 2, "r21": 1, "r31": 2}, calls(
        "em_lookup_s1_w1"
    )
    # several marks: each one's calls, the ones past convergence its answer
    out2, info2 = gather(m, protein, gap, want, n0, [1.0], [1.0], [1, 200])
    assert set(out2) >= {"em_flat_s1_it1", "em_flat_s1_it200", "map4_s1_it200"}, out2.keys()
    assert out2["em_flat_s1_it200"].sort(BY).equals(out["em_flat_s1"].sort(BY))
    assert info2["em_flat_s1_it1"]["iterations"] == 1, info2
    assert info2["em_flat_s1_it200"]["iterations"] == info["em_flat_s1"]["iterations"] < 200, info2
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
    r.add_argument("--iters", type=int, nargs="+", default=[100])
    r.add_argument("--prior-weight", type=float, nargs="+", default=[1.0, 3.0, 10.0])
    r.add_argument("--out", required=True)
    sub.add_parser("check")
    a = ap.parse_args()
    run(a) if a.cmd == "run" else check()


if __name__ == "__main__":
    main()
