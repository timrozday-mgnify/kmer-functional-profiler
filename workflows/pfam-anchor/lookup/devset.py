"""A development set of the lookup, small enough for the laptop (hpc/kfp-ablations/lookup-devset).

devset.py pick --bundle-families families.tsv --truth T.domains.parquet... --alignments A.parquet...
               --budget-gb 20 --max-family-gb 2 --out PREFIX
      PREFIX.txt (the families kept) and PREFIX.tsv (every family the truth or the reads touch:
      bytes, reads, truth, kept). The --largest truth families, then the truth's, then the
      others, by reads a byte, a family over --max-family-gb skipped, until --budget-gb of rows.
devset.py alignments --alignments S_pfam_alignments.parquet [--reads S_pfam_lookup.reads.parquet]
               --families F.txt --out PREFIX
      PREFIX.alignments.parquet: the sample's alignments of those families, sorted by family
      as bundle.py profile numbers them, so its qid is the row; orig_qid is the full run's qid.
      PREFIX.residues.faa: every row's residues, named by qid, for DIAMOND to the genes.
      PREFIX.baseline.reads.parquet: the full run's calls on those rows, by the new qid.
devset.py run --devset D --out RUN [--samples S...] [--k 2000 --second 1000 --margin 40
               --floor 0.4] [--threads 4 --max-gb 8] [--baseline]
      bundle.py profile on each sample's alignments (LOOKUP_CAND and LOOKUP_BIN pass through), then
      zymo_truth.py's score where the sample has truth. RUN/summary.tsv: a row a sample with the
      settings, wall and CPU seconds, peak GB, bundle-query's stage timers, the profile's summary
      and the score; RUN/S.domains.parquet per gene domain. --baseline scores the full run's calls
      (S.baseline.reads.parquet) instead, with no lookup. The watchdog kills a step past --max-gb.
      --max-family-gb G: only the families whose block is G GB or less (the baseline too).
devset.py check
"""

import argparse
import json
import os
import re
import resource
import signal
import subprocess
import sys
import time
from pathlib import Path

import polars as pl

acc = lambda c: pl.col(c).str.slice(2, 5).cast(pl.UInt32)  # noqa: E731


def choose(t: pl.DataFrame, budget: float, cap: float, largest: int = 0) -> pl.DataFrame:
    """t: acc, bytes, reads, truth -> with kept, in the order taken: the `largest` truth families
    under the cap (where the time and the ties are), then the truth's, then the others, each by
    reads a byte. By reads alone, 53 large families filled 15 GB (devset of 2026-12-01)."""
    big = t.filter(pl.col("truth") & (pl.col("bytes") <= cap)).top_k(largest, by="bytes")["acc"]
    t = t.with_columns(
        big=pl.col("acc").is_in(big.implode()), dense=pl.col("reads") / pl.col("bytes").clip(1)
    ).sort(["big", "truth", "dense", "acc"], descending=[True, True, True, False])
    kept, total = [], 0
    for b in t["bytes"]:
        k = b <= cap and total + b <= budget
        total += b * k
        kept.append(k)
    return t.with_columns(kept=pl.Series(kept)).drop("big", "dense")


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
    t = choose(t, a.budget_gb * 1e9, a.max_family_gb * 1e9, a.largest)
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


HERE = Path(__file__).resolve().parent
TRUTH_OF = {"ERR2984773": "std", "SRR12324253": "std", "SRR12829160": "std", "ERR2935805": "std"}
TRUTH_OF |= {"SRR23926920": "d6331", "SRR32629731": "d6331"}
TIMERS = re.compile(r"(\w[\w ]*?) ([\d.]+) s")


def watched(cmd: list[str], log: Path, max_gb: float) -> dict:
    """Run cmd, its stderr and stdout to log; kill its process group past max_gb of resident
    memory (a laptop run with no cap crashed it). Wall, CPU and peak GB."""
    t0, peak = time.time(), 0.0
    c0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    with open(log, "w") as f:
        child = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT, start_new_session=True)
        while child.poll() is None:
            ps = subprocess.run(["ps", "-A", "-o", "pgid=,rss="], capture_output=True, text=True)
            kb = sum(
                int(r)
                for g, r in (x.split() for x in ps.stdout.splitlines())
                if int(g) == child.pid
            )
            peak = max(peak, kb / 2**20)
            if peak > max_gb:
                os.killpg(child.pid, signal.SIGKILL)
                sys.exit(f"killed at {peak:.1f} GB (--max-gb {max_gb}); {log}")
            time.sleep(0.5)
    if child.returncode:
        sys.exit(f"exit {child.returncode}: {log}")
    c1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = c1.ru_utime + c1.ru_stime - c0.ru_utime - c0.ru_stime
    return {"wall_s": round(time.time() - t0, 1), "cpu_s": round(cpu, 1), "peak_gb": round(peak, 2)}


def timers(log: Path) -> dict:
    """bundle-query's stage line: read, decode, search seconds; CPU by stage; rows a read."""
    line = next((x for x in log.read_text().splitlines() if x.startswith("read ")), "")
    out = {f"t_{k.strip().replace(' ', '_')}": float(v) for k, v in TIMERS.findall(line)}
    rows = re.search(r"rows a read: (\d+) to the column score, (\d+) to the banded", line)
    if rows:
        out |= {"rows_column": int(rows[1]), "rows_banded": int(rows[2])}
    return out


def genes(d: Path, s: str) -> pl.DataFrame:
    """Each alignment's Zymo gene, from S.A.tsv once, then a Parquet beside it."""
    sys.path.insert(0, str(HERE))
    from zymo_lookup import read_genes

    p = d / f"samples/{s}.genes.parquet"
    if not p.exists():
        read_genes(d / f"samples/{s}.A.tsv").write_parquet(p)
    return pl.read_parquet(p)


def run(a: argparse.Namespace) -> None:
    sys.path.insert(0, str(HERE))
    from zymo_lookup import best_calls
    from zymo_truth import score

    d = a.devset
    a.out.mkdir(parents=True, exist_ok=True)
    samples = a.samples or sorted(
        p.name.removesuffix(".alignments.parquet")
        for p in (d / "samples").glob("*.alignments.parquet")
    )
    keys = ("k", "second", "margin", "floor", "baseline", "max_family_gb")
    settings = {k: getattr(a, k) for k in keys}
    fams = pl.read_csv(d / "bundle/families.tsv", separator="\t", has_header=False)
    fams = fams.filter(pl.col("column_6") <= (a.max_family_gb or 1e3) * 1e9)
    allowed = [f"PF{x:05d}" for x in fams["column_1"]]
    settings["cand"] = os.environ.get("LOOKUP_CAND", "")
    rows = []
    for s in samples:
        row = {"sample": s, **settings}
        aln = d / f"samples/{s}.alignments.parquet"
        if a.baseline:
            reads = d / f"samples/{s}.baseline.reads.parquet"
            if a.max_family_gb:
                x = pl.read_parquet(reads).filter(pl.col("pfam").is_in(allowed))
                reads = a.out / f"{s}.baseline.reads.parquet"
                x.write_parquet(reads)
        else:
            o = a.out / s
            if a.max_family_gb:  # the smaller families only; qids mapped back after
                x = (
                    pl.read_parquet(aln)
                    .with_row_index("dqid")
                    .filter(pl.col("pfam").is_in(allowed))
                )
                dqid = x["dqid"]
                aln = a.out / f"{s}.input.parquet"
                x.drop("dqid").write_parquet(aln)
            cmd = [
                sys.executable,
                str(HERE / "bundle.py"),
                "profile",
                "--bundle",
                str(d / "bundle"),
            ]
            cmd += ["--parquet", str(aln), "--out", str(o)]
            cmd += ["--k", str(a.k), "--second", str(a.second), "--margin", str(a.margin)]
            cmd += ["--floor", str(a.floor), "--threads", str(a.threads)]
            os.environ["POLARS_MAX_THREADS"] = str(a.threads)
            row |= watched(cmd, a.out / f"{s}.log", a.max_gb) | timers(a.out / f"{s}.log")
            row |= {
                k: v
                for k, v in json.loads(Path(f"{o}.summary.json").read_text()).items()
                if isinstance(v, int)
            }
            reads = Path(f"{o}.reads.parquet")
            if a.max_family_gb:
                r = pl.read_parquet(reads)
                r = r.with_columns(qid=dqid.gather(r["qid"]).cast(r["qid"].dtype))
                r.write_parquet(reads)
                aln.unlink()
        if s in TRUTH_OF:
            calls = best_calls(reads, a.floor).with_columns(pl.col("qid").cast(pl.UInt32))
            truth = pl.read_parquet(d / f"truth/{TRUTH_OF[s]}.reads.parquet")
            per, out = score(calls, genes(d, s), truth)
            per.write_parquet(a.out / f"{s}.domains.parquet")
            row |= out
        rows.append(row)
        print(json.dumps(row), file=sys.stderr)
    pl.DataFrame(rows, infer_schema_length=None).write_csv(
        a.out / "summary.tsv", separator="\t", float_precision=4
    )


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
    # truth first (2 over the cap), then by reads a byte: 3 fits, 4 doesn't, 5 does
    assert dict(c.select("acc", "kept").iter_rows()) == {
        1: True,
        2: False,
        3: True,
        4: False,
        5: True,
    }
    # the largest truth family under the cap first: 1 (5 bytes), then 3, then 5
    c = choose(t, 9, 20, largest=1)
    assert c.filter("kept")["acc"].to_list() == [1, 3, 5], c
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
    k.add_argument("--largest", type=int, default=5, help="truth families taken by size first")
    k.add_argument("--out", required=True)
    al = sub.add_parser("alignments")
    al.add_argument("--alignments", type=Path, required=True)
    al.add_argument("--reads", type=Path)
    al.add_argument("--families", type=Path, required=True)
    al.add_argument("--out", required=True)
    r = sub.add_parser("run")
    r.add_argument("--devset", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--samples", nargs="+")
    r.add_argument("--k", type=int, default=2000)
    r.add_argument("--second", type=int, default=1000)
    r.add_argument("--margin", type=int, default=40)
    r.add_argument("--floor", type=float, default=0.4)
    r.add_argument("--threads", type=int, default=4)
    r.add_argument("--max-gb", type=float, default=8)
    r.add_argument("--baseline", action="store_true")
    r.add_argument("--max-family-gb", type=float, help="only families whose block is this or less")
    sub.add_parser("check")
    a = p.parse_args()
    cmds = {"pick": pick, "alignments": alignments, "run": run, "check": lambda _: check()}
    cmds[a.cmd](a)


if __name__ == "__main__":
    main()
