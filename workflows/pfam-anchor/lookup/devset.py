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
      --trace N: N reads on truth gene domains a sample traced through bundle-query:
      RUN/S.trace.parquet (each read's outcome: right, tie_lost, or the stage its truth fell out
      at) and trace_* shares in the summary.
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


def footprint_gb(pgid: int) -> float:
    """The memory of a process group as top's MEM (macOS's footprint: compressed and swapped pages
    too, which ps's RSS leaves out: RSS read 4.6 GB when the footprint was 14 GB)."""
    ps = subprocess.run(["ps", "-A", "-o", "pid=,pgid="], capture_output=True, text=True).stdout
    pids = [p for p, g in (x.split() for x in ps.splitlines()) if int(g) == pgid]
    if not pids:
        return 0.0
    cmd = ["top", "-l", "1", "-stats", "pid,mem"] + [y for p in pids for y in ("-pid", p)]
    out = subprocess.run(cmd, capture_output=True, text=True).stdout.splitlines()
    unit = {"B": 2**-30, "K": 2**-20, "M": 2**-10, "G": 1.0, "T": 2**10}
    total = 0.0
    head = next((i for i, x in enumerate(out) if x.startswith("PID")), len(out))
    for line in out[head + 1 :]:
        m = re.fullmatch(r"\s*\d+\s+([\d.]+)([BKMGT])[+-]?\s*", line)
        if m:
            total += float(m[1]) * unit[m[2]]
    return total


def watched(cmd: list[str], log: Path, max_gb: float, env: dict | None = None) -> dict:
    """Run cmd, its stderr and stdout to log; kill its process group past max_gb of memory
    footprint (a laptop run with no cap crashed it). Wall, CPU and peak GB."""
    t0, peak = time.time(), 0.0
    c0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    with open(log, "w") as f:
        child = subprocess.Popen(
            cmd, stdout=f, stderr=subprocess.STDOUT, start_new_session=True, env=env
        )
        while child.poll() is None:
            peak = max(peak, footprint_gb(child.pid))
            if peak > max_gb:
                os.killpg(child.pid, signal.SIGKILL)
                child.wait()
                sys.exit(f"killed at {peak:.1f} GB (--max-gb {max_gb}); {log}")
            time.sleep(1)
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


STAGES = ["absent", "first_stage", "column_cut", "banded_lower", "tied"]


def lookup(a, d: Path, s: str, allowed: list[str] | None, trace: pl.DataFrame | None) -> tuple:
    """bundle.py profile on sample s (only `allowed` families if given; qids mapped back to the
    devset's). trace: qid, units (comma-joined) for LOOKUP_TRACE. -> (row, reads path, trace)."""
    aln, o, env = d / f"samples/{s}.alignments.parquet", a.out / s, dict(os.environ)
    dqid = None
    if allowed is not None:
        x = pl.read_parquet(aln).with_row_index("dqid").filter(pl.col("pfam").is_in(allowed))
        dqid = x["dqid"]
        aln = a.out / f"{s}.input.parquet"
        x.drop("dqid").write_parquet(aln)
    if trace is not None:
        t = (
            trace
            if dqid is None
            else trace.join(
                dqid.to_frame().with_row_index("iq"), left_on="qid", right_on="dqid"
            ).select(qid="iq", units="units")
        )
        t.write_csv(f"{o}.trace.in", separator="\t", include_header=False, quote_style="never")
        env |= {"LOOKUP_TRACE": f"{o}.trace.in", "LOOKUP_TRACE_OUT": f"{o}.trace.tsv"}
    cmd = [sys.executable, str(HERE / "bundle.py"), "profile", "--bundle", str(d / "bundle")]
    cmd += ["--parquet", str(aln), "--out", str(o)]
    cmd += ["--k", str(a.k), "--second", str(a.second), "--margin", str(a.margin)]
    cmd += ["--floor", str(a.floor), "--threads", str(a.threads)]
    env["POLARS_MAX_THREADS"] = str(a.threads)
    log = a.out / f"{s}.log"
    row = watched(cmd, log, a.max_gb, env) | timers(log)
    summary = json.loads(Path(f"{o}.summary.json").read_text())
    row |= {k: v for k, v in summary.items() if isinstance(v, int)}
    reads, traced = Path(f"{o}.reads.parquet"), None
    if trace is not None:
        traced = pl.read_csv(f"{o}.trace.tsv", separator="\t")
    if dqid is not None:
        r = pl.read_parquet(reads)
        r.with_columns(qid=dqid.gather(r["qid"]).cast(r["qid"].dtype)).write_parquet(reads)
        if traced is not None:
            traced = traced.with_columns(qid=dqid.gather(traced["qid"]).cast(pl.Int64))
        aln.unlink()
    return row, reads, traced


def sample_trace(
    d: Path, s: str, rg: pl.DataFrame, truth, n: int, seed: int, allowed
) -> pl.DataFrame:
    """n reads on a truth gene domain, at random: qid, units (the domain's closest clusters)."""
    sys.path.insert(0, str(HERE))
    from zymo_truth import truth_sets

    al = pl.read_parquet(d / f"samples/{s}.alignments.parquet", columns=["pfam"])
    al = al.with_row_index("qid").with_columns(pl.col("qid").cast(pl.UInt32))
    if allowed is not None:
        al = al.filter(pl.col("pfam").is_in(allowed))
    on = rg.join(al, on="qid").join(truth_sets(truth), on=["gene", "pfam"])
    qs = on.select("qid").unique().sort("qid").sample(min(n, on["qid"].n_unique()), seed=seed)
    return (
        on.join(qs, on="qid")
        .group_by("qid")
        .agg(units=pl.col("protein").unique().sort().cast(pl.String).str.join(","))
        .sort("qid")
    )


def stages(traced: pl.DataFrame, calls: pl.DataFrame) -> pl.DataFrame:
    """Per traced read: the furthest stage any of its truth units reached (STAGES), and whether
    the call is right (one of the units) or the units were tied and the EM named another."""
    t = traced.with_columns(
        stage=pl.when(pl.col("found") == 0)
        .then(0)
        .when(pl.col("kept") == 0)
        .then(1)
        .when(pl.col("col") < pl.col("cut"))
        .then(2)
        .when(pl.col("tied") == 0)
        .then(3)
        .otherwise(4)
    )
    per = t.group_by("qid").agg(
        pl.col("stage").max(),
        units=pl.col("unit"),
        band_gap=(pl.col("band_best") - pl.col("band")).min(),
        col_rank=pl.col("col_rank").min(),
    )
    c = calls.select(pl.col("qid").cast(pl.Int64), "protein")
    per = per.with_columns(pl.col("qid").cast(pl.Int64)).join(c, on="qid", how="left")
    right = pl.col("units").list.contains(pl.col("protein"))
    return per.with_columns(
        right=right.fill_null(False),
        outcome=pl.when(right.fill_null(False))
        .then(pl.lit("right"))
        .when(pl.col("stage") == 4)
        .then(pl.lit("tie_lost"))
        .otherwise(pl.col("stage").replace_strict(dict(enumerate(STAGES)))),
    )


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
    settings["cand"] = os.environ.get("LOOKUP_CAND", "")
    allowed = None
    if a.max_family_gb:
        fams = pl.read_csv(d / "bundle/families.tsv", separator="\t", has_header=False)
        fams = fams.filter(pl.col("column_6") <= a.max_family_gb * 1e9)
        allowed = [f"PF{x:05d}" for x in fams["column_1"]]
    rows = []
    for s in samples:
        row = {"sample": s, **settings}
        has_truth = s in TRUTH_OF
        truth = pl.read_parquet(d / f"truth/{TRUTH_OF[s]}.reads.parquet") if has_truth else None
        rg = genes(d, s) if has_truth else None
        if a.baseline:
            reads = d / f"samples/{s}.baseline.reads.parquet"
            if allowed is not None:
                x = pl.read_parquet(reads).filter(pl.col("pfam").is_in(allowed))
                reads = a.out / f"{s}.baseline.reads.parquet"
                x.write_parquet(reads)
        else:
            tr = None
            if a.trace and has_truth:
                tr = sample_trace(d, s, rg, truth, a.trace, a.seed, allowed)
            got, reads, traced = lookup(a, d, s, allowed, tr)
            row |= got
        # the cost to the next step: candidates a called read, and the distinct proteins over every
        # candidate list (the named protein where a read has none), which DIAMOND maps every read to
        bc = best_calls(reads, a.floor)
        if "proteins" in bc.columns:
            cands = bc.select(
                pl.coalesce(
                    pl.col("proteins"),
                    pl.concat_list(
                        pl.format("MGYP{}", pl.col("protein").cast(pl.String).str.zfill(12))
                    ),
                )
            )
            row["cands_per_read"] = round(float(cands.to_series().list.len().mean() or 0), 3)
            row["reference_proteins"] = cands.to_series().explode().n_unique()
        row["named_proteins"] = bc["protein"].n_unique()
        cl = Path(str(reads).replace(".reads.parquet", ".classes.parquet"))
        if cl.exists():  # the reference's proteins, with the equivalents reported beside them
            eq = pl.read_parquet(cl)
            row["reported_proteins"] = row.get("reference_proteins", 0) + int(
                eq["equivalents"].list.len().sum() or 0
            )
        if has_truth:
            calls = best_calls(reads, a.floor).with_columns(pl.col("qid").cast(pl.UInt32))
            cl = Path(str(reads).replace(".reads.parquet", ".classes.parquet"))
            per, out = score(calls, rg, truth, classes=pl.read_parquet(cl) if cl.exists() else None)
            per.write_parquet(a.out / f"{s}.domains.parquet")
            row |= out
            if not a.baseline and a.trace:
                every = pl.read_parquet(reads).with_columns(
                    protein=pl.col("protein").str.slice(4).cast(pl.Int64)
                )
                st = stages(traced, every)
                st.write_parquet(a.out / f"{s}.trace.parquet")
                n = st.group_by("outcome").len()
                row |= {f"trace_{k}": v / st.height for k, v in n.iter_rows()}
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
    # traced reads: 1 right; 2 tied but named another; 3 its unit under the cut; 4 absent; 5's two
    # units: one not kept, one beaten in the banded score (the furthest, banded_lower, counts)
    tr = pl.DataFrame(
        {
            "qid": [1, 2, 3, 4, 5, 5],
            "unit": [10, 20, 30, 40, 50, 51],
            "found": [1, 1, 1, 0, 1, 1],
            "kept": [1, 1, 1, 0, 0, 1],
            "col": [90, 90, 10, None, 5, 80],
            "cut": [50, 50, 50, None, 50, 50],
            "band": [100, 100, 20, None, 0, 70],
            "band_best": [100, 100, 100, None, 90, 90],
            "col_rank": [0, 0, 9, None, 99, 3],
            "tied": [1, 1, 0, 0, 0, 0],
        }
    )
    calls = pl.DataFrame({"qid": [1, 2, 3, 4, 5], "protein": [10, 21, 31, None, 52]})
    st = stages(tr, calls).sort("qid")
    want = ["right", "tie_lost", "column_cut", "absent", "banded_lower"]
    assert st["outcome"].to_list() == want, st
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
    r.add_argument("--trace", type=int, default=0, help="reads a sample traced (LOOKUP_TRACE)")
    r.add_argument("--seed", type=int, default=0)
    r.add_argument("--max-family-gb", type=float, help="only families whose block is this or less")
    sub.add_parser("check")
    a = p.parse_args()
    cmds = {"pick": pick, "alignments": alignments, "run": run, "check": lambda _: check()}
    cmds[a.cmd](a)


if __name__ == "__main__":
    main()
