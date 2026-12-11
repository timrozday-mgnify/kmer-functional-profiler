"""molpile against methods.py, and molpile's subsampled error models against the full fit.

parity  METHODS_ARM_DIR MOLPILE_ARM_DIR: the alt sites both report (target, col, alt), and of
        them: P(real) >= 0.5 in each, in both, mean |P difference|, the test in each; then the
        error model side by side (methods.py's err0.json, molpile's out0.model.tsv).
frac    FULL_PREFIX PREFIX...: per prefix (molpile run with --frac), its model against the full
        fit's (e_mol, e_read per Q char with >= 10^4 bases: ratio), its P >= 0.5 calls against
        the full fit's (shared, only here, only there), and its seconds (PREFIX.json).
asmtime ASMTIME_TSV: methods.py's per-component assembly seconds, by component pairs (< 1k,
        1k-10k, 10k-100k, >= 100k): components, pairs, seconds, the slowest; then the 10
        slowest components.
times   RESULTS: every RESULTS/<run>/<step>.time.txt (GNU time -v) as run, step, wall s, CPU s,
        peak RSS MB (a report still being written by another run's job is skipped).
ambig   SAM TARGETS_TSV: reads mapped (with secondaries) to the sample's targets and every other
        target the full run has, as competitors: reads whose primary is a competitor (they had
        another home), and per read the primary's AS against the best AS on another target (tie,
        within one sr mismatch (10), more, none), split by whether the primary is a sample target.
"""

# ruff: noqa: SIM115

import json
import sys
from collections import Counter
from pathlib import Path


def sites(path):
    out = {}
    for line in list(open(path))[2:]:
        t, c, _, a, _, _, _, p, _, ts, *_ = line.rstrip("\n").split("\t")
        out[(t, c, a)] = (float(p), int(ts))
    return out


def model(path):
    """{"emol": rate, char: (e_read, bases)} from molpile's model.tsv or methods.py's json."""
    if path.endswith(".json"):
        m = json.load(open(path))
        out = {"emol": m["emol"]}
        for c, r in m["qrate"].items():
            out[c] = (r, m["n"]["read_bases"].get(c, 0))
        return out
    out = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "emol":
            out["emol"] = float(f[1])
        elif f[0] == "q":
            out[f[1]] = (float(f[2]), int(f[4]))
    return out


def parity(mdir, rdir):
    a, b = sites(f"{mdir}/out0.snv.tsv"), sites(f"{rdir}/out0.snv.tsv")
    both = a.keys() & b.keys()
    pa = {k for k in both if a[k][0] >= 0.5}
    pb = {k for k in both if b[k][0] >= 0.5}
    dp = sum(abs(a[k][0] - b[k][0]) for k in both) / max(1, len(both))
    print(f"sites: methods {len(a)}, molpile {len(b)}, both {len(both)}")
    print(
        f"  of both: P>=0.5 methods {len(pa)}, molpile {len(pb)}, both {len(pa & pb)}; "
        f"mean |dP| {dp:.4f}"
    )
    ta = {k for k in both if a[k][1]}
    tb = {k for k in both if b[k][1]}
    print(f"  test: methods {len(ta)}, molpile {len(tb)}, both {len(ta & tb)}")
    pa_all = {k for k, v in a.items() if v[0] >= 0.5}
    pb_all = {k for k, v in b.items() if v[0] >= 0.5}
    print(
        f"  all P>=0.5: methods {len(pa_all)}, molpile {len(pb_all)}, both {len(pa_all & pb_all)}"
    )
    try:
        ma, mb = model(f"{mdir}/err0.json"), model(f"{rdir}/out0.model.tsv")
    except FileNotFoundError:
        return
    print(f"  e_mol: methods {ma['emol']:.3e}, molpile {mb['emol']:.3e}")
    for c in sorted(k for k in ma.keys() & mb.keys() if k != "emol"):
        print(
            f"  e_read {c}: methods {ma[c][0]:.3e} ({ma[c][1]}), "
            f"molpile {mb[c][0]:.3e} ({mb[c][1]})"
        )


def frac(full, prefixes):
    mf, cf = model(f"{full}.model.tsv"), sites(f"{full}.snv.tsv")
    callf = {k for k, v in cf.items() if v[0] >= 0.5}
    jf = json.load(open(f"{full}.json"))
    print(
        "prefix\tmodel_targets\tmodel_s\tcall_s\temol_ratio\te_read_max_ratio\tcalls\tshared\tonly_here\tonly_full"
    )
    print(
        f"{Path(full).name}\t{jf['model_targets']}\t{jf['model_seconds']}\t{jf['call_seconds']}\t1\t1\t{len(callf)}\t{len(callf)}\t0\t0"
    )
    for p in prefixes:
        m, j = model(f"{p}.model.tsv"), json.load(open(f"{p}.json"))
        calls = {k for k, v in sites(f"{p}.snv.tsv").items() if v[0] >= 0.5}
        big = [c for c in mf if c != "emol" and mf[c][1] >= 1e4 and c in m]
        worst = max(
            (max(m[c][0] / mf[c][0], mf[c][0] / m[c][0]) for c in big), default=float("nan")
        )
        print(
            f"{Path(p).name}\t{j['model_targets']}\t{j['model_seconds']}\t{j['call_seconds']}\t"
            f"{m['emol'] / mf['emol']:.3f}\t{worst:.3f}\t{len(calls)}\t{len(calls & callf)}\t"
            f"{len(calls - callf)}\t{len(callf - calls)}"
        )


def line(rows):
    """components, pairs, seconds, slowest, pairs per second."""
    p, s = sum(r[2] for r in rows), sum(r[4] for r in rows)
    top = max((r[4] for r in rows), default=0)
    return f"{len(rows)}\t{p}\t{s:.1f}\t{top:.1f}\t{p / max(s, 1e-9):.0f}"


def asmtime(path):
    rows = [line.rstrip("\n").split("\t") for line in list(open(path))[1:]]
    rows = [(c, int(t), int(p), int(h), float(s)) for c, t, p, h, s in rows]
    print("pairs\tcomponents\tpairs_sum\tseconds\tslowest_s\tpairs_per_s")
    for lo, hi, name in (
        (0, 1e3, "<1k"),
        (1e3, 1e4, "1k-10k"),
        (1e4, 1e5, "10k-100k"),
        (1e5, 1e12, ">=100k"),
    ):
        sel = [r for r in rows if lo <= r[2] < hi]
        if sel:
            print(f"{name}\t{line(sel)}")
    print(f"all\t{line(rows)}")
    print("\nslowest: component targets pairs haplotypes seconds")
    for r in sorted(rows, key=lambda r: -r[4])[:10]:
        print("\t".join(map(str, r)))


def times(results):
    print("run\tstep\twall_s\tcpu_s\trss_mb")
    for f in sorted(Path(results).glob("*/*.time.txt")):
        v = {}
        for line in open(f):
            k, _, x = line.strip().rpartition(": ")
            v[k] = x
        if "Elapsed (wall clock) time (h:mm:ss or m:ss)" not in v:
            continue
        h, m, s = (["0", "0"] + v["Elapsed (wall clock) time (h:mm:ss or m:ss)"].split(":"))[-3:]
        wall = int(h) * 3600 + int(m) * 60 + float(s)
        cpu = float(v["User time (seconds)"]) + float(v["System time (seconds)"])
        rss = int(v["Maximum resident set size (kbytes)"]) / 1024
        print(
            f"{f.parent.name}\t{f.name.removesuffix('.time.txt')}\t{wall:.1f}\t{cpu:.1f}\t{rss:.0f}"
        )


KINDS = ("tie", "within10", "more", "none")


def ambig(sam, targets):
    own = {line.split("\t", 1)[0] for line in list(open(targets))[1:]}
    prim, other = {}, {}  # (read, mate) -> (target, AS); best AS on each other target
    for line in open(sam):
        if line[0] == "@":
            continue
        f = line.split("\t", 11)
        flag = int(f[1])
        if flag & 0x804 or f[2] == "*":
            continue
        k = (f[0], 2 if flag & 0x80 else 1)
        a = next((int(x[5:]) for x in f[11].split("\t") if x.startswith("AS:i:")), 0)
        if flag & 0x100:
            other.setdefault(k, []).append((f[2], a))
        else:
            prim[k] = (f[2], a)
    n = Counter()
    for k, (t, a) in prim.items():
        b = max((x for u, x in other.get(k, ()) if u != t), default=None)
        d = "none" if b is None else "tie" if b >= a else "within10" if a - b <= 10 else "more"
        n[(t in own, d)] += 1
    tot = sum(n.values())
    print("primary\treads\tshare\ttie\twithin10\tmore\tnone")
    for side, name in ((True, "sample target"), (False, "competitor")):
        r = sum(v for (o, _), v in n.items() if o == side)
        shares = "\t".join(f"{n[(side, d)] / max(r, 1):.4f}" for d in KINDS)
        print(f"{name}\t{r}\t{r / max(tot, 1):.4f}\t{shares}")


if __name__ == "__main__":
    {
        "parity": lambda: parity(*sys.argv[2:4]),
        "frac": lambda: frac(sys.argv[2], sys.argv[3:]),
        "times": lambda: times(sys.argv[2]),
        "asmtime": lambda: asmtime(sys.argv[2]),
        "ambig": lambda: ambig(*sys.argv[2:4]),
    }[sys.argv[1]]()
