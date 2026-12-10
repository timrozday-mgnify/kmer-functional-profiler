"""Score methods.py's per-site P(real) (EH=...,post) against the simulated sources.

Each source is aligned to its case's consensus (minimap2 asm20); an alt base at a column is real
when a source of the case carries it there. The relative cases are left out (their reads are the
out-of-reference problem, scored elsewhere). Prints, per depth: calls and recall by rule (P(real)
cuts, the Poisson test, >= 3 molecules), the expected false calls (sum of 1 - P over the calls)
against the actual, and P(real) calibration by bin.

usage: snv_score.py DIR [-t] DEPTH...   (-t: P(real) with the per-target prior)
"""

# ruff: noqa: SIM115

import subprocess
import sys
from pathlib import Path


def fasta(path):
    out, name = {}, None
    for line in open(path):
        if line[0] == ">":
            name = line[1:].split()[0]
            out[name] = []
        else:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def truth_sites(d, depth):
    """{(target, col, base)} carried by a source (every base, so a row judged against a polished
    consensus base is judged right), {target: consensus}, and the cases' targets."""
    cons = fasta(d / f"call{depth}" / "consensus.fna")
    src = fasta(d / "sources.fna")
    by_case = {}
    for line in list(open(d / "truth.tsv"))[1:]:
        case, scen, name, _, _, refs, _ = line.rstrip("\n").split("\t")
        if not scen.startswith("relative"):
            by_case.setdefault(refs, []).append(name)
    real = set()
    for ref, names in by_case.items():
        if ref not in cons:
            continue
        (d / "tmp_t.fa").write_text(f">{ref}\n{cons[ref]}\n")
        (d / "tmp_s.fa").write_text("".join(f">{n}\n{src[n]}\n" for n in names))
        sam = subprocess.run(
            ["minimap2", "-ax", "asm20", str(d / "tmp_t.fa"), str(d / "tmp_s.fa")],
            capture_output=True,
            text=True,
            check=True,
        ).stdout
        for line in sam.splitlines():
            f = line.split("\t")
            if line[0] == "@" or int(f[1]) & 0x904 or f[2] == "*":
                continue
            r, q, num = int(f[3]) - 1, 0, ""
            for ch in f[5]:
                if ch.isdigit():
                    num += ch
                    continue
                n, num = int(num), ""
                if ch in "M=X":
                    for k in range(n):
                        if cons[ref][r + k] in "ACGT":
                            real.add((ref, r + k, f[9][q + k]))
                    r, q = r + n, q + n
                elif ch in "IS":
                    q += n
                elif ch in "DN":
                    r += n
    return real, cons, set(by_case)


PCOL = ""  # "t": P(real) with the per-target prior


def main():
    global PCOL
    d = Path(sys.argv[1])
    if sys.argv[2] == "-t":
        PCOL = "t"
        del sys.argv[2]
    bins = (0, 0.01, 0.1, 0.5, 0.9, 0.99, 1.0001)
    for depth in sys.argv[2:]:
        carried, cons, targets = truth_sites(d, depth)
        lines = open(d / f"out{depth}.snv.tsv").read().splitlines()
        # each column's base the rows were called against (EH polish may have changed call's)
        used = {(t, c): cons[t][c] for t, c, _ in carried}
        for line in lines[2:]:
            t, c, r, *_ = line.split("\t")
            used[(t, int(c))] = r
        real = {(t, c, b) for t, c, b in carried if b != used[(t, c)]}
        rows = []
        for line in lines[2:]:
            t, c, _, a, x, n, _, p, pt, ts, ma, *_ = line.split("\t")
            if t in targets:
                p = pt if PCOL == "t" else p
                rows.append(((t, int(c), a) in real, float(p), int(ts), int(ma), int(x)))
        pos = len(real)
        print(f"== depth {depth} ({lines[0][2:]}): {pos} true alt bases, {len(rows)} candidates")
        for name, keep in (
            ("P>=0.5", lambda r: r[1] >= 0.5),
            ("P>=0.9", lambda r: r[1] >= 0.9),
            ("test", lambda r: r[2]),
            (">=3 mol", lambda r: r[3]),
        ):
            sel = [r for r in rows if keep(r)]
            tp = sum(r[0] for r in sel)
            exp_fp = sum(1 - r[1] for r in sel)
            print(
                f"  {name:8} calls {len(sel):4}  true {tp:4}  false {len(sel) - tp:4}  "
                f"recall {tp / pos:.2f}  expected false {exp_fp:.1f}"
            )
        for lo, hi in zip(bins, bins[1:], strict=False):
            sel = [r for r in rows if lo <= r[1] < hi]
            if sel:
                mp, fr = sum(r[1] for r in sel) / len(sel), sum(r[0] for r in sel) / len(sel)
                print(
                    f"  P in [{lo}, {min(hi, 1)}): {len(sel):4} sites, "
                    f"mean P {mp:.3f}, real {fr:.3f}"
                )
        one = [r for r in rows if r[4] == 1]
        if one:
            hi1 = [r for r in one if r[1] >= 0.5]
            print(
                f"  single-molecule sites: {len(one)}, real {sum(r[0] for r in one)}; "
                f"P>=0.5: {len(hi1)}, real {sum(r[0] for r in hi1)}"
            )


if __name__ == "__main__":
    main()
