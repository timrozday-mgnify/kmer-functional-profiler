"""Each assembly path (out0.asm.tsv) of a Zymo run against the mock's genomes.

Per path: the best single hit (minimap2, k13 as hapdig.py, secondaries kept), its edits (NM plus
unaligned ends), and whether its locus is one of the component's targets (call's consensus CDS,
mapped the same way). Classes:
  own0     exact at a target's locus
  own_dup  exact at a target's locus another own0 path of the component already covers (overlap)
  other0   exact elsewhere in the genomes (a paralog, a neighbour's reads: real, not this target)
  err      1-3 edits from its best locus (an error copy); err_own / err_other by locus
  chimera  no hit covers >= 90% but two near-exact hits at different loci do
  chim_err a mosaic with a few unexplained bases (<= 1% + 3)
  div      > 3 edits, not a chimera (a relative absent from the mock, or junk)
usage: asmcls.py RUN_DIR ARM GENOMES.fna OUT.tsv
"""

# ruff: noqa: SIM115

import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

run, arm, db, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
MM = [
    "minimap2",
    "-c",
    "--cs",
    "-k",
    "13",
    "-w",
    "5",
    "-A",
    "2",
    "-B",
    "3",
    "-O",
    "4,24",
    "-E",
    "2,1",
    "-s",
    "40",
    "-m",
    "20",
    "-n",
    "2",
    "-p",
    "0.05",
    "-N",
    "50",
    "--secondary=yes",
    "-t",
    "6",
    db,
]


def hits_of(fa):
    h = defaultdict(list)
    for line in subprocess.run(
        MM + [fa], capture_output=True, text=True, check=True
    ).stdout.splitlines():
        f = line.split("\t")
        nm = next(int(x[5:]) for x in f[12:] if x.startswith("NM:i:"))
        cs = next(x[5:] for x in f[12:] if x.startswith("cs:Z:"))
        ok, p = set(), 0
        for op, x in re.findall(r"([:*+\-])([0-9a-z]+)", cs):
            if op == ":":
                ok.update(range(p, p + int(x)))
                p += int(x)
            elif op in "*":
                p += 1
            elif op == "+":
                p += len(x)
        qs, qe = int(f[2]), int(f[3])
        ok = {qs + x for x in ok} if f[4] == "+" else {qe - 1 - x for x in ok}
        h[f[0]].append(
            dict(
                ql=int(f[1]),
                qs=int(f[2]),
                qe=int(f[3]),
                ctg=f[5],
                s=int(f[7]),
                e=int(f[8]),
                nm=nm,
                edits=nm + int(f[1]) - (int(f[3]) - int(f[2])),
                ok=ok,
            )
        )
    return h


tmp = Path(out).with_suffix("")
tmp.mkdir(parents=True, exist_ok=True)
# target loci from call's consensus (N runs split: map the longest non-N stretch)
loc = {}
with open(tmp / "t.fa", "w") as w:
    name = None
    for line in open(run / "work/call0/consensus.fna"):
        if line.startswith(">"):
            name = line[1:].split()[0]
        else:
            seg = max(re.split("N+", line.strip()), key=len)
            if len(seg) >= 30:
                w.write(f">{name}\n{seg}\n")
for t, hs in hits_of(str(tmp / "t.fa")).items():
    b = min(hs, key=lambda x: (x["edits"], -(x["qe"] - x["qs"])))
    loc[t] = (b["ctg"], b["s"], b["e"])

paths = [x.rstrip("\n").split("\t") for x in open(run / arm / "out0.asm.tsv")]
with open(tmp / "p.fa", "w") as w:
    for i, (*_, seq) in enumerate(paths):
        w.write(f">{i}\n{seq}\n")
hits = hits_of(str(tmp / "p.fa"))


def near(h, ts, pad=300):
    return any(
        t in loc and loc[t][0] == h["ctg"] and h["s"] < loc[t][2] + pad and h["e"] > loc[t][1] - pad
        for t in ts
    )


rows, own_iv = [], defaultdict(list)
order = sorted(range(len(paths)), key=lambda i: (paths[i][0], -float(paths[i][3])))
for i in order:
    c, ts, h, pi, seq = paths[i]
    ts = ts.split(",")
    hs = hits.get(str(i), [])
    ql = len(seq)
    if not hs:
        rows.append((i, "nohit", 99, ""))
        continue
    b = min(hs, key=lambda x: (x["edits"], -(x["qe"] - x["qs"])))
    own = near(b, ts)
    if b["edits"] == 0:
        iv = (b["ctg"], b["s"], b["e"])
        if own:
            dup = any(
                x[0] == iv[0] and min(x[2], iv[2]) - max(x[1], iv[1]) > 0.5 * (iv[2] - iv[1])
                for x in own_iv[c]
            )
            own_iv[c].append(iv)
            cls = "own_dup" if dup else "own0"
        else:
            cls = "other0"
    elif b["edits"] <= 3:
        cls = "err_own" if own else "err_other"
    else:
        # a mosaic of real sequence: every base but <= 3 matched exactly by some hit
        cov = set().union(*(x["ok"] for x in hs))
        un = ql - len(cov)
        cls = "chimera" if un <= 3 else ("chim_err" if un <= 0.01 * ql + 3 else "div")
    rows.append((i, cls, b["edits"], f"{b['ctg']}:{b['s']}-{b['e']}"))
with open(out, "w") as f:
    f.write("i\tcomponent\tntargets\thap\tpi\tlen\tclass\tedits\tlocus\n")
    for i, cls, ed, lc in sorted(rows):
        c, ts, h, pi, seq = paths[i]
        f.write(f"{i}\t{c}\t{ts.count(',') + 1}\t{h}\t{pi}\t{len(seq)}\t{cls}\t{ed}\t{lc}\n")

# recall: targets with an exact path over >= 90% of their CDS (on real runs the CDS is call's
# consensus, so N stretches make this a floor)
whole = set()
for i, cls, _, lc in rows:
    if cls in ("own0", "own_dup"):
        ctg, se = lc.rsplit(":", 1)
        s, e = map(int, se.split("-"))
        for t in paths[i][1].split(","):
            if (
                t in loc
                and loc[t][0] == ctg
                and min(e, loc[t][2]) - max(s, loc[t][1]) >= 0.9 * (loc[t][2] - loc[t][1])
            ):
                whole.add(t)
print(f"{out}: {len(whole)} of {len(loc)} targets whole")
