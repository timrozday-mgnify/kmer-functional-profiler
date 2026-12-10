"""Two ways from kap map lines to per-target haplotypes, on the same recruited pairs.

Recruitment: a pair belongs to every target either mate has a DIAMOND line to. Targets
sharing >= SHARE of the smaller one's pairs form one component (local homology: a relative's
reads hit both). Reads are put on the targets' coding strand by their line's qframe (a mate
with no line: opposite its partner's strand), so both methods work single-stranded.

asm  local de Bruijn graph per component (k = K), solid k-mers (count >= 2), error branches
     cut by relative coverage (< REL of the strongest alternative), then haplotypes as paths:
     a beam through the unitig graph that takes, at each branch, the arms that read pairs link
     to the path's earlier arms (all arms where no pair links), then an EM over the complete
     paths with each pair's compatible paths; paths under MIN_PI dropped.
msa  call's nucleotide consensus per target (DIAMOND's columns, reference-guided), the
     component's pairs mapped to it with minimap2 (competitive across the component's
     consensuses), substitution columns with >= 3 alt reads and >= MIN_AF, then a mixture of
     K <= 4 haplotypes over those columns by BIC (the step-9 / CliqueSNV kind of phasing).

usage: methods.py DIR DEPTH  ->  DIR/out<DEPTH>.{asm,msa}.tsv (component, targets, hap, pi, seq)
"""

# ruff: noqa: SIM115

import gzip
import math
import os
import random
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

K, REL, MIN_PI, SHARE, BEAM = int(os.environ.get("K", 31)), 0.08, 0.03, 0.2, 64
MIN_AF, MIN_ALT = 0.05, 3
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def fastq(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        while h := f.readline():
            s = f.readline().strip()
            f.readline(), f.readline()
            yield h[1:].split()[0], s


def recruit(d, depth):
    """components: [(targets, {pair: (oriented mate1, oriented mate2)})]"""
    frame = {}  # (pair, mate) -> (target -> best (bits, frame))
    hits = defaultdict(set)
    for m in (1, 2):
        for line in open(d / f"d{depth}.r{m}.tsv"):
            f = line.split("\t")
            q, t, bits, fr = f[0], f[1], float(f[2]), int(f[7])
            hits[q].add(t)
            cur = frame.setdefault((q, m), {})
            if t not in cur or bits > cur[t][0]:
                cur[t] = (bits, fr)
    reads = {}
    for m in (1, 2):
        for name, s in fastq(d / f"d{depth}_{m}.fq"):
            if name in hits:
                reads[(name, m)] = s
    # components by shared pairs
    pairs_of = defaultdict(set)
    for q, ts in hits.items():
        for t in ts:
            pairs_of[t].add(q)
    parent = {t: t for t in pairs_of}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    ts = sorted(pairs_of)
    for i, a in enumerate(ts):
        for b in ts[i + 1 :]:
            n = len(pairs_of[a] & pairs_of[b])
            if n >= SHARE * min(len(pairs_of[a]), len(pairs_of[b])):
                parent[find(a)] = find(b)
    comps = defaultdict(set)
    for t in ts:
        comps[find(t)].add(t)
    out = []
    for targets in comps.values():
        pairs = {}
        for q in sorted(
            set().union(*(pairs_of[t] for t in targets))
        ):  # a fixed order: msa samples reads
            # strand from the best line of either mate to a component target
            best = None
            for m in (1, 2):
                for t, (bits, fr) in frame.get((q, m), {}).items():
                    if t in targets and (best is None or bits > best[0]):
                        best = (bits, m, fr)
            _, m, fr = best
            fwd1 = (fr > 0) == (m == 1)  # mate 1 on the coding strand as read
            r1, r2 = reads[(q, 1)], reads[(q, 2)]
            pairs[q] = (r1, rc(r2)) if fwd1 else (r2, rc(r1))
        out.append((sorted(targets), pairs))
    return out


# ---------------------------------------------------------------- assembly


def unitigs(kmers):
    """Compact the k-mer set: (seqs, {unitig: successors}, {unitig: predecessors}, coverage)."""
    ks = set(kmers)

    def succ(x):
        return [y for b in "ACGT" if (y := x[1:] + b) in ks]

    def pred(x):
        return [y for b in "ACGT" if (y := b + x[:-1]) in ks]

    seen, tigs, cov, where = set(), [], [], {}
    for x in ks:
        if x in seen:
            continue
        # walk back to the unitig start
        s = x
        while True:
            p = pred(s)
            if len(p) != 1 or len(succ(p[0])) != 1 or p[0] == x:
                break
            s = p[0]
        path = [s]
        seen.add(s)
        while True:
            n = succ(path[-1])
            if len(n) != 1 or len(pred(n[0])) != 1 or n[0] in seen:
                break
            path.append(n[0])
            seen.add(n[0])
        u = len(tigs)
        for i, y in enumerate(path):
            where[y] = (u, i)
        tigs.append(path[0] + "".join(y[-1] for y in path[1:]))
        cov.append(sum(kmers[y] for y in path) / len(path))
    out = defaultdict(set)
    inn = defaultdict(set)
    for u, s in enumerate(tigs):
        for y in succ(s[-K:]):
            v = where[y][0]
            out[u].add(v)
            inn[v].add(u)
    return tigs, out, inn, cov, where


def clean(kmers):
    """Drop error branches (and tips) below REL of the strongest alternative, until stable."""
    while True:
        tigs, out, inn, cov, where = unitigs(kmers)
        drop = set()
        for u in range(len(tigs)):
            for nb, back in ((out[u], inn), (inn[u], out)):
                if len(nb) > 1:
                    top = max(cov[v] for v in nb)
                    drop |= {v for v in nb if cov[v] < REL * top and len(back[v]) == 1}
        # short dead-end tips of low coverage
        for u in range(len(tigs)):
            if (not out[u] or not inn[u]) and len(tigs[u]) < 2 * K:
                nb = out[u] | inn[u]
                if nb and cov[u] < 0.2 * max(cov[v] for v in nb):
                    drop.add(u)
        if not drop:
            return tigs, out, inn, cov, where
        for u in drop:
            s = tigs[u]
            for i in range(len(s) - K + 1):
                kmers.pop(s[i : i + K], None)


def thread(seq, where):
    path = []
    for i in range(len(seq) - K + 1):
        w = where.get(seq[i : i + K])
        if w and (not path or path[-1] != w[0]):
            path.append(w[0])
    return path


def assemble(pairs):
    counts = Counter()
    for r1, r2 in pairs.values():
        for s in (r1, r2):
            for i in range(len(s) - K + 1):
                counts[s[i : i + K]] += 1
    kmers = {x: c for x, c in counts.items() if c >= 2}
    if not kmers:
        return []
    tigs, out, inn, cov, where = clean(kmers)
    alt = defaultdict(set)  # arms of the same branch point
    for u in range(len(tigs)):
        for nb in (out[u], inn[u]):
            if len(nb) > 1:
                for v in nb:
                    alt[v] |= nb - {v}
    sets = [set(thread(r1, where)) | set(thread(r2, where)) for r1, r2 in pairs.values()]
    by_tig = defaultdict(list)
    for i, s in enumerate(sets):
        for u in s:
            by_tig[u].append(i)

    def compatible(i, onpath):
        return not any((alt[u] & onpath) and u not in onpath for u in sets[i])

    done, beam = [], [[u] for u in range(len(tigs)) if not inn[u]]
    while beam:
        nxt = []
        for p in beam:
            nb = [v for v in out[p[-1]] if v not in p]
            if not nb:
                done.append(p)
                continue
            if len(nb) == 1:
                nxt.append(p + nb)
                continue
            onpath = set(p)
            # read threading: the arms that pairs link to the path's latest branch arm they
            # reach (an older one if none spans from the latest)
            linked = []
            for arm in [u for u in p if alt[u]][::-1]:
                sup = {
                    v: sum(1 for i in by_tig[v] if arm in sets[i] and compatible(i, onpath | {v}))
                    for v in nb
                }
                if any(sup.values()):
                    linked = [v for v in nb if sup[v] > 0]
                    break
            for v in linked or nb:
                nxt.append(p + [v])
        nxt.sort(key=lambda p: -sum(cov[u] * len(tigs[u]) for u in p))
        beam = nxt[:BEAM]
    if not done:
        return []
    # EM over complete paths: a pair counts for the paths that hold all of its unitigs and no
    # alternative arm (fully compatible)
    psets = [set(p) for p in done]
    comp = []
    for s in sets:
        c = [j for j, ps in enumerate(psets) if s and s <= ps]
        if c:
            comp.append(c)
    pi = [1 / len(done)] * len(done)
    for _ in range(3):
        for _ in range(200):
            new = [0.0] * len(done)
            for c in comp:
                z = sum(pi[j] for j in c)
                if z == 0:
                    continue
                for j in c:
                    new[j] += pi[j] / z
            tot = sum(new) or 1
            pi = [x / tot for x in new]
        pi = [x if x >= MIN_PI else 0.0 for x in pi]
        tot = sum(pi) or 1
        pi = [x / tot for x in pi]
    out_haps = []
    for j, p in enumerate(done):
        if pi[j] > 0:
            seq = tigs[p[0]] + "".join(tigs[u][K - 1 :] for u in p[1:])
            out_haps.append((pi[j], seq))
    return sorted(out_haps, reverse=True)


# ---------------------------------------------------------------- msa


def consensus(d, depth):
    seqs, name = {}, None
    for line in open(d / f"call{depth}" / "consensus.fna"):
        if line[0] == ">":
            name = line[1:].split()[0]
            seqs[name] = ""
        else:
            seqs[name] += line.strip()
    return seqs


def cigar_walk(pos, cigar, seq):
    """ref position (0-based) -> read base, substitutions and matches only."""
    out, r, q = {}, pos, 0
    num = ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
            continue
        n = int(num)
        num = ""
        if ch in "M=X":
            for k in range(n):
                out[r + k] = seq[q + k]
            r, q = r + n, q + n
        elif ch in "IS":
            q += n
        elif ch in "DN":
            r += n
    return out


def mixture(reads, cols, ref, seed=0):
    """reads: [{col: base}], cols: variable columns. Best K by BIC: [(pi, {col: base})]."""
    rng = random.Random(seed)
    n, e = len(reads), 0.01
    best = None
    for k in range(1, 5):
        top = None
        for _ in range(8):
            haps = (
                [{c: rd.get(c, ref[c]) for c in cols} for rd in rng.sample(reads, k)]
                if n >= k
                else None
            )
            if haps is None:
                break
            pi = [1 / k] * k
            for _ in range(60):
                ll, resp = 0.0, []
                for rd in reads:
                    lk = [
                        pi[h]
                        * math.prod(
                            (1 - e) if haps[h][c] == b else e / 3
                            for c, b in rd.items()
                            if c in haps[h]
                        )
                        for h in range(k)
                    ]
                    z = sum(lk) or 1e-300
                    ll += math.log(z)
                    resp.append([x / z for x in lk])
                pi = [max(sum(r[h] for r in resp) / n, 1e-9) for h in range(k)]
                for h in range(k):
                    for c in cols:
                        w = Counter()
                        for rd, r in zip(reads, resp, strict=True):
                            if c in rd:
                                w[rd[c]] += r[h]
                        if w:
                            haps[h][c] = w.most_common(1)[0][0]
            if top is None or ll > top[0]:
                top = (ll, pi, haps)
        if top is None:
            break
        ll, pi, haps = top
        bic = -2 * ll + (k * len(cols) + k - 1) * math.log(max(n, 2))
        if best is None or bic < best[0]:
            best = (bic, pi, haps)
    return list(zip(best[1], best[2], strict=True))


def msa(d, depth, comps):
    cons = consensus(d, depth)
    res = []
    for targets, pairs in comps:
        cs = {t: cons[t] for t in targets if t in cons}
        if not cs:
            continue
        fa = d / "tmp_cons.fa"
        fa.write_text("".join(f">{t}\n{s}\n" for t, s in cs.items()))
        fq = d / "tmp_reads.fa"
        fq.write_text(
            "".join(
                f">{q}/{m}\n{s}\n" for q, (r1, r2) in pairs.items() for m, s in ((1, r1), (2, r2))
            )
        )
        sam = subprocess.run(
            ["minimap2", "-ax", "sr", "--secondary=no", str(fa), str(fq)],
            capture_output=True,
            text=True,
            check=True,
        ).stdout
        per = defaultdict(lambda: defaultdict(dict))  # target -> pair -> {col: base}
        for line in sam.splitlines():
            if line[0] == "@":
                continue
            f = line.split("\t")
            if int(f[1]) & 0x904 or f[2] == "*":
                continue
            per[f[2]][f[0].rsplit("/", 1)[0]].update(cigar_walk(int(f[3]) - 1, f[5], f[9]))
        for t, s in cs.items():
            reads = list(per[t].values())
            pile = defaultdict(Counter)
            for rd in reads:
                for c, b in rd.items():
                    pile[c][b] += 1
            cols = []
            for c, cnt in pile.items():
                tot = sum(cnt.values())
                alt = [
                    b for b, x in cnt.items() if b != s[c] and x >= MIN_ALT and x >= MIN_AF * tot
                ]
                if alt:
                    cols.append(c)
            cols.sort()
            if not cols or not reads:
                res.append((targets, t, [(1.0, s)]))
                continue
            haps = mixture(
                [{c: rd[c] for c in cols if c in rd} for rd in reads if any(c in rd for c in cols)],
                cols,
                s,
            )
            seqs = []
            for p, h in haps:
                x = list(s)
                for c, b in h.items():
                    x[c] = b
                seqs.append((p, "".join(x)))
            res.append((targets, t, sorted(seqs, reverse=True)))
    return res


def main():
    d, depth = Path(sys.argv[1]), int(sys.argv[2])
    comps = recruit(d, depth)
    t0 = time.time()
    with open(d / f"out{depth}.asm.tsv", "w") as f:
        for ci, (targets, pairs) in enumerate(comps):
            for h, (pi, seq) in enumerate(assemble(pairs)):
                f.write(f"{ci}\t{','.join(targets)}\t{h}\t{pi:.4f}\t{seq}\n")
    t1 = time.time()
    with open(d / f"out{depth}.msa.tsv", "w") as f:
        for targets, t, haps in msa(d, depth, comps):
            for h, (pi, seq) in enumerate(haps):
                f.write(f"{t}\t{','.join(targets)}\t{h}\t{pi:.4f}\t{seq}\n")
    t2 = time.time()
    print(
        f"depth {depth}: {len(comps)} components; asm {t1 - t0:.1f} s, msa {t2 - t1:.1f} s "
        f"(+ call), components {[len(t) for t, _ in comps]}"
    )


if __name__ == "__main__":
    main()
