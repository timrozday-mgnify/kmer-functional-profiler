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

Error handling (EH, comma-separated; none by default), after sequencing-error-model's
pfam_snv_calling.md: a base's error rate is its library's measured rate for its Q bin (QRATE,
never 10^(-Q/10)) plus a Q-blind per-molecule rate EMOL; a disagreement is never settled by Q.
  mol   the unit is the molecule: duplicate pairs (same oriented 20-base ends) are one, mates
        and duplicates count a k-mer once (asm) or a column once, dropped where they disagree
        (msa)
  q     asm: k-mers holding a q:0+ base are not counted
  qt    asm: a solid k-mer also needs one occurrence without a q:0+ base (errors at low-Q
        bases cannot make their own k-mers solid; coverage is kept)
  btest asm: a branch arm is kept when its coverage is past the Poisson tail (ALPHA_B) of the
        errors the branch's total coverage would give at the library's mean measured rate,
        replacing the REL cut (DADA2's abundance test, on branches)
  bq    btest with per-base Q: each arm's molecules are counted at the base where the arms
        part, and its null is the branch's molecules times the arm's own mean measured rate
        there (DADA2 takes the variant's own qualities the same way); mates and duplicates
        agreeing on the base are one molecule with their rates multiplied
QSCALE multiplies the table methods.py uses and EMOL sets the per-molecule rate it assumes (a
misestimated error model); the reads keep theirs.
  test  msa: a column is variable when an allele's molecule count is past the Poisson tail
        (ALPHA) of the error it would take, replacing MIN_ALT
  emix  msa: the mixture uses each observation's own error rate instead of 0.01
  model both routes take the error model from the library itself (estimate(): one pass over
        all recruited pairs, mapped to call's consensus) instead of the constants: e_read per Q
        char from a read's disagreement with the rest of its molecule, e_mol from molecules
        whose reads agree on a base no other molecule shows. EMODEL=path uses a model saved
        from another read set of the library (err<depth>.json) instead.
  post  msa: every alt base any molecule shows gets P(real) (site_likelihood, posteriors) in
        DIR/out<DEPTH>.snv.tsv, next to the pass/fail tests
  div   both: molecules more than DIVMAX (0.03) from the consensus (msa) or the column majority
        (estimate) are dropped, as reads of another gene rather than errors
  polish msa: each column of call's consensus set to the base most of its molecules show
        (polish()), before divergence, SNVs and haplotypes are taken against it
  link  both: molecules carrying >= 2 repeated differences (in >= 2 molecules and, in msa, past
        the SNV test against their column's errors), and those sharing those molecules'
        differences (linked()), are another haplotype; within them the same again, up to 3
        (split()). msa gives each its own sequence (its molecules' majority) after the
        target's, and leaves their molecules out of the SNVs; estimate leaves them out too.
        DIR/out<DEPTH>.link.tsv lists, per target, molecules, the other haplotypes', columns
        they differ at, the columns polish changed, and the other haplotypes
  tips  asm: a dead-end unitig under 2K goes whatever its coverage where a sibling arm goes on
        further (by default only under 0.2 of its neighbour's coverage): a junction a deep library
        repeats, such as a fold-back at a hairpin, is not a haplotype; both arms of a real SNV near
        a region's end are dead ends, and stay
  ends  asm: a path that is a better-covered path (coverage times length) but for up to 2K bases at
        either end goes, before the EM (the tip rules at the path level)
  uniq  asm: after the EM, a path with no pair compatible with it alone among the kept paths
        goes (lowest pi first, then the EM again), until each kept path has one (parsimony:
        joins of two loci, or of two strains' arms, that no pair shows)
  sig   e_mol per change and fragment position (within ENDW of a fragment end or not), in the
        frame of the strand mate 1 read (the damaged strand), instead of one rate for all

ROUTES=asm,msa (default) or one of them; asm also writes DIR/out<DEPTH>.asmtime.tsv (per component:
targets, pairs, haplotypes, seconds).

usage: methods.py DIR DEPTH  ->  DIR/out<DEPTH>.{asm,msa}.tsv (component, targets, hap, pi, seq)
       (with EH model and no EMODEL, also DIR/err<DEPTH>.json)
"""

# ruff: noqa: SIM115

import gzip
import json
import math
import os
import random
import statistics
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

K, REL, MIN_PI, SHARE, BEAM = int(os.environ.get("K", 31)), 0.08, 0.03, 0.2, 64
MIN_AF, MIN_ALT = 0.05, 3
COMP = str.maketrans("ACGTN", "TGCAN")
EH = set(filter(None, os.environ.get("EH", "").split(",")))
# a library's measured error per Q bin (here the simulator's: make_sim.py QRATE); "I" is the
# flat simulation's 0.2%. EMOL: the per-molecule rate, which Q does not see.
QRATE = {"-": 6.7e-2, ":": 3.1e-3, "B": 5.6e-4, "G": 1.2e-4, "I": 2e-3}
QRATE = {c: r * float(os.environ.get("QSCALE", 1)) for c, r in QRATE.items()}
EMOL, ALPHA, ALPHA_B, QBAD = float(os.environ.get("EMOL", 2e-4)), 1e-4, 1e-5, 1e-2
ENDW = 10
DIVMAX = float(os.environ.get("DIVMAX", 0.03))  # EH div: molecules further from the consensus go


def divergence(ob, ref):
    """A molecule's share of columns ({col: (base, ...)}) that differ from ref ({col: base}).
    An error-bearing molecule differs at one or two; a read from another gene (a paralog, a
    relative) at several percent."""
    cols = [c for c in ob if ref.get(c, "N") in "ACGT"]
    return sum(ob[c][0] != ref[c] for c in cols) / len(cols) if cols else 0.0


def polish(s, obs):
    """call's consensus s with each column set to the base most of its molecules (obs: [{col:
    (base, ...)}]) show, where >= 2 do and that is more than half: call builds its consensus
    from protein columns and gets some bases wrong. Returns (sequence, columns changed)."""
    pile = defaultdict(Counter)
    for ob in obs:
        for c, o in ob.items():
            pile[c][o[0]] += 1
    x, n = list(s), 0
    for c, cnt in pile.items():
        b, k = cnt.most_common(1)[0]
        if b != s[c] and b in "ACGT" and k >= 2 and 2 * k > sum(cnt.values()):
            x[c], n = b, n + 1
    return "".join(x), n


def linked(reads, s, null=None):
    """Molecules (reads: [{col: base}]) of another haplotype: those carrying >= 2 repeated
    differences from s (two errors in one molecule, each repeated elsewhere, are rare; a
    relative's read has several), then every molecule carrying a difference that >= 2 of those
    show, until none join. Repeated: in >= 2 molecules and, given null ({col: molecules expected
    to show a given other base by error}), past the SNV test (ALPHA), so depth does not make
    errors repeat. Returns their indices."""
    rec = Counter((c, b) for rd in reads for c, b in rd.items() if b != s[c] and b in "ACGT")
    rec = {
        (c, b)
        for (c, b), n in rec.items()
        if n >= 2 and (null is None or poisson_sf(n, null.get(c, 0.0)) < ALPHA)
    }
    off = {i for i, rd in enumerate(reads) if sum((c, b) in rec for c, b in rd.items()) >= 2}
    while True:
        alts = Counter(k for i in off for k in reads[i].items() if k in rec)
        alts = {k for k, n in alts.items() if n >= 2}
        more = {
            i for i, rd in enumerate(reads) if i not in off and any(k in alts for k in rd.items())
        }
        if not more:
            return off
        off |= more


def split(obs, s, depth=3):
    """Haplotypes besides s's among molecules obs ([{col: (base, rate, fd, top)}]): linked()
    against each column's expected errors, those molecules' majority as the sequence, then the
    same within them (a third strain among the second's), up to depth. [(indices, sequence)]."""
    if not depth:
        return []
    null = defaultdict(float)
    for ob in obs:
        for c, o in ob.items():
            null[c] += pchange(*o[1:], "N", "N")
    off = sorted(linked([{c: o[0] for c, o in ob.items()} for ob in obs], s, null))
    if not off:
        return []
    os_ = [obs[i] for i in off]
    seq, _ = polish(s, os_)
    sub = split(os_, seq, depth - 1)
    taken = {j for g, _ in sub for j in g}
    return [([off[j] for j in range(len(off)) if j not in taken], seq)] + [
        ([off[j] for j in g], q) for g, q in sub
    ]


EMOLT = {}  # e_mol per (near a fragment end, from, to) in mate 1's frame; else EMOL / 3


def pchange(qprod, fd, top, frm, to):
    """P(a molecule shows `to` where it is `frm`): its reads' Q rates multiplied, a third of it
    for this change, plus e_mol for this change at fragment-end distance fd. top: the base is
    in the frame of the strand mate 1 read."""
    if not top:
        frm, to = frm.translate(COMP), to.translate(COMP)
    # a Q char measured near 1 (Q2 '#') must still leave P(right base) > 0
    return min(qprod, 0.75) / 3 + EMOLT.get((fd < ENDW, frm, to), EMOL / 3)


def rc(s):
    return s.translate(COMP)[::-1]


def fastq(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        while h := f.readline():
            s = f.readline().strip()
            f.readline()
            yield h[1:].split()[0], s, f.readline().strip()


def pair_name(q):
    """A mate's name without the /1 or /2 some FASTQ files end it with."""
    return q[:-2] if q[-2:] in ("/1", "/2") else q


def recruit(d, depth):
    """components: [(targets, {pair: (oriented mate1, oriented mate2, their qualities, whether
    the frame is mate 1's strand)})]"""
    frame = {}  # (pair, mate) -> (target -> best (bits, frame))
    hits = defaultdict(set)
    for m in (1, 2):
        for line in open(d / f"d{depth}.r{m}.tsv"):
            f = line.split("\t")
            q, t, bits, fr = pair_name(f[0]), f[1], float(f[2]), int(f[7])
            hits[q].add(t)
            cur = frame.setdefault((q, m), {})
            if t not in cur or bits > cur[t][0]:
                cur[t] = (bits, fr)
    reads = {}
    for m in (1, 2):
        for name, s, qs in fastq(d / f"d{depth}_{m}.fq"):
            name = pair_name(name)
            if name in hits:
                reads[(name, m)] = (s, qs)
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
            (r1, q1), (r2, q2) = reads[(q, 1)], reads[(q, 2)]
            pairs[q] = (
                (r1, rc(r2), q1, q2[::-1], True) if fwd1 else (r2, rc(r1), q2, q1[::-1], False)
            )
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


def site_support(pairs, wanted):
    """{(k-mer, offset): [(Q rate, fragment-end distance, top) per molecule showing it]}: the
    rate of the base at offset multiplied over the molecule's reads that show the k-mer."""
    out = defaultdict(list)
    for qs in molecules(pairs).values():
        seen = {}
        for q in qs:
            r1, r2, q1, q2, top = pairs[q]
            for s, ql, mate2 in ((r1, q1, False), (r2, q2, True)):
                for i in range(len(s) - K + 1):
                    for off in wanted.get(s[i : i + K], ()):
                        key = (s[i : i + K], off)
                        j = i + off
                        e, fd, _ = seen.get(key, (1.0, len(s), top))
                        fd = min(fd, len(s) - 1 - j if mate2 else j)
                        seen[key] = (e * QRATE.get(ql[j], 2e-3), fd, top)
        for key, o in seen.items():
            out[key].append(o)
    return out


def clean(kmers, ebar=None, pairs=None):
    """Drop error branches (and tips) below REL of the strongest alternative (or, given the mean
    error rate ebar, not past what error explains; given pairs, by each arm's own Q at the
    parting base), until stable."""
    while True:
        tigs, out, inn, cov, where = unitigs(kmers)
        drop = set()
        sup = None
        if pairs is not None:  # an out-arm parts at its first k-mer's last base, an in-arm at
            wanted = defaultdict(set)  # its last k-mer's first
            for u in range(len(tigs)):
                for v in out[u] if len(out[u]) > 1 else ():
                    wanted[tigs[v][:K]].add(K - 1)
                for v in inn[u] if len(inn[u]) > 1 else ():
                    wanted[tigs[v][-K:]].add(0)
            sup = site_support(pairs, wanted)
        for u in range(len(tigs)):
            for nb, back, side in ((out[u], inn, 1), (inn[u], out, 0)):
                if len(nb) > 1 and sup is not None:
                    obs = {
                        v: sup.get((tigs[v][:K], K - 1) if side else (tigs[v][-K:], 0), [])
                        for v in nb
                    }
                    base = {v: tigs[v][K - 1] if side else tigs[v][-K] for v in nb}
                    n = sum(len(o) for o in obs.values())
                    for v, o in obs.items():
                        if len(back[v]) != 1:
                            continue
                        if not o:
                            drop.add(v)
                            continue
                        frm = base[max((w for w in nb if w != v), key=lambda w: len(obs[w]))]
                        lam = n * sum(pchange(e, fd, t, frm, base[v]) for e, fd, t in o) / len(o)
                        if poisson_sf(len(o), lam) >= ALPHA_B:
                            drop.add(v)
                elif len(nb) > 1:
                    top = max(cov[v] for v in nb)
                    lam = sum(cov[v] for v in nb) * ebar / 3 if ebar else 0
                    drop |= {
                        v
                        for v in nb
                        if len(back[v]) == 1
                        and (
                            poisson_sf(round(cov[v]), lam) >= ALPHA_B
                            if ebar
                            else cov[v] < REL * top
                        )
                    }
        # short dead-end tips of low coverage; with EH tips, of any coverage where a sibling arm
        # goes on further (a junction a high-depth library repeats: a fold-back at a hairpin), while
        # the tip's part of the graph keeps another dead end that way (a region's ends hanging off
        # a cycle are tips too, and without them the beam has nowhere to start or end)
        part = list(range(len(tigs)))

        def root(x, part=part):
            while part[x] != x:
                part[x] = part[part[x]]
                x = part[x]
            return x

        for u in range(len(tigs)):
            for v in out[u]:
                part[root(u)] = root(v)
        ends = Counter((root(u), not out[u]) for u in range(len(tigs)) if not out[u] or not inn[u])
        for u in range(len(tigs)):
            if (not out[u] or not inn[u]) and len(tigs[u]) < 2 * K:
                nb = out[u] | inn[u]
                if not nb:
                    continue
                fwd = not out[u]  # a dead end going forward: its siblings are its parents' out-arms
                if cov[u] < 0.2 * max(cov[v] for v in nb):
                    drop.add(u)
                elif (
                    "tips" in EH
                    and ends[(root(u), fwd)] > 1
                    and any(
                        out[w] if fwd else inn[w]
                        for v in nb
                        for w in (out[v] if fwd else inn[v]) - {u}
                    )
                ):
                    drop.add(u)
                    ends[(root(u), fwd)] -= 1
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


def molecules(pairs, mol=None):
    """{molecule: [pair]}: duplicates share both oriented 20-base ends (reference-free)."""
    mol = "mol" in EH if mol is None else mol
    out = defaultdict(list)
    for q, (r1, r2, *_) in pairs.items():
        out[(r1[:20], r2[-20:]) if mol else q].append(q)
    return out


def kmers_of(s, qs, trusted=False):
    bad = [i for i, c in enumerate(qs) if QRATE.get(c, 0) > QBAD] if trusted or "q" in EH else []
    out, j = [], 0
    for i in range(len(s) - K + 1):
        while j < len(bad) and bad[j] < i:
            j += 1
        if j == len(bad) or bad[j] >= i + K:
            out.append(s[i : i + K])
    return out


def assemble(pairs):
    counts = Counter()
    if "mol" in EH:  # each molecule counts a k-mer once, over its mates and duplicates
        for qs in molecules(pairs).values():
            counts.update(
                {
                    x
                    for q in qs
                    for s, ql in zip(pairs[q][:2], pairs[q][2:4], strict=True)
                    for x in kmers_of(s, ql)
                }
            )
    else:
        for r1, r2, q1, q2, _ in pairs.values():
            for s, ql in ((r1, q1), (r2, q2)):
                counts.update(kmers_of(s, ql))
    trust = set()
    if "qt" in EH:
        for r1, r2, q1, q2, _ in pairs.values():
            trust.update(kmers_of(r1, q1, True), kmers_of(r2, q2, True))
    kmers = {x: c for x, c in counts.items() if c >= 2 and ("qt" not in EH or x in trust)}
    if not kmers:
        return []
    ebar = None
    if "btest" in EH:
        qs = "".join(q1 + q2 for _, _, q1, q2, _ in pairs.values())
        ebar = sum(QRATE.get(c, 2e-3) for c in qs) / len(qs) + EMOL
    tigs, out, inn, cov, where = clean(kmers, ebar, pairs if "bq" in EH else None)
    alt = defaultdict(set)  # arms of the same branch point
    for u in range(len(tigs)):
        for nb in (out[u], inn[u]):
            if len(nb) > 1:
                for v in nb:
                    alt[v] |= nb - {v}
    sets = [set(thread(r1, where)) | set(thread(r2, where)) for r1, r2, *_ in pairs.values()]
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
    if "ends" in EH:
        # a path that is a better-covered path but for up to 2K bases at either end goes: a foreign
        # end (a junction a deep library repeats, a fold-back) that the tip rules miss when it is
        # several unitigs or 2K and longer
        seqs = [tigs[p[0]] + "".join(tigs[u][K - 1 :] for u in p[1:]) for p in done]
        keep = []
        for j in sorted(
            range(len(done)), key=lambda j: -sum(cov[u] * len(tigs[u]) for u in done[j])
        ):
            core = seqs[j][2 * K : len(seqs[j]) - 2 * K]
            if not (len(core) >= K and any(core in seqs[o] for o in keep)):
                keep.append(j)
        done = [done[j] for j in sorted(keep)]
    # EM over complete paths: a pair counts for the paths that hold all of its unitigs and no
    # alternative arm (fully compatible)
    psets = [set(p) for p in done]
    comp = []
    for s in sets:
        c = [j for j, ps in enumerate(psets) if s and s <= ps]
        if c:
            comp.append(c)

    def em(pi):  # a path at 0 stays at 0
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
        return pi

    pi = em([1 / len(done)] * len(done))
    while "uniq" in EH:
        # parsimony: a path no pair is compatible with alone among the kept paths (each pair it
        # explains, another explains too: a join of two loci's paths across a repeat no pair
        # spans) goes, lowest pi first, and the EM reruns
        own = Counter(live[0] for c in comp if len(live := [j for j in c if pi[j] > 0]) == 1)
        idle = [j for j in range(len(done)) if pi[j] > 0 and not own[j]]
        if sum(x > 0 for x in pi) < 2 or not idle:
            break
        pi[min(idle, key=lambda j: pi[j])] = 0.0
        pi = em(pi)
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


def cigar_walk(pos, cigar, seq, qual):
    """ref position (0-based) -> (read base, its Q char, its index in seq), substitutions and
    matches only."""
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
                out[r + k] = (seq[q + k], qual[q + k], q + k)
            r, q = r + n, q + n
        elif ch in "IS":
            q += n
        elif ch in "DN":
            r += n
    return out


def mixture(reads, cols, ref, pr=None, seed=0):
    """reads: [{col: base}], cols: variable columns, pr(i, col, hap base, base): P(read i shows
    base at col | its haplotype has hap base) (else 0.99 / 0.01 spread over three).
    Best K by BIC: [(pi, {col: base})]."""
    rng = random.Random(seed)
    n = len(reads)
    pr = pr or (lambda i, c, h, b: 0.99 if h == b else 0.01 / 3)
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
                for i, rd in enumerate(reads):
                    lk = [
                        pi[h]
                        * math.prod(pr(i, c, haps[h][c], b) for c, b in rd.items() if c in haps[h])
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


def poisson_sf(x, lam):
    """P(X >= x), X ~ Poisson(lam)."""
    term = math.exp(-lam)
    cdf = 0.0
    for k in range(x):
        cdf += term
        term *= lam / (k + 1)
    return max(0.0, 1 - cdf)


def observe(d, cs, pairs):
    """The component's pairs mapped to its consensuses: [(target, pair, {col: (base, Q char,
    fragment-end distance, top)})], one per read in minimap2's order."""
    fa = d / "tmp_cons.fa"
    fa.write_text("".join(f">{t}\n{s}\n" for t, s in cs.items()))
    fq = d / "tmp_reads.fa"
    fq.write_text(
        "".join(
            f">{q}~{m}\n{s}\n" for q, (r1, r2, *_) in pairs.items() for m, s in ((1, r1), (2, r2))
        )
    )
    sam = subprocess.run(
        ["minimap2", "-ax", "sr", "--secondary=no", str(fa), str(fq)],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    out = []
    for line in sam.splitlines():
        if line[0] == "@":
            continue
        f = line.split("\t")
        flag = int(f[1])
        if flag & 0x904 or f[2] == "*":
            continue
        q, m = f[0].rsplit("~", 1)  # minimap2 strips /1 and /2
        qual, top, n = pairs[q][1 + int(m)], pairs[q][4], len(f[9])
        rev = bool(flag & 16)
        if rev:  # SAM holds the reverse complement of the read sent
            qual, top = qual[::-1], not top
        obs = {}
        for c, (b, qc, j) in cigar_walk(int(f[3]) - 1, f[5], f[9], qual).items():
            j = n - 1 - j if rev else j  # index in the read as sent
            obs[c] = (b, qc, n - 1 - j if m == "2" else j, top)
        out.append((f[2], q, obs))
    return out


def estimate(d, depth, comps):
    """The library's error model from all its recruited pairs, mapped to call's consensus:
    e_read per Q char from reads against the rest of their molecule (where the rest agree with
    the column's majority), e_mol per (near an end, from, to) from molecules whose reads all
    show a base that no other molecule at the column shows. Columns of >= 4 molecules."""
    cons = consensus(d, depth)
    rd, rn, me, mn = Counter(), Counter(), Counter(), Counter()
    td, tn = Counter(), Counter()  # every read base against the majority: the check
    tdc, tnc = Counter(), Counter()  # the same, molecules within DIVMAX of the majority only
    for targets, pairs in comps:
        cs = {t: cons[t] for t in targets if t in cons}
        if not cs:
            continue
        mol_of = {q: m for m, qs in molecules(pairs, True).items() for q in qs}
        per = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
        for t, q, obs in observe(d, cs, pairs):
            for c, o in obs.items():
                per[t][mol_of[q]][c].append(o)
        for mols in per.values():
            pile = defaultdict(Counter)  # col -> base -> molecules whose reads agree on it
            for cols in mols.values():
                for c, os_ in cols.items():
                    if len({o[0] for o in os_}) == 1:
                        pile[c][os_[0][0]] += 1
            major = {c: cnt.most_common(1)[0][0] for c, cnt in pile.items()}
            off = (
                linked(
                    [{c: os_[0][0] for c, os_ in cols.items()} for cols in mols.values()],
                    defaultdict(lambda: "N", major),
                )
                if "link" in EH
                else set()
            )
            for i, cols in enumerate(mols.values()):
                if "link" in EH:
                    close = i not in off
                else:
                    close = divergence({c: os_[0] for c, os_ in cols.items()}, major) <= DIVMAX
                if ("div" in EH or "link" in EH) and not close:
                    continue
                for c, os_ in cols.items():
                    if sum(pile[c].values()) < 4:
                        continue
                    ref = major[c]
                    for b, qc, _, _ in os_:
                        tn[qc] += 1
                        td[qc] += b != ref
                        tnc[qc] += close
                        tdc[qc] += close and b != ref
                    if len(os_) < 2:
                        continue
                    for i, (b, qc, _, _) in enumerate(os_):
                        if all(o[0] == ref for j, o in enumerate(os_) if j != i):
                            rn[qc] += 1
                            rd[qc] += b != ref
                    b, top = os_[0][0], os_[0][3]
                    if any(o[0] != b for o in os_):
                        continue
                    end = min(o[2] for o in os_) < ENDW
                    frm, to = (ref, b) if top else (ref.translate(COMP), b.translate(COMP))
                    mn[(end, frm)] += 1
                    if b != ref and pile[c][b] == 1:
                        me[(end, frm, to)] += 1
    # e_mol(end, from, to) = rate of the change x a factor for fragment position: each pooled
    # over the other, so every parameter has the whole library's events (a cell alone has few)
    pooled = sum(me.values()) / max(1, sum(mn.values()))  # per base, all three changes
    tot_f = Counter()
    for (_, f), n in mn.items():
        tot_f[f] += n
    op = {
        (f, t): (sum(me[(e, f, t)] for e in (False, True)) + 1) / (tot_f[f] + 3 / max(pooled, 1e-6))
        for f in "ACGT"
        for t in "ACGT"
        if f != t
    }
    pos = {
        e: (sum(v for k, v in me.items() if k[0] == e) + 1)
        / (sum(v for k, v in mn.items() if k[0] == e) + 1 / max(pooled, 1e-6))
        / max(pooled, 1e-6)
        for e in (False, True)
    }
    cells = {f"{int(e)}{f}{t}": op[(f, t)] * pos[e] for e in (False, True) for (f, t) in op}
    model = {
        "qrate": {c: (rd[c] + 1) / (rn[c] + 1) for c in sorted(rn)},
        "emol": pooled,
        "cells": cells,
        "n": {
            "read_bases": dict(rn),
            "read_errors": dict(rd),
            "mol_events": sum(me.values()),
            "mol_bases": sum(mn.values()),
        },
        # every read base against the column's majority (>= 4 molecules), per Q char: in a
        # one-strain sample this is the error rate measured against the truth, which the model,
        # e_read + e_mol, should match without having seen it
        "against_majority": {c: [td[c], tn[c]] for c in sorted(tn)},
        "against_majority_close": {c: [tdc[c], tnc[c]] for c in sorted(tn)},
    }
    (d / f"err{depth}.json").write_text(json.dumps(model, indent=1))
    return model


# alt frequencies a real variant may have (their weights are fitted: posteriors())
FGRID = [0.005 * 1.25**i for i in range(24)]  # 0.005 .. 0.83
SITES = []  # (target, col, from, to, molecules showing it, molecules, likelihoods, test pass,
# MIN_ALT pass, median divergence of the molecules showing it)


def site_likelihood(mols, c, frm, to):
    """(log P(molecules at c | error only), [log P(... | `to` real at frequency f) per f in
    FGRID]). Under error only a molecule shows `to` with its own pchange p (its Q, fragment
    position and change); under real, with f + (1-f) p."""
    ps = [(pchange(*o[c][1:], frm, to), o[c][0] == to) for o in mols if c in o]
    l0 = sum(math.log(p if show else 1 - p) for p, show in ps)
    l1 = [
        sum(math.log(f + (1 - f) * p if show else (1 - f) * (1 - p)) for p, show in ps)
        for f in FGRID
    ]
    return l0, l1


def posteriors(likelihoods, groups, chances):
    """P(real) per site, by EM over all of the library's sites, as the error model is:
    - the frequency spectrum of real variants (weights on FGRID, from flat), so a frequency
      the library's clear variants have makes a weak site likelier;
    - the prior (real alt bases per opportunity: covered columns x 3), for the library and,
      shrunk to it with the weight of SHRINK variants, per target (group), so a target that
      holds real variants (a strain mix) makes its weak sites likelier and a clonal one does
      not.
    Returns (P with the library prior, P with the per-target prior, library prior, spectrum)."""

    def post(llr, prior):
        return 1 / (1 + math.exp(-min(700, max(-700, llr))) * (1 - prior) / prior)

    w = [1 / len(FGRID)] * len(FGRID)
    lib = 1e-3
    tp = dict.fromkeys(chances, lib)
    for _ in range(200):
        lw = [math.log(x) for x in w]
        llr, resp = [], []
        for l0, l1 in likelihoods:
            v = [a + b for a, b in zip(l1, lw, strict=True)]
            top = max(v)
            z = sum(math.exp(x - top) for x in v)
            llr.append(top + math.log(z) - l0)
            resp.append([math.exp(x - top) / z for x in v])
        pl = [post(x, lib) for x in llr]
        pt = [post(x, tp[g]) for x, g in zip(llr, groups, strict=True)]
        lib = min(0.5, max(1e-7, sum(pl) / max(1, sum(chances.values()))))
        tot = Counter()
        for v, g in zip(pt, groups, strict=True):
            tot[g] += v
        tp = {g: (tot[g] + SHRINK) / (chances[g] + SHRINK / lib) for g in chances}
        w = [
            (sum(q * r[i] for q, r in zip(pt, resp, strict=True)) + 0.1)
            / (sum(pt) + 0.1 * len(FGRID))
            for i in range(len(FGRID))
        ]
    return pl, pt, lib, w


SHRINK = 2


def load_model(m):
    global EMOL
    QRATE.update(m["qrate"])
    EMOL = m["emol"]
    if "sig" in EH:
        EMOLT.update({(k[0] == "1", k[1], k[2]): r for k, r in m["cells"].items()})


def msa(d, depth, comps):
    cons = consensus(d, depth)
    res = []
    for targets, pairs in comps:
        cs = {t: cons[t] for t in targets if t in cons}
        if not cs:
            continue
        mol_of = {q: m for m, qs in molecules(pairs).items() for q in qs}
        # target -> molecule -> {col: (base, Q rate, fragment-end distance, top)}
        per = defaultdict(lambda: defaultdict(dict))
        clash = defaultdict(set)  # (target, molecule) -> columns its reads disagree on
        for t, q, raw in observe(d, cs, pairs):
            obs = {c: (b, QRATE.get(qc, 2e-3), fd, top) for c, (b, qc, fd, top) in raw.items()}
            if "mol" not in EH:
                per[t][q].update(obs)
                continue
            cur, bad = per[t][mol_of[q]], clash[(t, mol_of[q])]
            for c, (b, e, fd, top) in obs.items():
                if c in bad:
                    continue
                if c not in cur:
                    cur[c] = (b, e, fd, top)
                elif cur[c][0] == b:  # reads of one molecule agree: per-read error must repeat
                    cur[c] = (b, cur[c][1] * e, min(fd, cur[c][2]), top)
                else:  # never settled by Q: the molecule says nothing here
                    del cur[c]
                    bad.add(c)
        for t, s in cs.items():
            obs = list(per[t].values())
            npol, others = 0, []
            if "polish" in EH:
                s, npol = polish(s, obs)
            ref = dict(enumerate(s))
            divs = [divergence(ob, ref) for ob in obs]
            if "div" in EH:
                obs = [ob for ob, x in zip(obs, divs, strict=True) if x <= DIVMAX]
                divs = [x for x in divs if x <= DIVMAX]
            if "link" in EH:  # other haplotypes' molecules: their own sequences, not SNVs on s
                groups = split(obs, s)
                off = {i for g, _ in groups for i in g}
                n0 = len(obs)
                others = [(len(g) / n0, q) for g, q in groups if g]
                obs = [ob for i, ob in enumerate(obs) if i not in off]
                divs = [x for i, x in enumerate(divs) if i not in off]
                ocols = sum(a != b for _, q in groups for a, b in zip(s, q, strict=True))
                LINK.append((t, n0, len(off), ocols, npol, len(others)))
            elif "polish" in EH:
                LINK.append((t, len(obs), 0, 0, npol, 0))
            reads = [{c: o[0] for c, o in ob.items()} for ob in obs]
            pile = defaultdict(Counter)
            for rd in reads:
                for c, b in rd.items():
                    pile[c][b] += 1
            if "post" in EH:
                for c, cnt in pile.items():
                    if s[c] not in "ACGT":
                        continue
                    SITES.append(
                        (t, c, None, None, 0, sum(cnt.values()), 0.0, 0, 0, 0.0)
                    )  # coverage
                    tot = sum(cnt.values())
                    for b, x in cnt.items():
                        if b == s[c] or b not in "ACGT":
                            continue
                        null = sum(pchange(*o[c][1:], s[c], b) for o in obs if c in o)
                        SITES.append(
                            (
                                t,
                                c,
                                s[c],
                                b,
                                x,
                                tot,
                                site_likelihood(obs, c, s[c], b),
                                int(x >= MIN_AF * tot and poisson_sf(x, null) < ALPHA),
                                int(x >= MIN_AF * tot and x >= MIN_ALT),
                                statistics.median(
                                    d
                                    for ob, d in zip(obs, divs, strict=True)
                                    if ob.get(c, "N")[0] == b
                                ),
                            )
                        )
            cols = []
            for c, cnt in pile.items():
                tot = sum(cnt.values())
                alt = []
                for b, x in cnt.items():
                    if b == s[c] or x < MIN_AF * tot:
                        continue
                    if "test" in EH:  # expected molecules showing b by error
                        null = sum(pchange(*o[c][1:], s[c], b) for o in obs if c in o)
                        if poisson_sf(x, null) < ALPHA:
                            alt.append(b)
                    elif x >= MIN_ALT:
                        alt.append(b)
                if alt:
                    cols.append(c)
            cols.sort()
            if not cols or not reads:
                res.append((targets, t, with_others([(1.0, s)], others)))
                continue
            keep = [i for i, rd in enumerate(reads) if any(c in rd for c in cols)]
            kobs = [obs[i] for i in keep]

            def pr(i, c, h, b, kobs=kobs):
                _, e, fd, top = kobs[i][c]
                if h != b:
                    return pchange(e, fd, top, h, b)
                return max(1e-12, 1 - sum(pchange(e, fd, top, h, x) for x in "ACGT" if x != h))

            haps = mixture(
                [{c: reads[i][c] for c in cols if c in reads[i]} for i in keep],
                cols,
                s,
                pr if "emix" in EH else None,
            )
            seqs = []
            for p, h in haps:
                x = list(s)
                for c, b in h.items():
                    x[c] = b
                seqs.append((p, "".join(x)))
            res.append((targets, t, with_others(sorted(seqs, reverse=True), others)))
    return res


LINK = []  # EH polish / link, per target: (target, molecules, another haplotype's, columns
# where its sequence differs, columns polish changed)


def with_others(haps, others):
    """haps [(pi, seq)] with EH link's other haplotypes [(share, seq)] added after them."""
    w = sum(x for x, _ in others)
    return [(p * (1 - w), x) for p, x in haps] + others


def main():
    d, depth = Path(sys.argv[1]), int(sys.argv[2])
    comps = recruit(d, depth)
    if "model" in EH:
        em = os.environ.get("EMODEL")
        load_model(json.loads(Path(em).read_text()) if em else estimate(d, depth, comps))
    routes = os.environ.get("ROUTES", "asm,msa").split(",")
    t0 = time.time()
    if "asm" in routes:
        with (
            open(d / f"out{depth}.asm.tsv", "w") as f,
            open(d / f"out{depth}.asmtime.tsv", "w") as g,
        ):
            g.write("component\ttargets\tpairs\thaplotypes\tseconds\n")
            for ci, (targets, pairs) in enumerate(comps):
                tc = time.time()
                haps = assemble(pairs)
                g.write(
                    f"{ci}\t{len(targets)}\t{len(pairs)}\t{len(haps)}\t{time.time() - tc:.3f}\n"
                )
                for h, (pi, seq) in enumerate(haps):
                    f.write(f"{ci}\t{','.join(targets)}\t{h}\t{pi:.4f}\t{seq}\n")
    t1 = time.time()
    if "msa" not in routes:
        print(f"depth {depth}: {len(comps)} components; asm {t1 - t0:.1f} s")
        return
    with open(d / f"out{depth}.msa.tsv", "w") as f:
        for targets, t, haps in msa(d, depth, comps):
            for h, (pi, seq) in enumerate(haps):
                f.write(f"{t}\t{','.join(targets)}\t{h}\t{pi:.4f}\t{seq}\n")
    t2 = time.time()
    if LINK:
        (d / f"out{depth}.link.tsv").write_text(
            "target\tmol\tother_mol\tother_cols\tpolished\tother_haps\n"
            + "".join("\t".join(map(str, x)) + "\n" for x in LINK)
        )
    if "post" in EH:
        alts = [x for x in SITES if x[2]]
        chances = Counter()
        for x in SITES:
            if not x[2]:
                chances[x[0]] += 3
        cov = Counter(x[0] for x in SITES if not x[2])
        (d / f"out{depth}.cov.tsv").write_text(
            "".join(f"{t}\t{n}\n" for t, n in sorted(cov.items()))
        )
        pl, pt, prior, w = posteriors([x[6] for x in alts], [x[0] for x in alts], chances)
        with open(d / f"out{depth}.snv.tsv", "w") as f:
            spec = " ".join(f"{fr:.3g}:{x:.2f}" for fr, x in zip(FGRID, w, strict=True) if x > 0.02)
            f.write(f"# library prior {prior:.3e}; spectrum {spec}\n")
            f.write(
                "target\tcol\tref\talt\talt_mol\tmol\tllr\tp_real\tp_real_t\ttest\tmin_alt\talt_div\n"
            )
            for (t, c, r, a, x, n, (l0, l1), ts, ma, dv), p1, p2 in zip(alts, pl, pt, strict=True):
                top = max(l1)  # flat spectrum, for reading
                llr = top + math.log(sum(math.exp(v - top) for v in l1) / len(l1)) - l0
                f.write(
                    f"{t}\t{c}\t{r}\t{a}\t{x}\t{n}\t{llr:.3f}\t{p1:.4g}\t{p2:.4g}\t{ts}\t{ma}\t{dv:.4f}\n"
                )
    print(
        f"depth {depth}: {len(comps)} components; asm {t1 - t0:.1f} s, msa {t2 - t1:.1f} s "
        f"(+ call), components {[len(t) for t, _ in comps]}"
    )


if __name__ == "__main__":
    main()
