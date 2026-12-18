"""Per-target haplotypes by local assembly, beside call's pileup (hpc/kfp-ablations/asm-vs-msa,
README "Real reads").

The pairs call recruited are aligned again by DIAMOND blastx against the sample's proteins (they
are a small share of the sample), and a pair goes to every target either mate has a line to;
targets sharing >= SHARE of the smaller one's pairs form a component. Reads are put on the targets'
coding strand by their best line's frame. Per component: a de Bruijn graph (k = K, k-mers in >= 2
molecules, a molecule being a pair and its duplicates), branch arms under REL of the strongest
alternative and short low-coverage tips cut, then haplotypes as paths read off by a beam that
follows read pairs across branches; a path that is a better-covered one but for up to 2K bases at
either end goes (a foreign end a deep library repeats); an EM over the paths with each pair's
compatible paths; paths under MIN_PI go.

Each path then goes to its best protein (DIAMOND blastx against the same proteins):
  main / haplotype / fragment   a target of its component: the highest-pi path, one overlapping it
                                by >= OVERLAP aa, or one beside it
  family                        a target with >= 4 such paths that fail the four-gamete test
                                (strains of a gene descend clonally and show at most three of the
                                four allele combinations at two sites; mosaics of a family's copies
                                show four): its haplotypes are not reported as such
  reassigned                    another protein at >= SAME % (another gene's reads)
  out_of_reference              under OOR % to every protein: a relative the reference lacks
  other                         another protein at OOR to SAME %; noncoding: no line
On the Zymo mocks (one strain a species) this leaves 109 false haplotypes over 1,107 targets, where
the pileup route's mixture makes 429; about half the targets come back whole.
"""

import gzip
import json
import subprocess
import tempfile
from collections import Counter, defaultdict, deque
from collections.abc import Iterable, Iterator
from concurrent.futures import Future, ProcessPoolExecutor
from difflib import SequenceMatcher
from itertools import combinations, islice
from pathlib import Path
from typing import Any

import polars as pl

K, REL, MIN_PI, SHARE, BEAM = 31, 0.08, 0.03, 0.2, 64
# A sample's pairs, read in chunks, are spilled to Parquet in BUCKETS by component, one bucket in
# memory at a time: a log mock's full depth (ERR2935805, 89% Listeria) is tens of millions of pairs
CHUNK_PAIRS, BUCKETS = 1_000_000, 64
SAME, OOR, OVERLAP = 95.0, 90.0, 30
FIELDS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "bitscore",
    "qframe",
]
COMP = str.maketrans("ACGTN", "TGCAN")
Pairs = dict[str, tuple[str, str]]
Links = defaultdict[int, set[int]]
Graph = tuple[list[str], Links, Links, list[float], dict[str, tuple[int, int]]]


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def pair_name(q: str) -> str:
    """A mate's name without the /1 or /2 some FASTQ files end it with."""
    return q[:-2] if q[-2:] in ("/1", "/2") else q


def fastq(path: Path) -> Iterator[tuple[str, str]]:
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        while h := f.readline():
            s = f.readline().strip()
            f.readline()
            f.readline()
            yield h[1:].split()[0], s.upper()


def fasta(path: Path) -> Iterator[tuple[str, str]]:
    """(name, sequence) per record, a record's lines joined."""
    name: str | None = None
    seq: list[str] = []
    with open(path, errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0] if line[1:].split() else "", []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def blastx(db: Path, query: Path, out: Path, threads: int, top: bool) -> Path:
    """DIAMOND blastx, kap map's settings for reads (top: --top 10) or the 5 best for paths."""
    keep = ["--top", "10", "-F", "15"] if top else ["-k", "5"]
    subprocess.run(
        ["diamond", "blastx", "--db", str(db), "--query", str(query), "--out", str(out),
         "--threads", str(threads), "--sensitive", *keep, "--quiet", "--outfmt", "6", *FIELDS],
        check=True,
    )  # fmt: skip
    return out


def lines_table(lines: list[Path]) -> pl.DataFrame:
    """kfp-pileup asm's alignment table (pair, mate 0/1, seq_id, reverse, weight) from DIAMOND
    blastx lines, one file per mate."""
    return pl.concat(
        pl.read_csv(
            path,
            separator="\t",
            has_header=False,
            new_columns=FIELDS,
            schema_overrides={"qseqid": pl.String, "sseqid": pl.String},
        ).select(
            q=pl.col("qseqid").str.replace(r"/[12]$", ""),
            mate=pl.lit(m, pl.UInt8),
            seq_id="sseqid",
            reverse=pl.col("qframe") < 0,
            weight=pl.col("bitscore").cast(pl.Float64),
        )
        for m, path in enumerate(lines)
        if path.stat().st_size
    )


def recruited_table(path: Path) -> pl.DataFrame:
    """The same table from call's recruited.tsv.gz: its target alignments, weighted by their
    EM posterior."""
    return pl.read_csv(
        path, separator="\t", schema_overrides={"read_name": pl.String, "seq_id": pl.String}
    ).select(
        q=pl.col("read_name").str.replace(r"/[12]$", ""),
        mate=pl.col("mate").cast(pl.UInt8),
        seq_id="seq_id",
        reverse=pl.col("reverse").cast(pl.Boolean),
        weight=pl.col("weight").cast(pl.Float64),
    )


def recruit(
    table: pl.DataFrame, reads: list[Path], targets: set[str] | dict[str, int], tmp: Path
) -> Iterator[tuple[list[str], Pairs]]:
    """[(targets, {pair: (mate 1 or 2 on the coding strand, the other mate, reverse-complemented
    to the same strand)})] from the pairs' alignments to targets (lines_table or
    recruited_table): targets sharing >= SHARE of the smaller one's pairs are one component, a
    pair goes to every component it has an alignment in, on the strand of its best one there.
    The reads go to Parquet under tmp by component bucket; one bucket is read back at a time."""
    t = table.filter(pl.col("seq_id").is_in(list(targets)))
    qt = t.select("q", "seq_id").unique()
    size = dict(qt.group_by("seq_id").len().iter_rows())
    shared = (
        qt.join(qt, on="q")
        .filter(pl.col("seq_id") < pl.col("seq_id_right"))
        .group_by("seq_id", "seq_id_right")
        .len()
    )
    parent = {x: x for x in size}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b, n in shared.iter_rows():
        if n >= SHARE * min(size[a], size[b]):
            parent[find(a)] = find(b)
    members: defaultdict[str, list[str]] = defaultdict(list)
    for x in parent:
        members[find(x)].append(x)
    order = sorted(members, key=lambda c: min(members[c]))  # components numbered by least target
    bucket = {c: i * BUCKETS // max(len(order), 1) for i, c in enumerate(order)}
    best = (
        t.with_columns(comp=pl.col("seq_id").replace_strict({x: find(x) for x in parent}))
        .sort("weight", "seq_id", descending=[True, False])
        .unique(["q", "comp"], keep="first", maintain_order=True)
        .select(
            "comp",
            "q",
            fwd=pl.col("reverse") != (pl.col("mate") == 0),
            bucket=pl.col("comp").replace_strict(bucket, return_dtype=pl.Int32),
        )
    )
    del t, qt, shared
    rcx = pl.col("x").str.reverse().str.replace_many(["A", "C", "G", "T"], ["T", "G", "C", "A"])
    for k, chunk in enumerate(_pair_chunks(reads)):
        got = chunk.join(best, on="q").select(
            "bucket", "comp", "q",
            a=pl.when("fwd").then("r1").otherwise("r2"),
            x=pl.when("fwd").then("r2").otherwise("r1"),
        ).with_columns(b=rcx).drop("x")  # fmt: skip
        for (b,), g in got.partition_by("bucket", as_dict=True).items():
            (tmp / f"b{b}").mkdir(parents=True, exist_ok=True)
            g.drop("bucket").write_parquet(tmp / f"b{b}" / f"{k}.parquet")
    for b in range(BUCKETS):
        d = tmp / f"b{b}"
        if not d.exists():
            continue
        by_comp = pl.read_parquet(d / "*.parquet").partition_by("comp", as_dict=True)
        for c in (c for c in order if bucket[c] == b):
            cg = by_comp.pop((c,)) if (c,) in by_comp else None
            pairs: Pairs = (
                {} if cg is None else {q: (a, b_) for _, q, a, b_ in cg.sort("q").iter_rows()}
            )
            yield sorted(members[c]), pairs
        for f in d.iterdir():
            f.unlink()
        d.rmdir()


def _pair_chunks(reads: list[Path]) -> Iterator[pl.DataFrame]:
    """(q, r1, r2) a CHUNK_PAIRS at a time, from mate files in step (call writes them so)."""
    it = zip(*(fastq(r) for r in reads), strict=True)
    while True:
        rows = [
            (pair_name(m[0][0]), m[0][1], m[1][1] if len(m) > 1 else "")
            for m in islice(it, CHUNK_PAIRS)
        ]
        if not rows:
            return
        yield pl.DataFrame(rows, schema=["q", "r1", "r2"], orient="row")


def unitigs(kmers: dict[str, int]) -> Graph:
    """Compact the k-mer set: (seqs, {unitig: successors}, {unitig: predecessors}, coverage,
    {k-mer: (unitig, offset)})."""
    ks = set(kmers)

    def succ(x: str) -> list[str]:
        return [y for b in "ACGT" if (y := x[1:] + b) in ks]

    def pred(x: str) -> list[str]:
        return [y for b in "ACGT" if (y := b + x[:-1]) in ks]

    seen: set[str] = set()
    tigs: list[str] = []
    cov: list[float] = []
    where: dict[str, tuple[int, int]] = {}
    for x in ks:
        if x in seen:
            continue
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
    out: Links = defaultdict(set)
    inn: Links = defaultdict(set)
    for u, s in enumerate(tigs):
        for y in succ(s[-K:]):
            v = where[y][0]
            out[u].add(v)
            inn[v].add(u)
    return tigs, out, inn, cov, where


def clean(kmers: dict[str, int]) -> Graph:
    """Drop branch arms under REL of the strongest alternative, and dead-end tips under 2K at
    under 0.2 of their neighbour's coverage, until stable."""
    while True:
        tigs, out, inn, cov, where = unitigs(kmers)
        drop = set()
        for u in range(len(tigs)):
            for nb, back in ((out[u], inn), (inn[u], out)):
                if len(nb) > 1:
                    top = max(cov[v] for v in nb)
                    drop |= {v for v in nb if len(back[v]) == 1 and cov[v] < REL * top}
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


def thread(seq: str, where: dict[str, tuple[int, int]]) -> list[int]:
    path: list[int] = []
    for i in range(len(seq) - K + 1):
        w = where.get(seq[i : i + K])
        if w and (not path or path[-1] != w[0]):
            path.append(w[0])
    return path


def assemble(pairs: dict[str, tuple[str, str]]) -> list[tuple[float, str]]:
    """[(pi, sequence)] of a component's haplotypes, the most abundant first. Identical pairs are
    one, weighted by their number: a deep sample repeats many."""
    uniq = Counter(pairs.values())
    seqs_w = list(uniq.items())
    weight = [n for _, n in seqs_w]
    # duplicates share both oriented 20-base ends; a molecule counts a k-mer once
    mols: defaultdict[tuple[str, str], list[tuple[str, str]]] = defaultdict(list)
    for (r1, r2), _ in seqs_w:
        mols[(r1[:20], r2[-20:])].append((r1, r2))
    counts: Counter[str] = Counter()
    for ps in mols.values():
        counts.update({s[i : i + K] for p in ps for s in p for i in range(len(s) - K + 1)})
    kmers = {x: c for x, c in counts.items() if c >= 2 and "N" not in x}
    if not kmers:
        return []
    tigs, out, inn, cov, where = clean(kmers)
    alt: Links = defaultdict(set)  # arms of the same branch point
    for u in range(len(tigs)):
        for arms in (out[u], inn[u]):
            if len(arms) > 1:
                for v in arms:
                    alt[v] |= arms - {v}
    sets = [set(thread(r1, where)) | set(thread(r2, where)) for (r1, r2), _ in seqs_w]
    by_tig: defaultdict[int, list[int]] = defaultdict(list)
    for i, s in enumerate(sets):
        for u in s:
            by_tig[u].append(i)

    def compatible(i: int, onpath: set[int]) -> bool:
        return not any((alt[u] & onpath) and u not in onpath for u in sets[i])

    done: list[list[int]] = []
    beam = [[u] for u in range(len(tigs)) if not inn[u]]
    while beam:
        nxt: list[list[int]] = []
        for p in beam:
            nb = [v for v in out[p[-1]] if v not in p]
            if len(nb) <= 1:
                (nxt if nb else done).append(p + nb if nb else p)
                continue
            onpath, linked = set(p), list[int]()
            # read threading: the arms pairs link to the latest branch arm on the path they reach
            for arm in [u for u in p if alt[u]][::-1]:
                sup = {
                    v: sum(
                        weight[i]
                        for i in by_tig[v]
                        if arm in sets[i] and compatible(i, onpath | {v})
                    )
                    for v in nb
                }
                if any(sup.values()):
                    linked = [v for v in nb if sup[v] > 0]
                    break
            nxt += [p + [v] for v in linked or nb]
        nxt.sort(key=lambda p: -sum(cov[u] * len(tigs[u]) for u in p))
        beam = nxt[:BEAM]
    if not done:
        return []
    seqs = [tigs[p[0]] + "".join(tigs[u][K - 1 :] for u in p[1:]) for p in done]
    keep: list[int] = []  # a better-covered path's copy but for up to 2K bases at either end goes
    for j in sorted(range(len(done)), key=lambda j: -sum(cov[u] * len(tigs[u]) for u in done[j])):
        core = seqs[j][2 * K : len(seqs[j]) - 2 * K]
        if not (len(core) >= K and any(core in seqs[o] for o in keep)):
            keep.append(j)
    done, seqs = [done[j] for j in sorted(keep)], [seqs[j] for j in sorted(keep)]
    psets = [set(p) for p in done]
    comp = [
        (c, weight[i])
        for i, s in enumerate(sets)
        if s and (c := [j for j, ps in enumerate(psets) if s <= ps])
    ]
    pi = [1 / len(done)] * len(done)
    for _ in range(3):
        for _ in range(200):
            new = [0.0] * len(done)
            for c, n in comp:
                z = sum(pi[j] for j in c)
                for j in c:
                    new[j] += n * pi[j] / z if z else 0.0
            tot = sum(new) or 1
            pi = [x / tot for x in new]
        pi = [x if x >= MIN_PI else 0.0 for x in pi]
        tot = sum(pi) or 1
        pi = [x / tot for x in pi]
    return sorted(((pi[j], seqs[j]) for j in range(len(done)) if pi[j] > 0), reverse=True)


def _assemble_all(
    comps: Iterable[tuple[list[str], Pairs]], threads: int
) -> Iterator[tuple[list[str], list[tuple[float, str]]]]:
    """assemble() over the components, in order, THREADS at a time in processes, with at most
    4 x THREADS components in flight so the recruit's buckets still stream (one was 6.3 h on one
    core: ERR6785304, pfam-arms 2026-12-17)."""
    if threads <= 1:
        yield from ((ts, assemble(pairs)) for ts, pairs in comps)
        return
    with ProcessPoolExecutor(threads) as ex:
        todo: deque[tuple[list[str], Future[list[tuple[float, str]]]]] = deque()
        for ts, pairs in comps:
            todo.append((ts, ex.submit(assemble, pairs)))
            if len(todo) >= 4 * threads:
                t, f = todo.popleft()
                yield t, f.result()
        while todo:
            t, f = todo.popleft()
            yield t, f.result()


def four_gamete(seqs: list[str]) -> int:
    """Site pairs, among paths of one gene (seqs[0] the main one, the others aligned to it),
    covered by >= 4 paths and showing all four allele combinations."""
    m = seqs[0]
    obs = [dict.fromkeys(range(len(m)), True)]
    for s in seqs[1:]:
        o: dict[int, bool] = {}
        for tag, i1, i2, j1, j2 in SequenceMatcher(None, m, s, autojunk=False).get_opcodes():
            if tag == "equal" or (tag == "replace" and i2 - i1 == j2 - j1):
                o.update({i1 + k: m[i1 + k] == s[j1 + k] for k in range(i2 - i1)})
        obs.append(o)
    var = sorted({k for o in obs for k, v in o.items() if not v})
    n = 0
    for x, y in combinations(var, 2):
        cover = [(o[x], o[y]) for o in obs if x in o and y in o]
        n += len(cover) >= 4 and len(set(cover)) == 4
    return n


def classify(
    comps_haps: list[tuple[list[str], list[tuple[float, str]]]], lines: Path
) -> list[list[Any]]:
    """Rows (component, targets, hap, pi, class, protein, pident, aa span, family, sequence)."""
    best: dict[str, tuple[str, float, tuple[int, int], float]] = {}
    with open(lines) as fh:
        for line in fh:
            f = line.split("\t")
            if f[0] not in best or float(f[8]) > best[f[0]][3]:
                best[f[0]] = (f[1], float(f[2]), (int(f[6]), int(f[7])), float(f[8]))
    rows: list[list[Any]] = []
    own: defaultdict[tuple[int, str], list[int]] = defaultdict(list)
    for ci, (ts, haps) in enumerate(comps_haps):
        for h, (pi, seq) in enumerate(haps):
            b = best.get(f"{ci}.{h}")
            if b is None:
                cls = "noncoding"
            elif b[0] in ts:
                cls = "own"
                own[(ci, b[0])].append(len(rows))
            elif b[1] >= SAME:
                cls = "reassigned"
            elif b[1] < OOR:
                cls = "out_of_reference"
            else:
                cls = "other"
            rows.append([ci, ",".join(ts), h, pi, cls, b[0] if b else "", b[1] if b else 0.0,
                         b[2] if b else (0, 0), False, seq])  # fmt: skip
    for idx in own.values():
        idx.sort(key=lambda i: -rows[i][3])
        s0, e0 = rows[idx[0]][7]
        rows[idx[0]][4] = "main"
        hidx = [idx[0]]
        for i in idx[1:]:
            s, e = rows[i][7]
            if min(e, e0) - max(s, s0) >= OVERLAP:
                rows[i][4] = "haplotype"
                hidx.append(i)
            else:
                rows[i][4] = "fragment"
        if len(hidx) >= 4 and four_gamete([rows[i][9] for i in hidx]):
            for i in idx:
                rows[i][8] = True
            for i in hidx[1:]:
                rows[i][4] = "family"
    return rows


def run(
    faa: Path,
    consensus: Path,
    reads: list[Path],
    out: Path,
    threads: int = 1,
    assignments: Path | None = None,
) -> dict[str, int]:
    """haplotypes.tsv (every path, by class), haplotypes.fna (the targets' main paths and
    haplotypes, and the out-of-reference paths), and the counts."""
    out.mkdir(parents=True, exist_ok=True)
    targets = {name: len(seq) for name, seq in fasta(consensus)}
    # reads search the targets alone (recruit keeps only their lines); paths, few, all the proteins.
    # The map reference holds some proteins that are NUL bytes or empty, which makedb refuses:
    # PFAM_MAP drops them too (a NUL or no residue letter)
    rfa, tfa, dropped = out / "ref.faa", out / "targets.faa", 0
    with open(rfa, "w") as g, open(tfa, "w") as t:
        for name, seq in fasta(faa):
            if "\x00" in seq or not any(c.isalpha() for c in seq):
                dropped += 1
                continue
            g.write(f">{name}\n{seq}\n")
            if name in targets:
                t.write(f">{name}\n{seq}\n")
    db, tdb = out / "proteins", out / "targets"
    for src, d in ((rfa, db), (tfa, tdb)):
        subprocess.run(["diamond", "makedb", "--in", str(src), "-d", str(d), "--quiet",
                        "--threads", str(threads)], check=True)  # fmt: skip
    if assignments is None:  # align the reads here: the targets' lines only
        lines = [
            blastx(tdb, r, out / f"reads.r{m}.tsv", threads, True) for m, r in enumerate(reads, 1)
        ]
        table = lines_table(lines)
    else:  # call's own alignments of them
        lines, table = [], recruited_table(assignments)
    with tempfile.TemporaryDirectory(prefix=".reads-", dir=out) as tmp:
        haps = list(_assemble_all(recruit(table, reads, targets, Path(tmp)), threads))
    paths = out / "paths.fa"
    paths.write_text(
        "".join(
            f">{ci}.{h}\n{s}\n" for ci, (_, hs) in enumerate(haps) for h, (_, s) in enumerate(hs)
        )
    )
    rows = classify(haps, blastx(db, paths, out / "paths.tsv", threads, False))
    with open(out / "haplotypes.tsv", "w") as f, open(out / "haplotypes.fna", "w") as g:
        f.write("component\ttargets\thap\tpi\tclass\tprotein\tpident\tfamily\tlength\tsequence\n")
        for ci, ts, h, pi, cls, prot, pid, _, fam, seq in rows:
            f.write(
                f"{ci}\t{ts}\t{h}\t{pi:.4f}\t{cls}\t{prot}\t{pid:.1f}\t{fam}\t{len(seq)}\t{seq}\n"
            )
            if cls in ("main", "haplotype", "out_of_reference"):
                g.write(f">{prot}|{cls}|{ci}.{h} pi={pi:.4f} pident={pid:.1f}\n{seq}\n")
    for p in (
        db.with_suffix(".dmnd"),
        tdb.with_suffix(".dmnd"),
        rfa,
        tfa,
        paths,
        *lines,
        out / "paths.tsv",
    ):
        p.unlink(missing_ok=True)
    counts = Counter(r[4] for r in rows)
    fam = {(r[0], r[5]) for r in rows if r[8]}
    return {"targets": len(targets), "proteins_dropped": dropped, "components": len(haps),
            "paths": len(rows), "families": len(fam), **dict(sorted(counts.items()))}  # fmt: skip


if __name__ == "__main__":  # a check: a two-strain gene gives two haplotypes; a mosaic set fails
    import random

    rng = random.Random(1)
    a = "".join(rng.choice("ACGT") for _ in range(900))
    b = "".join(c if i % 97 else "ACGT"[("ACGT".index(c) + 1) % 4] for i, c in enumerate(a))
    pairs, n = {}, 0
    for src, depth in ((a, 30), (b, 15)):
        for _ in range(depth * len(src) // 300):
            i = rng.randrange(len(src) - 350)
            pairs[f"r{n}"] = (src[i : i + 150], src[i + 200 : i + 350])
            n += 1
    got = assemble(pairs)
    assert len(got) == 2, [p for p, _ in got]
    assert a[50:-50] in got[0][1] and b[50:-50] in got[1][1]
    assert abs(got[0][0] - 2 / 3) < 0.1, got[0][0]
    x = "".join(rng.choice("ACGT") for _ in range(200))
    y = x[:50] + "T" + x[51:150] + "G" + x[151:]
    z = x[:50] + "T" + x[51:]
    w = x[:150] + "G" + x[151:]
    assert four_gamete([x, z, w, y]) == 1  # all four of (50, 150): mosaic
    assert four_gamete([x, z, y, y]) == 0  # nested: clonal
    comps = [([f"t{i}"], pairs) for i in range(3)]
    assert list(_assemble_all(comps, 2)) == list(_assemble_all(comps, 1))
    print(json.dumps({"haplotypes": [round(p, 2) for p, _ in got]}))
