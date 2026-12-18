"""The self-contained annotated index: build it, check it, and profile a sample with it.

  bundle.py build   --hits H.parquet --seqs S.parquet --hmm Pfam-A.hmm --out DIR
                    [--label ko=KO.tsv ...] [--collapse 0.7 | --clusters C.parquet --collapse 0]
                    [--kfpfam-index X.tidx --kfpfam-prep DIR] [--mgnify 2026_07] [--pfam 37.4]
  bundle.py verify  DIR            every file's SHA-256
  bundle.py subset  --bundle DIR --families F --out DIR2   some families as a bundle of their own
  bundle.py profile --bundle DIR --parquet SAMPLE_pfam_alignments.parquet... --out PREFIX
                    [--floor 0.4] [--hmm Pfam-A.hmm] [--k 2000] [--second 1000] [--margin 0]
                    [--part I/N]   only the I-th of N runs of families, for merge
  bundle.py merge   --bundle DIR --parts PART.reads.parquet... --out PREFIX [--floor 0.4]
                    the parts into what one profile writes
  bundle.py reference --reads S_pfam_lookup.reads.parquet... --release DIR --out-dir DIR
                    [--floor 0.4]   each sample's mapping reference (kap map), in one scan of
                    the release: DIR/<S>.faa
  bundle.py gather  --map S_pfam_map.r1.tsv.gz [r2] --out PREFIX [--scale 0.25] [--iters 400]
                    kap map's gather: each mate to one protein, by an EM over every map line

A bundle:
  manifest.json   format, releases, flank, collapse, schemes, and each file's bytes and SHA-256
  rows.bin        residues, alignments and labels, a block per family (rs/src/bundle.rs)
  families.tsv    where each family's block is
  labels.<scheme>.tsv   family, label name: a family's names in number order (1 on; 0 is
                  unlabelled). A protein's several labels are one name, joined by +. A family
                  keeps its 65,535 commonest names; rows of others are unlabelled, and the
                  manifest counts them
  hmm/Pfam-A.hmm, kfpfam/index.tidx, kfpfam/prep/   what kfpfam and HMMER need to align reads
                  to the same models

H: protein_id, pfam_accession, hmm_from, ali_from, ali_to, cigar, above_ga (pfam-reannotate's
columns); only GA domains are taken. S: protein_id, sequence. Labels: protein_id<TAB>label,
several lines a protein if it has several. Unlabelled proteins stay in: without them, reads of
unlabelled proteins go to labelled relatives (ANNOTATION.md).

C: protein_id, cluster_rep. With it, H's proteins that are not their cluster's representative
are members: the first stage scans representatives only, and the members of the clusters it
keeps join the later stages (REPORT.md, "Members second pass"). A call names a cluster by its
representative. Members are only kept uncollapsed, as collapsing at 70% would merge each into
its representative.

profile writes PREFIX.<scheme>.tsv (label, reads, mean similarity), PREFIX.reads.parquet (every
alignment's call, weak ones too) and PREFIX.summary.json. A read counts once a scheme, for its
best-scoring alignment; calls under --floor of the read's own score are dropped. Where several
proteins tie for a read's best score (or come within 10 of it), `protein` is the one bundle-query's
EM over the family's reads gives the most of it (`share`); `proteins` lists the named protein, then
the read's other candidates tied or near on the most of the family's reads, at most 5
(LOOKUP_TOP), one of each group no read tells apart; PREFIX.classes.parquet holds each listed
protein's equivalents in such a group.
"""

import argparse
import hashlib
import itertools
import json
import os
import shutil
import struct
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import polars as pl
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
LOOKUP = Path(os.environ.get("LOOKUP_BIN", HERE / "rs/target/release/lookup"))
# 2: members; 3: as differences; 4: no member accessions, CIGAR diffs (rs/src/bundle.rs);
# 5: labels numbered within a family
FORMAT = 5
LABELS = 65535  # a row's label is a u16
FLANK = 10
AA = "ACDEFGHIKLMNPQRSTVWY"
CODE = np.full(256, 20, np.uint8)
for _i, _a in enumerate(AA):
    CODE[ord(_a)] = _i
OPS = {"M": 0, "I": 1, "D": 2}


def sha(p: Path) -> str:
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def cigar_ops(cigar: str) -> list[tuple[int, int]]:
    out, n = [], 0
    for c in cigar:
        if c.isdigit():
            n = 10 * n + int(c)
        else:
            out.append((OPS[c], n))
            n = 0
    return out


def record(
    acc: int,
    hmm_from: int,
    left: int,
    right: int,
    cigar: str,
    seq: str,
    labels: tuple[int, ...] = (),
    cluster: int = 0,
) -> bytes:
    ops = cigar_ops(cigar)
    return b"".join(
        (
            struct.pack("<QHBBH", acc, hmm_from, left, right, len(ops)),
            *(struct.pack("<BH", o, n) for o, n in ops),
            struct.pack("<H", len(seq)),
            CODE[np.frombuffer(seq.encode(), np.uint8)].tobytes(),
            struct.pack(f"<{len(labels)}H", *labels),
            struct.pack("<Q", cluster),  # a member's representative; 0 for a representative
        )
    )


def models_of(hmm: Path) -> dict[int, tuple[int, int]]:
    """Accession -> columns, version."""
    out, acc, length = {}, None, None
    with open(hmm) as f:
        for line in f:
            if line.startswith("LENG"):
                length = int(line.split()[1])
            elif line.startswith("ACC"):
                acc, _, version = line.split()[1][2:].partition(".")
                acc, version = int(acc), int(version or 0)
            elif line.startswith("//"):
                out[acc] = length, version
    return out


def place(src: Path, dst: Path) -> None:
    """A copy, not a link: rebuilding the source later must not change the bundle."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dst)


# The rows a part is built from, one per domain: residues are the domain and up to FLANK either
# side, left and right say how many of them are flank. cluster_rep is the protein's cluster (null:
# no members). label_<scheme>: a protein's labels in that scheme, sorted and joined by +, or null.
PART = [
    "protein_id",
    "pfam_accession",
    "hmm_from",
    "cigar",
    "left",
    "right",
    "residues",
    "cluster_rep",
]


def rows_of(a: argparse.Namespace, lengths: dict[int, int]) -> tuple[pl.DataFrame, list[str]]:
    """build's inputs (whole hits, sequences, label TSVs, clusters) as part rows."""
    hits = pl.read_parquet(
        a.hits,
        columns=[
            "protein_id",
            "pfam_accession",
            "hmm_from",
            "ali_from",
            "ali_to",
            "cigar",
            "above_ga",
        ],
    ).filter("above_ga")
    unknown = set(hits["pfam_accession"].unique()) - set(lengths)
    if unknown:
        sys.exit(
            f"{len(unknown)} families of {a.hits} are not in {a.hmm}, PF{min(unknown):05d} for "
            "one: another release?"
        )
    seqs = pl.read_parquet(a.seqs, columns=["protein_id", "sequence"])
    d = hits.join(seqs, on="protein_id", how="left")
    if d["sequence"].null_count():
        sys.exit(f"{d['sequence'].null_count()} domains have no sequence in {a.seqs}")
    n = pl.col("sequence").str.len_bytes()
    d = d.with_columns(
        left=pl.min_horizontal(pl.lit(FLANK), pl.col("ali_from") - 1),
        right=pl.min_horizontal(pl.lit(FLANK), n - pl.col("ali_to")),
    ).with_columns(
        residues=pl.col("sequence").str.slice(
            pl.col("ali_from") - 1 - pl.col("left"),
            pl.col("ali_to") - pl.col("ali_from") + 1 + pl.col("left") + pl.col("right"),
        )
    )
    if a.clusters:
        c = pl.read_parquet(a.clusters, columns=["protein_id", "cluster_rep"])
        d = d.join(c, on="protein_id", how="left")
        if d["cluster_rep"].null_count():
            sys.exit(f"{d['cluster_rep'].null_count()} domains have no cluster in {a.clusters}")
    else:
        d = d.with_columns(cluster_rep=pl.lit(None, pl.Int64))
    schemes = []
    for spec in a.label:
        name, path = spec.split("=", 1)
        x = pl.read_csv(
            path,
            separator="\t",
            has_header=False,
            new_columns=["protein_id", "label"],
            schema_overrides={"label": pl.String},
        )
        x = x.group_by("protein_id").agg(
            pl.col("label").unique().sort().str.join("+").alias(f"label_{name}")
        )
        d = d.join(x, on="protein_id", how="left")
        schemes.append(name)
    return d.select(*PART, *(f"label_{s}" for s in schemes)), schemes


def label_names(d: pl.DataFrame, scheme: str) -> pl.DataFrame:
    """pfam_accession, label_<scheme>, number: each family's label names, numbered from 1."""
    c = f"label_{scheme}"
    fam = "pfam_accession"
    return (
        d.lazy()
        .filter(pl.col(c).is_not_null())
        .group_by(fam, c)
        .len()
        .sort(fam, "len", c, descending=[False, True, False])
        .filter(pl.int_range(pl.len()).over(fam) < LABELS)
        .sort(fam, c)
        .with_columns(number=pl.int_range(1, pl.len() + 1).over(fam))
        .drop("len")
        .collect()
    )


def write_part(
    d: pl.DataFrame,
    schemes: list[str],
    lengths: dict[int, int],
    collapse: float,
    out: Path,
) -> None:
    """Part rows -> out/rows.bin, families.tsv and labels.<scheme>.tsv, through bundle-build,
    family by family."""
    unknown = set(d["pfam_accession"].unique()) - set(lengths)
    if unknown:
        sys.exit(f"{len(unknown)} families are not in the models, PF{min(unknown):05d} for one")
    members = d["cluster_rep"].is_not_null() & (d["cluster_rep"] != d["protein_id"])
    if collapse > 0 and members.any():
        sys.exit("members are only kept uncollapsed: collapse 0")
    cols = [f"l{i}" for i in range(len(schemes))]
    out.mkdir(parents=True, exist_ok=True)
    dropped = {}
    for s, c in zip(schemes, cols, strict=True):
        names = label_names(d, s)
        label = f"label_{s}"
        names.select("pfam_accession", label).write_csv(
            out / f"labels.{s}.tsv", separator="\t", include_header=False, quote_style="never"
        )
        d = d.join(names, on=["pfam_accession", label], how="left").with_columns(
            pl.col("number").cast(pl.Int64).alias(c)
        )
        dropped[s] = d.filter(pl.col(label).is_not_null() & pl.col(c).is_null()).height
        if dropped[s]:
            print(f"warning: {s}: {dropped[s]} rows have labels past their family's {LABELS}")
        d = d.with_columns(pl.col(c).fill_null(0)).drop("number", label)  # 0: unlabelled
    (out / "dropped.json").write_text(json.dumps(dropped))
    d = d.with_columns(cluster=pl.when(members).then(pl.col("cluster_rep")).otherwise(0))
    # a member row only where it differs from the cluster's others: residues, start or labels
    domain = pl.col("residues").str.slice(
        pl.col("left"), pl.col("residues").str.len_bytes() - pl.col("left") - pl.col("right")
    )
    m = (
        d.filter(pl.col("cluster") > 0)
        .sort("pfam_accession", "cluster", "protein_id")
        .with_columns(key=domain)
        .unique(
            ["pfam_accession", "cluster", "key", "hmm_from", *cols],
            keep="first",
            maintain_order=True,
        )
        .drop("key")
    )
    d = pl.concat([d.filter(pl.col("cluster") == 0), m]).sort(
        "pfam_accession", pl.col("cluster") > 0, "cluster", "protein_id", "hmm_from"
    )
    p = subprocess.Popen([LOOKUP, "bundle-build", out, str(collapse)], stdin=subprocess.PIPE)
    assert p.stdin
    try:
        for (acc,), g in d.group_by("pfam_accession", maintain_order=True):
            p.stdin.write(struct.pack("<IIII", acc, lengths[acc], g.height, len(schemes)))
            for pid, hf, cg, left, right, res, cl, *lab in g.select(
                "protein_id", "hmm_from", "cigar", "left", "right", "residues", "cluster", *cols
            ).iter_rows():
                p.stdin.write(record(pid, hf, left, right, cg, res, tuple(lab), cl))
        p.stdin.close()
    except BrokenPipeError:
        pass
    if p.wait():
        sys.exit("bundle-build failed")


def finish(a: argparse.Namespace, out: Path, parts: list[Path]) -> None:
    """Parts -> one bundle in out: rows.bin and families.tsv joined (offsets shifted), labels, the
    models, kfpfam's files and the manifest."""
    # a part's schemes are in the order its rows have them
    drops = [json.loads((part / "dropped.json").read_text()) for part in parts]
    schemes = list(drops[0])
    for part, x in zip(parts, drops, strict=True):
        if list(x) != schemes:
            sys.exit(f"{part} has labels {list(x)}, and {parts[0]} {schemes}")
    dropped = {s: sum(x[s] for x in drops) for s in schemes}
    if parts == [out]:
        (out / "dropped.json").unlink()
    else:
        seen: set[int] = set()
        with open(out / "rows.bin", "wb") as rows, open(out / "families.tsv", "w") as tsv:
            at = 0
            for part in parts:
                for line in (part / "families.tsv").read_text().splitlines():
                    c = line.split("\t")
                    if int(c[0]) in seen:
                        sys.exit(f"PF{int(c[0]):05d} is in two parts")
                    seen.add(int(c[0]))
                    c[4] = str(int(c[4]) + at)
                    tsv.write("\t".join(c) + "\n")
                with open(part / "rows.bin", "rb") as f:
                    shutil.copyfileobj(f, rows, 1 << 24)
                at = rows.tell()
        for s in schemes:
            with open(out / f"labels.{s}.tsv", "wb") as f:
                for part in parts:
                    f.write((part / f"labels.{s}.tsv").read_bytes())
    place(a.hmm, out / "hmm/Pfam-A.hmm")
    if a.kfpfam_index:
        place(a.kfpfam_index, out / "kfpfam/index.tidx")
    if a.kfpfam_prep:
        for f in sorted(a.kfpfam_prep.rglob("*")):
            if f.is_file():
                place(f, out / "kfpfam/prep" / f.relative_to(a.kfpfam_prep))
    fams = pl.read_csv(out / "families.tsv", separator="\t", has_header=False)
    files = {
        str(f.relative_to(out)): {"bytes": f.stat().st_size, "sha256": sha(f)}
        for f in sorted(out.rglob("*"))
        if f.is_file()
    }
    prep = out / "kfpfam/prep/hmm.sha256"  # written by kfpfam_setup.sh
    if prep.exists() and prep.read_text().split()[0] != files["hmm/Pfam-A.hmm"]["sha256"]:
        sys.exit(f"{a.kfpfam_prep} was built from other models than {a.hmm}")
    manifest = {
        "format": FORMAT,
        "pfam": a.pfam,
        "mgnify": a.mgnify,
        "flank": FLANK,
        "collapse": a.collapse,
        "schemes": schemes,
        "rows_label_dropped": dropped,
        "families": fams.height,
        "rows": int(fams["column_3"].sum()),
        "rows_before_collapse": int(fams["column_4"].sum()),
        "member_rows": int(fams["column_7"].sum()),
        "member_rows_unreached": int(fams["column_8"].sum()),  # their representative has no row
        "files": files,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    b = files["rows.bin"]["bytes"]
    n = manifest["rows"] + manifest["member_rows"]
    print(
        f"{manifest['rows']} rows of {manifest['rows_before_collapse']} in {fams.height} families, "
        f"and {manifest['member_rows']} member rows "
        f"({manifest['member_rows_unreached']} unreached), "
        f"{b / max(n, 1):.1f} bytes a row, "
        f"{sum(f['bytes'] for f in files.values()) / 1e9:.2f} GB in all"
    )


def empty(out: Path) -> None:
    if out.exists() and any(out.iterdir()):
        sys.exit(f"{out} is not empty")
    out.mkdir(parents=True, exist_ok=True)


def build(a: argparse.Namespace) -> None:
    if a.clusters and a.collapse > 0:
        sys.exit("--clusters keeps members, which collapsing would merge away: add --collapse 0")
    empty(a.out)
    lengths = {k: v[0] for k, v in models_of(a.hmm).items()}
    d, schemes = rows_of(a, lengths)
    write_part(d, schemes, lengths, a.collapse, a.out)
    finish(a, a.out, [a.out])


def part_schemes(rows: list[Path]) -> list[str]:
    return [
        c.removeprefix("label_") for c in pq.read_schema(rows[0]).names if c.startswith("label_")
    ]


def build_part(a: argparse.Namespace) -> None:
    """Part rows (lookup-index's SPLIT) -> one part, its families whole."""
    empty(a.out)
    lengths = {k: v[0] for k, v in models_of(a.hmm).items()}
    schemes = part_schemes(a.rows)
    d = pl.read_parquet(a.rows, columns=[*PART, *(f"label_{s}" for s in schemes)])
    write_part(d, schemes, lengths, a.collapse, a.out)


def assemble(a: argparse.Namespace) -> None:
    empty(a.out)
    finish(a, a.out, a.parts)


def manifest_of(d: Path) -> dict:
    m = json.loads((d / "manifest.json").read_text())
    if m["format"] != FORMAT:
        sys.exit(f"{d} is format {m['format']}, and this reads {FORMAT}")
    for name, f in m["files"].items():
        p = d / name
        if not p.is_file() or p.stat().st_size != f["bytes"]:
            sys.exit(f"{p} is missing, or not {f['bytes']} bytes")
    return m


def verify(a: argparse.Namespace) -> None:
    m = manifest_of(a.bundle)
    bad = [n for n, f in m["files"].items() if sha(a.bundle / n) != f["sha256"]]
    if bad:
        sys.exit(f"changed since it was built: {', '.join(bad)}")
    print(
        f"{len(m['files'])} files as built: Pfam {m['pfam']}, MGnify {m['mgnify']}, {m['rows']} "
        "rows"
    )


def subset(a: argparse.Namespace) -> None:
    """Some families of a bundle as a bundle of their own: their blocks of rows.bin as they are,
    families.tsv's offsets shifted, their labels and models. Queries of those families give the
    same calls as on the whole bundle; kfpfam's files are left out."""
    m = manifest_of(a.bundle)
    keep = {int(x.removeprefix("PF")) for x in a.families.read_text().split()}
    empty(a.out)
    lines = [x.split("\t") for x in (a.bundle / "families.tsv").read_text().splitlines()]
    got = [c for c in lines if int(c[0]) in keep]
    with (
        open(a.bundle / "rows.bin", "rb") as src,
        open(a.out / "rows.bin", "wb") as dst,
        open(a.out / "families.tsv", "w") as tsv,
    ):
        for c in got:
            src.seek(int(c[4]))
            c[4], n = str(dst.tell()), int(c[5])
            while n:
                b = src.read(min(n, 1 << 24))
                if not b:
                    sys.exit(f"{a.bundle}/rows.bin is shorter than families.tsv says")
                dst.write(b)
                n -= len(b)
            tsv.write("\t".join(c) + "\n")
    for s in m["schemes"]:
        with open(a.bundle / f"labels.{s}.tsv") as f, open(a.out / f"labels.{s}.tsv", "w") as o:
            o.writelines(x for x in f if int(x.split("\t", 1)[0]) in keep)
    (a.out / "hmm").mkdir()
    with open(a.bundle / "hmm/Pfam-A.hmm") as f, open(a.out / "hmm/Pfam-A.hmm", "w") as o:
        rec, acc = [], None
        for line in f:
            rec.append(line)
            if line.startswith("ACC"):
                acc = int(line.split()[1][2:].partition(".")[0])
            elif line.startswith("//"):
                if acc in keep:
                    o.writelines(rec)
                rec, acc = [], None
    col = lambda i: sum(int(c[i]) for c in got)  # noqa: E731
    files = {
        str(f.relative_to(a.out)): {"bytes": f.stat().st_size, "sha256": sha(f)}
        for f in sorted(a.out.rglob("*"))
        if f.is_file()
    }
    m |= {
        "families": len(got),
        "rows": col(2),
        "rows_before_collapse": col(3),
        "member_rows": col(6),
        "member_rows_unreached": col(7),
        "files": files,
        "subset_of": {"bundle": str(a.bundle.resolve()), "families": len(lines)},
    }
    (a.out / "manifest.json").write_text(json.dumps(m, indent=1))
    print(
        f"{len(got)} of {len(keep)} families asked for ({len(keep) - len(got)} have no rows), "
        f"{files['rows.bin']['bytes'] / 1e9:.2f} GB of rows"
    )


def profile(a: argparse.Namespace) -> None:
    m = manifest_of(a.bundle)
    if a.hmm and sha(a.hmm) != m["files"]["hmm/Pfam-A.hmm"]["sha256"]:
        sys.exit(f"{a.hmm} is not the bundle's Pfam (release {m['pfam']}): columns would not agree")
    models = models_of(a.bundle / "hmm/Pfam-A.hmm")
    lengths = {k: v[0] for k, v in models.items()}
    parts = []
    for p in a.parquet:
        have = pq.read_schema(p).names
        x = pl.read_parquet(
            p,
            columns=[
                "read",
                "pfam",
                "hmm_from",
                "cigar",
                "residues",
                *({"pfam_version", "above_ga"} & set(have)),
            ],
        )
        x = x.with_columns(acc=pl.col("pfam").str.slice(2, 5).cast(pl.UInt32))
        unknown = set(x["acc"].unique()) - set(models)
        if unknown:
            sys.exit(
                f"{len(unknown)} of {p}'s families are not in the bundle's Pfam {m['pfam']}, "
                f"PF{min(unknown):05d} for one"
            )
        if "pfam_version" in have:
            got = x.select("acc", "pfam_version").unique()
            bad = [(f, v) for f, v in got.iter_rows() if models[f][1] != v]
            if bad:
                f, v = min(bad)
                sys.exit(
                    f"{p}: {len(bad)} of {got.height} families are other versions than the "
                    f"bundle's Pfam {m['pfam']}, PF{f:05d}.{v} for one, {models[f][1]} here"
                )
        elif not a.hmm:
            print(
                f"warning: {p} does not say which models it was aligned to; pass --hmm to check "
                "them",
                file=sys.stderr,
            )
        if a.ga_only and "above_ga" in have:
            x = x.filter("above_ga")
        parts.append(x.select("read", "pfam", "hmm_from", "cigar", "residues", "acc"))
    d = pl.concat(parts).sort("acc", maintain_order=True).with_row_index("qid")
    part, nparts = map(int, a.part.split("/"))
    if not 1 <= part <= nparts:
        sys.exit(f"--part {a.part}: I/N with 1 <= I <= N")
    if nparts > 1:
        d = d.filter(pl.col("acc").is_in(part_families(d["acc"], part, nparts)))
    tmp = Path(f"{a.out}.queries.bin")
    with open(tmp, "wb") as f:
        for (acc,), g in d.group_by("acc", maintain_order=True):
            f.write(struct.pack("<IIII", acc, lengths[acc], g.height, 0))
            for qid, hf, cg, seq in g.select("qid", "hmm_from", "cigar", "residues").iter_rows():
                f.write(record(qid, hf, 0, 0, cg, seq))
    calls = Path(f"{a.out}.calls.tsv")
    r = subprocess.run(
        [LOOKUP, "bundle-query", a.bundle, tmp, calls, str(a.k), str(a.second), str(a.margin)],
        env={**os.environ, "THREADS": str(a.threads)},
    )
    if r.returncode:
        sys.exit("bundle-query failed")
    names = ["qid", "score", "self", "ties", "acc", *m["schemes"]]
    c = pl.read_csv(
        calls,
        separator="\t",
        has_header=False,
        schema={**dict.fromkeys(names, pl.Int64), "share": pl.Float64, "cands": pl.String},
        raise_if_empty=False,  # a sample with no alignment
    )
    tmp.unlink()
    calls.unlink()
    write_classes(Path(f"{calls}.classes"), f"{a.out}.classes.parquet")
    c = c.with_columns(
        qid=pl.col("qid").cast(pl.UInt32), similarity=pl.col("score") / pl.col("self").clip(1)
    )
    x = d.select("qid", "read", "pfam").join(c, on="qid", how="left")
    x = x.with_columns(fam=pl.col("pfam").str.slice(2, 5).cast(pl.Int64))
    for s in m["schemes"]:
        names = pl.read_csv(
            a.bundle / f"labels.{s}.tsv",
            separator="\t",
            has_header=False,
            quote_char=None,
            raise_if_empty=False,
            schema={"fam": pl.Int64, "name": pl.String},
        ).with_columns(pl.int_range(1, pl.len() + 1).over("fam").alias(s))
        x = (
            x.join(names, on=["fam", s], how="left", maintain_order="left")
            .with_columns(pl.col("name").alias(s))
            .drop("name")
        )
    x = x.drop("fam")
    x = x.with_columns(
        protein=pl.when(pl.col("acc") > 0).then(mgyp(pl.col("acc"))),
        # the tie broken by abundance (bundle-query's EM over the family's reads), and the read's
        # candidates: the named, then the best supported (bundle.rs resolve)
        proteins=pl.when(pl.col("acc") > 0).then(
            pl.col("cands").str.split(",").list.eval(mgyp(pl.element().cast(pl.Int64)))
        ),
    ).drop("acc", "cands")
    if nparts > 1:  # merge writes the rest, from every part: a read's best call may be in another
        x.write_parquet(f"{a.out}.reads.parquet")
        print(f"part {a.part}: {x.height} alignments in {d['acc'].n_unique()} families")
        return
    summarise(x, m, a.out, a.floor)


def part_families(acc: pl.Series, part: int, nparts: int) -> list[int]:
    """The families of part `part` (1-based) of `nparts`: runs of families in accession order
    holding about equal shares of the alignments, so that each part reads only its own families'
    blocks of the bundle."""
    n = acc.value_counts().sort("acc")
    before = n["count"].cum_sum() - n["count"]
    which = before * nparts // max(int(n["count"].sum()), 1) + 1
    return n.filter(which == part)["acc"].to_list()


def mgyp(e: pl.Expr) -> pl.Expr:
    return pl.format("MGYP{}", e.cast(pl.String).str.zfill(12))


def write_classes(src: Path, out: str) -> None:
    """bundle-query's OUT.classes (proteins no read tells apart, of which reads list the first) as
    PREFIX.classes.parquet: protein, equivalents. The first goes to the reference; all are
    reported."""
    if not src.exists():  # a bundle-query that predates them
        return
    c = pl.read_csv(
        src,
        separator="\t",
        has_header=False,
        schema={"protein": pl.Int64, "equivalents": pl.String},
        raise_if_empty=False,
    )
    c.select(
        mgyp(pl.col("protein")).alias("protein"),
        pl.col("equivalents").str.split(",").list.eval(mgyp(pl.element().cast(pl.Int64))),
    ).write_parquet(out)
    src.unlink()


def merge(a: argparse.Namespace) -> None:
    """The parts of a profile (profile --part I/N, each its own PREFIX) into the profile one run
    would write."""
    m = manifest_of(a.bundle)
    out = f"{a.out}.reads.parquet"
    # A part is a run of families and qid numbers the sample's alignments in family order, so each
    # part holds one run of qids: sorted one at a time and written in that order, they are the whole
    # sample sorted, and only one part is ever in memory
    first = {p: pl.scan_parquet(p).select(pl.col("qid").min()).collect().item() for p in a.parts}
    schema = pl.concat(
        [pl.scan_parquet(p).head(0).collect() for p in a.parts], how="vertical_relaxed"
    ).schema
    n = 0
    with pq.ParquetWriter(
        out, pl.DataFrame(schema=schema).to_arrow().schema, compression="zstd"
    ) as w:
        for p in sorted((p for p in a.parts if first[p] is not None), key=first.get):
            x = pl.read_parquet(p).select(list(schema)).cast(schema).sort("qid")
            q = x["qid"]
            if q[0] != n or q[-1] != n + x.height - 1 or q.n_unique() != x.height:
                sys.exit(
                    f"{len(a.parts)} parts do not hold the whole sample's alignments once each "
                    f"({p} starts at {q[0]}, not {n}): a part is missing or twice"
                )
            w.write_table(x.to_arrow())
            n += x.height
            del x, q
    cl = [Path(str(p).replace(".reads.parquet", ".classes.parquet")) for p in a.parts]
    if all(p.exists() for p in cl):
        pl.concat([pl.read_parquet(p) for p in cl]).write_parquet(f"{a.out}.classes.parquet")
    report(out, m, a.out, a.floor)


def reference_ids(reads: Path, floor: float) -> pl.Series:
    """A sample's mapping reference (kap map's default): every candidate of a read called at or over
    the floor, and every protein in a group with one (PREFIX.classes.parquet beside the reads), as
    ints."""
    cands = (
        pl.scan_parquet(reads)
        .filter(pl.col("proteins").is_not_null() & (pl.col("similarity") >= floor))
        .select(pl.col("proteins").explode(empty_as_null=True))
        .drop_nulls()
        .unique()
        .select(p=pl.col("proteins").str.slice(4).cast(pl.Int64))
        .collect()
    )
    classes = Path(str(reads).removesuffix(".reads.parquet") + ".classes.parquet")
    if not classes.exists():
        return cands["p"]
    eq = (
        pl.read_parquet(classes)
        .explode("equivalents", empty_as_null=True)
        .drop_nulls()
        .select(
            p=pl.col("protein").str.slice(4).cast(pl.Int64),
            e=pl.col("equivalents").str.slice(4).cast(pl.Int64),
        )
        .join(cands, on="p", how="semi")
    )
    return pl.concat([cands["p"], eq["e"]]).unique()


def reference(a: argparse.Namespace) -> None:
    """Each sample's mapping reference, OUT/<sample>.faa, from one scan of the release's
    mgy_protein_sequences.parquet (its ids are spread over every row group, so one scan serves every
    sample); OUT/<sample>.json: proteins wanted, written, residues, dropped: left out for a
    sequence with a NUL or without a residue letter, and missing: not in the release, which fails
    the step."""
    ids = {
        p.name.removesuffix(".reads.parquet").removesuffix("_pfam_lookup"): reference_ids(
            p, a.floor
        )
        for p in a.reads
    }
    a.out_dir.mkdir(parents=True, exist_ok=True)
    wanted = pl.DataFrame({"protein_id": pl.concat(list(ids.values())).unique()})
    cache = a.out_dir / "sequences.parquet"
    src = (
        a.release
        if a.release.endswith(".parquet")
        else f"{a.release}/mgy_protein_sequences.parquet"
    )
    scan_release(src, wanted["protein_id"], cache)
    seqs = pl.read_parquet(cache)
    missing = 0
    for name, s in ids.items():
        x = seqs.join(pl.DataFrame({"protein_id": s}), on="protein_id").sort("protein_id")
        # the release holds some proteins whose sequence is NUL bytes (92 of 2026_07's in one
        # sample's reference) or empty, which DIAMOND refuses: left out (with any null), and counted
        q = pl.col("sequence")
        bad = (
            q.is_null() | q.str.contains("\x00", literal=True) | ~q.str.contains("[A-Za-z]")
        ).fill_null(True)
        dropped, x = x.filter(bad), x.filter(~bad)
        with open(a.out_dir / f"{name}.faa", "w") as f:
            for pid, seq in x.iter_rows():
                f.write(f">{pid}\n{seq}\n")
        info = {
            "proteins": s.len(),
            "written": x.height,
            "residues": int(x["sequence"].str.len_bytes().sum()),
            "dropped": dropped.height,
            "missing": s.n_unique() - x.height - dropped.height,
        }
        (a.out_dir / f"{name}.json").write_text(json.dumps(info) + "\n")
        print(name, json.dumps(info), flush=True)
        missing += info["missing"]
    cache.unlink()
    if missing > 0:
        sys.exit(f"reference: {missing} wanted proteins not found in {src}")


def scan_release(src: str, wanted: pl.Series, out: Path) -> None:
    """OUT: the rows of SRC (a Parquet file, or a directory of them) whose protein_id is in WANTED,
    read a row group at a time with pyarrow: ids first, then sequences only for a group with a
    match. ponytail: one row group at a time; a thread pool over groups if this is slow.
    polars' streaming semi-join over the release's 5.7 G rows (scan_parquet ... sink_parquet) lost
    most of some samples' proteins, differently from run to run (pfam-arms 2026-12-07 and -11:
    freshwater 1.04 M then 1 of 12.3 M, marine 3.83 M then 0.69 M), silently."""
    import pyarrow as pa
    import pyarrow.compute as pc

    files = sorted(Path(src).rglob("*.parquet")) if Path(src).is_dir() else [Path(src)]
    keys = pa.array(wanted.unique().to_numpy())
    w = None
    for path in files:
        f = pq.ParquetFile(path)
        for g in range(f.num_row_groups):
            ids = f.read_row_group(g, columns=["protein_id"]).column(0)
            mask = pc.is_in(ids, value_set=keys.cast(ids.type))
            if not pc.any(mask).as_py():
                continue
            t = f.read_row_group(g, columns=["protein_id", "sequence"]).filter(mask)
            if w is None:
                w = pq.ParquetWriter(out, t.schema)
            w.write_table(t)
    if w is None:
        pl.DataFrame(schema={"protein_id": pl.Int64, "sequence": pl.String}).write_parquet(out)
    else:
        w.close()


# kap map's gather (gather): a btop pair (read, protein) with a stop of the read facing X, or a
# frameshift, makes a line unclean (zymo_lookup.clean); lines read MAP_CHUNK at a time
UNCLEAN = r"[/\\]|^(?:..)*\*X"
MAP_CHUNK = 5_000_000
# pair_units joins about this many lines at a time, dense() indexes this many lines at a time
JOIN_LINES = 1 << 26
DENSE_LINES = 1 << 26


def dense(ids):
    """np.unique(ids, return_inverse=True), the inverse as int32, a slice at a time: the uniques
    of the slices' uniques, then each slice by np.searchsorted: 12 bytes a line over ids at the
    peak against np.unique's 41."""
    step = range(0, ids.size, DENSE_LINES)
    uniq = np.unique(np.concatenate([np.unique(ids[i : i + DENSE_LINES]) for i in step] or [ids]))
    inv = np.empty(ids.size, np.int32)
    for i in step:
        inv[i : i + DENSE_LINES] = np.searchsorted(uniq, ids[i : i + DENSE_LINES])
    return uniq, inv


def map_chunks(path: Path) -> Iterator[bytes]:
    """A map file's lines, MAP_CHUNK at a time, cut between two queries, never inside one."""
    with subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE) as z:
        assert z.stdout is not None
        carry: list[bytes] = []
        while more := list(itertools.islice(z.stdout, MAP_CHUNK)):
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


def map_lines(paths: list[Path], positions: bool = False):
    """Every clean line of a sample's map files (mate 1, then 2), each mate's best per protein:
    m (the mate, int32), protein (int64) and gap (bits under the mate's best, float32), and the
    mates (m, read, mate). A mate is a query of one file: DIAMOND writes a query's lines together,
    so mates are numbered by runs of the query as the file streams. About 16 bytes a line, and 24
    at the peak (a column's chunks and the column; the chunks' polars buffers included, which
    tracemalloc does not see) beside a fixed 1.4 GB or so for a chunk's text. With positions,
    also each kept line's first and last protein residue (sstart, send: int32, the best line's
    where a mate has several) and its read start signed by strand (qnt: qstart, negative on a
    reverse frame; int32)."""
    ms, ps, gs, names, ss, se, qs = [], [], [], [], [], [], []
    cols, names_in = [0, 1, 2, 8], ["q", "protein", "bits", "btop"]
    if positions:
        cols = [0, 1, 2, 3, 5, 6, 7, 8]
        names_in = ["q", "protein", "bits", "qstart", "sstart", "send", "qframe", "btop"]
    nm = 0
    for mate, path in enumerate(paths, 1):
        for buf in map_chunks(path):
            d = pl.read_csv(
                buf,
                separator="\t",
                has_header=False,
                columns=cols,
                new_columns=names_in,
                schema_overrides={"q": pl.String, "protein": pl.Int64, "bits": pl.Float32},
                infer_schema=False,
                quote_char=None,
            )
            d = (
                d.filter(~pl.col("btop").str.replace_all(r"\d+", "").str.contains(UNCLEAN))
                .with_columns(m=(pl.col("q") != pl.col("q").shift()).fill_null(True).cum_sum())
                .with_columns(
                    qnt=pl.col("qstart").cast(pl.Int32) * pl.col("qframe").cast(pl.Int32).sign()
                    if positions
                    else pl.lit(0)
                )
                .group_by("m", "q", "protein")
                .agg(
                    pl.col("bits").cast(pl.Float32).max(),
                    *(
                        [
                            pl.col(c).sort_by("bits").last().cast(pl.Int32)
                            for c in ("sstart", "send", "qnt")
                        ]
                        if positions
                        else []
                    ),
                )
                .with_columns(
                    m=(pl.col("m").cast(pl.Int64) - 1 + nm).cast(pl.Int32),
                    gap=pl.col("bits") - pl.col("bits").max().over("m"),
                )
            )
            if not d.height:
                continue
            names.append(
                d.group_by("m")
                .agg(read=pl.col("q").first())
                .with_columns(mate=pl.lit(mate, pl.Int8))
            )
            ms.append(d["m"].to_numpy())
            ps.append(d["protein"].to_numpy())
            gs.append(d["gap"].to_numpy())
            if positions:
                ss.append(d["sstart"].to_numpy())
                se.append(d["send"].to_numpy())
                qs.append(d["qnt"].to_numpy())
            nm = int(d["m"].max()) + 1
    if not ms:
        z = np.zeros(0, np.int32)
        out = (
            z,
            z.astype(np.int64),
            z.astype(np.float32),
            pl.DataFrame(schema={"m": pl.Int32, "read": pl.String, "mate": pl.Int8}),
        )
        return (*out, z, z, z) if positions else out

    def cat(xs):  # one column at a time, its chunks freed as it is made: not two copies of all
        x = np.concatenate(xs)
        xs.clear()
        return x

    out = cat(ms), cat(ps), cat(gs), pl.concat(names).sort("m")
    if not positions:
        return out
    return *out, cat(ss), cat(se), cat(qs)


def map_em(m, p, like, prior, nm: int, marks: list[int]):
    """P(protein | mate) ~ pi * like, pi re-estimated over every mate. At each iteration count in
    marks: (count, pi over proteins (in mates), each line's posterior w (float32, in place of a
    float64 copy a line), the log-likelihood, the iterations run), with prior pseudo-mates added at
    every step. Stops when pi moves under a thousandth of a mate (float32 posteriors summed over
    millions of mates are not finer); the marks past it get that answer. w is one array, rewritten:
    use it before the next."""
    pi = np.full(prior.size, nm / max(prior.size, 1)) + prior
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


def pair_of(q: pl.Expr) -> pl.Expr:
    """A mate's pair: its read name less a /1, /2, _1 or _2 ending."""
    return q.str.replace(r"(?:/[12]|_[12])$", "")


def pair_units(m, p, gap, names, nprot: int):
    """gather's units over map_lines' lines (m, p: a protein index under nprot, gap; names): a pair
    whose two mates have clean lines on a protein in common is one unit over those proteins,
    g = gap1 + gap2 (to the pair's best); every other mate is a unit of its own (g = its gap).
    Per unit line: uid (int32), up (protein index), g, g1 and g2 (mate 1's and mate 2's own gap;
    a lone mate's in g1, g2 NaN); per mate (names' order), mate_unit; per unit, paired. Joined with
    np.intersect1d over pair * nprot + protein keys, a block of pairs (about JOIN_LINES lines) at
    a time: a block's keys sort ahead of the next block's, so the answer is the whole join's,
    at a fraction of its peak: 24 bytes a line in blocks of a 25th against 72 whole, map_lines'
    arrays included (51 M synthetic lines, 2026-12-14), and a line's index int32 where it fits.
    Each block scans every line's pair once."""
    pcm = names.select(pair_of(pl.col("read")).rank("dense").cast(pl.Int64) - 1).to_series()
    pcm, mate = pcm.to_numpy(), names["mate"].to_numpy()
    npairs, nm = (int(pcm.max()) + 1 if pcm.size else 0), pcm.size
    n1 = int(np.searchsorted(mate[m] != 1, True))  # map_lines: mate 1's lines, then mate 2's
    assert (mate[m[n1:]] != 1).all(), "mate 1's lines must come first"
    cm = pcm.astype(np.int32)[m]  # each line's pair
    a, b = [], []
    ix = np.int32 if m.size < 2**31 else np.int64  # a line's index
    step = max(1, npairs * JOIN_LINES // max(m.size, 1))
    for lo in range(0, npairs, step):
        i1 = np.flatnonzero((cm[:n1] >= lo) & (cm[:n1] < lo + step))
        i2 = np.flatnonzero((cm[n1:] >= lo) & (cm[n1:] < lo + step)) + n1
        k1 = cm[i1].astype(np.int64) * nprot + p[i1]
        k2 = cm[i2].astype(np.int64) * nprot + p[i2]
        _, x, y = np.intersect1d(k1, k2, return_indices=True)
        a.append(i1[x].astype(ix))
        b.append(i2[y].astype(ix))
    a = np.concatenate(a) if a else np.zeros(0, ix)
    b = np.concatenate(b) if b else np.zeros(0, ix)
    pc = cm[a]
    g = gap[a] + gap[b]
    top = np.full(npairs, -np.inf, np.float32)
    np.maximum.at(top, pc, g)
    g -= top[pc]
    joined = np.zeros(npairs, bool)
    joined[pc] = True
    s = np.flatnonzero(~joined[cm]).astype(ix)
    del cm
    owner = np.where(joined[pcm], pcm, npairs + np.arange(nm))  # each mate's unit, uncompressed
    used = np.zeros(npairs + nm, bool)
    used[owner] = True
    code = (np.cumsum(used) - 1).astype(np.int32)
    uid = np.concatenate([code[pc], code[npairs + m[s].astype(np.int64)]])
    return (
        uid,
        np.concatenate([p[a], p[s]]),
        np.concatenate([g, gap[s]]),
        np.concatenate([gap[a], gap[s]]),
        np.concatenate([gap[b], np.full(s.size, np.nan, np.float32)]),
        code[owner],
        np.flatnonzero(used) < npairs,
    )


def gather(a: argparse.Namespace) -> None:
    """kap map's gather: an EM over the sample's every clean map line, a pair's two mates as one
    unit over the proteins both have lines on (pair_units()), P(protein | unit) ~ pi * 2^(scale *
    g), each unit to one protein and both its mates with it. PREFIX.proteins.tsv (protein, mates:
    the EM's expected mates on it; calls: mates called to it), PREFIX.calls.parquet (read, mate,
    protein, share: its unit's posterior, gap: the mate's bits under its best line) and
    PREFIX.summary.json. The protein the unit's posterior is highest on, then its best g, then the
    lower id. On the Zymo mocks' genome-expected bench (zymo_expect.py, 4 runs, 2026-12-09) the
    mate-by-mate EM at scale 0.25 and 400 iterations was 73-96% right, against 64-96% for the
    lookup's counts within 4 bits (1000 iterations gained under 0.1 point more); pairs as units
    took ERR2984773 from 81.8% to 82.5% (kfp-ablations/pileup-slice, 2026-12-10)."""
    m, protein, gap, names = map_lines(a.map)
    uniq, p = dense(protein)
    del protein
    nm = names.height
    info = {"mates": nm, "lines": int(m.size), "proteins": int(uniq.size)}
    uid, up, g, g1, g2, mate_unit, paired = pair_units(m, p, gap, names, uniq.size)
    del m, p, gap
    nu = paired.size
    info |= {"units": nu, "pair_units": int(paired.sum())}
    if nu:
        like = np.exp2(np.float32(a.scale) * g)
        _, _, w, ll, it = next(map_em(uid, up, like, np.zeros(uniq.size), nu, [a.iters]))
        info |= {"iterations": it, "loglik": ll}
        del like
        size = np.bincount(mate_unit, minlength=nu).astype(np.float32)
        mates = np.bincount(up, w * size[uid], minlength=uniq.size)
        best = np.zeros(nu, np.float32)
        np.maximum.at(best, uid, w)
        c = np.flatnonzero(w == best[uid])  # each unit's top lines (several where tied)
        pick = (
            pl.DataFrame(
                {"u": uid[c], "protein": uniq[up[c]], "share": w[c], "g": g[c], "g1": g1[c]}
                | {"g2": g2[c]}
            )
            .sort(["u", "g", "protein"], descending=[False, True, False])
            .unique("u", keep="first", maintain_order=True)
        )
        pick = pick.with_columns(paired=pl.Series(paired[pick["u"].to_numpy()]))
        del uid, up, g, g1, g2, w
        calls = (
            names.with_columns(u=pl.Series(mate_unit))
            .join(pick, on="u", how="left", maintain_order="left")
            .with_columns(
                gap=pl.when(pl.col("paired") & (pl.col("mate") != 1))
                .then(pl.col("g2"))
                .otherwise(pl.col("g1"))
            )
        )
        n = calls.group_by("protein").len("calls")
    else:
        mates = np.zeros(0)
        calls = names.with_columns(
            protein=pl.lit(None, pl.Int64),
            share=pl.lit(None, pl.Float32),
            gap=pl.lit(None, pl.Float32),
        )
        n = pl.DataFrame(schema={"protein": pl.Int64, "calls": pl.UInt32})
    calls.select("read", "mate", "protein", "share", "gap").write_parquet(f"{a.out}.calls.parquet")
    (
        pl.DataFrame({"protein": uniq, "mates": mates})
        .join(n, on="protein", how="left")
        .with_columns(pl.col("calls").fill_null(0))
        .filter(pl.col("mates") >= 0.5 / max(nm, 1))
        .sort(["mates", "protein"], descending=[True, False])
        .write_csv(f"{a.out}.proteins.tsv", separator="\t", float_precision=3)
    )
    info |= {"scale": a.scale, "max_iterations": a.iters}
    Path(f"{a.out}.summary.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info))


def summarise(x: pl.DataFrame, m: dict, out: str, floor: float) -> None:
    """PREFIX.reads.parquet (every alignment's call), PREFIX.<scheme>.tsv, PREFIX.summary.json."""
    x.write_parquet(f"{out}.reads.parquet")
    report(f"{out}.reads.parquet", m, out, floor)


def report(reads: str, m: dict, out: str, floor: float) -> None:
    """PREFIX.<scheme>.tsv and PREFIX.summary.json from PREFIX.reads.parquet, reading only the
    columns they use."""
    x = pl.scan_parquet(reads)
    has_proteins = "proteins" in x.collect_schema().names()
    alignments, indexed, reads_n = (
        x.select(pl.len(), pl.col("score").is_not_null().sum(), pl.col("read").n_unique())
        .collect(engine="streaming")
        .row(0)
    )
    best = (
        x.filter(pl.col("similarity") >= floor)
        .select(
            "read",
            "score",
            "qid",
            "similarity",
            *m["schemes"],
            *([pl.col("proteins").list.len().alias("n_proteins")] if has_proteins else []),
        )
        .sort("score", "qid", descending=[True, False])
        .unique("read", keep="first", maintain_order=True)
        .collect(engine="streaming")
    )
    summary = {
        "alignments": alignments,
        "alignments_in_families_indexed": int(indexed),
        "reads": reads_n,
        "reads_called": best.height,
        "reads_under_floor": reads_n - best.height,
        # called reads whose tie the EM could not break: several proteins listed
        "reads_ambiguous": int((best["n_proteins"] > 1).sum()) if has_proteins else None,
        "floor": floor,
        "pfam": m["pfam"],
        "mgnify": m["mgnify"],
        "labelled_reads": {},
    }
    for s in m["schemes"]:
        t = best.filter(pl.col(s).is_not_null())
        summary["labelled_reads"][s] = t.height
        t = (
            t.group_by(pl.col(s).alias("label"))
            .agg(reads=pl.len(), similarity=pl.col("similarity").mean().round(4))
            .sort(["reads", "label"], descending=[True, False])
        )
        t.write_csv(f"{out}.{s}.tsv", separator="\t")
    Path(f"{out}.summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary))


def main() -> None:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = p.add_subparsers(required=True)
    b = sub.add_parser("build")
    b.set_defaults(run=build)
    for x in ("hits", "seqs", "hmm", "out"):
        b.add_argument(f"--{x}", type=Path, required=True)
    b.add_argument("--label", action="append", default=[], metavar="SCHEME=TSV")
    b.add_argument("--collapse", type=float, default=0.7, help="0 keeps every row")
    b.add_argument("--clusters", type=Path, help="protein_id, cluster_rep: index members too")
    b.add_argument("--kfpfam-index", type=Path)
    b.add_argument("--kfpfam-prep", type=Path)
    b.add_argument("--mgnify", default="")
    b.add_argument("--pfam", default="")
    bp = sub.add_parser("build-part")
    bp.set_defaults(run=build_part)
    bp.add_argument("--rows", type=Path, nargs="+", required=True, help="part rows (bundle.PART)")
    bp.add_argument("--hmm", type=Path, required=True)
    bp.add_argument("--out", type=Path, required=True)
    bp.add_argument("--collapse", type=float, default=0.0)
    asm = sub.add_parser("assemble")
    asm.set_defaults(run=assemble)
    asm.add_argument("--parts", type=Path, nargs="+", required=True)
    asm.add_argument("--hmm", type=Path, required=True)
    asm.add_argument("--out", type=Path, required=True)
    asm.add_argument("--collapse", type=float, default=0.0, help="what the parts were built with")
    asm.add_argument("--kfpfam-index", type=Path)
    asm.add_argument("--kfpfam-prep", type=Path)
    asm.add_argument("--mgnify", default="")
    asm.add_argument("--pfam", default="")
    v = sub.add_parser("verify")
    v.set_defaults(run=verify)
    v.add_argument("bundle", type=Path)
    ss = sub.add_parser("subset")
    ss.set_defaults(run=subset)
    ss.add_argument("--bundle", type=Path, required=True)
    ss.add_argument("--families", type=Path, required=True, help="accessions, PF00005 or 5")
    ss.add_argument("--out", type=Path, required=True)
    q = sub.add_parser("profile")
    q.set_defaults(run=profile)
    q.add_argument("--bundle", type=Path, required=True)
    q.add_argument("--parquet", type=Path, nargs="+", required=True)
    q.add_argument("--out", required=True)
    q.add_argument("--floor", type=float, default=0.4)
    q.add_argument(
        "--ga-only",
        action="store_true",
        help="leave out the alignments under the gathering thresholds (pfam_weak_evalue)",
    )
    q.add_argument("--hmm", type=Path, help="the models the Parquets were aligned to, to check")
    q.add_argument("--k", type=int, default=2000, help="rows the scan keeps (REPORT.md)")
    q.add_argument("--second", type=int, default=1000, help="of those, rows to the banded score")
    q.add_argument(
        "--margin",
        type=int,
        default=0,
        help="and of those, only rows within this of the best column score (BLOSUM62); 0 for none. "
        "40 kept every real read's score on the slice, with 6.5x fewer rows (REPORT.md)",
    )
    q.add_argument("--threads", type=int, default=4)
    q.add_argument(
        "--part",
        default="1/1",
        help="I/N: only the I-th of N runs of families of about equal alignments, written as "
        "PREFIX.reads.parquet for merge",
    )
    mg = sub.add_parser("merge")
    mg.set_defaults(run=merge)
    mg.add_argument("--bundle", type=Path, required=True)
    mg.add_argument(
        "--parts", type=Path, nargs="+", required=True, help="the parts' PREFIX.reads.parquet"
    )
    mg.add_argument("--out", required=True)
    mg.add_argument("--floor", type=float, default=0.4)
    rf = sub.add_parser("reference")
    rf.set_defaults(run=reference)
    rf.add_argument("--reads", type=Path, nargs="+", required=True, help="PREFIX.reads.parquet")
    rf.add_argument(
        "--release", required=True, help="dir holding mgy_protein_sequences.parquet, or the file"
    )
    rf.add_argument("--out-dir", type=Path, required=True)
    rf.add_argument("--floor", type=float, default=0.4)
    ga = sub.add_parser("gather")
    ga.set_defaults(run=gather)
    ga.add_argument("--map", type=Path, nargs="+", required=True, help="S_pfam_map.r1.tsv.gz [r2]")
    ga.add_argument("--out", required=True)
    ga.add_argument(
        "--scale", type=float, default=0.25, help="P(protein | mate) ~ pi * 2^(scale * bits)"
    )
    ga.add_argument("--iters", type=int, default=400)
    a = p.parse_args()
    a.run(a)


if __name__ == "__main__":
    main()
