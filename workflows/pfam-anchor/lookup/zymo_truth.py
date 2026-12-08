"""Recall and precision of the lookup on the Zymo mocks against each known gene's closest MGnify
protein (hpc/kfp-ablations/lookup-truth).

  zymo_truth.py domains --faa genes.faa --hmm Pfam-A.hmm --out D.parquet [--threads N]
        the genes' Pfam domains at GA (pyhmmer; the kfpfam image), as the raw-reads pipeline's
        alignments: read (the gene), pfam, pfam_version, hmm_from, cigar, residues, above_ga.
        bundle.py profile on them, with LOOKUP_CAND=0 and K and SECOND far above the reads', gives
        each gene domain's closest MGnify90 proteins, every exact tie kept: the truth.
  zymo_truth.py reads   --reads S_pfam_lookup.reads.parquet --alignments S_pfam_alignments.parquet
                        --out PREFIX
        PREFIX.calls.parquet and PREFIX.reads.faa, each read's best call
  zymo_truth.py score   --calls PREFIX.calls.parquet --read-hits A.tsv --truth T.reads.parquet
                        --name S --out PREFIX [--classes LOOKUP.classes.parquet]
        PREFIX.summary.tsv, PREFIX.domains.parquet
  zymo_truth.py mapscore --calls PREFIX.calls.parquet --read-hits A.tsv --truth T.reads.parquet
                        --maphits Z.maphits.parquet --name S --out PREFIX [--classes ...]
                        [--lookup-reads S_pfam_lookup.reads.parquet]
        PREFIX.map_truth.tsv: kap map held to score's truth, on the reads lookup-zymo sampled (its
        maphits: each mate's best map hit and the hits within TIE bits). A mate's best hit is
        its call and its tied hits its candidates; its family is the read's lookup call's. The
        lookup's own calls on the same reads alongside. mapped: the share of those reads whose
        mate has a hit; read_right(_any) counts mapped mates only, _of_called counts every read.
        With --lookup-reads, also "map mate M, abundance": a mate's call among its tied hits is
        the one the lookup called most in the sample (an equivalent takes its class's count).
        Where maphits has proteins_clean, also "map mate M, clean" (and ", abundance"): the call
        from lines with no frameshift and no read stop facing an X (zymo_lookup.clean); a mate
        with none counts unmapped.
        Where it has proteins_clean_w4, also "map mate M, clean, abundance, 4 bits": that
        tie-break among the clean hits within 4 bits of the best (zymo_lookup.WIDE).
        PREFIX.map_truth_bins.tsv: per method and bin of the domain's similarity to its closest
        protein (SIM_LABELS), counts to pool over runs: called, reads (the map's: mapped),
        right, right_any
  zymo_truth.py check   the self-check

A read's gene: zymo_lookup.read_genes (DIAMOND, >= 95% identity over >= 95% of its residues). A
gene domain is (gene, Pfam family); a read is on it when the read's family is one of the gene's
GA domains.

score:
  recall_N        of gene domains with >= N reads, the share where some read was called to one of
                  the domain's closest proteins (recall_any_N: one of a read's candidates was)
  read_right      of reads on a gene domain, the share called to one of its closest proteins
  precision       of the distinct proteins called in the sample (each read's best call), the share
                  that are some Zymo gene domain's closest protein; _reads weighs them by reads,
                  _gene_reads counts only reads with a Zymo gene; precision_gene: distinct proteins
                  called by reads with a Zymo gene (proteins_gene of them)
  truth_proteins  the distinct closest proteins of gene domains with >= 1 read; truth_called: of
                  those, called for some read of the sample
"""

import argparse
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
COLS = ["read", "pfam", "pfam_version", "hmm_from", "cigar", "residues", "above_ga"]


def cigar(hmm_line: str, target_line: str) -> str:
    """M, I and D against the HMM, as hm-annotate's annotate.py writes them."""
    ops = "".join(
        "I" if h == "." else "D" if t == "-" else "M"
        for h, t in zip(hmm_line, target_line, strict=True)
    )
    return "".join(f"{len(m[0])}{m[1]}" for m in re.finditer(r"(.)\1*", ops))


def text(x) -> str:
    return x.decode() if isinstance(x, bytes) else x


def domains(a: argparse.Namespace) -> None:
    import pyarrow as pa
    import pyarrow.parquet as pq
    import pyhmmer

    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.easel.SequenceFile(a.faa, digital=True, alphabet=alphabet) as f:
        seqs = f.read_block()
    rows = {c: [] for c in COLS}
    with pyhmmer.plan7.HMMFile(a.hmm) as hmms:
        for hits in pyhmmer.hmmsearch(hmms, seqs, cpus=a.threads, bit_cutoffs="gathering"):
            acc, ver = text(hits.query.accession).split(".")
            for h in hits.included:
                for d in h.domains.included:
                    al = d.alignment
                    rows["read"].append(text(h.name))
                    rows["pfam"].append(acc)
                    rows["pfam_version"].append(int(ver))
                    rows["hmm_from"].append(al.hmm_from)
                    rows["cigar"].append(cigar(al.hmm_sequence, al.target_sequence))
                    rows["residues"].append(al.target_sequence.replace("-", "").upper())
                    rows["above_ga"].append(True)
    types = [pa.string(), pa.string(), pa.int16(), pa.int32(), pa.string(), pa.string(), pa.bool_()]
    t = pa.table(
        [pa.array(rows[c], type=ty) for c, ty in zip(COLS, types, strict=True)], names=COLS
    )
    pq.write_table(t, a.out)
    print(f"{t.num_rows} domains on {len(set(rows['read']))} of {len(seqs)} genes", file=sys.stderr)


def reads(a: argparse.Namespace) -> None:
    import polars as pl

    sys.path.insert(0, str(HERE))
    from zymo_lookup import best_calls

    c = best_calls(a.reads, a.floor)
    keep = ["qid", "read", "pfam", "protein", "similarity", "ties"]
    c = c.select(*keep, *(["proteins"] if "proteins" in c.columns else []))
    res = (
        pl.scan_parquet(a.alignments)
        .select("residues")
        .with_row_index("qid")
        .join(c.lazy().select("qid"), on="qid", how="semi")
        .collect()
    )
    c.write_parquet(f"{a.out}.calls.parquet")
    res.select(pl.format(">{}\n{}", "qid", "residues")).write_csv(
        f"{a.out}.reads.faa", include_header=False, quote_style="never"
    )
    print(f"{c.height} reads called", file=sys.stderr)


def truth_sets(t):
    """(gene, pfam, protein as an int, similarity): every closest protein of each gene domain."""
    import polars as pl

    col = "proteins" if "proteins" in t.columns else "protein"
    t = t.filter(pl.col(col).is_not_null())
    if col == "protein":
        t = t.with_columns(pl.col("protein").cast(pl.List(pl.String)).alias("proteins"))
    return (
        t.select(gene="read", pfam="pfam", similarity="similarity", protein="proteins")
        .explode("protein", empty_as_null=True)
        .drop_nulls("protein")
        .with_columns(pl.col("protein").str.slice(4).cast(pl.Int64))
        .unique(["gene", "pfam", "protein"])
    )


def class_members(classes):
    """(grp, protein) as ints: each class's listed protein (grp) and every member, itself too."""
    import polars as pl

    rep = pl.col("protein").str.slice(4).cast(pl.Int64)
    return pl.concat(
        [
            classes.select(grp=rep, protein=rep),
            classes.select(grp=rep, protein=pl.col("equivalents"))
            .explode("protein", empty_as_null=True)
            .drop_nulls()
            .with_columns(pl.col("protein").str.slice(4).cast(pl.Int64)),
        ]
    ).unique()


def abundance(reads, classes=None):
    """(protein, n) as ints: the lookup's calls per protein over the whole sample (bundle.py's
    PREFIX.reads.parquet), a class's members each taking its listed protein's count, as the map's
    reference holds them all and no read tells them apart."""
    import polars as pl

    n = (
        pl.scan_parquet(reads)
        .select(protein=pl.col("protein").str.slice(4).cast(pl.Int64))
        .drop_nulls()
        .group_by("protein")
        .agg(n=pl.len())
        .collect(engine="streaming")
    )
    if classes is None or not classes.height:
        return n
    eq = class_members(classes).join(n, left_on="grp", right_on="protein").select("protein", "n")
    return pl.concat([n, eq]).group_by("protein").agg(pl.col("n").max())


def tie_break(hm, abund):
    """Each mate's call among its hits within TIE (proteins): the one the lookup called most in the
    sample (abund), as the lookup's own tie-break by abundance; on a draw, DIAMOND's best hit."""
    import polars as pl

    pick = (
        hm.select("qid", best="protein", c="proteins")
        .explode("c", empty_as_null=True)
        .with_columns(pl.col("c").str.slice(4).cast(pl.Int64))
        .join(abund, left_on="c", right_on="protein", how="left")
        .with_columns(pl.col("n").fill_null(0), first=pl.col("c") == pl.col("best"))
        .sort(["n", "first", "c"], descending=[True, True, False])
        .group_by("qid", maintain_order=True)
        .agg(protein=pl.col("c").first())
    )
    return hm.drop("protein").join(pick, on="qid").select(hm.columns)


def score(calls, rg, truth, unique=True, classes=None):
    """Per gene domain, and the sample's figures (a dict). unique: also recall_N_unique,
    read_right_unique and read_right_any_unique, from the reads that match one gene only: a read of
    a window several genes share (strains of a species) counts for each, so a rare strain's gene can
    have reads, every one called to an abundant strain's protein, and no read of its own (D6331's
    E. coli, devset 2026-12-02). classes: bundle.py's PREFIX.classes (protein, equivalents): a
    truth protein counts with its whole class, which no read tells apart, for right and right_any
    alike (the map hits any member)."""
    import polars as pl

    sets = truth_sets(truth)
    domains_ = sets.group_by("gene", "pfam").agg(similarity=pl.col("similarity").max())
    any_sets = sets.select("gene", "pfam", "protein")
    if classes is not None and classes.height:
        # a truth protein counts with its whole class (the listed member and its equivalents),
        # which no read tells apart: the map's reference holds every member, so its hit may be
        # any of them. The truth is small, a read's candidates times their equivalents is not
        members = class_members(classes)
        any_sets = pl.concat(
            [
                any_sets,
                # each domain's classes once before expanding: the truth keeps every tie, so a
                # domain can list a whole class (8,714 members in SRR32629731's), and expanding
                # each listed member was k² rows a domain (out of 128 GB, Codon, 2026-12-07)
                any_sets.join(members, on="protein")
                .select("gene", "pfam", "grp")
                .unique()
                .join(members, on="grp")
                .select("gene", "pfam", "protein"),
            ]
        ).unique()
    if "proteins" in calls.columns:  # the tie-break's candidates; without them, the call alone
        # only candidates that are some domain's truth can count, so keep those while streaming:
        # every called read's candidates at once ran a full-depth sample out of 64 GB (Codon,
        # 2026-12-07); the truth is a few thousand proteins
        cand = (
            calls.lazy()
            .select("qid", protein="proteins")
            .explode("protein", empty_as_null=True)
            .drop_nulls()
            .with_columns(pl.col("protein").str.slice(4).cast(pl.Int64))
            .join(any_sets.lazy().select("protein").unique(), on="protein", how="semi")
            .collect(engine="streaming")
        )
    else:
        cand = calls.select("qid", "protein")
    on = rg.join(calls.select("qid", "pfam", "protein"), on="qid").join(
        domains_.select("gene", "pfam"), on=["gene", "pfam"], how="semi"
    )
    right = on.join(any_sets, on=["gene", "pfam", "protein"], how="semi")
    right_any = (
        on.select("qid", "gene", "pfam")
        .join(cand, on="qid")
        .join(any_sets, on=["gene", "pfam", "protein"], how="semi")
    )
    per = (
        on.group_by("gene", "pfam")
        .agg(reads=pl.col("qid").n_unique())
        .join(
            right.group_by("gene", "pfam").agg(right=pl.col("qid").n_unique()),
            on=["gene", "pfam"],
            how="left",
        )
        .join(
            right_any.group_by("gene", "pfam").agg(right_any=pl.col("qid").n_unique()),
            on=["gene", "pfam"],
            how="left",
        )
        .join(domains_, on=["gene", "pfam"], how="left")
        .with_columns(pl.col("right", "right_any").fill_null(0))
    )
    out = {
        "reads_called": calls.height,
        "reads_with_gene": rg["qid"].n_unique(),
        "reads_on_domain": on["qid"].n_unique(),
    }
    for n in (1, 10):
        p = per.filter(pl.col("reads") >= n)
        out[f"domains_{n}"] = p.height
        out[f"recall_{n}"] = float((p["right"] > 0).mean() or 0)
        out[f"recall_any_{n}"] = float((p["right_any"] > 0).mean() or 0)
    out["read_right"] = right["qid"].n_unique() / max(out["reads_on_domain"], 1)
    out["read_right_any"] = right_any["qid"].n_unique() / max(out["reads_on_domain"], 1)
    every = set(sets["protein"].to_list())
    called = calls.select(pl.col("protein").cast(pl.Int64)).drop_nulls()
    is_truth = called["protein"].is_in(list(every))
    out["called_proteins"] = called["protein"].n_unique()
    out["called_truth_proteins"] = called.filter(is_truth)["protein"].n_unique()
    out["precision"] = (
        out["called_proteins"] and out["called_truth_proteins"] / out["called_proteins"]
    )
    out["precision_reads"] = float(is_truth.mean() or 0)
    g = calls.join(rg.select("qid").unique(), on="qid", how="semi").select(
        pl.col("protein").cast(pl.Int64)
    )
    out["precision_gene_reads"] = float(g["protein"].is_in(list(every)).mean() or 0)
    # of the distinct proteins called by reads with a Zymo gene, the share that are some gene
    # domain's closest: the wrong proteins the lookup names, less reads of genes the standard lacks
    gp = g["protein"].unique()
    out["proteins_gene"] = gp.len()
    out["precision_gene"] = float(gp.is_in(list(every)).mean() or 0)
    seen = sets.join(per.select("gene", "pfam"), on=["gene", "pfam"], how="semi")
    tp = set(seen["protein"].to_list())
    out["truth_proteins"] = len(tp)
    out["truth_called"] = len(tp & set(called["protein"].to_list()))
    out["truth_similarity_median"] = float(domains_["similarity"].median() or 0)
    if unique:
        one = rg.join(rg.group_by("qid").len().filter(pl.col("len") == 1), on="qid", how="semi")
        _, u = score(calls, one, truth, unique=False, classes=classes)
        for k in ("recall_1", "recall_any_1", "recall_10", "read_right", "read_right_any"):
            out[f"{k}_unique"] = u[k]
        out["domains_unique_1"] = u["domains_1"]
    return per, out


def score_cmd(a: argparse.Namespace) -> None:
    import json

    import polars as pl

    sys.path.insert(0, str(HERE))
    from zymo_lookup import read_genes

    cols = ["qid", "pfam", "protein", "proteins"]
    calls = pl.read_parquet(
        a.calls, columns=[c for c in cols if c in pl.read_parquet_schema(a.calls)]
    )
    calls = calls.with_columns(pl.col("protein").cast(pl.String))
    calls = calls.with_columns(protein=pl.col("protein").str.replace("^MGYP", "").cast(pl.Int64))
    truth = pl.concat([pl.read_parquet(t) for t in a.truth], how="diagonal_relaxed")
    cl = pl.read_parquet(a.classes) if a.classes and a.classes.exists() else None
    per, out = score(calls, read_genes(a.read_hits), truth, classes=cl)
    per.write_parquet(f"{a.out}.domains.parquet")
    row = pl.DataFrame([{"sample": a.name, **out}])
    row.write_csv(f"{a.out}.summary.tsv", separator="\t", float_precision=4)
    print(json.dumps({"sample": a.name, **out}, indent=1))


# bins of a gene domain's similarity to its closest MGnify90 protein (score ratio, not AAI)
SIM_BREAKS = [0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 0.99999]
SIM_LABELS = ["<50", "50-60", "60-70", "70-80", "80-90", "90-95", "95-99", "99-100", "100"]


def by_similarity(per, method):
    """score()'s per-domain reads, right and right_any summed by the domain's similarity bin."""
    import polars as pl

    b = pl.col("similarity").cut(SIM_BREAKS, labels=SIM_LABELS, left_closed=True)
    return (
        per.group_by(sim_bin=b.cast(pl.String))
        .agg(pl.col("reads", "right", "right_any").sum())
        .with_columns(method=pl.lit(method))
    )


def map_score(calls, h, rg, truth, classes=None, abund=None, bins=None) -> list[dict]:
    """score()'s read figures for the lookup's calls and each mate's map hits on h's reads; with
    abund (abundance()), each mate's again with its call by tie_break ("map mate M, abundance").
    bins, a list: gets by_similarity() of each, the map's reads being the mapped ones."""
    import polars as pl

    q = pl.col("qid").cast(pl.UInt32)
    calls = calls.with_columns(q).join(h.select(q).unique(), on="qid", how="semi")
    rg = rg.with_columns(q).join(calls.select("qid"), on="qid", how="semi")
    keep = ("reads_called", "reads_on_domain", "read_right", "read_right_any")
    per, o = score(calls, rg, truth, unique=False, classes=classes)
    base = o["reads_on_domain"]
    if bins is not None:
        bins.append(by_similarity(per, "lookup"))
    rows = [{"method": "lookup", "mapped": 1.0, **{k: o[k] for k in keep}}]

    def as_calls(x, sfx=""):
        return x.drop_nulls(f"protein{sfx}").select(
            q,
            protein=pl.col(f"protein{sfx}").cast(pl.String).str.replace("^MGYP", "").cast(pl.Int64),
            proteins=pl.col(f"proteins{sfx}").list.eval(
                pl.lit("MGYP") + pl.element().cast(pl.String).str.replace("^MGYP", "")
            ),
        )

    for m in sorted(h["mate"].unique().to_list()):
        hm = h.filter(pl.col("mate") == m)
        # clean: the call from lines with no frameshift, no read stop facing X (zymo_lookup.clean)
        sets = {"": as_calls(hm)}
        if "proteins_clean" in h.columns:
            sets[", clean"] = as_calls(hm, "_clean")
        ways = {}
        for tag, x in sets.items():
            ways[f"map mate {m}{tag}"] = x
            if abund is not None:
                ways[f"map mate {m}{tag}, abundance"] = tie_break(x, abund)
        if abund is not None and "proteins_clean_w4" in h.columns:
            # the same tie-break among clean hits within WIDE bits (4), not TIE: on ERR2984773's
            # genome-expected bench (zymo_expect.py, 2026-12-08) 77.5% right against 75.3%
            w4 = as_calls(hm.with_columns(proteins_clean=pl.col("proteins_clean_w4")), "_clean")
            ways[f"map mate {m}, clean, abundance, 4 bits"] = tie_break(w4, abund)
        for method, x in ways.items():
            mc = calls.select("qid", "pfam").join(x, on="qid")
            per, o = score(mc, rg, truth, unique=False, classes=classes)
            if bins is not None:
                bins.append(by_similarity(per, method))
            r = {"method": method, "mapped": mc.height / max(calls.height, 1)}
            r |= {k: o[k] for k in keep}
            for k in ("read_right", "read_right_any"):  # an unmapped mate counts as wrong
                r[f"{k}_of_called"] = o[k] * o["reads_on_domain"] / max(base, 1)
            rows.append(r)
    return rows


def mapscore_cmd(a: argparse.Namespace) -> None:
    import polars as pl

    sys.path.insert(0, str(HERE))
    from zymo_lookup import read_genes

    cols = ["qid", "pfam", "protein", "proteins"]
    calls = pl.read_parquet(
        a.calls, columns=[c for c in cols if c in pl.read_parquet_schema(a.calls)]
    )
    calls = calls.with_columns(
        protein=pl.col("protein").cast(pl.String).str.replace("^MGYP", "").cast(pl.Int64)
    )
    truth = pl.concat([pl.read_parquet(t) for t in a.truth], how="diagonal_relaxed")
    cl = pl.read_parquet(a.classes) if a.classes and a.classes.exists() else None
    ab = abundance(a.lookup_reads, cl) if a.lookup_reads else None
    bins: list = []
    h = pl.read_parquet(a.maphits)
    rows = map_score(calls, h, read_genes(a.read_hits), truth, cl, ab, bins)
    out = pl.DataFrame([{"sample": a.name, **r} for r in rows], infer_schema_length=None)
    out.write_csv(f"{a.out}.map_truth.tsv", separator="\t", float_precision=4)
    # per bin, counts to pool over runs: called (the lookup's reads on a domain of the bin), then
    # per method its reads (the map's: mapped), right and right_any; a read counts for each of
    # its gene domains, as score()'s per-domain table
    b = pl.concat(bins)
    called = b.filter(pl.col("method") == "lookup").select("sim_bin", called="reads")
    b.join(called, on="sim_bin").select(
        pl.lit(a.name).alias("sample"), "method", "sim_bin", "called", "reads", "right", "right_any"
    ).sort("method", "sim_bin").write_csv(f"{a.out}.map_truth_bins.tsv", separator="\t")
    with pl.Config(tbl_cols=20, tbl_width_chars=200):
        print(out)


def check() -> None:
    """Gene g has domains PF1 (truth 10, 11 tied) and PF2 (truth 20); h's PF1 has truth 30.
    Reads: 0 and 1 on g PF1 (called 11 and 12, 12 with 10 as candidate), 2 on g PF2 (called 21),
    3 with no gene (called 30), 4 on g but a family g lacks (called 10)."""
    import polars as pl

    truth = pl.DataFrame(
        {
            "read": ["g", "g", "h"],
            "pfam": ["PF1", "PF2", "PF1"],
            "similarity": [1.0, 0.9, 1.0],
            "proteins": [["MGYP10", "MGYP11"], ["MGYP20"], ["MGYP30"]],
        }
    )
    calls = pl.DataFrame(
        {
            "qid": [0, 1, 2, 3, 4],
            "pfam": ["PF1", "PF1", "PF2", "PF1", "PF9"],
            "protein": [11, 12, 21, 30, 10],
            "proteins": [["MGYP11"], ["MGYP12", "MGYP10"], ["MGYP21"], ["MGYP30"], ["MGYP10"]],
        },
        schema_overrides={"qid": pl.UInt32},
    )
    rg = pl.DataFrame(
        {"qid": [0, 1, 2, 4], "gene": ["g", "g", "g", "g"]}, schema_overrides={"qid": pl.UInt32}
    )
    per, o = score(calls, rg, truth)
    assert (o["domains_1"], o["recall_1"], o["recall_any_1"]) == (2, 0.5, 0.5), o
    assert (o["reads_on_domain"], o["read_right"], o["read_right_any"]) == (3, 1 / 3, 2 / 3), o
    assert (o["called_proteins"], o["called_truth_proteins"]) == (5, 3), o  # 11, 30, 10 are truths
    assert abs(o["precision_reads"] - 0.6) < 1e-9 and abs(o["precision_gene_reads"] - 0.5) < 1e-9, o
    assert (o["truth_proteins"], o["truth_called"]) == (3, 2), o  # 10, 11, 20: 10 and 11 called
    # the map on reads 0-2 (0 and 2 sampled with mate 1 hits; 1 unmapped): 0 hits 10 (right),
    # 2 hits 21 with 20 tied (right_any only)
    h = pl.DataFrame(
        {
            "qid": [0, 1, 2],
            "mate": [1, 2, 1],
            "protein": ["10", "11", "21"],
            "proteins": [["10"], ["11"], ["20", "21"]],
        },
        schema_overrides={"qid": pl.UInt32, "mate": pl.Int8},
    )
    bins: list = []
    lk, m1, m2 = map_score(calls, h, rg, truth, bins=bins)
    # by similarity: g PF1 (1.0) holds reads 0 and 1, g PF2 (0.9) read 2; mate 1 maps 0 and 2
    b = {(r["method"], r["sim_bin"]): (r["reads"], r["right"], r["right_any"])
         for r in pl.concat(bins).to_dicts()}  # fmt: skip
    assert b[("lookup", "100")] == (2, 1, 2) and b[("lookup", "90-95")] == (1, 0, 0), b
    assert b[("map mate 1", "100")] == (1, 1, 1) and b[("map mate 1", "90-95")] == (1, 0, 1), b
    assert (lk["reads_on_domain"], lk["read_right"], lk["read_right_any"]) == (3, 1 / 3, 2 / 3), lk
    assert (m1["mapped"], m1["reads_on_domain"], m1["read_right"], m1["read_right_any"]) == (
        2 / 3,
        2,
        0.5,
        1.0,
    ), m1
    assert (
        abs(m1["read_right_of_called"] - 1 / 3) < 1e-9
        and abs(m1["read_right_any_of_called"] - 2 / 3) < 1e-9
    ), m1
    assert (m2["reads_on_domain"], m2["read_right"]) == (1, 1.0), (
        m2
    )  # read 1's mate 2 hits 11, a truth of g PF1
    # classes: 20 listed with equivalent 22; 15 listed with 11 (a truth) among its equivalents.
    # Read 2 hitting 22 and read 0 hitting 15 are right only once classes are given
    cl = pl.DataFrame({"protein": ["MGYP20", "MGYP15"], "equivalents": [["MGYP22"], ["MGYP11"]]})
    h = pl.DataFrame(
        {"qid": [0, 2], "mate": [1, 1], "protein": ["15", "22"], "proteins": [["15"], ["22"]]},
        schema_overrides={"qid": pl.UInt32, "mate": pl.Int8},
    )
    _, m = map_score(calls, h, rg, truth)
    assert (m["read_right"], m["read_right_any"]) == (0.0, 0.0), m
    _, m = map_score(calls, h, rg, truth, classes=cl)
    assert (m["read_right"], m["read_right_any"]) == (1.0, 1.0), m
    # tie-break: read 0's mate ties 10 and 12 (DIAMOND's best 12), read 2's 20 and 21 (best 21).
    # The lookup called 12 twice, 16 nine times (10 an equivalent of it), 20 five times, 21 once:
    # by abundance read 0 takes 10 and read 2 takes 20, both truths
    import tempfile

    cl = pl.DataFrame({"protein": ["MGYP16"], "equivalents": [["MGYP10"]]})
    with tempfile.TemporaryDirectory() as d:
        lk_reads = f"{d}/reads.parquet"
        pl.DataFrame(
            {"protein": ["MGYP12"] * 2 + ["MGYP16"] * 9 + ["MGYP20"] * 5 + ["MGYP21"]}
        ).write_parquet(lk_reads)
        ab = abundance(lk_reads, cl)
    h = pl.DataFrame(
        {
            "qid": [0, 2],
            "mate": [1, 1],
            "protein": ["12", "21"],
            "proteins": [["10", "12"], ["20", "21"]],
        },
        schema_overrides={"qid": pl.UInt32, "mate": pl.Int8},
    )
    _, raw, tb = map_score(calls, h, rg, truth, classes=cl, abund=ab)
    assert tb["method"] == "map mate 1, abundance", tb
    assert (raw["read_right"], raw["read_right_any"]) == (0.0, 1.0), raw
    assert (tb["read_right"], tb["read_right_any"]) == (1.0, 1.0), tb
    # clean lines: read 2's best 21 (wrong) is on a line not clean, its clean best 20 (right);
    # read 0 has no clean line, so counts unmapped there
    h = pl.DataFrame(
        {
            "qid": [0, 2],
            "mate": [1, 1],
            "protein": ["10", "21"],
            "proteins": [["10"], ["21"]],
            "protein_clean": [None, "20"],
            "proteins_clean": [None, ["20"]],
        },
        schema_overrides={"qid": pl.UInt32, "mate": pl.Int8, "proteins_clean": pl.List(pl.String)},
    )
    _, raw, cln = map_score(calls, h, rg, truth)
    assert cln["method"] == "map mate 1, clean" and cln["mapped"] == 0.5, cln
    assert (raw["read_right"], cln["read_right"], cln["read_right_of_called"]) == (0.5, 1.0, 0.5), (
        raw,
        cln,
    )
    # 4 bits: read 2's clean hits within 1 bit are 21 alone (wrong); within 4, 20 too, which the
    # lookup called more (5 against 1): right
    h = h.with_columns(
        protein_clean=pl.Series(["10", "21"]),
        proteins_clean=pl.Series([["10"], ["21"]]),
        proteins_clean_w4=pl.Series([["10"], ["20", "21"]]),
    )
    rows = {r["method"]: r for r in map_score(calls, h, rg, truth, classes=cl, abund=ab)}
    assert rows["map mate 1, clean, abundance"]["read_right"] == 0.5, rows
    assert rows["map mate 1, clean, abundance, 4 bits"]["read_right"] == 1.0, rows
    print("ok")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("domains")
    d.add_argument("--faa", required=True)
    d.add_argument("--hmm", required=True)
    d.add_argument("--out", required=True)
    d.add_argument("--threads", type=int, default=4)
    r = sub.add_parser("reads")
    r.add_argument("--reads", type=Path, required=True)
    r.add_argument("--alignments", type=Path, required=True)
    r.add_argument("--floor", type=float, default=0.4)
    r.add_argument("--out", required=True)
    s = sub.add_parser("score")
    s.add_argument("--calls", type=Path, required=True)
    s.add_argument("--read-hits", type=Path, required=True)
    s.add_argument("--truth", type=Path, nargs="+", required=True)
    s.add_argument("--name", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--classes", type=Path, help="bundle.py's PREFIX.classes.parquet, if any")
    m = sub.add_parser("mapscore")
    m.add_argument("--calls", type=Path, required=True)
    m.add_argument("--read-hits", type=Path, required=True)
    m.add_argument("--truth", type=Path, nargs="+", required=True)
    m.add_argument(
        "--maphits", type=Path, required=True, help="lookup-zymo's PREFIX.maphits.parquet"
    )
    m.add_argument(
        "--lookup-reads", type=Path, help="the lookup's PREFIX.reads.parquet: abundance tie-break"
    )
    m.add_argument("--name", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--classes", type=Path, help="bundle.py's PREFIX.classes.parquet, if any")
    sub.add_parser("check")
    a = p.parse_args()
    cmds = {"domains": domains, "reads": reads, "score": score_cmd, "mapscore": mapscore_cmd}
    cmds.get(a.cmd, lambda _: check())(a)


if __name__ == "__main__":
    main()
