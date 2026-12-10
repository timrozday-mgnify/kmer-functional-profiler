"""A gather over a whole sample's kap map lines: each mate's protein by an EM over every mate, not
the sampled few alone (hpc/kfp-ablations/lookup-expect, scored by zymo_expect.py score --calls).

  map_gather.py run --map S_pfam_map.r1.tsv.gz [r2] --pairs PREFIX.lines.parquet
                    --lookup-reads S_pfam_lookup.reads.parquet
                    --classes S_pfam_lookup.classes.parquet
                    --out PREFIX [--scale 0.25 0.5] [--prior-weight 1 3 10] [--iters 100 ...]
                    [--joint] [--ref-faa map_ref.faa]
        PREFIX.gather_<method>.parquet (pair, mate, protein) for the pairs in --pairs (the bench's
        sampled pairs), one file a method, for each scale S and prior weight W:
          em_flat_sS        P(protein | mate) ~ pi * 2^(S * bits), pi started flat, re-estimated
                            over every mate of the sample
          em_lookup_sS_wW   the same with the lookup's counts (plus one) as a prior: pseudo-mates
                            added at every step, W times the sample's mates in all (a start alone
                            fades: the EM converges to em_flat's answer)
          em_joint_sS       (--joint) em_flat with a pair as one unit over the proteins both
                            its mates have lines on (joint()); on the 20k sampled pairs alone
                            69.8% right against em_flat's 69.5%, split same-gene pairs 1.1%
                            against 4.2% (2026-12-09)
          em_cover_sS       (--ref-faa, the map's reference, for lengths) em_flat again with each
                            protein's likelihood times its coverage ratio (cover())
          em_uniform_sS     (--ref-faa) the same with a start-uniformity weight: 1 less the KS
                            distance past its 95% noise level between the called mates' projected
                            read starts and uniform placement, ends allowed for (uniformity())
          map4_sS           within WIDE (4) bits of the mate's best, the protein em_flat gives
                            most mates: the abundance tie-break with the map's counts, not the
                            lookup's
        On ERR2984773 (2026-12-08): on its 20k sampled pairs alone em_lookup was 78.6-78.9% right
        at S 0.25-0.5 and W 3-10; over all 8.8M pairs em_flat_s0.25 was 81.6%, em_lookup 78.7-80.2%
        and the lookup's tie-break within 4 bits 77.0%.
        With several --iters, each method's calls at each, PREFIX.gather_<method>_it<N>.parquet
        (one EM run a method, its answer taken at each count).
        On ERR2984773's sampled pairs alone, 25 to 2000 iterations were 69.4-69.5% right (em_flat
        s0.25), the log-likelihood flat from 200 (2026-12-09).
        and PREFIX.gather.json: mates, lines, proteins, each method's iterations and log-likelihood
  map_gather.py check

The lines, mates and EM are bundle.py gather's (map_lines, map_em): clean lines only, each mate's
best per protein, about 50 bytes a line at the peak.
"""

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bundle  # noqa: E402
from bundle import map_chunks, map_em, map_lines  # noqa: E402
from zymo_lookup import WIDE  # noqa: E402
from zymo_truth import abundance  # noqa: E402

BY = ["pair", "mate"]


def pair_of(q: pl.Expr) -> pl.Expr:
    return q.str.replace(r"(?:/[12]|_[12])$", "")


def lines(paths: list[Path], pairs: pl.Series, positions: bool = False):
    """bundle.map_lines' m, protein and gap over every clean line, the lines of the pairs in
    pairs: (i, pair, mate, protein, gap), i the line's index, the mates (names) and, with
    positions, each line's (sstart, send, qnt) (else None)."""
    m, protein, gap, names, *pos = map_lines(paths, positions)
    wm = names.filter(pair_of(pl.col("read")).is_in(pairs.implode()))
    i = np.flatnonzero(np.isin(m, wm["m"].to_numpy()))
    want = (
        pl.DataFrame({"i": i, "m": m[i], "protein": protein[i], "gap": gap[i]})
        .join(wm.select("m", "mate", pair=pair_of(pl.col("read"))), on="m")
        .select("i", "pair", "mate", "protein", "gap")
    )
    return m, protein, gap, want, names, (tuple(pos) if pos else None)


BIN = 10  # residues: em_cover's coverage bins
MIN_COVER_MATES = 10  # called mates a protein needs before its coverage counts


def lengths(faa: Path, ids: np.ndarray) -> np.ndarray:
    """The residues of each protein in ids (0 for one not in faa)."""
    want, out, name, n = set(ids.tolist()), {}, None, 0
    with open(faa) as f:
        for line in f:
            if line.startswith(">"):
                if name in want:
                    out[name] = n
                name, n = int(line[1:].split()[0]), 0
            else:
                n += len(line.strip())
    if name in want:
        out[name] = n
    return np.array([out.get(i, 0) for i in ids.tolist()], np.int64)


def coverage(p, lo, hi, plen, nprot):
    """Per protein: (called mates, observed/expected share of its BIN bins touched) from the
    called lines p (protein index), lo..hi (residues), plen. Expected: uniform starts, a bin
    missed by each mate with probability 1 - (span + BIN - 1) / L; ratio capped at 1."""
    n = np.bincount(p, minlength=nprot)
    span = float(np.mean(hi - lo + 1)) if p.size else 0.0
    nb = (plen + BIN - 1) // BIN
    kmax = int(nb.max()) + 1
    b0, b1 = (lo - 1) // BIN, (hi - 1) // BIN
    keys = [
        p[sel].astype(np.int64) * kmax + b0[sel] + k
        for k in range(int((b1 - b0).max()) + 1 if p.size else 0)
        if (sel := b0 + k <= b1).any()
    ]
    touched = (
        np.bincount(np.unique(np.concatenate(keys)) // kmax, minlength=nprot) if keys else n * 0
    )
    hit = np.minimum((span + BIN - 1) / np.maximum(plen, 1), 1.0)
    expected = nb * (1 - (1 - hit) ** n)
    # ponytail: under MIN_COVER_MATES the ratio is noise (the 0.2x bench lost 3 points ungated)
    ratio = np.minimum(touched / np.maximum(expected, 1e-9), 1.0)
    ratio = np.where(n >= MIN_COVER_MATES, ratio, 1.0)
    return n, ratio


KS95 = 1.36  # the KS statistic's 95% point is about KS95 / sqrt(n)


def uniformity(p, v, raa, mn, plen, nprot):
    """Per protein: (called mates, weight) from the called mates' projected read starts v
    (residues; a read overhanging the N-terminus starts below 1) against uniform placement:
    a read of raa residues aligned over at least mn starts anywhere in 1 - raa + mn .. L - mn + 1,
    so the ends' lower depth is expected, not penalised. Weight 1 - (D - KS95 / sqrt(n)), D the
    Kolmogorov-Smirnov distance, capped at 1: only a departure past the 95% noise level counts."""
    lo = 1 - raa + mn
    u = np.clip((v - lo) / np.maximum(plen[p] - mn + 1 - lo, 1), 0, 1)
    o = np.lexsort((u, p))
    p, u = p[o], u[o]
    n = np.bincount(p, minlength=nprot)
    r = np.arange(p.size) - (np.cumsum(n) - n)[p]  # rank within the protein
    d = np.zeros(nprot)
    np.maximum.at(d, p, np.maximum((r + 1) / n[p] - u, u - r / n[p]))
    weight = np.minimum(1 - (d - KS95 / np.sqrt(np.maximum(n, 1))), 1.0)
    return n, np.where(n >= MIN_COVER_MATES, weight, 1.0)


def cover(m, protein, gap, pos, plen_of, want, scales, iters):
    """em_cover_sS's calls for the mates in want, and run figures: em_flat, then each protein's
    likelihood times its coverage ratio (coverage(): the share of its bins its called mates
    touch, over what that many mates placed uniformly would), and the EM run again. A protein
    whose mates pile on part of it (a fusion, a longer multi-domain relative) loses to one they
    cover evenly; a fragment, covered evenly, is not touched. em_uniform_sS: the same with
    uniformity()'s weight, a test of where the called mates start, in place of the ratio."""
    uniq, p = np.unique(protein, return_inverse=True)
    p = p.astype(np.int32)
    lo, hi, qnt = pos
    rnt = int(np.abs(qnt).max()) if qnt.size else 0  # ponytail: one read length, the longest
    plen = plen_of(uniq)
    np.maximum.at(plen, p, hi.astype(np.int64))  # a line past the faa's length, or none read
    nm = int(m.max()) + 1 if m.size else 0  # m is not in order: group_by shuffles a chunk
    idx = want["i"].to_numpy()
    out, info = {}, {}
    for sc in scales:
        like = np.exp2(np.float32(sc) * gap)
        *_, w, _, _ = next(map_em(m, p, like, np.zeros(uniq.size), nm, [max(iters)]))
        best = np.zeros(nm, np.float32)
        np.maximum.at(best, m, w)
        c = np.flatnonzero(w == best[m])
        c = c[np.unique(m[c], return_index=True)[1]]  # one called line a mate
        lc, hc, qc = lo[c].astype(np.int64), hi[c].astype(np.int64), qnt[c].astype(np.int64)
        # the read's first base on the protein: qstart's offset back to the read's 5' end
        v = lc - np.where(qc > 0, qc - 1, rnt + qc) / 3
        mn = int((hc - lc).min()) + 1 if c.size else 0
        for name, (n, ratio) in {
            "em_cover": coverage(p[c], lc, hc, plen, uniq.size),
            "em_uniform": uniformity(p[c], v, rnt / 3, mn, plen, uniq.size),
        }.items():
            lk = like * ratio.astype(np.float32)[p]
            big = n >= MIN_COVER_MATES
            key = f"{name}_s{sc:g}"
            info[key] = {
                "proteins_10_mates": int(big.sum()),
                "ratio_below_0.5": int((big & (ratio < 0.5)).sum()),
            }
            for k, _, w, ll, it in map_em(m, p, lk, np.zeros(uniq.size), nm, iters):
                sfx = f"_it{k}" if len(iters) > 1 else ""
                info[key + sfx] = info[key] | {"iterations": it, "loglik": ll}
                out[key + sfx] = (
                    want.with_columns(w=pl.Series(w[idx]))
                    .sort(["w", "gap", "protein"], descending=[True, True, False])
                    .group_by("pair", "mate")
                    .first()
                    .select("pair", "mate", "protein")
                )
            del lk
        del like
    return out, info


def joint(m, protein, gap, names, pairs, scales, iters):
    """em_joint_sS's calls (pair, mate, protein) for the pairs in pairs, and run figures: a pair
    whose two mates have clean lines on a protein in common is one unit, P(protein | pair) ~ pi *
    2^(S * (gap1 + gap2)) over those proteins (to the pair's best); every other mate is a unit of
    its own, as em_flat. Both mates of a pair unit get its call."""
    pid = names.select(pair_of(pl.col("read")).rank("dense").cast(pl.Int64) - 1).to_series()
    code = pl.DataFrame({"pair": pair_of(names["read"]), "pc": pid}).unique("pc")
    pid, mate = pid.to_numpy(), names["mate"].to_numpy()
    d = pl.DataFrame({"m": m, "protein": protein, "gap": gap, "pc": pid[m], "mate": mate[m]})
    j = (
        d.filter(pl.col("mate") == 1)
        .join(d.filter(pl.col("mate") == 2), on=["pc", "protein"])
        .select("pc", "protein", g=pl.col("gap") + pl.col("gap_right"))
        .with_columns(pl.col("g") - pl.col("g").max().over("pc"))
    )
    npairs = int(pid.max()) + 1 if pid.size else 0
    single = d.filter(~pl.col("pc").is_in(j["pc"].unique().implode()))
    u = pl.concat(
        [
            j.select("pc", "protein", "g", unit=pl.col("pc"), mate=pl.lit(0, pl.Int8)),
            single.select(
                "pc", "protein", g="gap", unit=npairs + pl.col("m").cast(pl.Int64), mate="mate"
            ),
        ]
    )
    del d, j, single
    _, uid = np.unique(u["unit"].to_numpy(), return_inverse=True)
    uniq, p = np.unique(u["protein"].to_numpy(), return_inverse=True)
    nu = int(uid.max()) + 1
    wanted = code.filter(pl.col("pair").is_in(pairs.implode()))["pc"]
    idx = np.flatnonzero(u["pc"].is_in(wanted.implode()).to_numpy())
    want = u[idx].with_columns(uid=pl.Series(uid[idx]))
    g = u["g"].to_numpy().astype(np.float32)
    del u
    out, info = {}, {}
    for sc in scales:
        like = np.exp2(np.float32(sc) * g)
        for k, _, w, ll, it in map_em(
            uid.astype(np.int32), p.astype(np.int32), like, np.zeros(uniq.size), nu, iters
        ):
            sfx = f"_it{k}" if len(iters) > 1 else ""
            name = f"em_joint_s{sc:g}{sfx}"
            info[name] = {"iterations": it, "loglik": ll, "units": nu}
            best = (
                want.with_columns(w=pl.Series(w[idx]))
                .sort(["w", "g", "protein"], descending=[True, True, False])
                .group_by("uid")
                .first()
            )
            both = best.filter(pl.col("mate") == 0)
            out[name] = (
                pl.concat(
                    [
                        both.with_columns(mate=pl.lit(1, pl.Int8)),
                        both.with_columns(mate=pl.lit(2, pl.Int8)),
                        best.filter(pl.col("mate") != 0),
                    ]
                )
                .join(code, on="pc")
                .select("pair", "mate", "protein")
            )
        del like
    return out, info


def gather(m, protein, gap, want, n0, scales, weights, iters):
    """The methods' calls (pair, mate, protein) for the mates in want, and run figures."""
    uniq, p = np.unique(protein, return_inverse=True)
    del protein
    p = p.astype(np.int32)
    nm = int(m.max()) + 1 if m.size else 0  # m is not in order: group_by shuffles a chunk
    look = (
        pl.DataFrame({"protein": uniq})
        .join(n0, on="protein", how="left", maintain_order="left")["n"]
        .fill_null(0)
        .to_numpy()
        + 1.0
    )
    look /= look.sum()
    info = {"mates": nm, "lines": int(m.size), "proteins": int(uniq.size)}
    idx, kp = want["i"].to_numpy(), p[want["i"].to_numpy()]
    out = {}

    def pick(score):
        k = want.with_columns(w=pl.Series(score))
        k = k.sort(["w", "gap", "protein"], descending=[True, True, False])
        return k.group_by("pair", "mate").first().select("pair", "mate", "protein")

    for sc in scales:
        like = np.exp2(np.float32(sc) * gap)
        priors = {f"em_flat_s{sc:g}": np.zeros(uniq.size)}
        priors |= {f"em_lookup_s{sc:g}_w{wt:g}": look * wt * nm for wt in weights}
        for name, prior in priors.items():
            for k, pi, w, ll, it in map_em(m, p, like, prior, nm, iters):
                # one mark: the names as they were; several: each mark's calls, _it<k>
                sfx = f"_it{k}" if len(iters) > 1 else ""
                info[f"{name}{sfx}"] = {"iterations": it, "loglik": ll}
                out[f"{name}{sfx}"] = pick(w[idx])
                if name.startswith("em_flat"):
                    # the protein's mates, not this mate's posterior, among lines within WIDE bits
                    out[f"map4_s{sc:g}{sfx}"] = pick(np.where(gap[idx] >= -WIDE, pi[kp], -1.0))
        del like
    return out, info


def run(a: argparse.Namespace) -> None:
    pairs = pl.read_parquet(a.pairs, columns=["pair"])["pair"].unique()
    classes = pl.read_parquet(a.classes) if a.classes else None
    n0 = abundance(a.lookup_reads, classes)
    m, protein, gap, want, names, pos = lines(a.map, pairs, a.ref_faa is not None)
    out, info = gather(m, protein, gap, want, n0, a.scale, a.prior_weight, a.iters)
    if pos is not None:
        co, ci = cover(
            m, protein, gap, pos, lambda ids: lengths(a.ref_faa, ids), want, a.scale, a.iters
        )
        out |= co
        info |= ci
    if a.joint:
        jo, ji = joint(m, protein, gap, names, pairs, a.scale, a.iters)
        out |= jo
        info |= ji
    for name, c in out.items():
        c.write_parquet(f"{a.out}.gather_{name}.parquet")
    Path(f"{a.out}.gather.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info), file=sys.stderr)


def check() -> None:
    """Two proteins, 1 and 2, tie on every mate but one, where 1 is 10 bits better: the sample
    holds 1 more often, so every tied mate goes to 1. Mate r3/2's only line has a frameshift.
    Chunks of 2 lines cut r1/1's lines from r2/1's, never inside a query."""
    rows = {
        1: [
            ("r1/1", 1, 50.0, "30"),
            ("r1/1", 2, 50.0, "30"),
            ("r1/1", 2, 20.0, "30"),
            ("r2/1", 1, 60.0, "30"),
            ("r2/1", 2, 50.0, "30"),
            ("r3/1", 1, 40.0, "30"),
            ("r3/1", 2, 40.0, "30"),
        ],
        2: [("r1/2", 2, 60.0, "30"), ("r1/2", 1, 59.5, "30"), ("r3/2", 2, 60.0, "3/A26")],
    }
    bundle.MAP_CHUNK = 2
    with tempfile.TemporaryDirectory() as d:
        paths = []
        for mate, rs in rows.items():
            f = Path(d) / f"r{mate}.tsv"
            f.write_text(
                "".join(f"{q}\t{p}\t{b}\t1\t30\t1\t30\t1\t{bt}\t99\t30\n" for q, p, b, bt in rs)
            )
            subprocess.run(["gzip", str(f)], check=True)
            paths.append(Path(f"{f}.gz"))
        assert [c.count(b"\n") for c in map_chunks(paths[0])] == [3, 2, 2]
        m, protein, gap, want, names, _ = lines(paths, pl.Series(["r1", "r2", "r3"]))
    assert m.size == 8 and sorted(set(m)) == [0, 1, 2, 3], m  # a best per protein, r3/2 dropped
    assert want.height == 8, want
    n0 = pl.DataFrame({"protein": [2], "n": [100]}, schema_overrides={"protein": pl.Int64})
    out, info = gather(m, protein, gap, want, n0, [1.0], [1.0], [200])
    assert info["mates"] == 4 and info["proteins"] == 2, info

    def calls(name):
        return dict(out[name].select(pl.concat_str("pair", "mate"), "protein").rows())

    assert calls("em_flat_s1") == {"r11": 1, "r12": 1, "r21": 1, "r31": 1}, calls("em_flat_s1")
    assert calls("map4_s1") == {"r11": 1, "r12": 1, "r21": 1, "r31": 1}, calls("map4_s1")
    # the lookup's 100 calls of 2 outweigh 4 mates: the ties go to 2, r2/1 keeps 1 (1024x likelier)
    assert calls("em_lookup_s1_w1") == {"r11": 2, "r12": 2, "r21": 1, "r31": 2}, calls(
        "em_lookup_s1_w1"
    )
    # several marks: each one's calls, the ones past convergence its answer
    out2, info2 = gather(m, protein, gap, want, n0, [1.0], [1.0], [1, 200])
    assert set(out2) >= {"em_flat_s1_it1", "em_flat_s1_it200", "map4_s1_it200"}, out2.keys()
    assert out2["em_flat_s1_it200"].sort(BY).equals(out["em_flat_s1"].sort(BY))
    assert info2["em_flat_s1_it1"]["iterations"] == 1, info2
    assert info2["em_flat_s1_it200"]["iterations"] == info["em_flat_s1"]["iterations"] < 200, info2
    # joint: r1's mates share 1 and 2 (2 is 0.5 bits better over both), one unit, one protein;
    # r2/2 and r3/2 have no clean line, so r2/1 and r3/1 are units of their own
    jo, ji = joint(m, protein, gap, names, pl.Series(["r1", "r2", "r3"]), [1.0], [200])
    jc = dict(jo["em_joint_s1"].select(pl.concat_str("pair", "mate"), "protein").rows())
    assert set(jc) == {"r11", "r12", "r21", "r31"} and jc["r11"] == jc["r12"], jc
    assert jc["r21"] == 1 and ji["em_joint_s1"]["units"] == 3, (jc, ji)
    # cover: 20 mates tie on protein 1 (400 residues, a fusion) and 2 (100), all within residues
    # 1-100: em_flat takes the lower id, em_cover the protein they cover evenly
    k = np.arange(20)
    m2 = np.repeat(k, 2).astype(np.int32)
    prot2 = np.tile([1, 2], 20).astype(np.int64)
    lo2 = np.repeat(1 + (k * 7) % 70, 2).astype(np.int32)
    w2 = pl.DataFrame(
        {"i": np.arange(40), "pair": [f"q{j}" for j in m2], "mate": 1, "protein": prot2}
    )
    w2 = w2.with_columns(gap=pl.lit(0.0))
    co, ci = cover(
        m2,
        prot2,
        np.zeros(40, np.float32),
        (lo2, lo2 + 29, np.full(40, -90)),  # reverse frames, qstart 90: v = sstart
        lambda ids: np.array([400, 100]),
        w2,
        [1.0],
        [200],
    )
    assert set(co["em_cover_s1"]["protein"]) == {2}, co
    assert ci["em_cover_s1"]["ratio_below_0.5"] == 1, ci
    assert set(co["em_uniform_s1"]["protein"]) == {2}, co
    # uniform starts pass; starts all in the first quarter weigh less than a half
    n, wt = uniformity(np.zeros(40, int), np.arange(40) * 4.0 + 1, 0, 0, np.array([161]), 1)
    assert n[0] == 40 and wt[0] == 1.0, wt
    n, wt = uniformity(np.zeros(40, int), np.arange(1, 41.0), 0, 0, np.array([161]), 1)
    assert wt[0] < 0.5, wt
    n, ratio = coverage(
        np.array([0, 0]), np.array([1, 51]), np.array([50, 100]), np.array([100]), 1
    )
    assert n[0] == 2 and ratio[0] == 1.0, ratio
    print("ok")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--map", type=Path, nargs="+", required=True)
    r.add_argument(
        "--pairs", type=Path, required=True, help="zymo_expect.py's PREFIX.lines.parquet"
    )
    r.add_argument("--lookup-reads", type=Path, required=True)
    r.add_argument("--classes", type=Path)
    r.add_argument("--scale", type=float, nargs="+", default=[0.25, 0.5])
    r.add_argument("--iters", type=int, nargs="+", default=[100])
    r.add_argument("--prior-weight", type=float, nargs="*", default=[1.0, 3.0, 10.0])
    r.add_argument("--joint", action="store_true", help="also em_joint_sS (pairs as units)")
    r.add_argument(
        "--ref-faa", type=Path, help="the map's reference: also em_cover_sS and em_uniform_sS"
    )
    r.add_argument("--out", required=True)
    sub.add_parser("check")
    a = ap.parse_args()
    run(a) if a.cmd == "run" else check()


if __name__ == "__main__":
    main()
