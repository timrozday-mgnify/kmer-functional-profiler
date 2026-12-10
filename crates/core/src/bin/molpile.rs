//! The molecule pileup of `hpc/kfp-ablations/asm-vs-msa/methods.py` (its msa route under
//! EH=mol,test,emix,model,post[,polish][,link][,div]) for whole samples: reads mapped to call's
//! nucleotide consensuses, per target the molecules (mates and duplicates as one, a column they
//! disagree on dropped), the library's error model, SNVs with P(real), and haplotypes.
//!
//!   molpile CONS.fna SAM OUT_PREFIX [--model M.tsv | --frac F] [--polish] [--link]
//!           [--div X] [--threads N]
//!
//! SAM: `minimap2 -ax sr CONS.fna R1 R2`, grouped by target (`samtools sort`, or `sort -k3,3` on
//! the records): one target is held at a time, so memory is the largest target plus the sites.
//! Records with flag 0x904 or no target are skipped. Mates are paired by flag 0x80, or a name
//! ending ~1 / ~2 (methods.py's own reads). Duplicates are pairs with the same unclipped 5' ends
//! and strands (an absent mate: its RNEXT, PNEXT and strand); methods.py takes the same from
//! the reads' first 20 bases.
//!
//! Without --model, the error model is fitted first, on the targets whose name hashes below F
//! (default 1: all; a second pass over SAM), and written to OUT_PREFIX.model.tsv:
//!   emol  rate  molecule_events  molecule_bases
//!   q     char  e_read  read_errors  read_bases
//!   check char  against_majority  bases  against_majority_close  bases_close
//! e_read per Q char from a read against the rest of its molecule where they agree with the
//! column's majority; e_mol from molecules whose reads agree on a base no other molecule shows;
//! columns of >= 4 molecules. A base's chance of showing a given other base is
//! min(e_read product over its molecule's reads, 0.75) / 3 + e_mol / 3.
//!
//! Per target: --polish sets each consensus column to the base more than half of its molecules
//! (>= 2) show; --div X drops molecules more than X from the consensus; --link moves molecules
//! carrying >= 2 repeated differences (each passing the SNV test against its column's errors),
//! and those sharing such molecules' differences, to another haplotype (their majority), then
//! splits those the same way, up to 3 more haplotypes. Then per alt base any molecule shows, its likelihood
//! under error only and under a real variant at each frequency of FGRID, the Poisson test
//! (>= 5% of molecules, P < 1e-4) and the 3-molecule rule; the test's columns go to a mixture
//! of K <= 4 haplotypes by BIC. P(real) comes from an EM over all of the library's sites
//! (frequency spectrum, library prior, per-target prior shrunk to it).
//!
//! Writes OUT_PREFIX.{snv,cov,msa,link}.tsv in methods.py's columns (msa's component column is
//! the target), and OUT_PREFIX.json: seconds per pass, targets, molecules, sites, EM rounds.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::mpsc;
use std::sync::{Arc, Mutex};
use std::time::Instant;

const MIN_AF: f64 = 0.05;
const MIN_ALT: u32 = 3;
const ALPHA: f64 = 1e-4;
const SHRINK: f64 = 2.0;
const NF: usize = 24;
const MIN_COL_MOLS: u32 = 4;
const DEFAULT_RATE: f64 = 2e-3;

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

fn fgrid() -> [f64; NF] {
    std::array::from_fn(|i| 0.005 * 1.25f64.powi(i as i32))
}

/// A, C, G, T, anything else.
fn sym(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn is_acgt(b: u8) -> bool {
    sym(b) < 4
}

struct Opts {
    polish: bool,
    link: bool,
    div: Option<f64>,
    threads: usize,
    frac: f64,
}

struct Model {
    qrate: [f64; 128],
    emol: f64,
}

impl Model {
    fn rate(&self, q: u8) -> f64 {
        self.qrate[(q & 127) as usize]
    }
    fn pchange(&self, qprod: f64) -> f64 {
        qprod.min(0.75) / 3.0 + self.emol / 3.0
    }
    fn read(path: &Path) -> Res<Model> {
        let mut m = Model {
            qrate: [DEFAULT_RATE; 128],
            emol: 0.0,
        };
        for line in BufReader::new(File::open(path)?).lines() {
            let line = line?;
            let f: Vec<&str> = line.split('\t').collect();
            match f[0] {
                "emol" => m.emol = f[1].parse()?,
                "q" => m.qrate[(f[1].as_bytes()[0] & 127) as usize] = f[2].parse()?,
                _ => {}
            }
        }
        Ok(m)
    }
}

/// One read's aligned bases: (column, base, Q char), substitutions and matches only.
struct Rec {
    qname: String,
    mate: u8,
    obs: Vec<(u32, u8, u8)>,
    five: (i64, bool),
    mate_key: (u64, i64, bool),
    /// the read's first 20 bases as sequenced (methods.py's duplicate key)
    head: u64,
}

fn comp(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        x => x,
    }
}

fn fnv(s: &[u8]) -> u64 {
    s.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ b as u64).wrapping_mul(0x100_0000_01b3)
    })
}

fn parse_rec(line: &str) -> Res<Rec> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 11 {
        return Err(format!("short SAM record: {line}").into());
    }
    let flag: u16 = f[1].parse()?;
    let (mut qname, mut mate) = (f[0].to_string(), if flag & 0x80 != 0 { 2 } else { 1 });
    for (suf, m) in [("~1", 1), ("~2", 2), ("/1", 1), ("/2", 2)] {
        if let Some(q) = f[0].strip_suffix(suf) {
            (qname, mate) = (q.to_string(), m);
        }
    }
    let pos0: i64 = f[3].parse::<i64>()? - 1;
    let (seq, qual) = (f[9].as_bytes(), f[10].as_bytes());
    let (mut r, mut q, mut num) = (pos0, 0usize, 0usize);
    let (mut lead, mut trail, mut first) = (0i64, 0i64, true);
    let mut obs = Vec::with_capacity(seq.len());
    for &ch in f[5].as_bytes() {
        if ch.is_ascii_digit() {
            num = num * 10 + (ch - b'0') as usize;
            continue;
        }
        let n = num;
        num = 0;
        match ch {
            b'M' | b'=' | b'X' => {
                for k in 0..n {
                    let qc = if qual.len() == seq.len() {
                        qual[q + k]
                    } else {
                        b'I'
                    };
                    obs.push(((r + k as i64) as u32, seq[q + k].to_ascii_uppercase(), qc));
                }
                r += n as i64;
                q += n;
            }
            b'I' => q += n,
            b'S' => {
                q += n;
                if first {
                    lead = n as i64;
                } else {
                    trail = n as i64;
                }
            }
            b'D' | b'N' => r += n as i64,
            _ => {}
        }
        first = false;
    }
    let rev = flag & 16 != 0;
    let head = if rev {
        let rc: Vec<u8> = seq.iter().rev().take(20).map(|&b| comp(b)).collect();
        fnv(&rc)
    } else {
        fnv(&seq[..seq.len().min(20)])
    };
    let five = if rev {
        (r + trail, true)
    } else {
        (pos0 - lead, false)
    };
    let rnext = if f[6] == "=" { f[2] } else { f[6] };
    let mate_key = (
        fnv(rnext.as_bytes()),
        f[7].parse().unwrap_or(0),
        flag & 0x20 != 0,
    );
    Ok(Rec {
        qname,
        mate,
        obs,
        five,
        mate_key,
        head,
    })
}

type DupKey = (
    Option<(i64, bool)>,
    Option<(i64, bool)>,
    Option<(u64, i64, bool)>,
);

/// Reads grouped into molecules: a pair's mates, and pairs with the same ends.
fn molecules(recs: Vec<Rec>) -> Vec<Vec<Rec>> {
    let mut frag: Vec<Vec<Rec>> = Vec::new();
    let mut by_name: HashMap<String, usize> = HashMap::new();
    for r in recs {
        let i = *by_name.entry(r.qname.clone()).or_insert_with(|| {
            frag.push(Vec::new());
            frag.len() - 1
        });
        frag[i].push(r);
    }
    let mut mols: Vec<Vec<Rec>> = Vec::new();
    let mut by_key: HashMap<DupKey, usize> = HashMap::new();
    for f in frag {
        // both mates here: their first 20 bases as sequenced; else the ends' positions
        let both = f.iter().any(|r| r.mate == 1) && f.iter().any(|r| r.mate == 2);
        let end = |r: &Rec| if both { (r.head as i64, false) } else { r.five };
        let m1 = f.iter().find(|r| r.mate == 1).map(end);
        let m2 = f.iter().find(|r| r.mate == 2).map(end);
        let absent = if m1.is_none() || m2.is_none() {
            Some(f[0].mate_key)
        } else {
            None
        };
        let i = *by_key.entry((m1, m2, absent)).or_insert_with(|| {
            mols.push(Vec::new());
            mols.len() - 1
        });
        mols[i].extend(f);
    }
    mols
}

/// A molecule's columns: its reads' base where they all agree, with their rates multiplied.
struct Mol {
    cols: Vec<u32>,
    bases: Vec<u8>,
    rates: Vec<f64>,
}

fn merge(reads: &[Rec], m: &Model) -> Mol {
    let mut all: Vec<(u32, u8, f64)> = reads
        .iter()
        .flat_map(|r| r.obs.iter().map(|&(c, b, q)| (c, b, m.rate(q))))
        .collect();
    all.sort_by_key(|x| x.0);
    let mut out = Mol {
        cols: vec![],
        bases: vec![],
        rates: vec![],
    };
    let mut i = 0;
    while i < all.len() {
        let mut j = i;
        let (mut p, mut same) = (1.0, true);
        while j < all.len() && all[j].0 == all[i].0 {
            same &= all[j].1 == all[i].1;
            p *= all[j].2;
            j += 1;
        }
        if same {
            out.cols.push(all[i].0);
            out.bases.push(all[i].1);
            out.rates.push(p);
        }
        i = j;
    }
    out
}

/// Per column of s, molecules showing each symbol.
fn pile<'a>(s: &[u8], mols: impl Iterator<Item = &'a Mol>) -> Vec<[u32; 5]> {
    let mut p = vec![[0u32; 5]; s.len()];
    for m in mols {
        for (&c, &b) in m.cols.iter().zip(&m.bases) {
            if let Some(x) = p.get_mut(c as usize) {
                x[sym(b)] += 1;
            }
        }
    }
    p
}

const ACGT: &[u8; 4] = b"ACGT";

/// s with each column set to the base > half of its molecules (>= 2) show.
fn polish(s: &[u8], mols: &[&Mol]) -> (Vec<u8>, u32) {
    let p = pile(s, mols.iter().copied());
    let (mut x, mut n) = (s.to_vec(), 0);
    for (c, cnt) in p.iter().enumerate() {
        let tot: u32 = cnt.iter().sum();
        let (k, b) = (0..4).map(|i| (cnt[i], ACGT[i])).max().unwrap();
        if b != s[c] && k >= 2 && 2 * k > tot {
            x[c] = b;
            n += 1;
        }
    }
    (x, n)
}

fn divergence(m: &Mol, s: &[u8]) -> f64 {
    let (mut d, mut n) = (0u32, 0u32);
    for (&c, &b) in m.cols.iter().zip(&m.bases) {
        if let Some(&r) = s.get(c as usize) {
            if is_acgt(r) {
                n += 1;
                d += (b != r) as u32;
            }
        }
    }
    if n == 0 { 0.0 } else { d as f64 / n as f64 }
}

/// Molecules of another haplotype (methods.py's linked()): those carrying >= 2 differences from
/// s that are repeated, then every molecule carrying a difference >= 2 of those show, until none
/// join. A difference is repeated when its molecules pass the SNV test against the errors its
/// column's molecules would make (null: column -> expected molecules showing a given other base;
/// none: >= 2 molecules, for the model's own fit).
fn linked(mols: &[&Mol], s: &[u8], null: Option<&HashMap<u32, f64>>) -> HashSet<usize> {
    let alts = |m: &Mol| -> Vec<(u32, u8)> {
        m.cols
            .iter()
            .zip(&m.bases)
            .filter(|&(&c, &b)| is_acgt(b) && s.get(c as usize).is_some_and(|&r| r != b))
            .map(|(&c, &b)| (c, b))
            .collect()
    };
    let per: Vec<Vec<(u32, u8)>> = mols.iter().map(|m| alts(m)).collect();
    let mut rec: HashMap<(u32, u8), u32> = HashMap::new();
    for a in per.iter().flatten() {
        *rec.entry(*a).or_default() += 1;
    }
    rec.retain(|(c, _), n| {
        *n >= 2 && null.is_none_or(|nl| poisson_sf(*n, nl.get(c).copied().unwrap_or(0.0)) < ALPHA)
    });
    let mut off: HashSet<usize> = (0..per.len())
        .filter(|&i| per[i].iter().filter(|a| rec.contains_key(a)).count() >= 2)
        .collect();
    loop {
        let mut cnt: HashMap<(u32, u8), u32> = HashMap::new();
        for &i in &off {
            for a in per[i].iter().filter(|a| rec.contains_key(a)) {
                *cnt.entry(*a).or_default() += 1;
            }
        }
        let more: Vec<usize> = (0..per.len())
            .filter(|i| {
                !off.contains(i) && per[*i].iter().any(|a| cnt.get(a).is_some_and(|&n| n >= 2))
            })
            .collect();
        if more.is_empty() {
            return off;
        }
        off.extend(more);
    }
}

/// Per column, the molecules expected to show one given other base by error.
fn nulls(mols: &[&Mol], m: &Model) -> HashMap<u32, f64> {
    let mut out: HashMap<u32, f64> = HashMap::new();
    for x in mols {
        for (&c, &e) in x.cols.iter().zip(&x.rates) {
            *out.entry(c).or_default() += m.pchange(e);
        }
    }
    out
}

/// Haplotypes other than s's, as (molecule indices into mols, sequence): linked() on mols, its
/// molecules' majority as the sequence, then the same within them (a third strain among the
/// second's molecules), up to `depth` more.
fn split(mols: &[&Mol], s: &[u8], m: &Model, depth: usize) -> Vec<(Vec<usize>, Vec<u8>)> {
    if depth == 0 {
        return vec![];
    }
    let off = linked(mols, s, Some(&nulls(mols, m)));
    if off.is_empty() {
        return vec![];
    }
    let mut ix: Vec<usize> = off.into_iter().collect();
    ix.sort();
    let om: Vec<&Mol> = ix.iter().map(|&i| mols[i]).collect();
    let (seq, _) = polish(s, &om);
    let sub = split(&om, &seq, m, depth - 1);
    let taken: HashSet<usize> = sub.iter().flat_map(|g| g.0.iter().copied()).collect();
    let mut out = vec![(
        (0..ix.len())
            .filter(|j| !taken.contains(j))
            .map(|j| ix[j])
            .collect(),
        seq,
    )];
    out.extend(
        sub.into_iter()
            .map(|(g, q)| (g.into_iter().map(|j| ix[j]).collect(), q)),
    );
    out
}

fn poisson_sf(x: u32, lam: f64) -> f64 {
    let (mut term, mut cdf) = ((-lam).exp(), 0.0);
    for k in 0..x {
        cdf += term;
        term *= lam / (k + 1) as f64;
    }
    (1.0 - cdf).max(0.0)
}

fn median(mut v: Vec<f64>) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

struct Site {
    t: u32,
    c: u32,
    r: u8,
    a: u8,
    x: u32,
    n: u32,
    d: [f32; NF], // log P(... | real at FGRID[i]) - log P(... | error only)
    llr: f32,     // flat spectrum, for reading
    test: bool,
    min3: bool,
    div: f32,
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// methods.py's mixture with emix: reads [(column index, base, rate)], K <= 4 by BIC.
fn mixture(
    reads: &[Vec<(usize, u8, f64)>],
    ref_: &[u8],
    m: &Model,
    seed: u64,
) -> Vec<(f64, Vec<u8>)> {
    let (n, nc) = (reads.len(), ref_.len());
    let lpr = |h: u8, b: u8, e: f64| -> f64 {
        let p = m.pchange(e);
        if h == b {
            (1.0 - 3.0 * p).max(1e-12).ln()
        } else {
            p.ln()
        }
    };
    let mut rng = Rng(seed);
    let mut best: Option<(f64, Vec<f64>, Vec<Vec<u8>>)> = None;
    for k in 1..=4usize {
        if n < k {
            break;
        }
        let mut top: Option<(f64, Vec<f64>, Vec<Vec<u8>>)> = None;
        for _ in 0..8 {
            let mut pick: Vec<usize> = Vec::new();
            while pick.len() < k {
                let i = rng.below(n);
                if !pick.contains(&i) {
                    pick.push(i);
                }
            }
            let mut haps: Vec<Vec<u8>> = pick
                .iter()
                .map(|&i| {
                    let mut h = ref_.to_vec();
                    for &(c, b, _) in &reads[i] {
                        h[c] = b;
                    }
                    h
                })
                .collect();
            let mut pi = vec![1.0 / k as f64; k];
            let mut ll = 0.0;
            let mut resp = vec![0.0; n * k];
            for _ in 0..60 {
                ll = 0.0;
                for (i, rd) in reads.iter().enumerate() {
                    let lk: Vec<f64> = (0..k)
                        .map(|h| {
                            pi[h].ln()
                                + rd.iter()
                                    .map(|&(c, b, e)| lpr(haps[h][c], b, e))
                                    .sum::<f64>()
                        })
                        .collect();
                    let mx = lk.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    let z: f64 = lk.iter().map(|x| (x - mx).exp()).sum();
                    ll += mx + z.ln();
                    for h in 0..k {
                        resp[i * k + h] = (lk[h] - mx).exp() / z;
                    }
                }
                for h in 0..k {
                    pi[h] = ((0..n).map(|i| resp[i * k + h]).sum::<f64>() / n as f64).max(1e-9);
                    let mut w = vec![[0.0f64; 5]; nc];
                    for (i, rd) in reads.iter().enumerate() {
                        for &(c, b, _) in rd {
                            w[c][sym(b)] += resp[i * k + h];
                        }
                    }
                    for c in 0..nc {
                        let (j, &x) = w[c]
                            .iter()
                            .enumerate()
                            .max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(&a.0)))
                            .unwrap();
                        if x > 0.0 && j < 4 {
                            haps[h][c] = ACGT[j];
                        }
                    }
                }
            }
            if top.as_ref().is_none_or(|t| ll > t.0) {
                top = Some((ll, pi, haps));
            }
        }
        let (ll, pi, haps) = top.unwrap();
        let bic = -2.0 * ll + (k * nc + k - 1) as f64 * (n.max(2) as f64).ln();
        if best.as_ref().is_none_or(|b| bic < b.0) {
            best = Some((bic, pi, haps));
        }
    }
    let (_, pi, haps) = best.unwrap();
    pi.into_iter().zip(haps).collect()
}

struct TargetOut {
    haps: Vec<(f64, Vec<u8>)>,
    link: Option<(usize, usize, usize, u32, usize)>,
    sites: Vec<Site>,
    covered: u32,
    mols: usize,
}

fn call_target(ti: u32, name: &str, s0: &[u8], recs: Vec<Rec>, m: &Model, o: &Opts) -> TargetOut {
    let all: Vec<Mol> = molecules(recs).iter().map(|r| merge(r, m)).collect();
    let nm = all.len();
    let mut mols: Vec<&Mol> = all.iter().collect();
    let (s, npol) = if o.polish {
        polish(s0, &mols)
    } else {
        (s0.to_vec(), 0)
    };
    let mut divs: Vec<f64> = mols.iter().map(|x| divergence(x, &s)).collect();
    if let Some(dm) = o.div {
        let keep: Vec<bool> = divs.iter().map(|&d| d <= dm).collect();
        mols = mols
            .into_iter()
            .zip(&keep)
            .filter(|x| *x.1)
            .map(|x| x.0)
            .collect();
        divs = divs
            .into_iter()
            .zip(&keep)
            .filter(|x| *x.1)
            .map(|x| x.0)
            .collect();
    }
    let mut others: Vec<(f64, Vec<u8>)> = Vec::new();
    let mut link = None;
    if o.link {
        let groups = split(&mols, &s, m, 3);
        let n0 = mols.len();
        let off: HashSet<usize> = groups.iter().flat_map(|g| g.0.iter().copied()).collect();
        let ocols = groups
            .iter()
            .map(|(_, q)| q.iter().zip(&s).filter(|(a, b)| a != b).count())
            .sum();
        others = groups
            .into_iter()
            .filter(|g| !g.0.is_empty())
            .map(|(g, q)| (g.len() as f64 / n0 as f64, q))
            .collect();
        let keep: Vec<bool> = (0..n0).map(|i| !off.contains(&i)).collect();
        mols = mols
            .into_iter()
            .zip(&keep)
            .filter(|x| *x.1)
            .map(|x| x.0)
            .collect();
        divs = divs
            .into_iter()
            .zip(&keep)
            .filter(|x| *x.1)
            .map(|x| x.0)
            .collect();
        link = Some((n0, off.len(), ocols, npol, others.len()));
    } else if o.polish {
        link = Some((mols.len(), 0, 0, npol, 0));
    }
    // column-major: per column, (molecule, base, rate)
    let mut bycol: Vec<Vec<(u32, u8, f64)>> = vec![Vec::new(); s.len()];
    for (i, x) in mols.iter().enumerate() {
        for ((&c, &b), &e) in x.cols.iter().zip(&x.bases).zip(&x.rates) {
            if let Some(v) = bycol.get_mut(c as usize) {
                v.push((i as u32, b, e));
            }
        }
    }
    let grid = fgrid();
    let (mut sites, mut covered, mut cols) = (Vec::new(), 0u32, Vec::new());
    for (c, obs) in bycol.iter().enumerate() {
        if obs.is_empty() {
            continue;
        }
        let mut cnt = [0u32; 5];
        for &(_, b, _) in obs {
            cnt[sym(b)] += 1;
        }
        let tot: u32 = cnt.iter().sum();
        let r = s[c];
        if is_acgt(r) {
            covered += 1;
        }
        let mut variable = false;
        for (j, &a) in ACGT.iter().enumerate() {
            let x = cnt[j];
            if a == r || x == 0 {
                continue;
            }
            let null: f64 = obs.iter().map(|o| m.pchange(o.2)).sum();
            let test = x as f64 >= MIN_AF * tot as f64 && poisson_sf(x, null) < ALPHA;
            variable |= test;
            if !is_acgt(r) {
                continue;
            }
            let (mut l0, mut l1) = (0.0, [0.0f64; NF]);
            for &(_, b, e) in obs {
                let p = m.pchange(e);
                if b == a {
                    l0 += p.ln();
                    for (k, f) in grid.iter().enumerate() {
                        l1[k] += (f + (1.0 - f) * p).ln();
                    }
                } else {
                    l0 += (1.0 - p).ln();
                    for (k, f) in grid.iter().enumerate() {
                        l1[k] += ((1.0 - f) * (1.0 - p)).ln();
                    }
                }
            }
            let mx = l1.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let llr = mx + (l1.iter().map(|v| (v - mx).exp()).sum::<f64>() / NF as f64).ln() - l0;
            let div = median(
                obs.iter()
                    .filter(|o| o.1 == a)
                    .map(|o| divs[o.0 as usize])
                    .collect(),
            );
            sites.push(Site {
                t: ti,
                c: c as u32,
                r,
                a,
                x,
                n: tot,
                d: std::array::from_fn(|k| (l1[k] - l0) as f32),
                llr: llr as f32,
                test,
                min3: x as f64 >= MIN_AF * tot as f64 && x >= MIN_ALT,
                div: div as f32,
            });
        }
        if variable {
            cols.push(c);
        }
    }
    let mut haps = vec![(1.0, s.clone())];
    if !cols.is_empty() {
        let ix: HashMap<usize, usize> = cols.iter().enumerate().map(|(i, &c)| (c, i)).collect();
        let mut reads: Vec<Vec<(usize, u8, f64)>> = vec![Vec::new(); mols.len()];
        for &c in &cols {
            for &(i, b, e) in &bycol[c] {
                reads[i as usize].push((ix[&c], b, e));
            }
        }
        reads.retain(|r| !r.is_empty());
        let ref_: Vec<u8> = cols.iter().map(|&c| s[c]).collect();
        haps = mixture(&reads, &ref_, m, fnv(name.as_bytes()))
            .into_iter()
            .map(|(p, h)| {
                let mut x = s.clone();
                for (i, &c) in cols.iter().enumerate() {
                    x[c] = h[i];
                }
                (p, x)
            })
            .collect();
        haps.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)));
    }
    let w: f64 = others.iter().map(|x| x.0).sum();
    haps = haps.into_iter().map(|(p, x)| (p * (1.0 - w), x)).collect();
    haps.extend(others);
    TargetOut {
        haps,
        link,
        sites,
        covered,
        mols: nm,
    }
}

/// A molecule's columns with its reads' (base, Q char) each, in read order.
type ReadCols = Vec<(u32, Vec<(u8, u8)>)>;
/// One thread's share of an EM round: sum P (library prior), sum P (target prior), sum P x
/// spectrum responsibilities, per-target sum P.
type EmPart = (f64, f64, [f64; NF], HashMap<u32, f64>);

/// The error-model counts of one target (methods.py's estimate()).
#[derive(Default)]
struct Counts {
    rd: HashMap<u8, u64>,
    rn: HashMap<u8, u64>,
    me: u64,
    mn: u64,
    td: HashMap<u8, [u64; 4]>,
}

fn model_target(recs: Vec<Rec>, o: &Opts) -> Counts {
    let groups = molecules(recs);
    // per molecule, per column: the reads' (base, Q char), in read order
    let per: Vec<ReadCols> = groups
        .iter()
        .map(|reads| {
            let mut all: Vec<(u32, u8, u8)> =
                reads.iter().flat_map(|r| r.obs.iter().copied()).collect();
            all.sort_by_key(|x| x.0);
            let mut out: Vec<(u32, Vec<(u8, u8)>)> = Vec::new();
            for (c, b, q) in all {
                match out.last_mut() {
                    Some(l) if l.0 == c => l.1.push((b, q)),
                    _ => out.push((c, vec![(b, q)])),
                }
            }
            out
        })
        .collect();
    let mut pile: HashMap<u32, [u32; 5]> = HashMap::new();
    for cols in &per {
        for (c, os) in cols {
            if os.iter().all(|o| o.0 == os[0].0) {
                pile.entry(*c).or_default()[sym(os[0].0)] += 1;
            }
        }
    }
    let major: HashMap<u32, u8> = pile
        .iter()
        .map(|(&c, cnt)| {
            let j = (0..5)
                .max_by(|&a, &b| cnt[a].cmp(&cnt[b]).then(b.cmp(&a)))
                .unwrap();
            (c, if j < 4 { ACGT[j] } else { b'N' })
        })
        .collect();
    let first = |cols: &ReadCols| Mol {
        cols: cols.iter().map(|x| x.0).collect(),
        bases: cols.iter().map(|x| x.1[0].0).collect(),
        rates: vec![],
    };
    let firsts: Vec<Mol> = per.iter().map(first).collect();
    let max_col = major.keys().copied().max().map_or(0, |c| c as usize + 1);
    let mut mref = vec![b'N'; max_col];
    for (&c, &b) in &major {
        mref[c as usize] = b;
    }
    let off = if o.link {
        linked(&firsts.iter().collect::<Vec<_>>(), &mref, None)
    } else {
        HashSet::new()
    };
    let mut n = Counts::default();
    for (i, cols) in per.iter().enumerate() {
        let close = if o.link {
            !off.contains(&i)
        } else {
            divergence(&firsts[i], &mref) <= o.div.unwrap_or(0.03)
        };
        if (o.div.is_some() || o.link) && !close {
            continue;
        }
        for (c, os) in cols {
            let cnt = pile.get(c).copied().unwrap_or_default();
            if cnt.iter().sum::<u32>() < MIN_COL_MOLS {
                continue;
            }
            let r = major[c];
            for &(b, q) in os {
                let t = n.td.entry(q).or_default();
                t[1] += 1;
                t[0] += (b != r) as u64;
                t[3] += close as u64;
                t[2] += (close && b != r) as u64;
            }
            if os.len() < 2 {
                continue; // one read: its error is not told from the molecule's
            }
            for (i, &(b, q)) in os.iter().enumerate() {
                if os.iter().enumerate().all(|(j, o)| j == i || o.0 == r) {
                    *n.rn.entry(q).or_default() += 1;
                    *n.rd.entry(q).or_default() += (b != r) as u64;
                }
            }
            let b = os[0].0;
            if os.iter().any(|o| o.0 != b) {
                continue;
            }
            n.mn += 1;
            if b != r && cnt[sym(b)] == 1 {
                n.me += 1;
            }
        }
    }
    n
}

fn read_fasta(path: &Path) -> Res<Vec<(String, Vec<u8>)>> {
    let mut out: Vec<(String, Vec<u8>)> = Vec::new();
    for line in BufReader::new(File::open(path)?).lines() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            out.push((
                h.split_whitespace().next().unwrap_or("").to_string(),
                Vec::new(),
            ));
        } else if let Some(l) = out.last_mut() {
            l.1.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    Ok(out)
}

/// Every target block of SAM (records of one target together) through work, on threads.
fn each_target<R: Send>(
    sam: &Path,
    index: &HashMap<String, usize>,
    threads: usize,
    keep: impl Fn(usize) -> bool,
    work: impl Fn(usize, Vec<Rec>) -> R + Sync,
) -> Res<Vec<(usize, R)>> {
    let (tx, rx) = mpsc::sync_channel::<(usize, Vec<String>)>(threads * 2);
    let rx = Arc::new(Mutex::new(rx));
    let (otx, orx) = mpsc::channel::<(usize, Res<R>)>();
    std::thread::scope(|sc| -> Res<()> {
        for _ in 0..threads {
            let (rx, otx, work) = (Arc::clone(&rx), otx.clone(), &work);
            sc.spawn(move || {
                loop {
                    let job = rx.lock().unwrap().recv();
                    let Ok((t, lines)) = job else { break };
                    let recs: Res<Vec<Rec>> = lines.iter().map(|l| parse_rec(l)).collect();
                    let _ = otx.send((t, recs.map(|r| work(t, r))));
                }
            });
        }
        drop(otx);
        let (mut cur, mut block, mut done) = (None::<usize>, Vec::new(), HashSet::new());
        for line in BufReader::with_capacity(1 << 20, File::open(sam)?).lines() {
            let line = line?;
            if line.starts_with('@') {
                continue;
            }
            let mut f = line.splitn(4, '\t');
            let (_, flag, rname) = (f.next(), f.next(), f.next().unwrap_or("*"));
            let flag: u16 = flag.unwrap_or("4").parse()?;
            if flag & 0x904 != 0 || rname == "*" {
                continue;
            }
            let t = *index
                .get(rname)
                .ok_or_else(|| format!("{rname} is not in the consensuses"))?;
            if cur != Some(t) {
                if let Some(c) = cur {
                    done.insert(c);
                    if keep(c) {
                        tx.send((c, std::mem::take(&mut block)))?;
                    }
                    block.clear();
                }
                if done.contains(&t) {
                    return Err(
                        format!("{rname} again after other targets: sort SAM by target").into(),
                    );
                }
                cur = Some(t);
            }
            if keep(t) {
                block.push(line);
            }
        }
        if let Some(c) = cur {
            if keep(c) {
                tx.send((c, block))?;
            }
        }
        drop(tx);
        Ok(())
    })?;
    orx.into_iter().map(|(t, r)| r.map(|r| (t, r))).collect()
}

fn fit_model(
    sam: &Path,
    names: &[String],
    index: &HashMap<String, usize>,
    o: &Opts,
    out: &Path,
) -> Res<(Model, usize)> {
    let keep = |t: usize| (fnv(names[t].as_bytes()) as f64 / u64::MAX as f64) < o.frac;
    let parts = each_target(sam, index, o.threads, keep, |_, recs| model_target(recs, o))?;
    let mut n = Counts::default();
    for (_, p) in &parts {
        for (q, v) in &p.rd {
            *n.rd.entry(*q).or_default() += v;
        }
        for (q, v) in &p.rn {
            *n.rn.entry(*q).or_default() += v;
        }
        for (q, v) in &p.td {
            let t = n.td.entry(*q).or_default();
            for i in 0..4 {
                t[i] += v[i];
            }
        }
        n.me += p.me;
        n.mn += p.mn;
    }
    let mut m = Model {
        qrate: [DEFAULT_RATE; 128],
        emol: n.me as f64 / n.mn.max(1) as f64,
    };
    let mut w = BufWriter::new(File::create(out)?);
    writeln!(w, "emol\t{:.4e}\t{}\t{}", m.emol, n.me, n.mn)?;
    let mut qs: Vec<u8> = n.rn.keys().copied().collect();
    qs.sort();
    for q in qs {
        let (d, t) = (n.rd.get(&q).copied().unwrap_or(0), n.rn[&q]);
        m.qrate[(q & 127) as usize] = (d + 1) as f64 / (t + 1) as f64;
        writeln!(
            w,
            "q\t{}\t{:.4e}\t{d}\t{t}",
            q as char,
            m.qrate[(q & 127) as usize]
        )?;
    }
    let mut qs: Vec<u8> = n.td.keys().copied().collect();
    qs.sort();
    for q in qs {
        let t = n.td[&q];
        writeln!(
            w,
            "check\t{}\t{:.4e}\t{}\t{:.4e}\t{}",
            q as char,
            t[0] as f64 / t[1].max(1) as f64,
            t[1],
            t[2] as f64 / t[3].max(1) as f64,
            t[3]
        )?;
    }
    Ok((m, parts.len()))
}

/// P(real) per site (methods.py's posteriors()): (with the library prior, with the per-target
/// prior, the library prior, the spectrum, rounds).
fn posteriors(
    sites: &[Site],
    chances: &HashMap<u32, f64>,
    threads: usize,
) -> (Vec<f64>, Vec<f64>, f64, Vec<f64>, usize) {
    let post = |llr: f64, prior: f64| {
        1.0 / (1.0 + (-(llr.clamp(-700.0, 700.0))).exp() * (1.0 - prior) / prior)
    };
    let total: f64 = chances.values().sum();
    let mut w = vec![1.0 / NF as f64; NF];
    let mut lib = 1e-3;
    let mut tp: HashMap<u32, f64> = chances.keys().map(|&g| (g, lib)).collect();
    let llr_of = |s: &Site, lw: &[f64]| -> (f64, [f64; NF]) {
        let mut v = [0.0; NF];
        for i in 0..NF {
            v[i] = s.d[i] as f64 + lw[i];
        }
        let mx = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let z: f64 = v.iter().map(|x| (x - mx).exp()).sum();
        let mut r = [0.0; NF];
        for i in 0..NF {
            r[i] = (v[i] - mx).exp() / z;
        }
        (mx + z.ln(), r)
    };
    let chunk = sites.len().div_ceil(threads.max(1)).max(1);
    let mut rounds = 0;
    for _ in 0..200 {
        rounds += 1;
        let lw: Vec<f64> = w.iter().map(|x| x.ln()).collect();
        // per thread: sum pl, sum pt, sum pt * resp, per-target sum pt
        let parts: Vec<EmPart> = std::thread::scope(|sc| {
            let hs: Vec<_> = sites
                .chunks(chunk)
                .map(|ch| {
                    let (lw, tp, lib) = (&lw, &tp, lib);
                    sc.spawn(move || {
                        let (mut spl, mut spt, mut acc, mut tot) =
                            (0.0, 0.0, [0.0; NF], HashMap::new());
                        for s in ch {
                            let (llr, r) = llr_of(s, lw);
                            let pt = post(llr, tp[&s.t]);
                            spl += post(llr, lib);
                            spt += pt;
                            for i in 0..NF {
                                acc[i] += pt * r[i];
                            }
                            *tot.entry(s.t).or_insert(0.0) += pt;
                        }
                        (spl, spt, acc, tot)
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let (mut spl, mut spt, mut acc, mut tot) =
            (0.0, 0.0, [0.0; NF], HashMap::<u32, f64>::new());
        for (a, b, c, d) in parts {
            spl += a;
            spt += b;
            for i in 0..NF {
                acc[i] += c[i];
            }
            for (g, v) in d {
                *tot.entry(g).or_insert(0.0) += v;
            }
        }
        let lib2 = (spl / total.max(1.0)).clamp(1e-7, 0.5);
        let w2: Vec<f64> = (0..NF)
            .map(|i| (acc[i] + 0.1) / (spt + 0.1 * NF as f64))
            .collect();
        let change = w2
            .iter()
            .zip(&w)
            .map(|(a, b)| (a - b).abs())
            .fold((lib2 / lib - 1.0).abs(), f64::max);
        lib = lib2;
        w = w2;
        tp = chances
            .iter()
            .map(|(&g, &c)| {
                (
                    g,
                    (tot.get(&g).copied().unwrap_or(0.0) + SHRINK) / (c + SHRINK / lib),
                )
            })
            .collect();
        if change < 1e-7 {
            break;
        }
    }
    let lw: Vec<f64> = w.iter().map(|x| x.ln()).collect();
    let (pl, pt) = sites
        .iter()
        .map(|s| {
            let (llr, _) = llr_of(s, &lw);
            (post(llr, lib), post(llr, tp[&s.t]))
        })
        .unzip();
    (pl, pt, lib, w, rounds)
}

/// %g-like: n significant digits.
fn g(x: f64, n: usize) -> String {
    if x == 0.0 {
        return "0".into();
    }
    let e = x.abs().log10().floor() as i32;
    if (-5..n as i32).contains(&e) {
        let s = format!("{:.*}", (n as i32 - 1 - e).max(0) as usize, x);
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    } else {
        format!("{:.*e}", n - 1, x)
    }
}

fn main() -> Res<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut pos = Vec::new();
    let mut o = Opts {
        polish: false,
        link: false,
        div: None,
        threads: std::thread::available_parallelism().map_or(1, |n| n.get()),
        frac: 1.0,
    };
    let mut model_path = None;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("{a} needs a value"));
        match a.as_str() {
            "--polish" => o.polish = true,
            "--link" => o.link = true,
            "--div" => o.div = Some(val()?.parse()?),
            "--threads" => o.threads = val()?.parse()?,
            "--frac" => o.frac = val()?.parse()?,
            "--model" => model_path = Some(val()?.clone()),
            _ if a.starts_with("--") => return Err(format!("unknown option {a}").into()),
            _ => pos.push(a.clone()),
        }
    }
    let [cons, sam, prefix] = pos.as_slice() else {
        return Err("usage: molpile CONS.fna SAM OUT_PREFIX [--model M.tsv | --frac F] [--polish] [--link] [--div X] [--threads N]".into());
    };
    let (sam, out) = (Path::new(sam), |ext: &str| format!("{prefix}.{ext}"));
    let seqs = read_fasta(Path::new(cons))?;
    let names: Vec<String> = seqs.iter().map(|x| x.0.clone()).collect();
    let index: HashMap<String, usize> = names
        .iter()
        .enumerate()
        .map(|(i, n)| (n.clone(), i))
        .collect();

    let t0 = Instant::now();
    let (m, model_targets) = match &model_path {
        Some(p) => (Model::read(Path::new(p))?, 0),
        None => fit_model(sam, &names, &index, &o, Path::new(&out("model.tsv")))?,
    };
    let t1 = Instant::now();
    let mut res = each_target(
        sam,
        &index,
        o.threads,
        |_| true,
        |t, recs| call_target(t as u32, &names[t], &seqs[t].1, recs, &m, &o),
    )?;
    res.sort_by_key(|x| x.0);
    let t2 = Instant::now();

    let mut sites: Vec<Site> = Vec::new();
    let mut chances: HashMap<u32, f64> = HashMap::new();
    let (mut msa, mut lnk, mut cov) = (
        BufWriter::new(File::create(out("msa.tsv"))?),
        Vec::new(),
        BufWriter::new(File::create(out("cov.tsv"))?),
    );
    let mut seen = vec![false; names.len()];
    let mut nmols = 0;
    for (t, r) in res.iter_mut() {
        seen[*t] = true;
        nmols += r.mols;
        for (h, (p, x)) in r.haps.iter().enumerate() {
            writeln!(
                msa,
                "{0}\t{0}\t{h}\t{p:.4}\t{1}",
                names[*t],
                String::from_utf8_lossy(x)
            )?;
        }
        if let Some(l) = r.link {
            lnk.push((*t, l));
        }
        if r.covered > 0 {
            chances.insert(*t as u32, 3.0 * r.covered as f64);
            writeln!(cov, "{}\t{}", names[*t], r.covered)?;
        }
        sites.append(&mut r.sites);
    }
    for (_, s) in seqs.iter().enumerate().filter(|(t, _)| !seen[*t]) {
        writeln!(
            msa,
            "{0}\t{0}\t0\t1.0000\t{1}",
            s.0,
            String::from_utf8_lossy(&s.1)
        )?;
    }
    if o.polish || o.link {
        let mut w = BufWriter::new(File::create(out("link.tsv"))?);
        writeln!(
            w,
            "target\tmol\tother_mol\tother_cols\tpolished\tother_haps"
        )?;
        for (t, (a, b, c, d, e)) in lnk {
            writeln!(w, "{}\t{a}\t{b}\t{c}\t{d}\t{e}", names[t])?;
        }
    }
    let (pl, pt, prior, w, rounds) = posteriors(&sites, &chances, o.threads);
    let grid = fgrid();
    let mut snv = BufWriter::new(File::create(out("snv.tsv"))?);
    let spec: Vec<String> = grid
        .iter()
        .zip(&w)
        .filter(|x| *x.1 > 0.02)
        .map(|(f, x)| format!("{}:{x:.2}", g(*f, 3)))
        .collect();
    writeln!(
        snv,
        "# library prior {prior:.3e}; spectrum {}",
        spec.join(" ")
    )?;
    writeln!(
        snv,
        "target\tcol\tref\talt\talt_mol\tmol\tllr\tp_real\tp_real_t\ttest\tmin_alt\talt_div"
    )?;
    for ((s, p1), p2) in sites.iter().zip(&pl).zip(&pt) {
        writeln!(
            snv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{:.4}",
            names[s.t as usize],
            s.c,
            s.r as char,
            s.a as char,
            s.x,
            s.n,
            s.llr,
            g(*p1, 4),
            g(*p2, 4),
            s.test as u8,
            s.min3 as u8,
            s.div
        )?;
    }
    let t3 = Instant::now();
    let mut j = BufWriter::new(File::create(out("json"))?);
    writeln!(
        j,
        "{{\"model_seconds\": {:.2}, \"model_targets\": {model_targets}, \"call_seconds\": {:.2}, \
         \"posterior_seconds\": {:.2}, \"targets\": {}, \"molecules\": {nmols}, \"sites\": {}, \
         \"em_rounds\": {rounds}, \"threads\": {}}}",
        (t1 - t0).as_secs_f64(),
        (t2 - t1).as_secs_f64(),
        (t3 - t2).as_secs_f64(),
        res.len(),
        sites.len(),
        o.threads
    )?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mol(pairs: &[(u32, u8)]) -> Mol {
        Mol {
            cols: pairs.iter().map(|x| x.0).collect(),
            bases: pairs.iter().map(|x| x.1).collect(),
            rates: vec![1e-4; pairs.len()],
        }
    }

    #[test]
    fn polish_takes_a_strict_majority_of_two_or_more() {
        let s = b"AAAAAAAAAA";
        let three: Vec<Mol> = [b'C', b'C', b'C', b'A']
            .iter()
            .map(|&b| mol(&[(2, b)]))
            .collect();
        assert_eq!(
            polish(s, &three.iter().collect::<Vec<_>>()),
            (b"AACAAAAAAA".to_vec(), 1)
        );
        let tie: Vec<Mol> = [b'C', b'A'].iter().map(|&b| mol(&[(2, b)])).collect();
        assert_eq!(polish(s, &tie.iter().collect::<Vec<_>>()).1, 0);
        assert_eq!(polish(s, &[&mol(&[(2, b'C')])]).1, 0);
    }

    #[test]
    fn link_takes_a_relatives_molecules_not_errors_or_an_snv() {
        let s = b"AAAAAAAAAA";
        let base: Vec<(u32, u8)> = (0..10).map(|c| (c, b'A')).collect();
        let with = |alts: &[(u32, u8)]| {
            let mut v = base.clone();
            for &(c, b) in alts {
                v[c as usize] = (c, b);
            }
            mol(&v)
        };
        let mut mols: Vec<Mol> = (0..8).map(|_| mol(&base)).collect();
        mols.extend([with(&[(1, b'G')]), with(&[(1, b'G')]), with(&[(7, b'T')])]); // errors
        mols.extend((0..3).map(|_| with(&[(5, b'C')]))); // a real SNV on s
        mols.extend((0..3).map(|_| with(&[(3, b'G'), (8, b'C')]))); // a relative
        mols.push(mol(&[(3, b'G'), (4, b'A')])); // a relative's molecule with one of its differences
        let refs: Vec<&Mol> = mols.iter().collect();
        let mut off: Vec<usize> = linked(&refs, s, None).into_iter().collect();
        off.sort();
        assert_eq!(off, vec![14, 15, 16, 17]);
        // past the test at a high expected error count, two molecules are not a repeat
        let busy: HashMap<u32, f64> = (0..10).map(|c| (c, 5.0)).collect();
        assert!(linked(&refs, s, Some(&busy)).is_empty());
    }
}
