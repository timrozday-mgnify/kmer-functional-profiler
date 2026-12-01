//! Every read against a sample's reference proteins by spaced seeds (docs/pfam-anchor-plan.md,
//! "Mapping every read to the lookup's proteins", option 3), to time each seed shape against
//! DIAMOND on the same reads.
//!
//!   seedmap REF.faa SHAPES OUT_PREFIX READS_1.fastq.gz [READS_2.fastq.gz ...]
//!
//! SHAPES: one or more spaced shapes joined by commas (`10110001`, `110100011,110010101`,
//! `11111`). The index holds every window of every reference protein, a shape at a time, as a
//! sorted array of positions by key. Each read is translated in six frames; a frame's seeds that
//! fall on one diagonal of one protein at read positions a shape's span apart or more make a
//! candidate (the two-seed filter), and each candidate goes to `seed_align` (contiguous k-mer chains, fill,
//! X-drop). Writes OUT_PREFIX.rN.tsv for the Nth reads file, DIAMOND's
//! `qseqid sseqid pident length bitscore btop`, every hit with E <= 0.001 within 10% of the
//! mate's best bit score (`--top 10`), and OUT_PREFIX.json: index build seconds and bytes,
//! keys masked, mates, mates aligned, candidates and seconds a stage.
//!
//! Environment: RAYON_NUM_THREADS (default every CPU; seed_align reads it too), MAXOCC (a key with more positions is not used,
//! default 2000), MAXCAND (candidates a mate, the most seeded first, default 64), CHAIN_K
//! (seed_align's k-mer, default 3).

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::time::Instant;

use kmer_functional_profiler_core::{GeneticCode, SeedParams, seed_align, six_frames};
use needletail::parse_fastx_file;

const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
const BLOSUM62: [[i8; 20]; 20] = [
    [
        4, 0, -2, -1, -2, 0, -2, -1, -1, -1, -1, -2, -1, -1, -1, 1, 0, 0, -3, -2,
    ],
    [
        0, 9, -3, -4, -2, -3, -3, -1, -3, -1, -1, -3, -3, -3, -3, -1, -1, -1, -2, -2,
    ],
    [
        -2, -3, 6, 2, -3, -1, -1, -3, -1, -4, -3, 1, -1, 0, -2, 0, -1, -3, -4, -3,
    ],
    [
        -1, -4, 2, 5, -3, -2, 0, -3, 1, -3, -2, 0, -1, 2, 0, 0, -1, -2, -3, -2,
    ],
    [
        -2, -2, -3, -3, 6, -3, -1, 0, -3, 0, 0, -3, -4, -3, -3, -2, -2, -1, 1, 3,
    ],
    [
        0, -3, -1, -2, -3, 6, -2, -4, -2, -4, -3, 0, -2, -2, -2, 0, -2, -3, -2, -3,
    ],
    [
        -2, -3, -1, 0, -1, -2, 8, -3, -1, -3, -2, 1, -2, 0, 0, -1, -2, -3, -2, 2,
    ],
    [
        -1, -1, -3, -3, 0, -4, -3, 4, -3, 2, 1, -3, -3, -3, -3, -2, -1, 3, -3, -1,
    ],
    [
        -1, -3, -1, 1, -3, -2, -1, -3, 5, -2, -1, 0, -1, 1, 2, 0, -1, -2, -3, -2,
    ],
    [
        -1, -1, -4, -3, 0, -4, -3, 2, -2, 4, 2, -3, -3, -2, -2, -2, -1, 1, -2, -1,
    ],
    [
        -1, -1, -3, -2, 0, -3, -2, 1, -1, 2, 5, -2, -2, 0, -1, -1, -1, 1, -1, -1,
    ],
    [
        -2, -3, 1, 0, -3, 0, 1, -3, 0, -3, -2, 6, -2, 0, 0, 1, 0, -3, -4, -2,
    ],
    [
        -1, -3, -1, -1, -4, -2, -2, -3, -1, -3, -2, -2, 7, -1, -2, -1, -1, -2, -4, -3,
    ],
    [
        -1, -3, 0, 2, -3, -2, 0, -3, 1, -2, 0, 0, -1, 5, 1, 0, -1, -2, -2, -1,
    ],
    [
        -1, -3, -2, 0, -3, -2, 0, -3, 2, -2, -1, 0, -2, 1, 5, -1, -1, -3, -3, -2,
    ],
    [
        1, -1, 0, 0, -2, 0, -1, -2, 0, -2, -1, 1, -1, 0, -1, 4, 1, -2, -3, -2,
    ],
    [
        0, -1, -1, -1, -2, -2, -2, -1, -1, -1, -1, 0, -1, -1, -1, 1, 5, 0, -2, -2,
    ],
    [
        0, -1, -3, -2, -1, -3, -3, 3, -2, 1, 1, -3, -2, -2, -3, -2, 0, 4, -3, -1,
    ],
    [
        -3, -2, -4, -3, 1, -2, -2, -3, -3, -2, -1, -4, -4, -2, -3, -3, -2, -3, 11, 2,
    ],
    [
        -2, -2, -3, -2, 3, -3, 2, -1, -2, -1, -1, -2, -3, -1, -2, -2, -2, -1, 2, 7,
    ],
];
// DIAMOND's BLOSUM62 11/1 statistics
const LAMBDA: f64 = 0.267;
const K: f64 = 0.041;

/// The 0..20 code of each byte, 255 for anything else (X, stops).
fn codes() -> [u8; 256] {
    let mut c = [255u8; 256];
    for (i, &a) in AA.iter().enumerate() {
        c[a as usize] = i as u8;
        c[a.to_ascii_lowercase() as usize] = i as u8;
    }
    c
}

/// seed_align's matrix: BLOSUM62 by byte pair, -1 for X, -4 against a stop.
fn matrix() -> Vec<i8> {
    let c = codes();
    let mut m = vec![-1i8; 1 << 16];
    for a in 0..256usize {
        for b in 0..256usize {
            let (x, y) = (c[a], c[b]);
            m[a << 8 | b] = if a == b'*' as usize || b == b'*' as usize {
                -4
            } else if x < 20 && y < 20 {
                BLOSUM62[x as usize][y as usize]
            } else {
                -1
            };
        }
    }
    m
}

/// A shape's offsets: where its 1s are.
fn offsets(shape: &str) -> (Vec<usize>, usize) {
    let o: Vec<usize> = shape
        .bytes()
        .enumerate()
        .filter(|x| x.1 == b'1')
        .map(|x| x.0)
        .collect();
    assert!(
        !o.is_empty() && shape.bytes().all(|b| b == b'0' || b == b'1'),
        "shape {shape}: 0s and 1s"
    );
    (o, shape.len())
}

/// The key of the window at `s[i..]`, None when a sampled residue is not one of the 20.
#[inline]
fn key(s: &[u8], i: usize, off: &[usize], c: &[u8; 256]) -> Option<usize> {
    let mut k = 0usize;
    for &o in off {
        let x = c[s[i + o] as usize];
        if x >= 20 {
            return None;
        }
        k = k * 20 + x as usize;
    }
    Some(k)
}

/// One shape's index: positions (on the concatenated reference) by key.
struct Index {
    off: Vec<usize>,
    span: usize,
    start: Vec<u32>, // key k's positions are pos[start[k]..start[k + 1]]
    pos: Vec<u32>,
}

impl Index {
    fn build(shape: &str, seq: &[u8], bounds: &[usize], c: &[u8; 256]) -> Self {
        let (off, span) = offsets(shape);
        let keys = 20usize.pow(off.len() as u32);
        let mut start = vec![0u32; keys + 1];
        let windows = |f: &mut dyn FnMut(usize, usize)| {
            for w in bounds.windows(2) {
                let (s, e) = (w[0], w[1]);
                for i in s..e.saturating_sub(span - 1).max(s) {
                    if let Some(k) = key(seq, i, &off, c) {
                        f(k, i);
                    }
                }
            }
        };
        windows(&mut |k, _| start[k + 1] += 1);
        for k in 0..keys {
            start[k + 1] = start[k]
                .checked_add(start[k + 1])
                .expect("over 2^32 windows");
        }
        let mut fill = start.clone();
        let mut pos = vec![0u32; start[keys] as usize];
        windows(&mut |k, i| {
            pos[fill[k] as usize] = i as u32;
            fill[k] += 1;
        });
        Self {
            off,
            span,
            start,
            pos,
        }
    }
    fn bytes(&self) -> usize {
        4 * (self.start.len() + self.pos.len())
    }
}

struct Reference {
    ids: Vec<String>,
    seq: Vec<u8>,       // every protein, uppercase, end to end
    bounds: Vec<usize>, // protein p is seq[bounds[p]..bounds[p + 1]]
}

fn read_faa(path: &str) -> Reference {
    let mut r = Reference {
        ids: vec![],
        seq: vec![],
        bounds: vec![0],
    };
    for line in BufReader::new(File::open(path).expect("REF.faa")).lines() {
        let line = line.unwrap();
        if let Some(h) = line.strip_prefix('>') {
            if !r.ids.is_empty() {
                r.bounds.push(r.seq.len());
            }
            r.ids
                .push(h.split_whitespace().next().unwrap_or("").to_owned());
        } else {
            r.seq
                .extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if !r.ids.is_empty() {
        r.bounds.push(r.seq.len());
    }
    r
}

/// A mate's six frames and its candidates.
type Seeded = ([Vec<u8>; 6], Vec<(u8, u32)>);

/// Candidates of one mate: (frame, protein), most seeded first.
fn candidates(
    frames: &[Vec<u8>; 6],
    ix: &[Index],
    r: &Reference,
    c: &[u8; 256],
    maxocc: usize,
    maxcand: usize,
    seeds: &mut Vec<(i64, u16)>,
) -> Vec<(u8, u32)> {
    let mut found: HashMap<(u8, u32), u32> = HashMap::new();
    let span = ix.iter().map(|x| x.span).min().unwrap_or(1);
    for (f, s) in frames.iter().enumerate() {
        seeds.clear();
        for x in ix {
            for i in 0..s.len().saturating_sub(x.span - 1) {
                let Some(k) = key(s, i, &x.off, c) else {
                    continue;
                };
                let hits = &x.pos[x.start[k] as usize..x.start[k + 1] as usize];
                if hits.len() <= maxocc {
                    seeds.extend(hits.iter().map(|&g| (g as i64 - i as i64, i as u16)));
                }
            }
        }
        seeds.sort_unstable();
        seeds.dedup();
        // two seeds on one diagonal a shape's span apart or more (overlapping windows are one
        // match): a window of one protein, so the diagonal names it
        for run in seeds.chunk_by(|a, b| a.0 == b.0) {
            if (run[run.len() - 1].1 - run[0].1) as usize >= span {
                let g = (run[0].0 + run[0].1 as i64) as usize;
                let p = r.bounds.partition_point(|&b| b <= g) - 1;
                *found.entry((f as u8, p as u32)).or_default() += run.len() as u32;
            }
        }
    }
    let mut v: Vec<((u8, u32), u32)> = found.into_iter().collect();
    v.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    v.truncate(maxcand);
    v.into_iter().map(|x| x.0).collect()
}

/// Identities and columns of a BTOP.
fn btop_stats(b: &str) -> (usize, usize) {
    let (mut id, mut cols, mut num) = (0, 0, 0usize);
    let mut pair = 0;
    for ch in b.bytes() {
        if ch.is_ascii_digit() {
            num = num * 10 + (ch - b'0') as usize;
        } else {
            id += num;
            cols += num;
            num = 0;
            pair += 1;
            if pair == 2 {
                cols += 1;
                pair = 0;
            }
        }
    }
    (id + num, cols + num)
}

fn env(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(
        a.len() >= 5,
        "seedmap REF.faa SHAPES OUT_PREFIX READS_1.fastq.gz [READS_2 ...]"
    );
    let threads = env(
        "RAYON_NUM_THREADS",
        std::thread::available_parallelism().map_or(1, |n| n.get()),
    );
    let (maxocc, maxcand) = (env("MAXOCC", 2000), env("MAXCAND", 64));
    let params = SeedParams {
        k: env("CHAIN_K", 3),
        band: 8,
        x_drop: 15,
    };
    let (c, m) = (codes(), matrix());
    let t0 = Instant::now();
    let r = read_faa(&a[1]);
    let t_ref = t0.elapsed().as_secs_f64();
    let t1 = Instant::now();
    let ix: Vec<Index> = a[2]
        .split(',')
        .map(|s| Index::build(s, &r.seq, &r.bounds, &c))
        .collect();
    let t_index = t1.elapsed().as_secs_f64();
    let masked: usize = ix
        .iter()
        .map(|x| {
            x.start
                .windows(2)
                .filter(|w| (w[1] - w[0]) as usize > maxocc)
                .count()
        })
        .sum();
    let targets: Vec<&[u8]> = r.bounds.windows(2).map(|w| &r.seq[w[0]..w[1]]).collect();
    let n_residues = r.seq.len() as f64;
    let (mut mates, mut aligned, mut cands, mut lines) = (0usize, 0usize, 0usize, 0usize);
    let (mut t_seed, mut t_align) = (0.0, 0.0);
    for (fi, path) in a[4..].iter().enumerate() {
        let mut out = BufWriter::new(File::create(format!("{}.r{}.tsv", a[3], fi + 1)).unwrap());
        let mut reader = parse_fastx_file(path).expect("a FASTQ");
        loop {
            let mut batch: Vec<(String, Vec<u8>)> = Vec::with_capacity(100_000);
            while batch.len() < 100_000 {
                let Some(rec) = reader.next() else { break };
                let rec = rec.expect("a FASTQ record");
                let name = String::from_utf8_lossy(rec.id())
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_owned();
                batch.push((name, rec.seq().into_owned()));
            }
            if batch.is_empty() {
                break;
            }
            mates += batch.len();
            // seeds and candidates, each thread a share of the batch
            let ts = Instant::now();
            let per = batch.len().div_ceil(threads);
            let parts: Vec<Vec<Seeded>> = std::thread::scope(|s| {
                let hs: Vec<_> = batch
                    .chunks(per)
                    .map(|ch| {
                        let (ix, r, c) = (&ix, &r, &c);
                        s.spawn(move || {
                            let mut seeds = vec![];
                            ch.iter()
                                .map(|(_, dna)| {
                                    let fr = six_frames(dna, GeneticCode::Bacterial);
                                    let cs = candidates(&fr, ix, r, c, maxocc, maxcand, &mut seeds);
                                    (fr, cs)
                                })
                                .collect()
                        })
                    })
                    .collect();
                hs.into_iter().map(|h| h.join().unwrap()).collect()
            });
            t_seed += ts.elapsed().as_secs_f64();
            // every candidate of the batch to seed_align at once: query = a mate's frame
            let ta = Instant::now();
            let (mut queries, mut pq, mut pt, mut mate_of) = (vec![], vec![], vec![], vec![]);
            for (mi, (fr, cs)) in parts.into_iter().flatten().enumerate() {
                let base = queries.len() as u32;
                let fr: Vec<Vec<u8>> = fr.into();
                for &(f, p) in &cs {
                    pq.push(base + f as u32);
                    pt.push(p);
                    mate_of.push(mi);
                }
                queries.extend(fr);
            }
            cands += pq.len();
            let mut order: Vec<usize> = (0..pq.len()).collect();
            order.sort_unstable_by_key(|&i| pt[i]); // seed_align indexes a target once per run of it
            let (pq, pt, mate_of): (Vec<u32>, Vec<u32>, Vec<usize>) = (
                order.iter().map(|&i| pq[i]).collect(),
                order.iter().map(|&i| pt[i]).collect(),
                order.iter().map(|&i| mate_of[i]).collect(),
            );
            let qs: Vec<&[u8]> = queries.iter().map(Vec::as_slice).collect();
            let got = seed_align(&qs, &targets, &pq, &pt, &params, &m);
            // each mate's hits at E <= 0.001, within 10% of its best bit score
            let mut best: HashMap<usize, Vec<(f64, u32, String)>> = HashMap::new();
            for (i, al) in got.into_iter().enumerate() {
                let Some(al) = al else { continue };
                let bits = (LAMBDA * al.raw as f64 - K.ln()) / std::f64::consts::LN_2;
                let qlen = queries[pq[i] as usize].len() as f64;
                if qlen * n_residues * (-bits * std::f64::consts::LN_2).exp() > 1e-3 {
                    continue;
                }
                best.entry(mate_of[i])
                    .or_default()
                    .push((bits, pt[i], al.btop));
            }
            aligned += best.len();
            let mut keys: Vec<usize> = best.keys().copied().collect();
            keys.sort_unstable();
            for mi in keys {
                let mut hits = best.remove(&mi).unwrap();
                hits.sort_by(|a, b| b.0.total_cmp(&a.0));
                let mut seen = std::collections::HashSet::new();
                hits.retain(|h| seen.insert(h.1)); // a protein once: its best frame
                let top = hits[0].0 * 0.9;
                for (bits, p, btop) in hits.into_iter().take_while(|h| h.0 >= top) {
                    let (id, cols) = btop_stats(&btop);
                    let pident = 100.0 * id as f64 / cols.max(1) as f64;
                    writeln!(
                        out,
                        "{}\t{}\t{pident:.1}\t{cols}\t{bits:.1}\t{btop}",
                        batch[mi].0, r.ids[p as usize]
                    )
                    .unwrap();
                    lines += 1;
                }
            }
            t_align += ta.elapsed().as_secs_f64();
        }
    }
    let stats = format!(
        "{{\"shapes\": \"{}\", \"proteins\": {}, \"residues\": {}, \"index_bytes\": {}, \"keys_masked\": {masked}, \
         \"maxocc\": {maxocc}, \"maxcand\": {maxcand}, \"mates\": {mates}, \"mates_aligned\": {aligned}, \
         \"candidates\": {cands}, \"lines\": {lines}, \"read_ref_s\": {t_ref:.1}, \"index_s\": {t_index:.1}, \
         \"seed_s\": {t_seed:.1}, \"align_s\": {t_align:.1}, \"threads\": {threads}}}",
        a[2],
        r.ids.len(),
        r.seq.len(),
        ix.iter().map(Index::bytes).sum::<usize>()
    );
    std::fs::write(format!("{}.json", a[3]), format!("{stats}\n")).unwrap();
    println!("{stats}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn index_finds_every_window() {
        let c = codes();
        let r = Reference {
            ids: vec!["a".into(), "b".into()],
            seq: b"ACDEFGHIKLWY".to_vec(),
            bounds: vec![0, 6, 12],
        };
        let x = Index::build("101", &r.seq, &r.bounds, &c);
        // windows of 3 within each protein: 4 + 4, none across the boundary
        assert_eq!(x.pos.len(), 8);
        let k = key(b"AXF", 0, &x.off, &c).unwrap(); // A?F: nowhere
        assert_eq!(
            &x.pos[x.start[k] as usize..x.start[k + 1] as usize],
            &[] as &[u32]
        );
        let k = key(b"AXD", 0, &x.off, &c).unwrap(); // A?D: ACD at 0
        assert_eq!(&x.pos[x.start[k] as usize..x.start[k + 1] as usize], &[0]);
    }

    #[test]
    fn two_seeds_on_a_diagonal_name_the_protein() {
        let c = codes();
        let r = Reference {
            ids: vec!["x".into(), "y".into()],
            seq: b"MKTAYIAKQRQISFVKSHFSRQWWWWWWWWWWWWGHIKLMNPQRSTVWYACDE".to_vec(),
            bounds: vec![0, 34, 53],
        };
        let ix = vec![Index::build("11111", &r.seq, &r.bounds, &c)];
        let mut fr: [Vec<u8>; 6] = Default::default();
        fr[2] = b"GHIKLMNPQRSTV".to_vec();
        let got = candidates(&fr, &ix, &r, &c, 2000, 64, &mut vec![]);
        assert_eq!(got, vec![(2, 1)]);
        // one 6-residue match is two overlapping 5-mer seeds: no candidate
        fr[2] = b"AAGHIKLMAA".to_vec();
        assert!(candidates(&fr, &ix, &r, &c, 2000, 64, &mut vec![]).is_empty());
    }

    #[test]
    fn btop_counts() {
        assert_eq!(btop_stats("7Y-9TA2"), (18, 20));
        assert_eq!(btop_stats("12"), (12, 12));
    }
}
