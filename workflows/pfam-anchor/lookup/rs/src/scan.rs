//! The residue scan end to end, one thread: a family's GA representative rows by column, the read's residues scored in
//! quarter bits, the top K rows by histogram, then columns (BLOSUM62) -> top SECOND -> banded gapped -> the call.
//! MEMBERS=1: the member rows of every cluster among the top K join the columns and banded stages (prep.py member-seqs),
//! less those taken from a simulated read's own protein.
use crate::cand::fam;
use crate::data::*;
use crate::sw;
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

const TILE: usize = 16384;

pub fn kadane(it: impl Iterator<Item = i16>) -> i16 {
    let (mut cur, mut best) = (0i16, 0i16);
    for s in it {
        cur = (cur + s).max(0);
        best = best.max(cur);
    }
    best
}

/// `kadane` of many rows at once: row j's score is the best run of `prof[i][rows[j][cols[i]]]` over i. Sixteen rows
/// go together, their running scores lanes of one vector, so the adds and maxima are SIMD and the rows' chains overlap;
/// only the table lookups stay scalar. `prof[i]`: the score of each residue code (< 32) at the read's i-th column.
pub fn kadane_rows(prof: &[[i16; 32]], cols: &[usize], rows: &[&[u8]], out: &mut Vec<i16>) {
    const L: usize = 16;
    // ponytail: the lookups stay scalar; NEON tbl in their place measured no faster (devset, 2026-12-02)
    for ch in rows.chunks(L) {
        let (mut cur, mut best) = ([0i16; L], [0i16; L]);
        for (p, &c) in prof.iter().zip(cols) {
            let mut s = [0i16; L];
            for (x, r) in s.iter_mut().zip(ch) {
                *x = p[(r[c] & 31) as usize];
            }
            for l in 0..L {
                cur[l] = (cur[l] + s[l]).max(0);
                best[l] = best[l].max(cur[l]);
            }
        }
        out.extend_from_slice(&best[..ch.len()]);
    }
}


/// Scores of every row: quarter bits of the residues that match. `cols`: (the column's bytes, residue, weight).
pub fn score_rows(cols: &[(&[u8], u8, u16)], out: &mut [u16]) {
    out.fill(0);
    for lo in (0..out.len()).step_by(TILE) {
        let hi = (lo + TILE).min(out.len());
        let acc = &mut out[lo..hi];
        for &(c, q, w) in cols {
            // q and w are copies: read through `cols` they stop the loop vectorising (1.14 ns a row and column)
            for (x, &v) in acc.iter_mut().zip(&c[lo..hi]) {
                *x = x.wrapping_add(if v == q { w } else { 0 });
            }
        }
    }
}

/// The score of the k-th best row (1 at least, so that a row without a match is never kept).
pub fn bar(scores: &[u16], k: usize) -> u16 {
    let top = scores.iter().copied().max().unwrap_or(0) as usize;
    let mut h = vec![0u32; top + 1];
    scores.iter().for_each(|&s| h[s as usize] += 1);
    let mut n = 0;
    for s in (1..=top).rev() {
        n += h[s] as usize;
        if n >= k {
            return s as u16;
        }
    }
    1
}

/// Rows to a tile in `scan_batch`: a read's scores (u16) and the columns it reads stay in cache for the whole batch.
pub const BATCH_TILE: usize = 4096;

/// The first stage for a batch of reads at once, as `score_rows` then `bar` then the rows at or over the bar, per read.
/// `m`: the family's residues by column (column c's rows at c * nr..); `reads`: each read's (column, residue, weight).
/// Rows go a tile at a time to every read of the batch, so a tile is read from memory once for all of them, not once a
/// read. A read keeps only rows at or over the bar of the rows scored so far, which is never over the final bar, so no
/// read holds a score for every row. Returns each read's rows in row order.
pub fn scan_batch(m: &[u8], nr: usize, reads: &[Vec<(usize, u8, u16)>], k: usize) -> Vec<Vec<u32>> {
    // per read: a histogram of scores so far, the bar (the highest score that k rows reach or pass, or 1: `bar`), the
    // rows at or over it, and how many rows score at least the bar
    struct St {
        h: Vec<u32>,
        bar: usize,
        above: usize,
        keep: Vec<(u32, u16)>,
    }
    let mut acc = vec![0u16; BATCH_TILE];
    let mut st: Vec<St> = reads.iter().map(|cols| {
        // scores add up as u16, wrapping as `score_rows`'s do: past 65,535 every value can occur
        let most = cols.iter().map(|x| x.2 as usize).sum::<usize>().min(u16::MAX as usize);
        St { h: vec![0; most + 2], bar: 1, above: 0, keep: vec![] }
    }).collect();
    for lo in (0..nr).step_by(BATCH_TILE) {
        let hi = (lo + BATCH_TILE).min(nr);
        let acc = &mut acc[..hi - lo];
        for (cols, x) in reads.iter().zip(st.iter_mut()) {
            acc.fill(0);
            for &(c, q, w) in cols {
                for (a, &v) in acc.iter_mut().zip(&m[c * nr + lo..c * nr + hi]) {
                    *a = a.wrapping_add(if v == q { w } else { 0 });
                }
            }
            let b = x.bar as u16;
            for (j, &s) in acc.iter().enumerate() {
                x.h[s as usize] += 1;
                if s >= b {
                    x.above += 1;
                    x.keep.push(((lo + j) as u32, s));
                }
            }
            // raise the bar while k rows still reach the next score
            while x.above - x.h[x.bar] as usize >= k {
                x.above -= x.h[x.bar] as usize;
                x.bar += 1;
            }
            if x.keep.len() > 4 * k.max(BATCH_TILE) {
                let b = x.bar as u16;
                x.keep.retain(|y| y.1 >= b);
            }
        }
    }
    st.into_iter().map(|x| {
        let b = x.bar as u16;
        x.keep.into_iter().filter(|y| y.1 >= b).map(|y| y.0).collect()
    }).collect()
}

/// `flank`: residues either side of the domain for the banded score, or the whole protein.
/// `configs`: K:SECOND pairs; `subs`: keep 1 in 2^sub units; `limit`: the first queries only (0: all).
/// scan.tsv: sub, k, second, qid, score, ties, units. scan_times.tsv: core-seconds by stage, summed over threads.
/// `members`: also score the members of the clusters the first stage keeps (their FLANK-10 residues, whatever `flank`).
#[allow(clippy::too_many_arguments)]
pub fn run(dir: &Path, out: &Path, configs: &[(usize, usize, i16)], subs: &[u32], threads: usize, limit: usize, weak: bool, flank: Option<usize>, members: bool) {
    let fams = families(dir);
    let q = Queries::load(dir, &fams);
    let rows = Rows::load(dir, "reps", &fams);
    let units = family_units(&fams, &[&rows]);
    let ga = if weak { vec![1u8; rows.unit.len()] } else { bytes(&dir.join("reps.ga")) };
    let t = Seqs::load(dir, "reps");
    let bl = blosum();
    let nq = if limit > 0 { limit.min(q.len()) } else { q.len() };
    let mem = members.then(|| Members::load(dir, &fams, q.len()));
    let mut o = String::from("sub\tk\tsecond\tqid\tscore\tties\tunits\tmargin\n");
    let mut times = String::from("sub\tk\tsecond\tthreads\treads\trows_read\tcells\trows_kept\tscan_s\ttop_s\tcolumns_s\tgapped_s\twall_s\tmember_rows\tmargin\tbanded_rows\n");
    for &sub in subs {
        let mut sums = vec![[0f64; 10]; configs.len()]; // rows, cells, kept, scan, top, columns, gapped, wall, member rows, banded rows
        for fi in 0..fams.len() {
            let mine: Vec<usize> = (0..nq).filter(|&i| q.fam[i] as usize == fi).collect();
            if mine.is_empty() {
                continue;
            }
            let f = fam(&fams[fi], fi, &rows, Some(&ga), &units[fi], sub);
            let n = f.rows.len();
            if n == 0 {
                continue;
            }
            let mut m = vec![NONE; n * f.len];
            for (r, row) in f.rows.iter().enumerate() {
                for (c, &a) in row.iter().enumerate() {
                    m[c * n + r] = a;
                }
            }
            for (ci, &(k, second, margin)) in configs.iter().enumerate() {
                let done = std::sync::Mutex::new((vec![], [0f64; 10]));
                let next = std::sync::atomic::AtomicUsize::new(0);
                let wall = Instant::now();
                parallel(threads, threads, |_| {
                    let mut s = vec![0u16; n];
                    let (mut buf, mut lines, mut a) = (vec![], vec![], [0f64; 10]);
                    loop {
                        let x = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        let Some(&i) = mine.get(x) else { break };
                        let (row, pos, qs) = (q.row(i), q.rowpos(i), q.seqs.get(i));
                        let cols: Vec<usize> = (0..f.len).filter(|&c| row[c] < 20).collect();
                        let t0 = Instant::now();
                        let cw: Vec<(&[u8], u8, u16)> = cols.iter()
                            .map(|&c| (&m[c * n..(c + 1) * n], row[c], (4.0 * f.bits[c][row[c] as usize]).round() as u16))
                            .collect();
                        score_rows(&cw, &mut s);
                        let t1 = Instant::now();
                        let b = bar(&s, k.min(n));
                        let cand: Vec<u32> = (0..n as u32).filter(|&r| s[r as usize] >= b).collect();
                        let t2 = Instant::now();
                        let col_score = |x: &[u8]| {
                            let sc = |c: &usize| if x[*c] < 21 { bl[row[*c] as usize][x[*c] as usize] } else { -4 };
                            kadane(cols.iter().map(sc))
                        };
                        // (column score, row, a member row?)
                        let mut v: Vec<(i16, u32, bool)> = cand.iter().map(|&r| (col_score(f.rows[r as usize]), r, false)).collect();
                        if let Some(m) = &mem {
                            let mut us: Vec<u32> = cand.iter().map(|&r| f.units[f.slot[r as usize] as usize]).collect();
                            us.sort_unstable();
                            us.dedup();
                            let n0 = v.len();
                            for u in us {
                                for x in m.of(fi, u) {
                                    if m.rep[x] == 0 && m.prot[x] != m.qprot[i] {
                                        v.push((col_score(m.row(fi, x, f.len)), x as u32, true));
                                    }
                                }
                            }
                            a[8] += (v.len() - n0) as f64;
                        }
                        v.sort_unstable_by(|a, b| b.cmp(a));
                        let mut cut = v.get(second.min(v.len()).saturating_sub(1)).map_or(0, |x| x.0);
                        if margin > 0 {
                            cut = cut.max(v.first().map_or(0, |x| x.0).saturating_sub(margin));
                        }
                        a[9] += v.iter().take_while(|x| x.0 >= cut).count() as f64;
                        let t3 = Instant::now();
                        let mut best: (i16, Vec<u32>) = (0, vec![]);
                        for &(_, r, is_member) in v.iter().take_while(|x| x.0 >= cut) {
                            let (x, tp) = match (&mem, is_member) {
                                (Some(m), true) => (m.row(fi, r as usize, f.len), m.pos(fi, r as usize, f.len)),
                                _ => (f.rows[r as usize], f.pos[r as usize]),
                            };
                            let mut d: Vec<i32> = cols.iter().filter(|&&c| x[c] == row[c]).map(|&c| tp[c] as i32 - pos[c] as i32).collect();
                            d.sort_unstable();
                            let Some(&d) = d.get(d.len() / 2) else { continue };
                            let u = match (&mem, is_member) {
                                (Some(m), true) => m.rows.unit[r as usize],
                                _ => f.units[f.slot[r as usize] as usize],
                            };
                            let (tt, d) = match (&mem, is_member) {
                                // a member's stored residues: FLANK 10 either side of its domain
                                (Some(m), true) => (m.seqs.get(r as usize), d - m.base[r as usize] as i32),
                                _ => match flank {
                                None => (t.get(u as usize), d),
                                // only the domain's own residues, inserts included, as an index without proteins holds
                                Some(w) => {
                                    let on = || tp.iter().copied().filter(|&p| p != u16::MAX);
                                    let (a, b) = (on().min().unwrap() as usize, on().max().unwrap() as usize + 1);
                                    let p = t.get(u as usize);
                                    let a = a.saturating_sub(w);
                                    (&p[a..(b + w).min(p.len())], d - a as i32)
                                }
                                },
                            };
                            let lo = (d - 8).clamp(0, tt.len() as i32);
                            let hi = (qs.len() as i32 + d + 8).clamp(lo, tt.len() as i32);
                            let sc = sw::score(qs, &tt[lo as usize..hi as usize], &bl, Some((d - 8 - lo, d + 8 - lo)), &mut buf);
                            if sc > best.0 {
                                best = (sc, vec![u]);
                            } else if sc == best.0 && !best.1.contains(&u) {
                                best.1.push(u);
                            }
                        }
                        let t4 = Instant::now();
                        let d = |a: Instant, b: Instant| (b - a).as_secs_f64();
                        for (x, y) in a.iter_mut().zip([n as f64, (n * cols.len()) as f64, cand.len() as f64, d(t0, t1), d(t1, t2), d(t2, t3), d(t3, t4), 0.0]) {
                            *x += y;
                        }
                        let l: Vec<String> = best.1.iter().take(200).map(|u| u.to_string()).collect();
                        lines.push((i, format!("{sub}\t{k}\t{second}\t{i}\t{}\t{}\t{}\t{margin}\n", best.0, best.1.len(), l.join(","))));
                    }
                    let mut g = done.lock().unwrap();
                    g.0.extend(lines);
                    g.1.iter_mut().zip(a).for_each(|(x, y)| *x += y);
                });
                let wall = wall.elapsed().as_secs_f64();
                let (mut lines, a) = done.into_inner().unwrap();
                lines.sort();
                lines.iter().for_each(|x| o.push_str(&x.1));
                sums[ci].iter_mut().zip(a).for_each(|(x, y)| *x += y);
                sums[ci][7] += wall;
            }
        }
        for (&(k, second, margin), a) in configs.iter().zip(&sums) {
            writeln!(times, "{sub}\t{k}\t{second}\t{threads}\t{nq}\t{:.0}\t{:.0}\t{:.0}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.0}\t{margin}\t{:.0}", a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9]).unwrap();
            eprintln!("sub {sub} K {k} second {second} margin {margin} threads {threads}: {:.0} rows to the banded score a read; scan {:.3} + top {:.3} ns a row, {:.1} GB/s a thread; columns {:.0} + gapped {:.0} us a read", a[9] / nq as f64,
                a[3] * 1e9 / a[0], a[4] * 1e9 / a[0], a[1] / a[3] / 1e9, a[5] * 1e6 / nq as f64, a[6] * 1e6 / nq as f64);
        }
    }
    std::fs::write(out, o).unwrap();
    std::fs::write(out.with_extension("times.tsv"), times).unwrap();
}

/// The members arm for the second pass: rows, their residues (FLANK 10 either side), proteins, and each query's own protein.
pub struct Members {
    pub rows: Rows,
    pub seqs: Seqs,
    pub base: Vec<u32>,
    pub prot: Vec<i64>,
    pub rep: Vec<u8>, // 1: the representative's own row, which the first stage has already
    pub qprot: Vec<i64>,
}
impl Members {
    pub fn load(dir: &Path, fams: &[Family], nq: usize) -> Self {
        let rows = Rows::load(dir, "members", fams);
        for f in 0..fams.len() {
            assert!(rows.unit[rows.row0[f]..rows.row0[f + 1]].is_sorted(), "members.unit is not by cluster within a family");
        }
        let i64s = |p: &Path| u64s(p).into_iter().map(|x| x as i64).collect::<Vec<_>>();
        let q = dir.join("q.prot"); // binz has none: no query there comes from a member
        let qprot = if q.exists() { i64s(&q) } else { vec![-1; nq] };
        let m = Members { seqs: Seqs::load(dir, "members"), base: u32s(&dir.join("members.base")), prot: i64s(&dir.join("members.prot")), rep: bytes(&dir.join("members.rep")), rows, qprot };
        let n = m.rows.unit.len();
        assert!(m.seqs.len() == n && m.base.len() == n && m.prot.len() == n && m.rep.len() == n);
        assert_eq!(m.qprot.len(), nq);
        m
    }
    /// Member rows (global indices) of unit `u` in family `fi`.
    pub fn of(&self, fi: usize, u: u32) -> std::ops::Range<usize> {
        let (r0, r1) = (self.rows.row0[fi], self.rows.row0[fi + 1]);
        let s = &self.rows.unit[r0..r1];
        r0 + s.partition_point(|&x| x < u)..r0 + s.partition_point(|&x| x <= u)
    }
    fn at(&self, fi: usize, x: usize, len: usize) -> usize {
        self.rows.byte0[fi] + (x - self.rows.row0[fi]) * len
    }
    pub fn row(&self, fi: usize, x: usize, len: usize) -> &[u8] {
        let b = self.at(fi, x, len);
        &self.rows.codes[b..b + len]
    }
    pub fn pos(&self, fi: usize, x: usize, len: usize) -> &[u16] {
        let b = self.at(fi, x, len);
        &self.rows.pos[b..b + len]
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn kadane_rows_is_kadane() {
        let bl = crate::data::blosum();
        let len = 90;
        let rnd = |n: usize, s: u64| -> Vec<u8> { (0..n).map(|k| (crate::cand::hash(s * 7919 + k as u64) % 22) as u8).collect() };
        let read = rnd(len, 1);
        let cols: Vec<usize> = (0..len).filter(|&c| read[c] < 20 && c % 3 != 0).collect();
        let prof: Vec<[i16; 32]> = cols.iter().map(|&c| std::array::from_fn(|a| if a < 21 { bl[read[c] as usize][a] } else { -4 })).collect();
        let rows: Vec<Vec<u8>> = (0..37).map(|j| rnd(len, 100 + j)).collect();
        let refs: Vec<&[u8]> = rows.iter().map(|r| &r[..]).collect();
        let mut got = vec![];
        super::kadane_rows(&prof, &cols, &refs, &mut got);
        let want: Vec<i16> = rows.iter().map(|x| super::kadane(cols.iter().map(|&c| if x[c] < 21 { bl[read[c] as usize][x[c] as usize] } else { -4 }))).collect();
        assert_eq!(got, want);
    }
    use super::*;
    #[test]
    fn scores_and_bar() {
        let n = 2 * TILE + 5;
        let cols: Vec<Vec<u8>> = (0..7u64).map(|c| (0..n as u64).map(|r| (crate::cand::hash(r * 7 + c) % 21) as u8).collect()).collect();
        let w: Vec<(&[u8], u8, u16)> = cols.iter().enumerate().map(|(i, c)| (&c[..], i as u8, 3 + i as u16)).collect();
        let mut s = vec![0; n];
        score_rows(&w, &mut s);
        for r in 0..n {
            assert_eq!(s[r], w.iter().filter(|x| x.0[r] == x.1).map(|x| x.2).sum::<u16>());
        }
        let mut v = s.clone();
        v.sort_unstable_by(|a, b| b.cmp(a));
        assert_eq!(bar(&s, 500), v[499].max(1));
    }
    /// The batched scan keeps exactly the rows that one read at a time does, for any K, ties and wrapping included.
    #[test]
    fn batch_is_the_scan() {
        let (n, len) = (3 * BATCH_TILE + 17, 30);
        let h = crate::cand::hash;
        // few residues, so that many rows tie
        let mut m = vec![0u8; n * len];
        for c in 0..len {
            for r in 0..n {
                m[c * n + r] = if h((r * 31 + c) as u64) % 9 == 0 { 21 } else { (h((r * 7 + c * 3) as u64) % 4) as u8 };
            }
        }
        let reads: Vec<Vec<(usize, u8, u16)>> = (0..9u64).map(|i| {
            (0..len).filter(|&c| h(i * 100 + c as u64) % 3 > 0)
                .map(|c| (c, (h(i + c as u64) % 4) as u8, if i == 8 { 5000 } else { 1 + (h(i * 3 + c as u64) % 40) as u16 }))
                .collect()
        }).collect();
        for k in [1, 5, 700, BATCH_TILE + 3, n + 10] {
            let got = scan_batch(&m, n, &reads, k.min(n));
            for (cols, g) in reads.iter().zip(&got) {
                let cw: Vec<(&[u8], u8, u16)> = cols.iter().map(|&(c, q, w)| (&m[c * n..(c + 1) * n], q, w)).collect();
                let mut s = vec![0u16; n];
                score_rows(&cw, &mut s);
                let lo = bar(&s, k.min(n));
                let want: Vec<u32> = (0..n as u32).filter(|&r| s[r as usize] >= lo).collect();
                assert_eq!(g, &want, "K {k}");
            }
        }
    }
}

#[cfg(test)]
mod bench_scan {
    use super::*;
    /// cargo test --release bench_first_stage -- --ignored --nocapture: ns a row, one read at a time against batched
    #[test]
    #[ignore]
    fn bench_first_stage() {
        let h = crate::cand::hash;
        let (n, len, nq, k) = (400_000usize, 200usize, 256usize, 2000usize);
        let m: Vec<u8> = (0..n * len).map(|i| (h(i as u64) % 20) as u8).collect();
        let reads: Vec<Vec<(usize, u8, u16)>> = (0..nq as u64).map(|i| {
            let s = (h(i) % 150) as usize;
            (s..s + 45).map(|c| (c, (h(i * 1000 + c as u64) % 20) as u8, 1 + (h(i + c as u64) % 40) as u16)).collect()
        }).collect();
        for threads in [1, 4, 8] {
            let t = std::time::Instant::now();
            let next = std::sync::atomic::AtomicUsize::new(0);
            crate::data::parallel(threads, threads, |_| {
                let mut s = vec![0u16; n];
                loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(cols) = reads.get(i) else { break };
                    let cw: Vec<(&[u8], u8, u16)> = cols.iter().map(|&(c, q, w)| (&m[c * n..(c + 1) * n], q, w)).collect();
                    score_rows(&cw, &mut s);
                    let b = bar(&s, k);
                    std::hint::black_box((0..n as u32).filter(|&r| s[r as usize] >= b).count());
                }
            });
            let one = t.elapsed().as_secs_f64() * 1e9 * threads as f64 / (n * nq) as f64;
            let mut line = format!("{threads} threads: one at a time {one:.2} ns a row (CPU)");
            for batch in [4, 16, 64] {
                let t = std::time::Instant::now();
                let next = std::sync::atomic::AtomicUsize::new(0);
                crate::data::parallel(threads, threads, |_| loop {
                    let lo = next.fetch_add(batch, std::sync::atomic::Ordering::Relaxed);
                    if lo >= nq {
                        break;
                    }
                    std::hint::black_box(scan_batch(&m, n, &reads[lo..(lo + batch).min(nq)], k));
                });
                line += &format!(", batch {batch} {:.2}", t.elapsed().as_secs_f64() * 1e9 * threads as f64 / (n * nq) as f64);
            }
            eprintln!("{line}");
        }
    }
}
