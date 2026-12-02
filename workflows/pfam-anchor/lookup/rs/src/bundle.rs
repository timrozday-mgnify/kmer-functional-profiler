//! The self-contained index: `rows.bin`, a block per family, read one family at a time.
//!
//! Block (format 4): "KFAB", acc u32, columns u32, rows u32, schemes u32, members u32, then seven lengths u64, then
//!   bits      columns x 20 bytes: quarter bits of a residue at a column, from the representatives' rows before collapsing
//!   heads     representatives x 10: accession 5 bytes, hmm_from u16, sequence length u16, flanks (left << 4 | right);
//!             then members x 5, the same without the accession (a member is known by its cluster)
//!   labels    schemes x rows u16: 0 is unlabelled
//!   ops       the rows' CIGARs, one after another: op << 6 | length - 1, with lengths over 62 as 63 and a u16; 0xFF ends a row.
//!             A member whose CIGAR is its parent's cut to the member's columns has 0xFD and a LEB128 column count
//!   seq       representatives' residues, flanks included, 5 bits each, each row from a whole byte; then each member's
//!             literal residues (see runs), the same way
//!   parents   per member, zigzag LEB128 of its parent's row less the previous member's: the last `members` rows are
//!             members of other proteins' clusters, sorted by cluster, and the parent is the row of the cluster's
//!             representative each is stored against, which names the cluster. The first stage
//!             scans representatives only; the members of the clusters it keeps join the column and banded stages.
//!   runs      per member, pairs (copied, literal) covering its residues in order: a copied residue is the parent's at
//!             the same place (`mapping`), a literal one is read from seq. A pair of under 63 copied and at most 3
//!             literal is one byte, literal << 6 | copied; otherwise 63, then both as LEB128. Members differ from their
//!             representative at a few residues, so most are copied.
//! All little-endian. Accessions fit 5 bytes: 1.1e12.
use crate::cand::hash;
use crate::data::*;
use crate::scan::{kadane, kadane_rows, scan_batch};
use crate::sw;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::Mutex;

const MAGIC: &[u8; 4] = b"KFAB";
const HEAD: usize = 10;
const TOP: usize = 24 + 7 * 8; // the block's fixed header
const CLIPPED: u8 = 0xFD; // a member's CIGAR is its parent's, cut to the member's columns
const ESCAPE: u8 = 63; // a pair of runs that does not fit a byte

#[derive(Clone, Default, Debug, PartialEq)]
pub struct Row {
    pub acc: u64,
    pub hmm_from: u16, // 1-based
    pub left: u8,
    pub right: u8,
    pub ops: Vec<(u8, u16)>, // 0 M, 1 I, 2 D
    pub seq: Vec<u8>,
    pub labels: Vec<u16>,
    pub cluster: u64, // a member's representative; 0 for a representative
}
impl Row {
    /// The cluster the row stands for.
    pub fn unit(&self) -> u64 {
        if self.cluster == 0 { self.acc } else { self.cluster }
    }
    /// Calls `f(column, position in seq)` for each residue on a match column, checking the row against a model of
    /// `len` columns.
    pub fn walk(&self, len: usize, mut f: impl FnMut(usize, usize)) -> Result<(), String> {
        let (mut c, mut p) = (self.hmm_from as usize - 1, self.left as usize);
        for &(op, n) in &self.ops {
            let n = n as usize;
            if op != 1 && c + n > len {
                return Err(format!("{}: column {} of {len}", self.acc, c + n));
            }
            if op != 2 && p + n > self.seq.len() {
                return Err(format!("{}: residue {} of {}", self.acc, p + n, self.seq.len()));
            }
            match op {
                0 => {
                    (0..n).for_each(|k| f(c + k, p + k));
                    c += n;
                    p += n;
                }
                1 => p += n,
                _ => c += n,
            }
        }
        if p + self.right as usize != self.seq.len() {
            return Err(format!("{}: the CIGAR uses {p} residues and {} flank, of {}", self.acc, self.right, self.seq.len()));
        }
        Ok(())
    }
    /// Residues on the model's columns, and each one's position in `seq` (u16::MAX: none).
    pub fn columns(&self, len: usize) -> Result<(Vec<u8>, Vec<u16>), String> {
        let (mut codes, mut pos) = (vec![NONE; len], vec![u16::MAX; len]);
        self.columns_into(&mut codes, &mut pos)?;
        Ok((codes, pos))
    }
    /// `columns` into buffers of the model's length, which are overwritten.
    pub fn columns_into(&self, codes: &mut [u8], pos: &mut [u16]) -> Result<(), String> {
        codes.fill(NONE);
        pos.fill(u16::MAX);
        self.walk(codes.len(), |c, p| {
            codes[c] = self.seq[p];
            pos[c] = p as u16;
        })
    }
}

/// Rows in a few vectors rather than a `Row` each, which is 96 bytes and two allocations before its residues: a
/// cluster's decoded members, held while a family is searched. `row(i)` gives row i back.
#[derive(Default)]
pub struct Packed {
    heads: Vec<(u64, u64, u16, u8, u8, u32, u32)>, // acc, cluster, hmm_from, left, right, where seq and ops end
    seq: Vec<u8>,
    ops: Vec<(u8, u16)>,
    labels: Vec<u16>, // schemes a row
    schemes: usize,
}
impl Packed {
    pub fn new(rows: &[Row]) -> Packed {
        let mut p = Packed { schemes: rows.first().map_or(0, |r| r.labels.len()), ..Default::default() };
        for r in rows {
            p.seq.extend_from_slice(&r.seq);
            p.ops.extend_from_slice(&r.ops);
            p.labels.extend_from_slice(&r.labels);
            p.heads.push((r.acc, r.cluster, r.hmm_from, r.left, r.right, p.seq.len() as u32, p.ops.len() as u32));
        }
        p
    }
    /// Rows held.
    pub fn rows(&self) -> usize {
        self.heads.len()
    }
    /// Row i's residues.
    pub fn seq(&self, i: usize) -> &[u8] {
        let s0 = if i == 0 { 0 } else { self.heads[i - 1].5 };
        &self.seq[s0 as usize..self.heads[i].5 as usize]
    }
    pub fn row(&self, i: usize) -> Row {
        let (acc, cluster, hmm_from, left, right, se, oe) = self.heads[i];
        let (ss, os) = if i == 0 { (0, 0) } else { (self.heads[i - 1].5, self.heads[i - 1].6) };
        Row {
            acc,
            hmm_from,
            left,
            right,
            ops: self.ops[os as usize..oe as usize].to_vec(),
            seq: self.seq[ss as usize..se as usize].to_vec(),
            labels: self.labels[i * self.schemes..(i + 1) * self.schemes].to_vec(),
            cluster,
        }
    }
}

/// Where each of a row's residues falls in another row (its parent), given the parent's position at each column
/// (`Row::columns`): through the columns both cover, and for flanks, inserts and columns the parent lacks, at the same
/// offset from the nearest such column before (after, for the left flank). None when the rows share no column.
pub fn mapping(r: &Row, parent_pos: &[u16]) -> Vec<Option<usize>> {
    let (mut c, mut p, mut anchors) = (r.hmm_from as usize - 1, r.left as usize, vec![]);
    for &(op, n) in &r.ops {
        for _ in 0..n {
            match op {
                0 => {
                    if let Some(&q) = parent_pos.get(c).filter(|&&q| q != u16::MAX) {
                        anchors.push((p, q as usize));
                    }
                    c += 1;
                    p += 1;
                }
                1 => p += 1,
                _ => c += 1,
            }
        }
    }
    let mut k = 0;
    (0..r.seq.len())
        .map(|p| {
            while k + 1 < anchors.len() && anchors[k + 1].0 <= p {
                k += 1;
            }
            let &(a, q) = anchors.get(k)?;
            (q + p).checked_sub(a)
        })
        .collect()
}

fn zigzag(x: i64) -> usize {
    ((x << 1) ^ (x >> 63)) as usize
}
fn unzigzag(x: usize) -> i64 {
    (x >> 1) as i64 ^ -((x & 1) as i64)
}

fn leb(mut x: usize, out: &mut Vec<u8>) {
    while x >= 128 {
        out.push(x as u8 | 128);
        x >>= 7;
    }
    out.push(x as u8);
}
fn unleb(b: &[u8], at: &mut usize) -> Option<usize> {
    let (mut x, mut sh) = (0usize, 0);
    loop {
        let y = *b.get(*at)?;
        *at += 1;
        x |= ((y & 127) as usize) << sh;
        if y < 128 {
            return Some(x);
        }
        sh += 7;
        if sh > 28 {
            return None;
        }
    }
}

/// A CIGAR's ops over columns c0..c1 only (0-based, `from` its first column): inserts kept only between two kept columns.
pub fn clip(ops: &[(u8, u16)], from: usize, c0: usize, c1: usize) -> Vec<(u8, u16)> {
    let (mut c, mut out): (usize, Vec<(u8, u16)>) = (from, vec![]);
    for &(op, n) in ops {
        let n = n as usize;
        let (a, b) = if op == 1 { (c, c) } else { (c.max(c0), (c + n).min(c1)) };
        let keep = if op == 1 { c > c0 && c < c1 } else { a < b };
        if keep {
            let k = if op == 1 { n } else { b - a };
            match out.last_mut() {
                Some(x) if x.0 == op => x.1 += k as u16,
                _ => out.push((op, k as u16)),
            }
        }
        if op != 1 {
            c += n;
        }
    }
    out
}
/// Columns a CIGAR covers (M and D).
fn span(ops: &[(u8, u16)]) -> usize {
    ops.iter().filter(|x| x.0 != 1).map(|x| x.1 as usize).sum()
}

fn put_pair(a: usize, b: usize, out: &mut Vec<u8>) {
    if a < ESCAPE as usize && b <= 3 {
        out.push((b as u8) << 6 | a as u8);
    } else {
        out.push(ESCAPE);
        leb(a, out);
        leb(b, out);
    }
}
fn get_pair(s: &[u8], at: &mut usize) -> Option<(usize, usize)> {
    let x = *s.get(*at)?;
    *at += 1;
    if x == ESCAPE {
        Some((unleb(s, at)?, unleb(s, at)?))
    } else {
        Some(((x & 63) as usize, (x >> 6) as usize))
    }
}

/// A member against its parent: the runs, and the literal residues.
fn diff(r: &Row, parent: &Row, parent_pos: &[u16]) -> (Vec<u8>, Vec<u8>) {
    let m = mapping(r, parent_pos);
    let same: Vec<bool> = (0..r.seq.len()).map(|p| m[p].is_some_and(|q| parent.seq.get(q) == Some(&r.seq[p]))).collect();
    let (mut runs, mut lit, mut p) = (vec![], vec![], 0);
    while p < same.len() {
        let a = same[p..].iter().take_while(|&&x| x).count();
        let b = same[p + a..].iter().take_while(|&&x| !x).count();
        put_pair(a, b, &mut runs);
        lit.extend_from_slice(&r.seq[p + a..p + a + b]);
        p += a + b;
    }
    (runs, lit)
}

pub fn pack5(seq: &[u8], out: &mut Vec<u8>) {
    let (mut acc, mut n) = (0u32, 0);
    for &a in seq {
        acc |= (a as u32) << n;
        n += 5;
        while n >= 8 {
            out.push(acc as u8);
            acc >>= 8;
            n -= 8;
        }
    }
    if n > 0 {
        out.push(acc as u8);
    }
}
pub fn unpack5(b: &[u8], len: usize) -> Vec<u8> {
    (0..len)
        .map(|i| {
            let (at, sh) = (i * 5 / 8, i * 5 % 8);
            let w = b[at] as u16 | (b.get(at + 1).copied().unwrap_or(0) as u16) << 8;
            ((w >> sh) & 31) as u8
        })
        .collect()
}
fn pack_ops(ops: &[(u8, u16)], out: &mut Vec<u8>) {
    for &(op, n) in ops {
        assert!(op < 3 && n > 0);
        if n <= 63 {
            out.push(op << 6 | (n - 1) as u8);
        } else {
            out.push(op << 6 | 63);
            out.extend_from_slice(&n.to_le_bytes());
        }
    }
    out.push(0xFF);
}
fn unpack_ops(b: &[u8], at: &mut usize) -> Option<Vec<(u8, u16)>> {
    let mut v = vec![];
    loop {
        let x = *b.get(*at)?;
        *at += 1;
        if x == 0xFF {
            return Some(v);
        }
        let n = x & 63;
        if n < 63 {
            v.push((x >> 6, n as u16 + 1));
        } else {
            v.push((x >> 6, u16::from_le_bytes(b.get(*at..*at + 2)?.try_into().unwrap())));
            *at += 2;
        }
    }
}

// ------------------------------------------------------------- a stream of rows, as bundle.py writes it

struct In<R: Read>(R);
impl<R: Read> In<R> {
    fn n<const N: usize>(&mut self) -> Option<[u8; N]> {
        let mut b = [0; N];
        self.0.read_exact(&mut b).ok().map(|_| b)
    }
    fn u32(&mut self) -> Option<u32> {
        self.n().map(u32::from_le_bytes)
    }
    fn u16(&mut self) -> Option<u16> {
        self.n().map(u16::from_le_bytes)
    }
    fn row(&mut self, schemes: usize) -> Option<Row> {
        let mut r = Row { acc: u64::from_le_bytes(self.n()?), hmm_from: self.u16()?, ..Row::default() };
        [r.left, r.right] = self.n()?;
        for _ in 0..self.u16()? {
            let [op] = self.n()?;
            r.ops.push((op, self.u16()?));
        }
        let mut seq = vec![0; self.u16()? as usize];
        self.0.read_exact(&mut seq).ok()?;
        r.seq = seq;
        for _ in 0..schemes {
            r.labels.push(self.u16()?);
        }
        r.cluster = u64::from_le_bytes(self.n()?);
        Some(r)
    }
}

/// Greedy collapse, longest first: a row joins a kept one with the same labels that matches at least `t` of its residues.
// ponytail: all against all within a label, so a family of millions of rows needs a clusterer in front (ANNOTATION.md)
fn collapse(cols: &[Vec<u8>], rows: &[Row], t: f32) -> Vec<usize> {
    let n: Vec<usize> = cols.iter().map(|c| c.iter().filter(|&&a| a < 20).count()).collect();
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by_key(|&i| (std::cmp::Reverse(n[i]), rows[i].acc, i));
    if t <= 0.0 {
        return (0..rows.len()).collect();
    }
    let mut kept: std::collections::HashMap<&[u16], Vec<usize>> = Default::default();
    for i in order {
        let need = (t * n[i] as f32).ceil() as usize;
        let k = kept.entry(&rows[i].labels).or_default();
        if !k.iter().any(|&j| cols[j].iter().zip(&cols[i]).filter(|(a, b)| a == b && **b < 20).count() >= need) {
            k.push(i);
        }
    }
    let mut v: Vec<usize> = kept.into_values().flatten().collect();
    v.sort_unstable();
    v
}

/// `rows`: representatives, then members sorted by cluster, each with a representative row of its cluster. A member is
/// stored against whichever of its representative's rows leaves the fewest literal residues.
fn block(acc: u32, len: usize, schemes: usize, rows: &[Row], bits: &[u8]) -> Vec<u8> {
    let (mut heads, mut labels, mut ops, mut seq, mut parents, mut runs) = (vec![], vec![], vec![], vec![], vec![], vec![]);
    let members = rows.iter().filter(|r| r.cluster > 0).count();
    let nr = rows.len() - members;
    assert!(rows[..nr].iter().all(|r| r.cluster == 0), "members must come last");
    assert!(rows[nr..].is_sorted_by_key(|r| r.cluster), "members must be sorted by cluster");
    let mut of: std::collections::HashMap<u64, Vec<usize>> = Default::default();
    rows[..nr].iter().enumerate().for_each(|(i, r)| of.entry(r.acc).or_default().push(i));
    let mut ppos: Vec<Option<Vec<u16>>> = vec![None; nr];
    let mut last = 0i64;
    for r in rows {
        assert!(r.left < 16 && r.right < 16 && r.acc < 1 << 40 && r.seq.len() < 65536);
        if r.cluster == 0 {
            heads.extend_from_slice(&r.acc.to_le_bytes()[..5]);
        }
        heads.extend_from_slice(&r.hmm_from.to_le_bytes());
        heads.extend_from_slice(&(r.seq.len() as u16).to_le_bytes());
        heads.push(r.left << 4 | r.right);
        if r.cluster == 0 {
            pack_ops(&r.ops, &mut ops);
            pack5(&r.seq, &mut seq);
            continue;
        }
        let cands = of.get(&r.cluster).unwrap_or_else(|| panic!("PF{acc:05}: {}'s representative {} has no row", r.acc, r.cluster));
        let (i, (ru, lit)) = cands.iter().map(|&i| {
            let pp = ppos[i].get_or_insert_with(|| rows[i].columns(len).expect("a representative's row").1);
            (i, diff(r, &rows[i], pp))
        }).min_by_key(|(i, (_, lit))| (lit.len(), *i)).unwrap();
        let (c0, w) = (r.hmm_from as usize - 1, span(&r.ops));
        if clip(&rows[i].ops, rows[i].hmm_from as usize - 1, c0, c0 + w) == r.ops {
            ops.push(CLIPPED);
            leb(w, &mut ops);
        } else {
            pack_ops(&r.ops, &mut ops);
        }
        leb(zigzag(i as i64 - last), &mut parents);
        last = i as i64;
        runs.extend_from_slice(&ru);
        pack5(&lit, &mut seq);
    }
    for s in 0..schemes {
        rows.iter().for_each(|r| labels.extend_from_slice(&r.labels[s].to_le_bytes()));
    }
    let mut o = MAGIC.to_vec();
    for x in [acc, len as u32, rows.len() as u32, schemes as u32, members as u32] {
        o.extend_from_slice(&x.to_le_bytes());
    }
    let parts: [&[u8]; 7] = [bits, &heads, &labels, &ops, &seq, &parents, &runs];
    parts.iter().for_each(|p| o.extend_from_slice(&(p.len() as u64).to_le_bytes()));
    parts.iter().for_each(|p| o.extend_from_slice(p));
    o
}

#[cfg_attr(not(test), allow(dead_code))] // tests: the whole block, against `layout` and its parts
pub struct Block {
    pub acc: u32,
    pub len: usize,
    pub reps: usize, // rows[..reps] are representatives, rows[reps..] members
    pub bits: Vec<u8>,
    pub rows: Vec<Row>,
}
/// The whole block decoded: `layout`, then every representative and every cluster's members.
#[cfg_attr(not(test), allow(dead_code))]
pub fn read_block(b: &[u8]) -> Result<Block, String> {
    let l = layout(b)?;
    let mut rows = (0..l.reps).map(|i| l.rep(i)).collect::<Result<Vec<_>, _>>()?;
    for k in 0..l.clusters.len() {
        let m = l.members(k)?;
        rows.extend(m);
    }
    Ok(Block { acc: l.acc, len: l.len, reps: l.reps, bits: l.part[0].to_vec(), rows })
}

/// A cluster with members: its representative's accession, its members (indices among the block's members), and
/// where in the parts its first member's bytes start (CIGARs, residues, parents, runs) with the parent row before it.
#[derive(Clone, Copy, Debug)]
pub struct Cluster {
    pub acc: u64,
    pub first: usize,
    pub n: usize,
    at: [usize; 4],
    last: i64,
}

/// Where a block's rows are, from one pass that decodes nothing: representatives can then be decoded in parallel
/// (`rep`), and a cluster's members only when a read keeps the cluster (`members`).
pub struct Layout<'a> {
    pub acc: u32,
    pub len: usize,
    pub n: usize,
    pub reps: usize,
    schemes: usize,
    part: Vec<&'a [u8]>,
    rep_at: Vec<(usize, usize)>, // a representative's CIGAR and residues
    pub clusters: Vec<Cluster>,  // in the block's order, which is by accession
}

fn skip_ops(b: &[u8], at: &mut usize) -> Option<()> {
    loop {
        let x = *b.get(*at)?;
        *at += 1;
        if x == 0xFF {
            return Some(());
        }
        if x & 63 == 63 {
            *at += 2;
        }
    }
}

pub fn layout(b: &[u8]) -> Result<Layout<'_>, String> {
    let u = |at: usize| -> u32 { u32::from_le_bytes(b[at..at + 4].try_into().unwrap()) };
    if b.len() < TOP || &b[..4] != MAGIC {
        return Err("not a block".into());
    }
    let (acc, len, n, schemes, members) = (u(4), u(8) as usize, u(12) as usize, u(16) as usize, u(20) as usize);
    let sizes: Vec<usize> = (0..7).map(|i| u64::from_le_bytes(b[24 + 8 * i..32 + 8 * i].try_into().unwrap()) as usize).collect();
    if TOP + sizes.iter().sum::<usize>() != b.len() || sizes[0] != 20 * len || sizes[1] != HEAD * n - 5 * members || sizes[2] != 2 * n * schemes
        || members > n {
        return Err(format!("PF{acc:05}: the block's sizes do not add up"));
    }
    let mut at = TOP;
    let part: Vec<&[u8]> = sizes.iter().map(|&s| { at += s; &b[at - s..at] }).collect();
    let nr = n - members;
    let mut l = Layout { acc, len, n, reps: nr, schemes, part, rep_at: Vec::with_capacity(nr), clusters: vec![] };
    let (mut o, mut q, mut ra, mut pa, mut last) = (0, 0, 0, 0, 0i64);
    for i in 0..n {
        let sl = l.head(i).2;
        if i < nr {
            l.rep_at.push((o, q));
            skip_ops(l.part[3], &mut o).ok_or("short CIGARs")?;
            q += (5 * sl).div_ceil(8);
            continue;
        }
        let state = ([o, q, pa, ra], last);
        if l.part[3].get(o) == Some(&CLIPPED) {
            o += 1;
            unleb(l.part[3], &mut o).ok_or("short CIGARs")?;
        } else {
            skip_ops(l.part[3], &mut o).ok_or("short CIGARs")?;
        }
        let pi = last + unzigzag(unleb(l.part[5], &mut pa).ok_or("short parents")?);
        last = pi;
        let pi = usize::try_from(pi).ok().filter(|&x| x < nr).ok_or_else(|| format!("PF{acc:05}: a member's parent is not a representative"))?;
        let cl = l.head(pi).0;
        match l.clusters.last_mut() {
            Some(c) if c.acc == cl => c.n += 1,
            _ => l.clusters.push(Cluster { acc: cl, first: i - nr, n: 1, at: state.0, last: state.1 }),
        }
        let (mut p, mut lit) = (0, 0);
        while p < sl {
            let (a, e) = get_pair(l.part[6], &mut ra).ok_or("short runs")?;
            if p + a + e > sl {
                return Err(format!("PF{acc:05}: a member's runs pass its end"));
            }
            lit += e;
            p += a + e;
        }
        q += (5 * lit).div_ceil(8);
    }
    if o > l.part[3].len() || q > l.part[4].len() {
        return Err(format!("PF{acc:05}: short {}", if q > l.part[4].len() { "sequences" } else { "CIGARs" }));
    }
    if o != l.part[3].len() || q != l.part[4].len() || pa != l.part[5].len() || ra != l.part[6].len() {
        return Err(format!("PF{acc:05}: bytes left over"));
    }
    if !l.clusters.is_sorted_by_key(|c| c.acc) {
        return Err(format!("PF{acc:05}: members are not sorted by cluster"));
    }
    Ok(l)
}

impl Layout<'_> {
    /// Row i's accession (0 for a member: a member's head has none, only its last 5 bytes), hmm_from, residues and
    /// flanks.
    fn head(&self, i: usize) -> (u64, u16, usize, u8) {
        let nr = self.reps;
        let (acc, h) = match i.checked_sub(nr) {
            None => (self.part[1][HEAD * i..HEAD * i + 5].iter().rev().fold(0, |a, &x| a << 8 | x as u64), &self.part[1][HEAD * i + 5..HEAD * (i + 1)]),
            Some(j) => (0, &self.part[1][HEAD * nr + 5 * j..HEAD * nr + 5 * (j + 1)]),
        };
        (acc, u16::from_le_bytes([h[0], h[1]]), u16::from_le_bytes([h[2], h[3]]) as usize, h[4])
    }
    fn row_head(&self, i: usize) -> Row {
        let (acc, hmm_from, sl, fl) = self.head(i);
        let n = self.n;
        let part = &self.part[2];
        Row {
            acc,
            hmm_from,
            left: fl >> 4,
            right: fl & 15,
            ops: vec![],
            seq: vec![0; sl],
            labels: (0..self.schemes).map(|s| { let x = 2 * (s * n + i); u16::from_le_bytes([part[x], part[x + 1]]) }).collect(),
            cluster: 0,
        }
    }
    /// Representative i.
    pub fn rep(&self, i: usize) -> Result<Row, String> {
        let mut r = self.row_head(i);
        let (mut o, q) = self.rep_at[i];
        r.ops = unpack_ops(self.part[3], &mut o).ok_or("short CIGARs")?;
        let bytes = self.part[4].get(q..q + (5 * r.seq.len()).div_ceil(8)).ok_or("short sequences")?;
        r.seq = unpack5(bytes, r.seq.len());
        Ok(r)
    }
    /// The members of cluster k; their parents (representatives) are decoded here, as few as the cluster has.
    pub fn members(&self, k: usize) -> Result<Vec<Row>, String> {
        let (acc, len, nr, part) = (self.acc, self.len, self.reps, &self.part);
        let c = self.clusters[k];
        let ([mut o, mut q, mut pa, mut ra], mut last) = (c.at, c.last);
        // the parents and their positions by column: a cluster has few parents
        let mut ppos: Vec<(usize, Row, Vec<u16>)> = vec![];
        let mut out = Vec::with_capacity(c.n);
        for j in c.first..c.first + c.n {
            let mut r = self.row_head(nr + j);
            let sl = r.seq.len();
            let mut clipped = None;
            if part[3].get(o) == Some(&CLIPPED) {
                o += 1; // the parent's, cut below
                clipped = Some(unleb(part[3], &mut o).ok_or("short CIGARs")?);
            } else {
                r.ops = unpack_ops(part[3], &mut o).ok_or("short CIGARs")?;
            }
            let pi = last + unzigzag(unleb(part[5], &mut pa).ok_or("short parents")?);
            last = pi;
            let pi = usize::try_from(pi).ok().filter(|&x| x < nr).ok_or_else(|| format!("PF{acc:05}: a member's parent is not a representative"))?;
            let at = match ppos.iter().position(|x| x.0 == pi) {
                Some(x) => x,
                None => {
                    let parent = self.rep(pi)?;
                    let cols = parent.columns(len)?.1;
                    ppos.push((pi, parent, cols));
                    ppos.len() - 1
                }
            };
            let parent = &ppos[at].1;
            r.cluster = parent.acc;
            if let Some(w) = clipped {
                let c0 = r.hmm_from as usize - 1;
                r.ops = clip(&parent.ops, parent.hmm_from as usize - 1, c0, c0 + w);
                if span(&r.ops) != w {
                    return Err(format!("PF{acc:05}: a member's columns are not all its parent's"));
                }
            }
            let m = mapping(&r, &ppos[at].2);
            let (mut p, mut literal_at) = (0, vec![]);
            while p < sl {
                let (a, e) = get_pair(part[6], &mut ra).ok_or("short runs")?;
                if p + a + e > sl {
                    return Err(format!("PF{acc:05}: a member's runs pass its end"));
                }
                for k in p..p + a {
                    r.seq[k] = *m[k].and_then(|x| parent.seq.get(x)).ok_or_else(|| format!("PF{acc:05}: a copied residue outside the parent"))?;
                }
                literal_at.extend(p + a..p + a + e);
                p += a + e;
            }
            let bytes = part[4].get(q..q + (5 * literal_at.len()).div_ceil(8)).ok_or("short sequences")?;
            q += bytes.len();
            let got = unpack5(bytes, literal_at.len());
            for (k, x) in literal_at.into_iter().zip(got) {
                r.seq[k] = x;
            }
            out.push(r);
        }
        Ok(out)
    }
}

/// bundle-build OUT_DIR T < stream: (acc u32, columns u32, rows u32, schemes u32, rows...)*. Writes rows.bin and families.tsv
/// (accession, columns, representative rows, before collapsing, offset, bytes, member rows, members left out).
pub fn build(out: &Path, t: f32) {
    let mut f = std::io::BufWriter::with_capacity(1 << 20, File::create(out.join("rows.bin")).unwrap());
    let mut i = In(std::io::BufReader::with_capacity(1 << 20, std::io::stdin().lock()));
    let (mut tsv, mut at, mut last) = (String::new(), 0u64, 0u32);
    while let Some(acc) = i.u32() {
        let (len, n, schemes) = (i.u32().unwrap() as usize, i.u32().unwrap() as usize, i.u32().unwrap() as usize);
        assert!(acc > last, "families out of order");
        last = acc;
        let all: Vec<Row> = (0..n).map(|_| i.row(schemes).expect("the stream ends inside a family")).collect();
        let (rows, mut members): (Vec<Row>, Vec<Row>) = all.into_iter().partition(|r| r.cluster == 0);
        assert!(members.is_empty() || t <= 0.0, "members are only kept uncollapsed (collapse 0)");
        let cols: Vec<Vec<u8>> = rows.iter().map(|r| r.columns(len).unwrap_or_else(|e| panic!("PF{acc:05} {e}")).0).collect();
        let mut count = vec![[0u32; AA]; len];
        cols.iter().for_each(|x| x.iter().enumerate().for_each(|(c, &a)| count[c][a as usize] += 1));
        let mut bits = vec![0u8; 20 * len];
        for c in 0..len {
            let s = count[c][..20].iter().sum::<u32>() as f32;
            for a in 0..20 {
                let p = (count[c][a] as f32 + 0.05) / (s + 1.0);
                bits[20 * c + a] = (-4.0 * p.log2()).round().clamp(0.0, 255.0) as u8;
            }
        }
        let mut kept: Vec<Row> = collapse(&cols, &rows, t).into_iter().map(|k| rows[k].clone()).collect();
        // a member whose representative has no row in the family is never reached: left out
        let mut reps: Vec<u64> = kept.iter().map(|r| r.acc).collect();
        reps.sort_unstable();
        let before = members.len();
        members.retain(|r| reps.binary_search(&r.cluster).is_ok());
        members.iter().for_each(|r| { r.columns(len).unwrap_or_else(|e| panic!("PF{acc:05} {e}")); });
        members.sort_by_key(|r| r.cluster);
        let (nr, nm) = (kept.len(), members.len());
        kept.append(&mut members);
        let b = block(acc, len, schemes, &kept, &bits);
        f.write_all(&b).unwrap();
        writeln!(tsv, "{acc}\t{len}\t{nr}\t{}\t{at}\t{}\t{nm}\t{}", rows.len(), b.len(), before - nm).unwrap();
        at += b.len() as u64;
    }
    f.flush().unwrap();
    std::fs::write(out.join("families.tsv"), tsv).unwrap();
}

/// The exact shortcut's windows: KW residues, sampled by content (a window whose hash is 0 mod KS), so identical
/// sequences sample the same windows wherever they lie.
const KW: usize = 10;
const KS: u32 = 4;
fn sampled(seq: &[u8], mut f: impl FnMut(u32)) {
    // a rolling hash, base 21 (exact below 21^KW < 2^64), mixed; a window with a residue past 19 is skipped
    const POW: u64 = 21u64.pow(KW as u32 - 1);
    let (mut h, mut run) = (0u64, 0usize);
    for (i, &a) in seq.iter().enumerate() {
        if a >= 20 {
            (h, run) = (0, 0);
            continue;
        }
        if run == KW {
            h -= seq[i - KW] as u64 * POW;
        } else {
            run += 1;
        }
        h = h * 21 + a as u64;
        if run == KW {
            let m = (h.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 32) as u32;
            if m % KS == 0 {
                f(m);
            }
        }
    }
}

/// Reads to a batch of the first stage (`scan_batch`).
const BATCH: usize = 16;
/// LOOKUP_TRACE_OUT's columns: a traced read and unit; whether the unit has a representative row in the family;
/// whether the first stage kept it; the unit's best column score over its rows, the read's best, the cut, and
/// how many rows beat the unit's; the unit's best banded score (-1: no shared residue), the read's best; whether
/// the unit is among the tied best.
const TRACE_HEADER: &str = "qid\tunit\tfound\tkept\tcol\tcol_best\tcut\tcol_rank\tband\tband_best\ttied\n";


/// A pointer that threads may write through at places no other thread writes.
struct Shared(*mut u8);
unsafe impl Sync for Shared {}

/// A read's call after the tie-break: the cluster named, its posterior, and every cluster with at least `cand()` of
/// the named cluster's posterior (the named one too), most likely first.
#[derive(Debug, PartialEq)]
pub struct Resolved {
    pub unit: u64,
    pub share: f64,
    pub cands: Vec<u64>,
}
/// With `LOOKUP_CAND` set, a read's candidates are the clusters with that share of the named cluster's posterior or
/// more (0 lists every tied cluster, as a truth set wants); unset, the named and then the clusters tied or near on the
/// most reads (`resolve`).
fn cand() -> Option<f64> {
    std::env::var("LOOKUP_CAND").ok().map(|x| x.parse().unwrap())
}

/// Ties broken by abundance: an EM over a family's clusters, each read's tied clusters (`sets`, in the order a tie
/// in posterior falls back on) the ones it may come from. A cluster that explains many reads, as the read's own
/// protein does over every window of its gene, takes the reads it shares with clusters that explain few. Clusters
/// that are always tied together stay equal, so their reads stay ambiguous, and list them all as candidates.
/// Also returns the groups no read tells apart that a read lists one of: that one first, then the rest (LOOKUP_CLASSES).
pub fn resolve(sets: &[Vec<(u64, f64)>]) -> (Vec<Resolved>, Vec<Vec<u64>>) {
    use std::collections::HashMap;
    let mut id: HashMap<u64, u32> = HashMap::new();
    let ix: Vec<Vec<(u32, u64)>> = sets.iter()
        .map(|s| s.iter().map(|&(u, w)| { let n = id.len() as u32; (*id.entry(u).or_insert(n), w.to_bits()) }).collect()).collect();
    // reads with the same candidates and weights are one term, counted
    let mut uniq: HashMap<Vec<(u32, u64)>, f64> = HashMap::new();
    for s in ix.iter().filter(|s| s.len() > 1) {
        let mut k = s.clone();
        k.sort_unstable();
        *uniq.entry(k).or_default() += 1.0;
    }
    let mut pi = vec![0.0f64; id.len()];
    let fixed: Vec<f64> = { // the reads with one cluster, the same every round
        let mut f = vec![0.0; id.len()];
        ix.iter().filter(|s| s.len() == 1).for_each(|s| f[s[0].0 as usize] += 1.0);
        f
    };
    let n = ix.iter().filter(|s| !s.is_empty()).count().max(1) as f64;
    pi.iter_mut().for_each(|p| *p = 1.0 / id.len().max(1) as f64);
    if !uniq.is_empty() {
        // in a fixed order: a HashMap's differs run to run, and the sums' rounding with it, which named the other of
        // an exact tie (2 reads in 104,111 on the devset)
        let mut terms: Vec<(&Vec<(u32, u64)>, f64)> = uniq.iter().map(|(k, &w)| (k, w)).collect();
        terms.sort_unstable_by(|a, b| a.0.cmp(b.0));
        // ponytail: one thread, a family at a time; rounds until no share moves by 1e-6 of a read's, at most 500
        for _ in 0..500 {
            let mut next = fixed.clone();
            for (s, w) in &terms {
                let z: f64 = s.iter().map(|&(u, l)| pi[u as usize] * f64::from_bits(l)).sum();
                if z > 0.0 {
                    s.iter().for_each(|&(u, l)| next[u as usize] += w * pi[u as usize] * f64::from_bits(l) / z);
                }
            }
            let mut moved = 0.0f64;
            for (p, x) in pi.iter_mut().zip(&next) {
                let x = x / n;
                moved = moved.max((x - *p).abs());
                *p = x;
            }
            if moved * n < 1e-6 {
                break;
            }
        }
    }
    let min = cand();
    // a read's candidates, unless LOOKUP_CAND: the named, then the clusters tied or near on the most of the family's
    // reads, at most LOOKUP_TOP (5) in all. The EM's posterior drives a cluster whose reads another cluster also
    // explains, with a few more, to nothing, though it is often the read's true protein (conserved families, where
    // one consensus-like protein collects reads of many species); its support stays near the named one's. Devset,
    // six Zymo runs: gene domains with the truth among their reads' candidates .958-.981 by posterior (0.001),
    // .980-.988 with 3 (1.3-2.9 candidates a read), .986-.993 with 5 (1.4-4.5)
    let top: usize = std::env::var("LOOKUP_TOP").map_or(5, |x| x.parse().unwrap());
    let mut support = vec![0u32; id.len()];
    ix.iter().flatten().for_each(|&(u, _)| support[u as usize] += 1);
    // clusters no read tells apart: candidates of the same reads with the same weights, so the same posterior
    // everywhere. A read lists one of each (the first, as named), as one serves the reads as well as all: on the devset
    // they cut a sample's reference 2.4-15x (LOOKUP_CLASSES=0: list them all)
    let classes = std::env::var("LOOKUP_CLASSES").map_or(true, |x| x != "0");
    let mut sig = vec![0u64; id.len()];
    if classes {
        for (k, s) in ix.iter().enumerate() {
            for &(u, w) in s {
                sig[u as usize] = hash(sig[u as usize] ^ hash(k as u64 ^ w.rotate_left(17)));
            }
        }
    }
    let calls: Vec<Resolved> = sets.iter().zip(&ix).map(|(s, i)| {
        let z: f64 = i.iter().map(|&(u, l)| pi[u as usize] * f64::from_bits(l)).sum();
        let post: Vec<f64> = i.iter()
            .map(|&(u, l)| if z > 0.0 { pi[u as usize] * f64::from_bits(l) / z } else { 1.0 / i.len() as f64 }).collect();
        // the first of the highest, so an exact tie names what the hash order named before
        let best = (0..s.len()).fold(None, |b: Option<usize>, j| match b { Some(b) if post[b] >= post[j] => Some(b), _ => Some(j) });
        let mut c: Vec<usize> = match min {
            Some(min) => {
                let floor = best.map_or(0.0, |b| min * post[b]);
                let mut c: Vec<usize> = (0..s.len()).filter(|&j| post[j] >= floor).collect();
                c.sort_by(|&a, &b| post[b].total_cmp(&post[a]).then(a.cmp(&b)));
                c
            }
            None => {
                let mut c: Vec<usize> = (0..s.len()).collect();
                let sup = |j: usize| support[i[j].0 as usize];
                c.sort_by(|&a, &b| (Some(b) == best).cmp(&(Some(a) == best))
                    .then(sup(b).cmp(&sup(a))).then(post[b].total_cmp(&post[a])).then(a.cmp(&b)));
                c
            }
        };
        if classes {
            let mut seen = std::collections::HashSet::new();
            c.retain(|&j| seen.insert(sig[i[j].0 as usize]));
        }
        if min.is_none() && top > 0 {
            c.truncate(top);
        }
        match best {
            Some(b) => Resolved { unit: s[b].0, share: post[b], cands: c.iter().map(|&j| s[j].0).collect() },
            None => Resolved { unit: 0, share: 0.0, cands: vec![] },
        }
    }).collect();
    let mut groups = vec![];
    if classes {
        let mut by: HashMap<u64, Vec<u64>> = HashMap::new();
        for (&u, &k) in &id {
            by.entry(sig[k as usize]).or_default().push(u);
        }
        let mut done = std::collections::HashSet::new();
        for u in calls.iter().flat_map(|c| &c.cands) {
            let g = &by[&sig[id[u] as usize]];
            if g.len() > 1 && done.insert(sig[id[u] as usize]) {
                let mut rest: Vec<u64> = g.iter().copied().filter(|x| x != u).collect();
                rest.sort_unstable();
                groups.push([vec![*u], rest].concat());
            }
        }
    }
    (calls, groups)
}

/// bundle-query DIR QUERIES OUT K SECOND [MARGIN]: QUERIES is the same stream with no schemes, a row's accession being
/// the query's id. OUT: qid, score, self score, tied clusters, the accession named (the tie broken by `resolve`, over
/// the family's reads), then each scheme's commonest label among the tied rows, then the named cluster's posterior and
/// the candidates' accessions, comma-separated (`resolve`). A cluster is named by its representative's accession, also when a member's row scored best.
/// The banded score sees the best SECOND rows by column score, and with MARGIN > 0 only those within MARGIN of the
/// read's best column score.
pub fn query(dir: &Path, queries: &Path, out: &Path, k: usize, second: usize, margin: i16, threads: usize) {
    use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering::Relaxed};
    use std::sync::OnceLock;
    use std::time::Instant;
    let index: Vec<Vec<u64>> = std::fs::read_to_string(dir.join("families.tsv")).unwrap().lines()
        .map(|l| l.split('\t').map(|x| x.parse().unwrap()).collect()).collect();
    let mut f = File::open(dir.join("rows.bin")).unwrap();
    let mut i = In(std::io::BufReader::new(File::open(queries).unwrap()));
    let bl = blosum();
    let mut o = String::new();
    let (mut t_read, mut t_decode, mut t_search) = (0.0, 0.0, 0.0);
    // CPU time by stage, summed over threads, in ns: first stage, members decoded, column scores, banded
    let cpu: [AtomicU64; 4] = Default::default();
    // reads searched, and rows they took to the column and banded scores
    let rows: [AtomicU64; 3] = Default::default();
    let expand: Option<i16> = std::env::var("LOOKUP_EXPAND").ok().map(|x| x.parse().unwrap());
    // LOOKUP_NEAR d (default 10): a read's candidates for the tie-break are the clusters within d of its best banded
    // score, not only those tied at it, each weighed exp(LOOKUP_LAMBDA * (score - best)) (BLOSUM62's half bits:
    // ln 2 / 2), so an abundant protein takes back a read a sequencing error moved to a relative. Devset, six Zymo
    // runs: precision of distinct proteins +6-19 points, recall_1 -0.006 at most; 20 no better than 10; 0: exact ties
    let near_d: i16 = std::env::var("LOOKUP_NEAR").map_or(10, |x| x.parse().unwrap());
    let lambda: f64 = std::env::var("LOOKUP_LAMBDA").map_or(std::f64::consts::LN_2 / 2.0, |x| x.parse().unwrap());
    // the exact shortcut (`exact_rows`), in a family with no more than LOOKUP_EXACT rows (representatives and members)
    // a distinct read: its index costs about 2 us a row (every member decoded), and saves about 5 ms a read settled
    // (devset, 2026-12-02). 0: never
    let exact_rows_a_read: usize = std::env::var("LOOKUP_EXACT").map_or(3000, |x| x.parse().unwrap());
    // reads the shortcut settled, members decoded for its index, families indexed
    let exact_n: [AtomicU64; 3] = Default::default();
    let ns = |t: Instant| t.elapsed().as_nanos() as u64;
    // LOOKUP_TRACE: lines `qid<TAB>unit,unit...` (the truth's clusters); where each unit falls out goes to
    // LOOKUP_TRACE_OUT (TRACE_HEADER). For diagnosis only: it decodes the truth's members whether kept or not.
    let trace: std::collections::HashMap<u64, Vec<u64>> = std::env::var("LOOKUP_TRACE").map_or_else(|_| Default::default(), |p| {
        std::fs::read_to_string(p).unwrap().lines().map(|l| {
            let (q, us) = l.split_once('\t').expect("LOOKUP_TRACE: qid<TAB>units");
            (q.parse().unwrap(), us.split(',').map(|u| u.parse().unwrap()).collect())
        }).collect()
    });
    let traced = Mutex::new(String::from(TRACE_HEADER));
    let mut eq = String::new();
    while let Some(acc) = i.u32() {
        let (len, n, _) = (i.u32().unwrap() as usize, i.u32().unwrap() as usize, i.u32().unwrap());
        let qs: Vec<Row> = (0..n).map(|_| i.row(0).expect("the queries end inside a family")).collect();
        // identical queries (the same columns and residues: duplicate reads, or reads cut to the same window) are
        // searched once and their calls copied: 17-74% of a sample's alignments on the devset (2026-12-02)
        let (uq, dup) = {
            let mut first: std::collections::HashMap<(u16, &[(u8, u16)], &[u8]), usize> = Default::default();
            let dup: Vec<usize> = qs.iter().enumerate()
                .map(|(j, q)| *first.entry((q.hmm_from, &q.ops[..], &q.seq[..])).or_insert(j)).collect();
            let mut uq: Vec<usize> = (0..qs.len()).filter(|&j| dup[j] == j).collect();
            // by first column, so a batch's reads share columns, and the first stage's tiles of them stay in cache
            // (10% less first-stage CPU on the devset)
            uq.sort_by_key(|&j| (qs[j].hmm_from, j));
            (uq, dup)
        };
        let Some(x) = index.iter().find(|x| x[0] == acc as u64) else { continue }; // a family with no row in the index
        assert_eq!(x[1] as usize, len, "PF{acc:05}: the reads' model has {len} columns, the index's {}", x[1]);
        let t0 = Instant::now();
        let mut b = vec![0; x[5] as usize];
        f.seek(SeekFrom::Start(x[4])).unwrap();
        f.read_exact(&mut b).expect("rows.bin is shorter than families.tsv says");
        let t1 = Instant::now();
        let lay = layout(&b).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!((lay.acc, lay.len), (acc, len));
        let nr = lay.reps; // the first stage sees representatives only
        // a representative's accession, and the whole row, decoded when wanted: kept decoded, the rows took ~300 bytes
        // each (3.7 GB for PF00005's 12 M)
        let rep_acc = |r: usize| lay.head(r).0;
        let rep_row = |r: usize| lay.rep(r).unwrap_or_else(|e| panic!("PF{acc:05} {e}"));
        let bits = &lay.part[0];
        // the representatives' residues by column, each row written by one thread
        // the representatives' residues by column (the first stage) and by row (the column scores), each row written
        // by one thread
        let (mut m, mut rm) = (vec![NONE; nr * len], vec![NONE; nr * len]);
        let (mp, rp) = (Shared(m.as_mut_ptr()), Shared(rm.as_mut_ptr()));
        parallel(nr.div_ceil(4096), threads.min(nr.div_ceil(4096)), |t| {
            let (mp, rp) = (&mp, &rp);
            for r in t * 4096..nr.min((t + 1) * 4096) {
                let x = rep_row(r);
                x.walk(len, |_, _| {}).unwrap_or_else(|e| panic!("PF{acc:05} {e}"));
                // SAFETY: walk checked the columns (c < len), and row r is this thread's only
                x.walk(len, |c, p| unsafe {
                    *mp.0.add(c * nr + r) = x.seq[p];
                    *rp.0.add(r * len + c) = x.seq[p];
                }).unwrap();
            }
        });
        // a cluster's members and their residues by column, decoded when a read first keeps the cluster
        let members: Vec<OnceLock<(Packed, Vec<u8>)>> = (0..lay.clusters.len()).map(|_| OnceLock::new()).collect();
        let cluster = |k: usize| -> &(Packed, Vec<u8>) {
            members[k].get_or_init(|| {
                let t = Instant::now();
                let x = lay.members(k).unwrap_or_else(|e| panic!("{e}"));
                let mut codes = vec![NONE; x.len() * len];
                for (r, ch) in x.iter().zip(codes.chunks_mut(len)) {
                    r.walk(len, |c, p| ch[c] = r.seq[p]).unwrap_or_else(|e| panic!("PF{acc:05} {e}"));
                }
                cpu[1].fetch_add(ns(t), Relaxed);
                (Packed::new(&x), codes)
            })
        };
        let member = |j: usize| -> Row {
            let k = lay.clusters.partition_point(|c| c.first + c.n <= j);
            cluster(k).0.row(j - lay.clusters[k].first)
        };
        let row_of = |r: usize| -> Row { if r < nr { rep_row(r) } else { member(r - nr) } };
        let cluster_of = |r: usize| lay.clusters.binary_search_by_key(&rep_acc(r), |c| c.acc).ok();
        // the exact shortcut's index: (window hash, representative), each sampled window of a cluster's rows
        // (representative and members, all decoded here) once
        let members_n: usize = lay.clusters.iter().map(|c| c.n).sum();
        let exact = !uq.is_empty() && (nr + members_n) <= exact_rows_a_read.saturating_mul(uq.len());
        let exact_ix: Vec<(u32, u32)> = if exact {
            exact_n[2].fetch_add(1, Relaxed);
            parallel(lay.clusters.len(), threads, |k| { cluster(k); });
            exact_n[1].fetch_add(members_n as u64, Relaxed);
            let parts: Vec<Mutex<Vec<(u32, u32)>>> = (0..nr.div_ceil(4096)).map(|_| Default::default()).collect();
            parallel(parts.len(), threads, |t| {
                let (mut out, mut hs) = (vec![], vec![]);
                for r in t * 4096..nr.min((t + 1) * 4096) {
                    hs.clear();
                    sampled(&rep_row(r).seq, |h| hs.push(h));
                    if let Some(k) = cluster_of(r) {
                        let p = &cluster(k).0;
                        (0..p.rows()).for_each(|i| sampled(p.seq(i), |h| hs.push(h)));
                    }
                    hs.sort_unstable();
                    hs.dedup();
                    out.extend(hs.iter().map(|&h| (h, r as u32)));
                }
                *parts[t].lock().unwrap() = out;
            });
            let mut ix: Vec<(u32, u32)> = parts.into_iter().flat_map(|p| p.into_inner().unwrap()).collect();
            ix.sort_unstable();
            ix
        } else {
            vec![]
        };
        // The exact shortcut: the rows whose sequence holds the read's whole, found through the read's sampled window
        // with the fewest clusters. Such a row scores the read's own score, which no row can pass (BLOSUM62 scores a
        // residue highest against itself), so these rows are the read's ties, from the whole family. None when no row
        // holds the read, or the read samples no window: the full search.
        let exact_rows = |q: &Row| -> Option<Vec<usize>> {
            // each window's clusters (sorted by representative); a row holding the read holds every window of it, so
            // its cluster is in every list: the shortest list, kept where the others hold it too
            let mut lists: Vec<&[(u32, u32)]> = vec![];
            sampled(&q.seq, |h| {
                let lo = exact_ix.partition_point(|x| x.0 < h);
                lists.push(&exact_ix[lo..lo + exact_ix[lo..].partition_point(|x| x.0 == h)]);
            });
            lists.sort_by_key(|l| l.len());
            let (first, rest) = lists.split_first()?;
            let holds = |t: &[u8]| t.windows(q.seq.len()).any(|w| w == &q.seq[..]);
            let mut rows = vec![];
            for &(_, r) in first.iter().filter(|x| rest.iter().all(|l| l.binary_search_by_key(&x.1, |y| y.1).is_ok())) {
                let r = r as usize;
                // a cluster is tied through its first row that holds the read: ties are clusters
                if holds(&rep_row(r).seq) {
                    rows.push(r);
                } else if let Some(k) = cluster_of(r) {
                    let p = &cluster(k).0;
                    rows.extend((0..p.rows()).find(|&i| holds(p.seq(i))).map(|i| nr + lay.clusters[k].first + i));
                }
            }
            (!rows.is_empty()).then_some(rows)
        };
        // the traced units' representatives, and the rows of their clusters (representative first)
        let rep_of: std::collections::HashMap<u64, usize> = if qs.iter().any(|q| trace.contains_key(&q.acc)) {
            (0..nr).map(|r| (rep_acc(r), r)).collect()
        } else {
            Default::default()
        };
        let unit_rows = |r: usize| -> Vec<usize> {
            let mut v = vec![r];
            if let Ok(k) = lay.clusters.binary_search_by_key(&rep_acc(r), |c| c.acc) {
                cluster(k);
                v.extend((0..lay.clusters[k].n).map(|t| nr + lay.clusters[k].first + t));
            }
            v
        };
        let t2 = Instant::now();
        let lines = Mutex::new(vec![]);
        let next = AtomicUsize::new(0);
        parallel(threads, threads, |_| {
            let (mut buf, mut mine, mut x, mut tp) = (vec![], vec![], vec![NONE; len], vec![0u16; len]);
            loop {
                let lo = next.fetch_add(BATCH, Relaxed);
                let Some(batch) = uq.get(lo..(lo + BATCH).min(uq.len())) else { break };
                if batch.is_empty() {
                    break;
                }
                let batch: Vec<&Row> = batch.iter().map(|&j| &qs[j]).collect();
                let t = Instant::now();
                let rp: Vec<(Vec<u8>, Vec<u16>)> = batch.iter()
                    .map(|q| q.columns(len).unwrap_or_else(|e| panic!("PF{acc:05}, read {e}: another Pfam release?"))).collect();
                let cws: Vec<Vec<(usize, u8, u16)>> = rp.iter()
                    .map(|(row, _)| (0..len).filter(|&c| row[c] < 20).map(|c| (c, row[c], bits[20 * c + row[c] as usize] as u16)).collect())
                    .collect();
                let short: Vec<Option<Vec<usize>>> = batch.iter().map(|q| if exact { exact_rows(q) } else { None }).collect();
                let need: Vec<Vec<(usize, u8, u16)>> = cws.iter().zip(&short).filter(|x| x.1.is_none()).map(|x| x.0.clone()).collect();
                let mut scanned = scan_batch(&m, nr, &need, k.clamp(1, nr.max(1))).into_iter();
                let kept: Vec<Vec<u32>> = short.iter().map(|x| if x.is_none() { scanned.next().unwrap() } else { vec![] }).collect();
                cpu[0].fetch_add(ns(t), Relaxed);
                for (((q, (row, pos)), keep), short) in batch.iter().zip(&rp).zip(kept).zip(short) {
                    let own: i32 = q.seq.iter().filter(|&&a| a < 20).map(|&a| bl[a as usize][a as usize] as i32).sum();
                    let mut scored: Vec<(i16, usize)> = vec![]; // every banded score, with LOOKUP_NEAR
                    let best: (i16, Vec<usize>) = if let Some(rows) = short {
                        exact_n[0].fetch_add(1, Relaxed);
                        (own as i16, rows)
                    } else {
                    let t = Instant::now();
                    let cols: Vec<usize> = (0..len).filter(|&c| row[c] < 20).collect();
                    let col_score = |x: &[u8]| kadane(cols.iter().map(|&c| if x[c] < 21 { bl[row[c] as usize][x[c] as usize] } else { -4 }));
                    // (column score, row): representatives, then the members of their clusters, sixteen rows at a time
                    let prof: Vec<[i16; 32]> = cols.iter()
                        .map(|&c| std::array::from_fn(|a| if a < 21 { bl[row[c] as usize][a] } else { -4 })).collect();
                    let (mut sc, mut refs, mut ids): (Vec<i16>, Vec<&[u8]>, Vec<usize>) = (vec![], vec![], vec![]);
                    for &r in &keep {
                        refs.push(&rm[r as usize * len..(r as usize + 1) * len]);
                        ids.push(r as usize);
                    }
                    kadane_rows(&prof, &cols, &refs, &mut sc);
                    let mut v: Vec<(i16, usize)> = sc.iter().copied().zip(ids.iter().copied()).collect();
                    let mut members_t = 0;
                    if !lay.clusters.is_empty() {
                        // LOOKUP_EXPAND d: only the clusters whose representative's column score is within d of the
                        // read's best representative's (experimental; unset: every kept cluster. Devset, SRR32629731:
                        // d 60 11% less CPU for 0.001 of read_right, d 20 26% for 0.02)
                        let top = v.iter().map(|x| x.0).max().unwrap_or(0);
                        let mut us: Vec<u64> = v.iter().filter(|x| expand.is_none_or(|d| x.0 >= top.saturating_sub(d)))
                            .map(|x| rep_acc(x.1)).collect();
                        us.sort_unstable();
                        us.dedup();
                        (refs, ids, sc) = (vec![], vec![], vec![]);
                        for u in us {
                            if let Ok(k) = lay.clusters.binary_search_by_key(&u, |c| c.acc) {
                                let tm = Instant::now();
                                let codes = &cluster(k).1;
                                members_t += ns(tm);
                                let first = nr + lay.clusters[k].first;
                                for (t, x) in codes.chunks(len).enumerate() {
                                    refs.push(x);
                                    ids.push(first + t);
                                }
                            }
                        }
                        kadane_rows(&prof, &cols, &refs, &mut sc);
                        v.extend(sc.iter().copied().zip(ids.iter().copied()));
                    }
                    rows[0].fetch_add(1, Relaxed);
                    rows[1].fetch_add(v.len() as u64, Relaxed);
                    // the cut: the SECOND-th best column score, raised to MARGIN under the best; only the rows at or
                    // over it are sorted (a selection, not a sort of every row)
                    let all = trace.contains_key(&q.acc).then(|| v.clone()); // the trace ranks the truth among all
                    let mut cut = if v.is_empty() {
                        0
                    } else {
                        let n = second.min(v.len()).max(1);
                        v.select_nth_unstable_by(n - 1, |a, b| b.0.cmp(&a.0)).1 .0
                    };
                    if margin > 0 {
                        cut = cut.max(v.iter().map(|x| x.0).max().unwrap_or(0).saturating_sub(margin));
                    }
                    v.retain(|x| x.0 >= cut);
                    v.sort_unstable_by(|a, b| b.cmp(a));
                    rows[2].fetch_add(v.iter().take_while(|x| x.0 >= cut).count() as u64, Relaxed);
                    cpu[2].fetch_add(ns(t).saturating_sub(members_t), Relaxed);
                    let t = Instant::now();
                    let mut best: (i16, Vec<usize>) = (0, vec![]);
                    // the banded score of row r: on the diagonal of the read's median offset to the row on shared
                    // residues; None with no shared residue
                    // scores by target window and band: rows tied over the read's window (a median of 49 tied
                    // clusters on the devset) are scored once
                    let mut seen: std::collections::HashMap<(Vec<u8>, i32), i16> = Default::default();
                    let mut band = |r: usize| -> Option<i16> {
                        let rw = row_of(r);
                        rw.columns_into(&mut x, &mut tp).unwrap();
                        let mut d: Vec<i32> = cols.iter().filter(|&&c| x[c] == row[c]).map(|&c| tp[c] as i32 - pos[c] as i32).collect();
                        d.sort_unstable();
                        let &d = d.get(d.len() / 2)?;
                        let tt = &rw.seq;
                        let a = (d - 8).clamp(0, tt.len() as i32);
                        let e = (q.seq.len() as i32 + d + 8).clamp(a, tt.len() as i32);
                        let w = &tt[a as usize..e as usize];
                        if let Some(&sc) = seen.get(&(w.to_vec(), d - a)) {
                            return Some(sc);
                        }
                        let sc = sw::score(&q.seq, w, &bl, Some((d - 8 - a, d + 8 - a)), &mut buf);
                        seen.insert((w.to_vec(), d - a), sc);
                        Some(sc)
                    };
                    for &(_, r) in v.iter().take_while(|x| x.0 >= cut) {
                        let Some(sc) = band(r) else { continue };
                        if near_d > 0 {
                            scored.push((sc, r));
                        }
                        if sc > best.0 {
                            best = (sc, vec![r]);
                        } else if sc == best.0 && sc > 0 {
                            best.1.push(r);
                        }
                    }
                    cpu[3].fetch_add(ns(t), Relaxed);
                    for &u in trace.get(&q.acc).into_iter().flatten() {
                        let mut l = format!("{}\t{u}", q.acc);
                        let Some(&ru) = rep_of.get(&u) else {
                            writeln!(l, "\t0\t0\t\t\t\t\t\t\t0").unwrap();
                            traced.lock().unwrap().push_str(&l);
                            continue;
                        };
                        let rows = unit_rows(ru);
                        let col = |j: usize| -> i16 {
                            if j < nr {
                                return col_score(&rm[j * len..(j + 1) * len]);
                            }
                            let m = j - nr;
                            let k = lay.clusters.partition_point(|c| c.first + c.n <= m);
                            let o = (m - lay.clusters[k].first) * len;
                            col_score(&cluster(k).1[o..o + len])
                        };
                        let tc = rows.iter().map(|&j| col(j)).max().unwrap();
                        let tb = rows.iter().filter_map(|&j| band(j)).max().unwrap_or(-1);
                        writeln!(l, "\t1\t{}\t{tc}\t{}\t{cut}\t{}\t{tb}\t{}\t{}",
                                 keep.iter().any(|&r| r as usize == ru) as u8, v.first().map_or(0, |x| x.0),
                                 all.as_ref().unwrap().iter().filter(|x| x.0 > tc).count(), best.0,
                                 best.1.iter().any(|r| rows.contains(r)) as u8).unwrap();
                        traced.lock().unwrap().push_str(&l);
                    }
                    best
                    };
                    // the candidates: (cluster, its best score), the tied and those within LOOKUP_NEAR
                    let mut tied: Vec<(u64, i16)> = best.1.iter().map(|&r| (row_of(r).unit(), best.0))
                        .chain(scored.iter().filter(|x| x.0 > 0 && x.0 >= best.0 - near_d && x.0 < best.0).map(|&(sc, r)| (row_of(r).unit(), sc)))
                        .collect();
                    // in hash order, as an exact tie in posterior names the first; a cluster once, at its best
                    tied.sort_unstable_by_key(|&(u, sc)| (hash(u), u, std::cmp::Reverse(sc)));
                    tied.dedup_by_key(|x| x.0);
                    let nties = tied.iter().filter(|x| x.1 == best.0).count();
                    let mut labels = String::new();
                    for sch in 0..if lay.n > 0 { lay.schemes } else { 0 } {
                        let mut c: std::collections::BTreeMap<u16, usize> = Default::default();
                        best.1.iter().for_each(|&r| *c.entry(row_of(r).labels[sch]).or_default() += 1);
                        // commonest; a label before none, then the lower number, on a tie
                        let top = c.iter().max_by_key(|(&x, &n)| (n, x > 0, std::cmp::Reverse(x))).map_or(0, |x| *x.0);
                        write!(labels, "\t{top}").unwrap();
                    }
                    mine.push((q.acc, (own, best.0, nties), labels, tied));
                }
            }
            lines.lock().unwrap().extend(mine);
        });
        let mut l = lines.into_inner().unwrap();
        if uq.len() < qs.len() {
            let at: std::collections::HashMap<u64, usize> = l.iter().enumerate().map(|(k, x)| (x.0, k)).collect();
            let copies: Vec<_> = (0..qs.len()).filter(|&j| dup[j] != j).map(|j| {
                let x = &l[at[&qs[dup[j]].acc]];
                (qs[j].acc, x.1, x.2.clone(), x.3.clone())
            }).collect();
            l.extend(copies);
        }
        l.sort_unstable_by_key(|x| x.0);
        let sets: Vec<Vec<(u64, f64)>> = l.iter()
            .map(|x| x.3.iter().map(|&(u, sc)| (u, (lambda * (sc - x.1 .1) as f64).exp())).collect()).collect();
        let (calls, groups) = resolve(&sets);
        for g in groups {
            let rest: Vec<String> = g[1..].iter().map(|u| u.to_string()).collect();
            writeln!(eq, "{}\t{}", g[0], rest.join(",")).unwrap();
        }
        for (x, c) in l.iter().zip(calls) {
            let cands: Vec<String> = c.cands.iter().map(|u| u.to_string()).collect();
            let (own, top, nties) = x.1;
            // the score of the cluster named, which with LOOKUP_NEAR may be under the read's best
            let sc = x.3.iter().find(|y| y.0 == c.unit).map_or(top, |y| y.1);
            writeln!(o, "{}\t{sc}\t{own}\t{nties}\t{}{}\t{:.4}\t{}", x.0, c.unit, x.2, c.share, cands.join(",")).unwrap();
        }
        t_read += (t1 - t0).as_secs_f64();
        t_decode += (t2 - t1).as_secs_f64();
        t_search += t2.elapsed().as_secs_f64();
    }
    std::fs::write(out, o).unwrap();
    // the groups no read tells apart that reads list one of: OUT.classes, the one listed, then the rest
    let mut p = out.as_os_str().to_owned();
    p.push(".classes");
    std::fs::write(p, eq).unwrap();
    if let Ok(p) = std::env::var("LOOKUP_TRACE_OUT") {
        std::fs::write(p, traced.into_inner().unwrap()).unwrap();
    }
    let c: Vec<f64> = cpu.iter().map(|x| x.load(Relaxed) as f64 / 1e9).collect();
    let r: Vec<f64> = rows.iter().map(|x| x.load(Relaxed) as f64).collect();
    eprintln!("read {t_read:.2} s, decode {t_decode:.2} s, search {t_search:.2} s on {threads} threads; \
               search CPU: first stage {:.1} s, members {:.1} s, columns {:.1} s, banded {:.1} s; \
               rows a read: {:.0} to the column score, {:.0} to the banded; exact shortcut: {} reads in {} families, {} members decoded for it",
               c[0], c[1], c[2], c[3], r[1] / r[0].max(1.0), r[2] / r[0].max(1.0), exact_n[0].load(Relaxed), exact_n[2].load(Relaxed), exact_n[1].load(Relaxed));
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn windows_sampled_by_content() {
        let s: Vec<u8> = (0..200u64).map(|i| (hash(i) % 20) as u8).collect();
        let (mut a, mut b) = (vec![], vec![]);
        sampled(&s[50..150], |h| a.push(h));
        let shifted = [vec![3u8; 7], s[50..150].to_vec()].concat();
        sampled(&shifted, |h| b.push(h));
        b.retain(|h| a.contains(h));
        assert!(!a.is_empty() && a == b, "{a:?} {b:?}");
        // a residue past 19 breaks windows
        let mut c = vec![];
        sampled(&[s[50..55].to_vec(), vec![20], s[55..60].to_vec()].concat(), |h| c.push(h));
        assert!(c.is_empty());
    }
    #[test]
    fn packed_gives_rows_back() {
        let r = rows();
        let p = Packed::new(&r);
        assert!((0..r.len()).all(|i| p.row(i) == r[i]));
    }
    #[test]
    fn resolve_breaks_ties_by_abundance() {
        let one = |s: &[Vec<u64>]| -> Vec<Vec<(u64, f64)>> { s.iter().map(|x| x.iter().map(|&u| (u, 1.0)).collect()).collect() };
        // gene protein 1 over five windows; homologues 2 and 3 share one window each; 7 and 8 always tied
        let sets = one(&[vec![1], vec![2, 1], vec![1, 3], vec![1, 2], vec![1], vec![8, 7], vec![7, 8], vec![]]);
        let r = resolve(&sets).0;
        for x in &r[..5] {
            // named 1; a homologue sharing the read's window is still listed after it (by support)
            assert_eq!((x.unit, x.cands[0]), (1, 1), "{r:?}");
            assert!(x.share > 0.99, "{r:?}");
        }
        // equal, so the first of the hash order (the set's own order) is named; no read tells them apart, so it alone
        // is listed
        assert_eq!((r[5].unit, r[6].unit), (8, 7));
        assert!((r[5].share - 0.5).abs() < 1e-9 && r[5].cands == [8], "{r:?}");
        assert_eq!(r[7], Resolved { unit: 0, share: 0.0, cands: vec![] });
        // no read of a cluster alone: the one in more sets takes them
        let r = resolve(&one(&[vec![4, 5], vec![5, 6], vec![5]])).0;
        assert!(r.iter().all(|x| x.unit == 5 && x.share > 0.99), "{r:?}");
        // an even tie of 30 on one read, under 0.1 of it each: no read tells them apart, so the named one is listed
        let (r, g) = resolve(&one(&[(1..=30).collect::<Vec<u64>>()]));
        assert_eq!((g.len(), g[0][0], g[0].len()), (1, r[0].unit, 30), "{g:?}");
        assert_eq!(r[0].cands, [r[0].unit], "{r:?}");
        // and told apart (each with a read of its own), LOOKUP_TOP of them are listed, the named first
        let mut sets: Vec<Vec<u64>> = vec![(1..=30).collect()];
        sets.extend((1..=30).map(|u| vec![u]));
        let r = resolve(&one(&sets)).0;
        assert_eq!((r[0].cands.len(), r[0].cands[0]), (5, r[0].unit), "{r:?}");
        // near candidates: a read with an error scores 9 best, a little over gene protein 1, which explains ten other
        // reads; weighed by its lower score, protein 1 still takes it. Alone, 9 keeps it.
        let near = |w: f64| [vec![vec![(9, 1.0), (1, w)]], vec![vec![(1, 1.0)]; 10]].concat();
        assert_eq!(resolve(&near((-2.0f64).exp())).0[0].unit, 1);
        assert_eq!(resolve(&[vec![(9, 1.0), (1, (-2.0f64).exp())]]).0[0].unit, 9);
        // support: 1 ties gene protein 2 on ten reads and has three more (another species' conserved windows), so the
        // EM names 1 and gives 2 nothing; 2 is listed next all the same, before 9, tied on one read only
        let mut sets: Vec<Vec<u64>> = vec![vec![1, 2, 9]];
        sets.extend(std::iter::repeat_n(vec![1, 2], 9));
        sets.extend(std::iter::repeat_n(vec![1], 3));
        let r = resolve(&one(&sets)).0;
        assert_eq!(r[0].cands, [1, 2, 9], "{r:?}");
        assert!(r[0].unit == 1 && r[0].share > 0.99, "{r:?}");
        // 7 and 8 tie on every read: one of them listed; 5 is told apart by a read of its own, so it stays
        let r = resolve(&one(&[vec![7, 8, 5], vec![8, 7], vec![7, 8], vec![5]])).0;
        assert_eq!(r[0].cands.len(), 2, "{r:?}");
        assert!(r[0].cands.contains(&r[0].unit) && r[0].cands.contains(&5), "{r:?}");
    }
    /// What reading gives back: members without their accessions.
    fn known(rows: &[Row]) -> Vec<Row> {
        rows.iter().map(|r| Row { acc: if r.cluster > 0 { 0 } else { r.acc }, ..r.clone() }).collect()
    }
    fn rows() -> Vec<Row> {
        (0..50u64).map(|i| {
            let long = 60 + (i * 7 % 90) as u16;
            let ops = vec![(0, long), (1, 3), (0, 5), (2, 64), (0, 63), (0, 62)];
            let (left, right) = ((i % 11) as u8, (i % 4) as u8);
            let n = left as usize + long as usize + 3 + 5 + 63 + 62 + right as usize;
            // the last 10 are members of rows 1-10's clusters
            let cluster = if i >= 40 { (i - 39) * 21_000_000_003 } else { 0 };
            Row { acc: i * 21_000_000_003, hmm_from: 1 + (i % 5) as u16, left, right, ops, labels: vec![i as u16, 65535 - i as u16], cluster,
                  seq: (0..n as u64).map(|k| (hash(i * 1000 + k) % 21) as u8).collect() }
        }).collect()
    }
    #[test]
    fn round_trip() {
        let (r, bits) = (rows(), vec![7u8; 20 * 400]);
        let mut b = block(44, 400, 2, &r, &bits);
        let x = read_block(&b).unwrap();
        assert_eq!((x.acc, x.len, &x.bits, &x.rows), (44, 400, &bits, &known(&r)));
        assert!(read_block(&b[..b.len() - 1]).is_err(), "a cut block must not pass");
        b[16] = 1;
        assert!(read_block(&b).is_err(), "nor a wrong number of schemes");
        assert_eq!(x.reps, 40);
        assert_eq!(r[45].unit(), r[6].acc);
        assert_eq!(r[5].unit(), r[5].acc);
    }
    #[test]
    fn members_are_stored_as_differences() {
        // a representative of 3 domains' worth of residues, and a member: 4 substitutions, an insert of 2 where the
        // representative has none, a start 5 columns later, and other flanks
        let rnd = |n: u64, s: u64| -> Vec<u8> { (0..n).map(|k| (hash(s * 7919 + k) % 20) as u8).collect() };
        let core = rnd(120, 1);
        let rep = Row { acc: 7, hmm_from: 1, left: 10, right: 10, ops: vec![(0, 120)], labels: vec![],
                        seq: [rnd(10, 2), core.clone(), rnd(10, 3)].concat(), cluster: 0 };
        let mut mc = core[5..].to_vec();
        for k in [3, 40, 41, 90] {
            mc[k] = (mc[k] + 1) % 20;
        }
        mc.splice(60..60, [4u8, 9]);
        let mem = Row { acc: 8, hmm_from: 6, left: 7, right: 10, ops: vec![(0, 60), (1, 2), (0, 55)], labels: vec![],
                        seq: [rnd(7, 4), mc, rep.seq[130..140].to_vec()].concat(), cluster: 7 };
        assert!(mem.columns(120).is_ok());
        let v = vec![rep.clone(), mem.clone()];
        let b = block(1, 120, 0, &v, &[0u8; 2400]);
        let x = read_block(&b).unwrap();
        assert_eq!(x.rows, known(&v));
        // literals: 7 left flank + 4 substituted + 2 inserted; the right flank is the representative's, so copied
        let (_, lit) = diff(&mem, &rep, &rep.columns(120).unwrap().1);
        assert_eq!(lit.len(), 13);
        let plain = block(1, 120, 0, &[rep.clone(), Row { cluster: 0, ..mem.clone() }], &[0u8; 2400]);
        assert!(b.len() + 40 < plain.len(), "{} against {} stored plainly", b.len(), plain.len());
        let mut bad = b.clone();
        let at = bad.len() - 1;
        bad[at] = 0x7f; // the last run: past the member's end
        assert!(read_block(&bad).is_err());
    }
    #[test]
    fn cigars_and_runs_as_differences() {
        // columns 0..10 M, insert 3, 10..14 deleted, 14..30 M; cut to columns 5..20
        let ops = vec![(0, 10), (1, 3), (2, 4), (0, 16)];
        assert_eq!(clip(&ops, 0, 5, 20), vec![(0, 5), (1, 3), (2, 4), (0, 6)]);
        assert_eq!(clip(&ops, 0, 10, 20), vec![(2, 4), (0, 6)], "an insert at the cut is dropped");
        assert_eq!(clip(&ops, 0, 0, 30), ops);
        let mut b = vec![];
        for (a, e) in [(0, 0), (62, 3), (63, 0), (5, 4), (1000, 2)] {
            put_pair(a, e, &mut b);
        }
        assert_eq!(b.len(), 2 + 3 + 3 + 4, "two pairs in a byte each");
        let mut at = 0;
        let got: Vec<_> = (0..5).map(|_| get_pair(&b, &mut at).unwrap()).collect();
        assert_eq!(got, vec![(0, 0), (62, 3), (63, 0), (5, 4), (1000, 2)]);
        // a member whose CIGAR is its representative's cut to its columns: 2 bytes of CIGAR, and back exactly
        let s: Vec<u8> = (0..60u64).map(|k| (hash(k) % 20) as u8).collect();
        let rep = Row { acc: 3, hmm_from: 1, left: 0, right: 0, ops: vec![(0, 20), (1, 2), (0, 38)], seq: s.clone(), labels: vec![], cluster: 0 };
        let mem = Row { acc: 4, hmm_from: 6, left: 0, right: 0, ops: vec![(0, 15), (1, 2), (0, 30)], seq: s[5..52].to_vec(), labels: vec![], cluster: 3 };
        let v = vec![rep.clone(), mem];
        let blk = block(1, 58, 0, &v, &[0u8; 20 * 58]);
        assert_eq!(read_block(&blk).unwrap().rows, known(&v));
        let ops_part = u64::from_le_bytes(blk[24 + 3 * 8..32 + 3 * 8].try_into().unwrap());
        let rep_ops = { let mut x = vec![]; pack_ops(&rep.ops, &mut x); x.len() as u64 };
        assert_eq!(ops_part, rep_ops + 2);
    }
    #[test]
    #[should_panic(expected = "members must come last")]
    fn members_last() {
        let mut r = rows();
        r.swap(0, 45);
        block(44, 400, 2, &r, &[7u8; 20 * 400]);
    }
    #[test]
    fn columns_are_checked() {
        let r = rows().remove(3);
        assert!(r.columns(400).is_ok());
        assert!(r.columns(200).is_err(), "past the model");
        assert!(Row { seq: r.seq[1..].to_vec(), ..r.clone() }.columns(400).is_err(), "a residue short");
    }
    #[test]
    fn collapse_keeps_labels_apart() {
        let r = rows().remove(1);
        let other = Row { labels: vec![9, 9], ..r.clone() };
        let v = vec![r.clone(), r, other];
        let c: Vec<Vec<u8>> = v.iter().map(|x| x.columns(400).unwrap().0).collect();
        assert_eq!(collapse(&c, &v, 0.7).len(), 2);
        assert_eq!(collapse(&c, &v, 0.0).len(), 3);
    }
}
