//! GFF3 (and GTF) input for `features`: spliced CDS, transcripts and
//! proteins cut out of a genome, as `gffread -x`, `-w` and `-y` write them.
//!
//! The annotation is read whole; CDS lines are joined per parent
//! transcript, exons per transcript, and any other feature is its own
//! lines. Sequences come from the genome's `.fai`/`.gzi` when fresh (only
//! the bases needed are read, in annotation order), or else from one pass
//! through the genome, the records being written in annotation order at
//! the end.

use super::Ctx;
use crate::io::fai::Indexed;
use crate::io::output::Out;
use crate::seq;
use crate::translate::Code;
use anyhow::{bail, Context, Result};
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{Read, Write};
use std::path::Path;

const NONE: u32 = u32::MAX;
const NO_PHASE: u8 = 3;

/// What `features` asked for, as far as GFF input is concerned.
pub struct Opts<'a> {
    /// every type (`-t all`)
    pub all: bool,
    /// types to keep, lowercased
    pub types: &'a [String],
    /// gene/ID filter, lowercased
    pub genes: &'a [String],
    /// write proteins
    pub protein: bool,
    /// genetic code (`-T`)
    pub table: Option<u8>,
    /// list instead of sequences
    pub list: bool,
    /// line width for sequences
    pub width: usize,
    /// the genome (`-G`)
    pub genome: Option<&'a Path>,
}

/// True if `head` (the start of a file) looks like GFF3 or GTF rather than
/// GenBank/EMBL: a `##gff-version` line, or a first feature line of 9
/// tab-separated columns with numeric start and end.
pub fn sniff(head: &[u8]) -> bool {
    let s = head.trim_ascii_start();
    if s.starts_with(b"##gff-version") {
        return true;
    }
    for line in s.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        return f.len() >= 9
            && [f[3], f[4]]
                .iter()
                .all(|c| !c.is_empty() && c.iter().all(u8::is_ascii_digit));
    }
    false
}

/// Strings numbered in order of first appearance.
#[derive(Default)]
struct Names {
    map: HashMap<Box<[u8]>, u32, BuildHasherDefault<Fx>>,
    list: Vec<Box<[u8]>>,
}

/// A fast hash for short IDs (FxHash's mixing, 8 bytes at a time); the
/// keys come from one file, so no protection against crafted collisions is
/// needed.
#[derive(Default)]
struct Fx(u64);

impl Hasher for Fx {
    fn write(&mut self, b: &[u8]) {
        const K: u64 = 0x517c_c1b7_2722_0a95;
        let mut h = self.0;
        let mut c = b.chunks_exact(8);
        for w in &mut c {
            let w = u64::from_le_bytes(w.try_into().unwrap());
            h = (h.rotate_left(5) ^ w).wrapping_mul(K);
        }
        for &x in c.remainder() {
            h = (h.rotate_left(5) ^ x as u64).wrapping_mul(K);
        }
        self.0 = h;
    }

    fn finish(&self) -> u64 {
        self.0
    }
}

impl Names {
    fn get(&mut self, s: &[u8]) -> u32 {
        if let Some(&i) = self.map.get(s) {
            return i;
        }
        let i = self.list.len() as u32;
        let b: Box<[u8]> = s.into();
        self.map.insert(b.clone(), i);
        self.list.push(b);
        i
    }

    fn find(&self, s: &[u8]) -> Option<u32> {
        self.map.get(s).copied()
    }

    fn str(&self, i: u32) -> Cow<'_, str> {
        String::from_utf8_lossy(&self.list[i as usize])
    }
}

/// One feature line.
struct Line {
    seq: u32,
    kind: u32,
    /// 0-based, half-open; `end` may pass the end of a circular sequence
    start: u64,
    end: u64,
    strand: u8,
    phase: u8,
    id: u32,
    /// range in `Gff::parents`
    parents: (u32, u32),
    /// the raw attribute column, a range in `Gff::text`
    attrs: (usize, usize),
}

/// A parsed annotation.
struct Gff {
    text: Vec<u8>,
    gtf: bool,
    lines: Vec<Line>,
    parents: Vec<u32>,
    ids: Names,
    seqs: Names,
    kinds: Names,
    /// sequences marked `Is_circular=true`
    circular: HashSet<u32>,
    /// where a `##FASTA` section starts in `text`
    fasta: Option<usize>,
    /// line numbers of features with start after end (left out)
    backwards: Vec<usize>,
    /// lines sharing each ID, and lines naming it as a parent (file order)
    by_id: Vec<Vec<u32>>,
    children: Vec<Vec<u32>>,
}

fn parse_err(label: &str, n: usize, what: &str) -> anyhow::Error {
    anyhow::anyhow!("{label}: line {n}: {what}")
}

/// Decodes GFF3 percent escapes (`%3B` for `;`, `%2C` for `,`, ...).
fn unescape(v: &[u8]) -> Cow<'_, [u8]> {
    if !v.contains(&b'%') {
        return Cow::Borrowed(v);
    }
    let hex = |c: u8| (c as char).to_digit(16).map(|d| d as u8);
    let mut out = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if v[i] == b'%' && i + 2 < v.len() {
            if let (Some(a), Some(b)) = (hex(v[i + 1]), hex(v[i + 2])) {
                out.push(a << 4 | b);
                i += 3;
                continue;
            }
        }
        out.push(v[i]);
        i += 1;
    }
    Cow::Owned(out)
}

/// The value of attribute `key` in a raw attribute column (GFF3
/// `key=value;...`, or GTF `key "value"; ...`), unescaped.
fn attr<'a>(raw: &'a [u8], key: &str, gtf: bool) -> Option<Cow<'a, [u8]>> {
    for field in raw.split(|&b| b == b';') {
        let field = field.trim_ascii();
        if gtf {
            let Some(sp) = field.iter().position(|b| b.is_ascii_whitespace()) else {
                continue;
            };
            if &field[..sp] == key.as_bytes() {
                let v = field[sp..].trim_ascii();
                let v = v.strip_prefix(b"\"").unwrap_or(v);
                let v = v.strip_suffix(b"\"").unwrap_or(v);
                return Some(Cow::Borrowed(v));
            }
        } else if let Some(eq) = field.iter().position(|&b| b == b'=') {
            if &field[..eq] == key.as_bytes() {
                return Some(unescape(&field[eq + 1..]));
            }
        }
    }
    None
}

impl Gff {
    fn parse(text: Vec<u8>, label: &str) -> Result<Gff> {
        let mut g = Gff {
            text: Vec::new(),
            gtf: false,
            lines: Vec::new(),
            parents: Vec::new(),
            ids: Names::default(),
            seqs: Names::default(),
            kinds: Names::default(),
            circular: HashSet::new(),
            fasta: None,
            backwards: Vec::new(),
            by_id: Vec::new(),
            children: Vec::new(),
        };
        let mut style_known = false;
        let mut pos = 0;
        let mut n = 0;
        while pos < text.len() {
            let end = memchr::memchr(b'\n', &text[pos..]).map_or(text.len(), |i| pos + i);
            let (from, mut line) = (pos, &text[pos..end]);
            pos = end + 1;
            n += 1;
            line = line.strip_suffix(b"\r").unwrap_or(line);
            if line.is_empty() || line.iter().all(u8::is_ascii_whitespace) {
                continue;
            }
            if line.starts_with(b"##FASTA") || line[0] == b'>' {
                let at = if line[0] == b'>' { from } else { pos };
                g.fasta = Some(at.min(text.len()));
                break;
            }
            if line[0] == b'#' {
                continue;
            }
            let mut f: [&[u8]; 9] = [b""; 9];
            let mut cols = 0;
            for (k, c) in line.splitn(9, |&b| b == b'\t').enumerate() {
                f[k] = c;
                cols = k + 1;
            }
            if cols < 9 {
                return Err(parse_err(
                    label,
                    n,
                    "expected 9 tab-separated columns (GFF3 or GTF)",
                ));
            }
            let num = |c: &[u8], what: &str| -> Result<u64> {
                let t = c.trim_ascii();
                if !t.is_empty() && t.len() < 20 && t.iter().all(u8::is_ascii_digit) {
                    return Ok(t.iter().fold(0, |v, &d| v * 10 + (d - b'0') as u64));
                }
                Err(parse_err(
                    label,
                    n,
                    &format!("bad {what} {:?}", String::from_utf8_lossy(c)),
                ))
            };
            let (start, end) = (num(f[3], "start")?, num(f[4], "end")?);
            if start == 0 {
                return Err(parse_err(label, n, "start 0 (GFF is 1-based)"));
            }
            if end < start {
                // not GFF3, but NCBI writes some trans-spliced transcripts so
                g.backwards.push(n);
                continue;
            }
            let strand = match f[6] {
                b"+" | b"-" | b"." | b"?" => f[6][0],
                s => {
                    return Err(parse_err(
                        label,
                        n,
                        &format!("bad strand {:?}", String::from_utf8_lossy(s)),
                    ))
                }
            };
            let phase = match f[7] {
                b"0" => 0,
                b"1" => 1,
                b"2" => 2,
                _ => NO_PHASE,
            };
            let raw = f[8];
            if !style_known {
                // GTF: `key "value";`, GFF3: `key=value;`
                let first = raw.split(|&b| b == b';').next().unwrap_or(b"").trim_ascii();
                g.gtf = !first.contains(&b'=') && first.contains(&b'"');
                style_known = true;
            }
            let attrs_at = from + (raw.as_ptr() as usize - line.as_ptr() as usize);
            let seq = g.seqs.get(f[0]);
            let kind = g.kinds.get(f[2]);
            let p0 = g.parents.len() as u32;
            let mut id = NONE;
            if g.gtf {
                let lower = f[2].to_ascii_lowercase();
                let gene = attr(raw, "gene_id", true);
                let tx = attr(raw, "transcript_id", true);
                match lower.as_slice() {
                    b"gene" => {
                        if let Some(v) = gene {
                            id = g.ids.get(&v);
                        }
                    }
                    b"transcript" | b"mrna" => {
                        if let Some(v) = tx {
                            id = g.ids.get(&v);
                        }
                        if let Some(v) = gene {
                            let p = g.ids.get(&v);
                            g.parents.push(p);
                        }
                    }
                    _ => {
                        if let Some(v) = tx.or(gene) {
                            let p = g.ids.get(&v);
                            g.parents.push(p);
                        }
                    }
                }
            } else {
                for field in raw.split(|&b| b == b';') {
                    let field = field.trim_ascii();
                    if let Some(v) = field.strip_prefix(b"ID=") {
                        id = g.ids.get(&unescape(v));
                    } else if let Some(v) = field.strip_prefix(b"Parent=") {
                        for p in v.split(|&b| b == b',') {
                            if !p.is_empty() {
                                let p = g.ids.get(&unescape(p));
                                g.parents.push(p);
                            }
                        }
                    } else if field.eq_ignore_ascii_case(b"Is_circular=true") {
                        g.circular.insert(seq);
                    }
                }
            }
            g.lines.push(Line {
                seq,
                kind,
                start: start - 1,
                end,
                strand,
                phase,
                id,
                parents: (p0, g.parents.len() as u32),
                attrs: (attrs_at, attrs_at + raw.len()),
            });
        }
        g.text = text;
        let k = g.ids.list.len();
        g.by_id = vec![Vec::new(); k];
        g.children = vec![Vec::new(); k];
        for (i, l) in g.lines.iter().enumerate() {
            if l.id != NONE {
                g.by_id[l.id as usize].push(i as u32);
            }
            for &p in &g.parents[l.parents.0 as usize..l.parents.1 as usize] {
                g.children[p as usize].push(i as u32);
            }
        }
        Ok(g)
    }

    fn line(&self, i: u32) -> &Line {
        &self.lines[i as usize]
    }

    fn raw(&self, i: u32) -> &[u8] {
        let (a, b) = self.line(i).attrs;
        &self.text[a..b]
    }

    fn attr(&self, i: u32, key: &str) -> Option<Cow<'_, [u8]>> {
        attr(self.raw(i), key, self.gtf).filter(|v| !v.is_empty())
    }

    fn parents_of(&self, i: u32) -> &[u32] {
        let l = self.line(i);
        &self.parents[l.parents.0 as usize..l.parents.1 as usize]
    }

    fn kind_lower(&self, k: u32) -> String {
        self.kinds.str(k).to_ascii_lowercase()
    }

    /// The gene `id` belongs to: the nearest ancestor (or itself) of a
    /// gene type, else its top ancestor; NONE for a parentless feature
    /// that isn't a gene.
    fn gene_of(&self, id: u32) -> u32 {
        let mut cur = id;
        for _ in 0..8 {
            let Some(&own) = self.by_id[cur as usize].first() else {
                return if cur == id { NONE } else { cur };
            };
            if gene_like(&self.kind_lower(self.line(own).kind)) {
                return cur;
            }
            match self.parents_of(own).first() {
                Some(&p) => cur = p,
                None => return if cur == id { NONE } else { cur },
            }
        }
        cur
    }
}

/// Gene types: written as their own span, never spliced.
fn gene_like(k: &str) -> bool {
    k == "gene" || k.ends_with("_gene") || k == "pseudogene"
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Seg {
    start: u64,
    end: u64,
    minus: bool,
}

/// One sequence to write.
struct Rec {
    label: String,
    kind: u32,
    seq: u32,
    /// pieces, 5' to 3'
    segs: Vec<Seg>,
    /// strands differ between pieces (trans-splicing): file order kept
    mixed: bool,
    /// bases dropped at the 5' end (the phase of a CDS)
    trim: u64,
    /// the CDS within a transcript, 1-based inclusive
    cds: Option<(u64, u64)>,
    /// the line whose attributes describe it
    main: u32,
    /// the ID it is named by, and its gene
    key: u32,
    gene: u32,
}

/// Pieces of `lines` 5' to 3', whether their strands differ, and the
/// 5'-most line.
fn order(g: &Gff, lines: &[u32]) -> (Vec<Seg>, bool, u32) {
    let segs: Vec<(Seg, u32)> = lines
        .iter()
        .map(|&i| {
            let l = g.line(i);
            (
                Seg {
                    start: l.start,
                    end: l.end,
                    minus: l.strand == b'-',
                },
                i,
            )
        })
        .collect();
    let minus = segs.first().is_some_and(|s| s.0.minus);
    let mixed = segs.iter().any(|s| s.0.minus != minus);
    let mut segs = segs;
    if !mixed {
        segs.sort_by_key(|s| (s.0.start, s.0.end));
        segs.dedup_by_key(|s| (s.0.start, s.0.end));
        if minus {
            segs.reverse();
        }
    }
    let first = segs.first().map_or(NONE, |s| s.1);
    (segs.into_iter().map(|s| s.0).collect(), mixed, first)
}

/// Position (0-based) of genomic base `g` in the spliced `segs`.
fn tx_offset(segs: &[Seg], g: u64) -> Option<u64> {
    let mut off = 0;
    for s in segs {
        if s.start <= g && g < s.end {
            return Some(off + if s.minus { s.end - 1 - g } else { g - s.start });
        }
        off += s.end - s.start;
    }
    None
}

/// Where the (phase-trimmed) CDS of `cds` lies in transcript `tx`.
fn cds_in(tx: &[Seg], cds: &[Seg], trim: u64) -> Option<(u64, u64)> {
    let minus = cds.first()?.minus;
    let lo = cds.iter().map(|s| s.start).min()?;
    let hi = cds.iter().map(|s| s.end).max()?;
    let (five, three) = if minus {
        (hi.checked_sub(1 + trim)?, lo)
    } else {
        (lo + trim, hi - 1)
    };
    let (a, b) = (tx_offset(tx, five)?, tx_offset(tx, three)?);
    (a <= b).then_some((a + 1, b + 1))
}

/// Selection of records.
struct Select<'a> {
    all: bool,
    types: &'a [String],
}

impl Select<'_> {
    fn has(&self, t: &str) -> bool {
        self.types.iter().any(|x| x == t)
    }
}

fn records(g: &Gff, sel: &Select) -> Vec<Rec> {
    let nk = g.kinds.list.len();
    let lower: Vec<String> = (0..nk as u32).map(|k| g.kind_lower(k)).collect();
    let is_cds: Vec<bool> = lower.iter().map(|k| k == "cds").collect();
    let is_exon: Vec<bool> = lower.iter().map(|k| k == "exon").collect();
    let wanted: Vec<bool> = lower.iter().map(|k| sel.all || sel.has(k)).collect();
    let cds_of = |id: u32| -> Vec<u32> {
        g.children[id as usize]
            .iter()
            .copied()
            .filter(|&c| is_cds[g.line(c).kind as usize])
            .collect()
    };
    let exons_of = |id: u32| -> Vec<u32> {
        g.children[id as usize]
            .iter()
            .copied()
            .filter(|&c| is_exon[g.line(c).kind as usize])
            .collect()
    };
    let own_label = |i: u32| -> String {
        let l = g.line(i);
        if l.id != NONE {
            return g.ids.str(l.id).into_owned();
        }
        if let Some(n) = g.attr(i, "Name") {
            return String::from_utf8_lossy(&n).into_owned();
        }
        format!("{}:{}-{}", g.seqs.str(l.seq), l.start + 1, l.end)
    };
    let mut recs: Vec<(u32, u8, Rec)> = Vec::new();
    // a transcript-like feature spliced from its exons (else its CDS),
    // with where its CDS lies
    let spliced = |id: u32, kind: u32, main: u32| -> Option<Rec> {
        let exons = exons_of(id);
        let cds = cds_of(id);
        let parts = if exons.is_empty() { &cds } else { &exons };
        if parts.is_empty() {
            return None;
        }
        let (segs, mixed, _) = order(g, parts);
        let cds_pos = if cds.is_empty() || mixed {
            None
        } else {
            let (cs, cmixed, first) = order(g, &cds);
            let ph = g.line(first).phase;
            let trim = if ph == NO_PHASE { 0 } else { ph as u64 };
            (!cmixed).then(|| cds_in(&segs, &cs, trim)).flatten()
        };
        Some(Rec {
            label: g.ids.str(id).into_owned(),
            kind,
            seq: g.line(parts[0]).seq,
            segs,
            mixed,
            trim: 0,
            cds: cds_pos,
            main,
            key: id,
            gene: g.gene_of(id),
        })
    };

    // CDS lines, joined per parent (else per ID, else alone)
    if sel.all || sel.has("cds") {
        let mut groups: Vec<(u64, Vec<u32>)> = Vec::new();
        let mut at: HashMap<u64, usize> = HashMap::new();
        for (i, l) in g.lines.iter().enumerate() {
            if !is_cds[l.kind as usize] {
                continue;
            }
            let i = i as u32;
            let ps = g.parents_of(i);
            let keys: Vec<u64> = if !ps.is_empty() {
                ps.iter().map(|&p| p as u64).collect()
            } else if l.id != NONE {
                vec![l.id as u64]
            } else {
                vec![1 << 32 | i as u64]
            };
            for k in keys {
                let j = *at.entry(k).or_insert_with(|| {
                    groups.push((k, Vec::new()));
                    groups.len() - 1
                });
                groups[j].1.push(i);
            }
        }
        for (k, lines) in groups {
            let (segs, mixed, first) = order(g, &lines);
            let ph = g.line(first).phase;
            let (label, key, anchor) = if k >> 32 == 0 {
                let id = k as u32;
                let anchor = g.by_id[id as usize].first().copied().unwrap_or(lines[0]);
                (g.ids.str(id).into_owned(), id, anchor)
            } else {
                (own_label(lines[0]), NONE, lines[0])
            };
            recs.push((
                anchor,
                0,
                Rec {
                    label,
                    kind: g.line(lines[0]).kind,
                    seq: g.line(lines[0]).seq,
                    segs,
                    mixed,
                    trim: if ph == NO_PHASE { 0 } else { ph as u64 },
                    cds: None,
                    main: lines[0],
                    key,
                    gene: if key == NONE { NONE } else { g.gene_of(key) },
                },
            ));
        }
    }

    // -t exon: every transcript (anything with exon or CDS parts), spliced
    if !sel.all && sel.has("exon") {
        let mut tx_kind = None;
        for id in 0..g.ids.list.len() as u32 {
            let kids = &g.children[id as usize];
            if !kids.iter().any(|&c| {
                let k = g.line(c).kind as usize;
                is_exon[k] || is_cds[k]
            }) {
                continue;
            }
            let own = g.by_id[id as usize].first().copied();
            let anchor = own.unwrap_or(kids[0]);
            let kind = match own {
                Some(o) => g.line(o).kind,
                None => *tx_kind.get_or_insert_with(|| {
                    g.kinds.find(b"transcript").unwrap_or(g.line(kids[0]).kind)
                }),
            };
            if let Some(r) = spliced(id, kind, own.unwrap_or(kids[0])) {
                recs.push((anchor, 1, r));
            }
        }
    }

    // every other wanted feature: spliced if it has parts, else its lines
    for (i, l) in g.lines.iter().enumerate() {
        let k = l.kind as usize;
        if !wanted[k] || is_cds[k] || is_exon[k] {
            continue;
        }
        let i = i as u32;
        let lines: Vec<u32> = if l.id != NONE {
            if g.by_id[l.id as usize][0] != i {
                continue;
            }
            g.by_id[l.id as usize].clone()
        } else {
            vec![i]
        };
        if l.id != NONE && !gene_like(&lower[k]) {
            if let Some(r) = spliced(l.id, l.kind, i) {
                recs.push((i, 2, r));
                continue;
            }
        }
        let (segs, mixed, _) = order(g, &lines);
        let gene = if l.id == NONE {
            g.parents_of(i).first().map_or(NONE, |&p| g.gene_of(p))
        } else {
            g.gene_of(l.id)
        };
        recs.push((
            i,
            2,
            Rec {
                label: own_label(i),
                kind: l.kind,
                seq: l.seq,
                segs,
                mixed,
                trim: 0,
                cds: None,
                main: i,
                key: l.id,
                gene,
            },
        ));
    }
    recs.sort_by_key(|r| (r.0, r.1));
    recs.into_iter().map(|r| r.2).collect()
}

/// Strips the prefixes Ensembl and NCBI put on IDs (`gene:`, `rna-`, ...).
fn bare(id: &str) -> &str {
    for p in [
        "gene:",
        "transcript:",
        "CDS:",
        "gene-",
        "rna-",
        "cds-",
        "exon-",
        "id-",
    ] {
        if let Some(s) = id.strip_prefix(p) {
            return s;
        }
    }
    id
}

/// Names a record can be picked by with `-g`.
fn names_of(g: &Gff, r: &Rec) -> Vec<String> {
    fn add(g: &Gff, v: &mut Vec<String>, line: u32, keys: &[&str]) {
        for k in keys {
            if let Some(x) = g.attr(line, k) {
                v.push(String::from_utf8_lossy(&x).into_owned());
            }
        }
    }
    let mut v = vec![r.label.clone(), bare(&r.label).to_string()];
    let own = [
        "Name",
        "gene",
        "gene_name",
        "gene_id",
        "locus_tag",
        "protein_id",
        "transcript_id",
    ];
    add(g, &mut v, r.main, &own);
    if r.key != NONE {
        if let Some(&line) = g.by_id[r.key as usize].first() {
            add(g, &mut v, line, &["Name", "gene", "locus_tag"]);
        }
    }
    if r.gene != NONE {
        let gid = g.ids.str(r.gene).into_owned();
        v.push(bare(&gid).to_string());
        v.push(gid);
        if let Some(&line) = g.by_id[r.gene as usize].first() {
            add(
                g,
                &mut v,
                line,
                &["Name", "gene", "gene_name", "gene_id", "locus_tag"],
            );
        }
    }
    v.iter_mut().for_each(|s| s.make_ascii_lowercase());
    v
}

/// The gene's display name (Name, else gene/gene_name), if any.
fn gene_name(g: &Gff, gene: u32) -> Option<String> {
    let own = *g.by_id.get(gene as usize)?.first()?;
    ["Name", "gene", "gene_name"]
        .iter()
        .find_map(|k| g.attr(own, k))
        .map(|v| String::from_utf8_lossy(&v).into_owned())
}

fn product(g: &Gff, r: &Rec) -> String {
    let mut lines = vec![r.main];
    if r.key != NONE {
        lines.extend(g.by_id[r.key as usize].first());
    }
    if r.gene != NONE {
        lines.extend(g.by_id[r.gene as usize].first());
    }
    lines
        .iter()
        .find_map(|&i| g.attr(i, "product").or_else(|| g.attr(i, "description")))
        .map(|v| String::from_utf8_lossy(&v).into_owned())
        .unwrap_or_default()
}

fn span(r: &Rec) -> (u64, u64, char) {
    let lo = r.segs.iter().map(|s| s.start).min().unwrap_or(0);
    let hi = r.segs.iter().map(|s| s.end).max().unwrap_or(0);
    let strand = match (r.mixed, r.segs.first().is_some_and(|s| s.minus)) {
        (true, _) => '.',
        (_, true) => '-',
        _ => '+',
    };
    (lo + 1, hi, strand)
}

/// GenBank-style location of the pieces: `join(1..10,20..30)`,
/// `complement(...)`.
fn location(r: &Rec) -> String {
    let piece = |s: &Seg| format!("{}..{}", s.start + 1, s.end);
    let join = |v: Vec<String>| {
        if v.len() == 1 {
            v.into_iter().next().unwrap()
        } else {
            format!("join({})", v.join(","))
        }
    };
    if r.mixed {
        return join(
            r.segs
                .iter()
                .map(|s| {
                    if s.minus {
                        format!("complement({})", piece(s))
                    } else {
                        piece(s)
                    }
                })
                .collect(),
        );
    }
    let minus = r.segs.first().is_some_and(|s| s.minus);
    let mut segs = r.segs.clone();
    segs.sort_by_key(|s| s.start);
    let j = join(segs.iter().map(piece).collect());
    if minus {
        format!("complement({j})")
    } else {
        j
    }
}

/// Appends bases `[start, end)` of one sequence to the buffer.
type Get<'a> = dyn FnMut(u64, u64, &mut Vec<u8>) -> Result<()> + 'a;

/// Cuts out `r`'s sequence (5' to 3', phase trimmed) with `get(start,
/// end, out)`, which appends bases of its sequence (length `len`).
/// Err(reason) if it can't be.
fn cut(
    r: &Rec,
    len: u64,
    circular: bool,
    get: &mut Get,
    dna: &mut Vec<u8>,
) -> Result<std::result::Result<(), String>> {
    dna.clear();
    for s in &r.segs {
        let at = dna.len();
        let (mut a, mut b) = (s.start, s.end);
        if circular && len > 0 && a >= len {
            // a piece after the origin, numbered on from the end (GFF3)
            let k = a / len * len;
            a -= k;
            b -= k;
        }
        if b <= len {
            get(a, b, dna)?;
        } else if circular && b - a <= len {
            // across the origin: GFF3 gives such an end past the length
            get(a, len, dna)?;
            get(0, b - len, dna)?;
        } else {
            return Ok(Err(format!(
                "{}..{} runs past the end of {} ({len} bases)",
                s.start + 1,
                s.end,
                if circular {
                    "the circular sequence"
                } else {
                    "the sequence"
                }
            )));
        }
        if s.minus {
            seq::revcomp(&mut dna[at..]);
        }
    }
    if r.trim > 0 {
        if r.trim as usize >= dna.len() {
            return Ok(Err("the CDS is no longer than its phase".into()));
        }
        dna.drain(..r.trim as usize);
    }
    Ok(Ok(()))
}

/// Writes `features` output for one GFF3/GTF input; returns (written,
/// skipped).
pub fn run<R: Read>(
    ctx: &Ctx,
    o: &Opts,
    label: &str,
    mut src: R,
    out: &mut Out,
    codes: &mut HashMap<u8, Code>,
) -> Result<(u64, u64)> {
    let mut text = Vec::new();
    src.read_to_end(&mut text)
        .with_context(|| format!("reading {label}"))?;
    let g = Gff::parse(text, label)?;
    if let Some(first) = g.backwards.first() {
        eprintln!(
            "mmft features: {label}: left out {} line(s) whose start is after their end (first: line {first})",
            g.backwards.len()
        );
    }
    let sel = Select {
        all: o.all,
        types: o.types,
    };
    let mut recs = records(&g, &sel);
    if !o.genes.is_empty() {
        recs.retain(|r| names_of(&g, r).iter().any(|n| o.genes.contains(n)));
    }
    // repeated names get _2, _3, ...
    let mut seen: HashMap<String, usize> = HashMap::new();
    for r in &mut recs {
        let k = seen.entry(r.label.clone()).or_insert(0);
        *k += 1;
        if *k > 1 {
            r.label = format!("{}_{k}", r.label);
        }
    }
    let mut written = 0u64;
    if o.list {
        for r in &recs {
            let (start, end, strand) = span(r);
            let bases: u64 = r.segs.iter().map(|s| s.end - s.start).sum();
            // the gene's name, else its ID, else the record's own name
            let name = (r.gene != NONE)
                .then(|| gene_name(&g, r.gene).unwrap_or_else(|| g.ids.str(r.gene).into_owned()))
                .or_else(|| {
                    g.attr(r.main, "Name")
                        .map(|v| String::from_utf8_lossy(&v).into_owned())
                })
                .unwrap_or_else(|| r.label.clone());
            writeln!(
                out,
                "{}\t{name}\t{}\t{start}\t{end}\t{strand}\t{bases}\t{}:{}\t{}",
                r.label,
                g.kinds.str(r.kind),
                g.seqs.str(r.seq),
                location(r),
                product(&g, r)
            )?;
            written += 1;
        }
        return Ok((written, 0));
    }

    let mut skipped = 0u64;
    let mut dna = Vec::new();
    let mut prot = Vec::new();
    let mut gone: HashMap<u32, u64> = HashMap::new();
    let mut past: Vec<String> = Vec::new();
    // header and sequence of record `r`, from its bases in `dna`
    let mut emit = |r: &Rec, dna: &[u8], w: &mut Vec<u8>| -> Result<()> {
        let (start, end, strand) = span(r);
        let mut head = format!(
            "{} {} {}:{start}-{end}({strand})",
            r.label,
            g.kinds.str(r.kind),
            g.seqs.str(r.seq)
        );
        if r.gene != NONE && r.gene != r.key {
            head.push_str(&format!(" gene={}", g.ids.str(r.gene)));
            if let Some(n) = gene_name(&g, r.gene) {
                if n != *g.ids.str(r.gene) {
                    head.push_str(&format!(" name={n}"));
                }
            }
        }
        if let Some((a, b)) = r.cds {
            head.push_str(&format!(" CDS={a}-{b}"));
        }
        let p = product(&g, r);
        if !p.is_empty() {
            head.push(' ');
            head.push_str(&p);
        }
        if o.protein {
            let table = match o.table {
                Some(t) => t,
                None => g
                    .attr(r.main, "transl_table")
                    .and_then(|t| std::str::from_utf8(&t).ok()?.trim().parse().ok())
                    .unwrap_or(1),
            };
            let code = match codes.entry(table) {
                std::collections::hash_map::Entry::Occupied(c) => c.into_mut(),
                std::collections::hash_map::Entry::Vacant(v) => v.insert(Code::new(table)?),
            };
            prot.clear();
            code.translate(dna, &mut prot);
            if prot.last() == Some(&b'*') {
                prot.pop();
            }
            fasta_into(w, head.as_bytes(), &prot, o.width);
        } else {
            fasta_into(w, head.as_bytes(), dna, o.width);
        }
        Ok(())
    };

    let indexed = match o.genome {
        Some(p) if !ctx.no_index => Indexed::open(p)?,
        _ => None,
    };
    let mut buf = Vec::new();
    if let Some(ix) = indexed {
        // only the bases needed, in annotation order
        let mut f = ix.fetcher()?;
        for r in &recs {
            let name = &g.seqs.list[r.seq as usize];
            let Some(e) = ix.entry(name) else {
                *gone.entry(r.seq).or_insert(0) += 1;
                continue;
            };
            let circ = g.circular.contains(&r.seq);
            let mut get = |a: u64, b: u64, out: &mut Vec<u8>| f.fetch(e, a, b, out);
            match cut(r, e.len, circ, &mut get, &mut dna)? {
                Ok(()) => {
                    buf.clear();
                    emit(r, &dna, &mut buf)?;
                    out.put(&buf)?;
                    written += 1;
                }
                Err(why) => past.push(format!("{}: {why}", r.label)),
            }
        }
    } else {
        // one pass through the genome (or the ##FASTA section); records
        // written in annotation order at the end
        let mut on: HashMap<u32, Vec<usize>> = HashMap::new();
        for (i, r) in recs.iter().enumerate() {
            on.entry(r.seq).or_default().push(i);
        }
        let mut done: Vec<Option<Vec<u8>>> = (0..recs.len()).map(|_| None).collect();
        let mut seen_seq: HashSet<u32> = HashSet::new();
        let mut reader = match (o.genome, g.fasta) {
            (Some(p), _) => ctx.reader(Some(p))?,
            (None, Some(at)) => crate::io::fasta::Reader::new(std::io::Cursor::new(g.text[at..].to_vec())),
            (None, None) => bail!(
                "{label}: GFF input needs the genome: give it with -G FASTA (or add a ##FASTA section)"
            ),
        };
        while let Some(rec) = reader.next()? {
            let Some(s) = g.seqs.find(rec.id()) else {
                continue;
            };
            let Some(idx) = on.get(&s) else {
                continue;
            };
            if !seen_seq.insert(s) {
                continue;
            }
            let bases = rec.bases();
            let len = bases.len() as u64;
            let circ = g.circular.contains(&s);
            let mut get = |a: u64, b: u64, out: &mut Vec<u8>| {
                out.extend_from_slice(&bases[a as usize..b as usize]);
                Ok(())
            };
            for &i in idx {
                match cut(&recs[i], len, circ, &mut get, &mut dna)? {
                    Ok(()) => {
                        let mut w = Vec::new();
                        emit(&recs[i], &dna, &mut w)?;
                        done[i] = Some(w);
                    }
                    Err(why) => past.push(format!("{}: {why}", recs[i].label)),
                }
            }
        }
        for (i, r) in recs.iter().enumerate() {
            match &done[i] {
                Some(w) => {
                    out.put(w)?;
                    written += 1;
                }
                None if !seen_seq.contains(&r.seq) => *gone.entry(r.seq).or_insert(0) += 1,
                None => {}
            }
        }
    }
    let mut gone: Vec<(u32, u64)> = gone.into_iter().collect();
    gone.sort();
    for (s, n) in gone {
        eprintln!(
            "mmft features: {label}: skipped {n} feature(s) on {}: not in the genome",
            g.seqs.str(s)
        );
        skipped += n;
    }
    for p in past.iter().take(5) {
        eprintln!("mmft features: {label}: skipped {p}");
    }
    if past.len() > 5 {
        eprintln!("mmft features: {label}: ... and {} more", past.len() - 5);
    }
    skipped += past.len() as u64;
    Ok((written, skipped))
}

/// Appends a FASTA record to `w`, `width` bases per line (0 = one line).
fn fasta_into(w: &mut Vec<u8>, head: &[u8], seq: &[u8], width: usize) {
    w.push(b'>');
    w.extend_from_slice(head);
    w.push(b'\n');
    if width == 0 {
        w.extend_from_slice(seq);
        w.push(b'\n');
        return;
    }
    for line in seq.chunks(width) {
        w.extend_from_slice(line);
        w.push(b'\n');
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // chr1: CC ATGAAA [intron GTAAGTTTTAG] TTTGGGTAA CC: a codon split by the intron
    // chr2: the reverse complement of ATGCC [GTAAGAG] CTGA, a minus-strand gene
    // chr3: circular; a CDS from 10 runs 3 bases past the end, across the origin
    const GENOME: &[(&str, &str)] = &[
        ("chr1", "CCATGAAAGTAAGTTTTAGTTTGGGTAACC"),
        ("chr2", "TCAGCTCTTACGGCAT"),
        ("chr3", "TAGCCCCCCATG"),
    ];

    const GFF: &str = "##gff-version 3
chr1\tt\tgene\t1\t30\t.\t+\t.\tID=g1;Name=NAC%2C1
chr1\tt\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1
chr1\tt\texon\t1\t8\t.\t+\t.\tParent=t1
chr1\tt\texon\t20\t30\t.\t+\t.\tParent=t1
chr1\tt\tmRNA\t3\t8\t.\t+\t.\tID=t1b;Parent=g1
chr1\tt\tCDS\t3\t8\t.\t+\t0\tParent=t1,t1b
chr1\tt\tCDS\t20\t28\t.\t+\t0\tParent=t1
###
chr2\tt\tgene\t1\t16\t.\t-\t.\tID=g2
chr2\tt\tmRNA\t1\t16\t.\t-\t.\tID=t2;Parent=g2
chr2\tt\texon\t12\t16\t.\t-\t.\tParent=t2
chr2\tt\texon\t1\t4\t.\t-\t.\tParent=t2
chr2\tt\tCDS\t1\t4\t.\t-\t1\tParent=t2
chr2\tt\tCDS\t12\t16\t.\t-\t0\tParent=t2
chr2\tt\tmRNA\t12\t15\t.\t-\t.\tID=t3;Parent=g2
chr2\tt\tCDS\t12\t15\t.\t-\t1\tParent=t3
chr3\tt\tregion\t1\t12\t.\t+\t.\tID=chr3;Is_circular=true
chr3\tt\tCDS\t10\t15\t.\t+\t.\tID=c4
chr3\tt\tmRNA\t12\t5\t.\t?\t.\tID=backwards
";

    fn parsed() -> Gff {
        Gff::parse(GFF.as_bytes().to_vec(), "t.gff").unwrap()
    }

    fn sel(types: &[&str]) -> Vec<String> {
        types.iter().map(|t| t.to_string()).collect()
    }

    /// Records of `types` with their sequences, cut from GENOME.
    fn cut_all(g: &Gff, types: &[&str]) -> Vec<(String, String)> {
        let types = sel(types);
        let recs = records(
            g,
            &Select {
                all: false,
                types: &types,
            },
        );
        let mut dna = Vec::new();
        recs.iter()
            .map(|r| {
                let name = g.seqs.str(r.seq).into_owned();
                let s = GENOME.iter().find(|x| x.0 == name).unwrap().1.as_bytes();
                let mut get = |a: u64, b: u64, o: &mut Vec<u8>| {
                    o.extend_from_slice(&s[a as usize..b as usize]);
                    Ok(())
                };
                let circ = g.circular.contains(&r.seq);
                cut(r, s.len() as u64, circ, &mut get, &mut dna)
                    .unwrap()
                    .unwrap();
                (r.label.clone(), String::from_utf8(dna.clone()).unwrap())
            })
            .collect()
    }

    #[test]
    fn sniffs_gff_and_gtf_not_genbank() {
        assert!(sniff(b"##gff-version 3\n"));
        assert!(sniff(b"# comment\nchr1\tx\tgene\t1\t9\t.\t+\t.\tID=g\n"));
        assert!(sniff(
            b"1\tx\texon\t5\t9\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\";\n"
        ));
        assert!(!sniff(b"LOCUS       NC_000932 154478 bp DNA circular\n"));
        assert!(!sniff(b">chr1\nACGT\n"));
        assert!(!sniff(b"chr1\tx\tgene\tone\t9\t.\t+\t.\tID=g\n"));
    }

    #[test]
    fn unescapes_percent_codes() {
        assert_eq!(&*unescape(b"a%3Bb%2C%3Dc"), b"a;b,=c");
        assert_eq!(&*unescape(b"100%"), b"100%");
        assert_eq!(&*unescape(b"%zz%4"), b"%zz%4");
        assert_eq!(
            attr(b"ID=x;Name=NAC%2C1", "Name", false).as_deref(),
            Some(&b"NAC,1"[..])
        );
        assert_eq!(
            attr(
                b"gene_id \"g1\"; transcript_id \"t1\";",
                "transcript_id",
                true
            )
            .as_deref(),
            Some(&b"t1"[..])
        );
    }

    #[test]
    fn joins_cds_per_transcript_along_the_strand() {
        let g = parsed();
        assert_eq!(g.backwards.len(), 1);
        let got = cut_all(&g, &["cds"]);
        let want = [
            ("t1", "ATGAAATTTGGGTAA"), // across the intron
            ("t1b", "ATGAAA"),         // a CDS line with two parents
            ("t2", "ATGCCCTGA"),       // minus strand, 5'-most piece first
            ("t3", "GCC"),             // phase 1 drops a base
            ("c4", "ATGTAG"),          // across the origin of chr3
        ];
        let want: Vec<(String, String)> = want
            .iter()
            .map(|(a, b)| (a.to_string(), b.to_string()))
            .collect();
        assert_eq!(got, want);
    }

    #[test]
    fn transcripts_from_exons_with_their_cds() {
        let g = parsed();
        let types = sel(&["exon"]);
        let recs = records(
            &g,
            &Select {
                all: false,
                types: &types,
            },
        );
        let t1 = recs.iter().find(|r| r.label == "t1").unwrap();
        assert_eq!(t1.cds, Some((3, 17)));
        let t2 = recs.iter().find(|r| r.label == "t2").unwrap();
        assert_eq!(t2.cds, Some((1, 9)));
        assert_eq!(g.ids.str(t1.gene), "g1");
        assert_eq!(gene_name(&g, t1.gene).as_deref(), Some("NAC,1"));
        let got = cut_all(&g, &["exon"]);
        assert!(got.contains(&("t1".into(), "CCATGAAATTTGGGTAACC".into())));
        assert!(got.contains(&("t2".into(), "ATGCCCTGA".into())));
        // t1b has no exons: its CDS stands in, as gffread -w does
        assert!(got.contains(&("t1b".into(), "ATGAAA".into())));
        // genes are their span, minus strand reverse-complemented
        let genes = cut_all(&g, &["gene"]);
        assert_eq!(genes[1], ("g2".into(), "ATGCCGTAAGAGCTGA".into()));
    }

    #[test]
    fn pieces_past_the_end_are_refused_unless_circular() {
        let g = parsed();
        let types = sel(&["cds"]);
        let recs = records(
            &g,
            &Select {
                all: false,
                types: &types,
            },
        );
        let c4 = recs.iter().find(|r| r.label == "c4").unwrap();
        let s = b"TAGCCCCCCATG";
        let mut get = |a: u64, b: u64, o: &mut Vec<u8>| {
            o.extend_from_slice(&s[a as usize..b as usize]);
            Ok(())
        };
        let mut dna = Vec::new();
        assert!(cut(c4, 12, false, &mut get, &mut dna).unwrap().is_err());
        assert!(cut(c4, 12, true, &mut get, &mut dna).unwrap().is_ok());
        // numbered on past the origin entirely (as NCBI does): mapped back
        let r = Rec {
            segs: vec![Seg {
                start: 21,
                end: 24,
                minus: false,
            }],
            ..recs.into_iter().find(|r| r.label == "c4").unwrap()
        };
        assert!(cut(&r, 12, true, &mut get, &mut dna).unwrap().is_ok());
        assert_eq!(dna, b"ATG");
    }

    #[test]
    fn names_for_gene_filter_drop_prefixes() {
        assert_eq!(bare("gene:AT1G01010"), "AT1G01010");
        assert_eq!(bare("rna-NM_099983.2"), "NM_099983.2");
        assert_eq!(bare("HLA-A"), "HLA-A");
        let g = parsed();
        let types = sel(&["cds"]);
        let recs = records(
            &g,
            &Select {
                all: false,
                types: &types,
            },
        );
        let t1 = recs.iter().find(|r| r.label == "t1").unwrap();
        let n = names_of(&g, t1);
        assert!(n.contains(&"g1".to_string()) && n.contains(&"nac,1".to_string()));
    }
}
