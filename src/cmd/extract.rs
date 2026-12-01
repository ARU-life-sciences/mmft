//! extract (subseq) and faidx.

use super::pieces;
use super::{Ctx, Width, Wrap};
use crate::io::fai::{self, Indexed};
use crate::io::input::{self, Compression};
use crate::par;
use crate::seq;
use crate::util::{parse_pos, parse_range};
use anyhow::{bail, Context, Result};
use clap::Args;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
#[command(
    after_help = "Regions: NAME (whole sequence), NAME:START-END, NAME:START- or NAME:START \
(to the end); 1-based inclusive, commas allowed (chr1:1,000-2,000). For a name that \
contains ':' write {NAME} or {NAME}:START-END; a region that could mean two sequences is \
an error, as in samtools. BED rows with strand '-' are reverse-complemented. Output keeps \
the order the regions were given in. With a fresh FASTA.fai (and FASTA.gzi for BGZF \
.fa.gz) only the requested bytes are read; otherwise the file is streamed once.

With --flank the extra bases are added on both sides and the header gives the coordinates \
actually cut. With --circular a region may run across the origin: START after END \
(ctg:150000-200), or END past the length (ctg:154000-154600); headers of such regions \
read START-END with START after END. FASTQ input gives FASTQ (qualities cut alongside).

Examples:
  mmft extract genome.fa.gz chr1:1-1000 chrM
  mmft extract -b peaks.bed -N genome.fa
  mmft extract -b te.bed -N --mark-strand no genome.fa   bare column-4 names, no '/rc'
  mmft extract -b hits.bed --flank 5k genome.fa   hits with 5 kb either side
  mmft extract --ends 20k asm.fa.gz             first and last 20 kb of every sequence
  mmft extract --ends 20k asm.fa.gz SUPER_1     ... of SUPER_1 only
  mmft extract -c mito.fa ctg1:150000-200       across the origin of a circular contig
  mmft extract -R regions.txt genome.fa
  mmft extract -r 1-100 reads.fq        first 100 bases (and qualities) of every read"
)]
pub struct ExtractArgs {
    /// FASTA file (plain, gzip or BGZF); '-' for stdin
    #[arg(value_name = "FASTA")]
    pub fasta: PathBuf,
    /// Regions to extract
    #[arg(value_name = "REGION")]
    pub regions: Vec<String>,
    /// File of regions, one per line (same syntax as REGION)
    #[arg(short = 'R', long, value_name = "FILE")]
    pub region_file: Option<PathBuf>,
    /// BED file (0-based); column 6 '-' reverse-complements
    #[arg(short = 'b', long, value_name = "FILE")]
    pub bed: Option<PathBuf>,
    /// Same START-END range from every record (1-based inclusive)
    #[arg(short = 'r', long, value_name = "START-END")]
    pub range: Option<String>,
    /// Reverse-complement every extracted sequence, whatever its BED strand (header gets '/rc'
    /// unless --mark-strand says otherwise)
    #[arg(short = 'i', long = "rc")]
    pub rc: bool,
    /// Name BED records by column 4 instead of NAME:START-END
    #[arg(short = 'N', long)]
    pub bed_names: bool,
    /// How headers show the strand: rc ('/rc' after reverse-complemented pieces), no (nothing),
    /// sign ('(+)' or '(-)' after every piece, as bedtools getfasta -s)
    #[arg(long, value_enum, value_name = "HOW", default_value_t = MarkStrand::Rc)]
    pub mark_strand: MarkStrand,
    /// Add N bases on both sides of each region (clipped at the ends, or wrapped with -c)
    #[arg(short = 'f', long, value_name = "N")]
    pub flank: Option<String>,
    /// The first and last N bases of every sequence (or of each NAME given)
    #[arg(short = 'e', long, value_name = "N", conflicts_with_all = ["range", "bed"])]
    pub ends: Option<String>,
    /// Sequences are circular: regions and flanks may run across the origin
    #[arg(short = 'c', long)]
    pub circular: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

/// How a header shows that a piece is reverse-complemented (samtools faidx
/// --mark-strand).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, clap::ValueEnum)]
pub enum MarkStrand {
    /// '/rc' after reverse-complemented pieces
    #[default]
    Rc,
    /// no mark
    No,
    /// '(+)' or '(-)' after every piece
    Sign,
}

/// Options that change how every region is cut.
#[derive(Clone, Copy, Default)]
struct Opts {
    flank: u64,
    circular: bool,
    mark: MarkStrand,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Without regions: writes FASTA.fai (and FASTA.gzi for BGZF), like \
`samtools faidx`. Plain gzip can't be indexed; recompress with `mmft seq -o x.fa.gz` (BGZF). \
With regions: same as `mmft extract`."
)]
pub struct FaidxArgs {
    /// FASTA file (plain or BGZF)
    #[arg(value_name = "FASTA")]
    pub fasta: PathBuf,
    /// Regions to extract instead of indexing
    #[arg(value_name = "REGION")]
    pub regions: Vec<String>,
    /// Write the .fai to stdout instead of next to the FASTA (no .gzi)
    #[arg(long)]
    pub stdout: bool,
    /// Reverse-complement extracted regions
    #[arg(short = 'i', long = "rc")]
    pub rc: bool,
    /// How headers show the strand: rc ('/rc' after reverse-complemented regions), no, sign
    /// ('(+)' or '(-)')
    #[arg(long, value_enum, value_name = "HOW", default_value_t = MarkStrand::Rc)]
    pub mark_strand: MarkStrand,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Clone, Debug)]
struct Req {
    /// sequence name as parsed (before the last ':' if a range was given)
    name: Vec<u8>,
    /// the whole region string, tried as a name first (names may contain ':')
    whole: Option<Vec<u8>>,
    /// 0-based start
    start: u64,
    /// 0-based exclusive end; None = to the end
    end: Option<u64>,
    has_range: bool,
    rc: bool,
    label: Option<Vec<u8>>,
    /// the last this many bases (`--ends`); `start`/`end` are then unused
    tail: Option<u64>,
    /// (circular) the region runs across the origin: `end` is past the
    /// sequence's end, counted from its start again
    wrap: bool,
}

fn whole_req(name: &str, rc: bool) -> Req {
    Req {
        name: name.as_bytes().to_vec(),
        whole: None,
        start: 0,
        end: None,
        has_range: false,
        rc,
        label: None,
        tail: None,
        wrap: false,
    }
}

/// The first and last `n` bases of the sequence `q` names.
fn ends_of(q: &Req, n: u64) -> [Req; 2] {
    let mut h = q.clone();
    h.has_range = true;
    h.start = 0;
    h.end = Some(n);
    let mut t = h.clone();
    t.tail = Some(n);
    [h, t]
}

/// Could `r` be meant as a range (digits, commas, k/m/g, '-')?
fn looks_like_range(r: &str) -> bool {
    r.chars().any(|c| c.is_ascii_digit())
        && r.chars().all(|c| {
            c.is_ascii_digit()
                || matches!(c, ',' | '_' | '-' | '.' | 'k' | 'K' | 'm' | 'M' | 'g' | 'G')
        })
}

/// START-END (either may be left out), or one position. With `circular`,
/// START may be after END (the range runs across the origin).
fn parse_range_or_pos(r: &str, circular: bool) -> Result<(Option<u64>, Option<u64>)> {
    if circular {
        if let Some((a, b)) = r.split_once('-') {
            if !a.trim().is_empty() && !b.trim().is_empty() {
                let (a, b) = (parse_pos(a.trim())?, parse_pos(b.trim())?);
                if a == 0 || b == 0 {
                    bail!("positions are 1-based");
                }
                return Ok((Some(a), Some(b)));
            }
        }
    }
    if r.contains('-') {
        parse_range(r).map_err(|e| {
            if e.to_string().contains("start is after end") {
                e.context("a range across the origin of a circular sequence needs --circular")
            } else {
                e
            }
        })
    } else {
        match parse_pos(r)? {
            0 => bail!("positions are 1-based"),
            p => Ok((Some(p), None)),
        }
    }
}

fn ranged(name: &str, whole: Option<&str>, range: &str, rc: bool, circular: bool) -> Result<Req> {
    let (a, b) = parse_range_or_pos(range, circular)?;
    let start = a.unwrap_or(1) - 1;
    Ok(Req {
        name: name.as_bytes().to_vec(),
        whole: whole.map(|w| w.as_bytes().to_vec()),
        start,
        end: b,
        has_range: true,
        rc,
        label: None,
        tail: None,
        wrap: b.is_some_and(|b| b <= start),
    })
}

/// NAME | NAME:START-END | NAME:START- | NAME:START, or {NAME}[:RANGE] for
/// names that contain ':'.
fn parse_region(s: &str, rc: bool, circular: bool) -> Result<Req> {
    let s = s.trim();
    if s.is_empty() {
        bail!("empty region");
    }
    if let Some(rest) = s.strip_prefix('{') {
        let Some((name, after)) = rest.split_once('}') else {
            bail!("region '{s}': missing '}}'");
        };
        if after.is_empty() {
            return Ok(whole_req(name, rc));
        }
        let Some(range) = after.strip_prefix(':') else {
            bail!("region '{s}': expected {{NAME}} or {{NAME}}:START-END");
        };
        return ranged(name, None, range, rc, circular)
            .with_context(|| format!("bad region '{s}'"));
    }
    if let Some((name, range)) = s.rsplit_once(':') {
        if !name.is_empty() && looks_like_range(range) {
            return ranged(name, Some(s), range, rc, circular)
                .with_context(|| format!("bad region '{s}'"));
        }
    }
    Ok(whole_req(s, rc))
}

fn ambiguous(req: &Req) -> anyhow::Error {
    let w = String::from_utf8_lossy(req.whole.as_deref().unwrap_or_default()).into_owned();
    let n = String::from_utf8_lossy(&req.name).into_owned();
    let range = w
        .strip_prefix(&n)
        .unwrap_or("")
        .trim_start_matches(':')
        .to_string();
    anyhow::anyhow!(
        "region '{w}' is ambiguous: sequences '{n}' and '{w}' both exist; write {{{n}}}:{range} or {{{w}}}"
    )
}

fn parse_bed(path: &Path, rc_all: bool, names: bool, circular: bool) -> Result<Vec<Req>> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut v = Vec::new();
    for (i, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track")
            || line.starts_with("browser")
        {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 3 {
            bail!("{}:{}: BED needs at least 3 columns", path.display(), i + 1);
        }
        let num = |x: &str| -> Result<u64> {
            x.trim()
                .parse()
                .with_context(|| format!("{}:{}: bad coordinate '{x}'", path.display(), i + 1))
        };
        let (s, e) = (num(c[1])?, num(c[2])?);
        if e < s && !circular {
            bail!(
                "{}:{}: end before start (for a region across the origin of a circular sequence, use --circular)",
                path.display(),
                i + 1
            );
        }
        let minus = c.get(5).is_some_and(|x| x.trim() == "-");
        v.push(Req {
            name: c[0].as_bytes().to_vec(),
            whole: None,
            start: s,
            end: Some(e),
            has_range: true,
            rc: rc_all || minus,
            label: if names {
                c.get(3).map(|x| x.as_bytes().to_vec())
            } else {
                None
            },
            tail: None,
            wrap: e < s,
        });
    }
    Ok(v)
}

/// The output header for `req` cut at `[start, end)` of a sequence of `len`
/// bases (`end` past `len` runs across the origin).
fn header(req: &Req, name: &[u8], start: u64, end: u64, len: u64, mark: MarkStrand) -> Vec<u8> {
    let mut h = match &req.label {
        Some(l) => l.clone(),
        None if req.has_range => {
            let mut h = name.to_vec();
            let e = if end > len { end - len } else { end };
            h.extend_from_slice(format!(":{}-{}", start + 1, e).as_bytes());
            h
        }
        None => name.to_vec(),
    };
    match (mark, req.rc) {
        (MarkStrand::Rc, true) => h.extend_from_slice(b"/rc"),
        (MarkStrand::Sign, true) => h.extend_from_slice(b"(-)"),
        (MarkStrand::Sign, false) => h.extend_from_slice(b"(+)"),
        _ => {}
    }
    h
}

/// Whether `req` is the tail of `--ends` on a sequence no longer than the
/// tail (the head already gave all of it).
fn short_tail(req: &Req, len: u64) -> bool {
    req.tail.is_some_and(|n| len <= n)
}

/// Where `req` is cut from a sequence of `len` bases: `[start, end)` with
/// `start < len`; `end` is past `len` only for circular sequences (the cut
/// runs on from the start). None if it is out of range.
fn clip(req: &Req, len: u64, o: Opts) -> Option<(u64, u64)> {
    let (s, mut e) = match req.tail {
        Some(n) => (len.saturating_sub(n), len),
        None => (req.start, req.end.unwrap_or(len)),
    };
    let flank = if req.has_range { o.flank } else { 0 };
    if !o.circular || len == 0 {
        let e = e.min(len);
        if s >= e && !(len == 0 && !req.has_range) {
            return None;
        }
        return Some((s.saturating_sub(flank), (e + flank).min(len).max(s)));
    }
    if s >= len {
        return None;
    }
    if req.wrap {
        e += len;
    }
    if e <= s {
        return None;
    }
    // at most once round
    let e = e.min(s + len);
    let (mut s2, mut e2) = (s as i128 - flank as i128, e as i128 + flank as i128);
    if e2 - s2 > len as i128 {
        // the flanks meet: the whole circle, from the left flank on
        e2 = s2 + len as i128;
    }
    if s2 < 0 {
        s2 += len as i128;
        e2 += len as i128;
    }
    Some((s2 as u64, e2 as u64))
}

/// Appends bases `[s, e)` of `seq` to `out`, running on from the start
/// past the end (circular).
pub(crate) fn cut(seq: &[u8], s: u64, e: u64, out: &mut Vec<u8>) {
    let len = seq.len() as u64;
    if e <= len {
        out.extend_from_slice(&seq[s as usize..e as usize]);
    } else {
        out.extend_from_slice(&seq[s as usize..]);
        out.extend_from_slice(&seq[..(e - len) as usize]);
    }
}

/// Why `req` gives nothing from a sequence of `len` bases.
fn range_warning(req: &Req, len: u64) -> String {
    if req.end == Some(req.start) {
        return format!(
            "mmft: warning: zero-length region at {}:{} (0-based) skipped",
            String::from_utf8_lossy(&req.name),
            req.start
        );
    }
    format!(
        "mmft: warning: region {}:{}-{} is outside {} (length {len}); skipped",
        String::from_utf8_lossy(&req.name),
        req.start + 1,
        req.end.map(|e| e.to_string()).unwrap_or_default(),
        String::from_utf8_lossy(&req.name),
    )
}

fn collect_requests(a: &ExtractArgs) -> Result<Vec<Req>> {
    let mut reqs = Vec::new();
    for r in &a.regions {
        reqs.push(parse_region(r, a.rc, a.circular)?);
    }
    if let Some(p) = &a.region_file {
        let f = File::open(p).with_context(|| format!("cannot open {}", p.display()))?;
        for line in BufReader::new(f).lines() {
            let line = line?;
            if !line.trim().is_empty() {
                reqs.push(parse_region(&line, a.rc, a.circular)?);
            }
        }
    }
    if let Some(p) = &a.bed {
        reqs.extend(parse_bed(p, a.rc, a.bed_names, a.circular)?);
    }
    Ok(reqs)
}

pub fn extract(ctx: &Ctx, a: &ExtractArgs) -> Result<()> {
    let opts = Opts {
        flank: a.flank.as_deref().map(parse_pos).transpose()?.unwrap_or(0),
        circular: a.circular,
        mark: a.mark_strand,
    };
    // the same cuts from every record
    let mut every: Vec<Req> = Vec::new();
    if let Some(r) = a.range.as_deref() {
        let (s, e) = parse_range_or_pos(r, a.circular)?;
        let start = s.unwrap_or(1) - 1;
        every.push(Req {
            name: vec![],
            whole: None,
            start,
            end: e,
            has_range: true,
            rc: a.rc,
            label: None,
            tail: None,
            wrap: e.is_some_and(|e| e <= start),
        });
    }
    let mut reqs = collect_requests(a)?;
    if let Some(n) = a.ends.as_deref() {
        let n = parse_pos(n)?;
        if n == 0 {
            bail!("--ends must be at least 1");
        }
        if reqs.is_empty() {
            every.extend(ends_of(&whole_req("", a.rc), n));
        } else {
            if let Some(q) = reqs.iter().find(|q| q.has_range) {
                bail!(
                    "--ends takes sequence names, not ranges ('{}' has one)",
                    String::from_utf8_lossy(q.whole.as_deref().unwrap_or(&q.name))
                );
            }
            reqs = reqs.iter().flat_map(|q| ends_of(q, n)).collect();
        }
    }
    if !every.is_empty() && !reqs.is_empty() {
        bail!("use either --range or regions/-R/-b, not both");
    }
    if every.is_empty() && reqs.is_empty() {
        bail!("no regions given (REGION arguments, -R FILE, -b BED, -r START-END or --ends N)");
    }
    run(ctx, &a.fasta, reqs, every, &a.wrap, opts)
}

fn run(
    ctx: &Ctx,
    fasta: &Path,
    reqs: Vec<Req>,
    every: Vec<Req>,
    wrap: &Wrap,
    o: Opts,
) -> Result<()> {
    let stdin = fasta.as_os_str() == "-";
    if !stdin && !ctx.no_index {
        if let Some(ix) = Indexed::open(fasta)? {
            if !ix.is_bgzf() || random_access_pays(&ix, &reqs, &every, o) {
                return run_indexed(ctx, ix, reqs, every, wrap, o);
            }
        }
    }
    run_stream(ctx, fasta, reqs, every, wrap, o)
}

/// For BGZF, each region costs at least one 64 KiB block inflation; with
/// thousands of regions one parallel pass over the whole file is faster.
fn random_access_pays(ix: &Indexed, reqs: &[Req], every: &[Req], o: Opts) -> bool {
    const BLOCK: u64 = 1 << 16;
    let total: u64 = ix.fai.entries.iter().map(|e| e.len).sum();
    let cost_of = |q: &Req, len: u64| BLOCK + clip(q, len, o).map_or(0, |(s, t)| t - s);
    let cost: u64 = if every.is_empty() {
        reqs.iter()
            .map(|q| cost_of(q, ix.fai.get(&q.name).map_or(0, |i| ix.fai.entries[i].len)))
            .sum()
    } else {
        ix.fai
            .entries
            .iter()
            .map(|e| every.iter().map(|q| cost_of(q, e.len)).sum::<u64>())
            .sum()
    };
    // both ways run on every thread now: compare the bytes inflated
    cost <= total
}

fn run_indexed(
    ctx: &Ctx,
    ix: Indexed,
    reqs: Vec<Req>,
    every: Vec<Req>,
    wrap: &Wrap,
    o: Opts,
) -> Result<()> {
    // with --range/--ends, records shorter than the range are skipped quietly
    let quiet = !every.is_empty();
    // the regions to cut, in order: (sequence, request)
    let mut todo: Vec<(usize, Req)> = Vec::new();
    let mut missing = Vec::new();
    if !every.is_empty() {
        for i in 0..ix.fai.entries.len() {
            todo.extend(every.iter().map(|q| (i, q.clone())));
        }
    } else {
        for req in reqs {
            let whole = req.whole.as_deref().and_then(|w| ix.fai.get(w));
            if whole.is_some() && ix.fai.get(&req.name).is_some() {
                return Err(ambiguous(&req));
            }
            if let Some(i) = whole {
                let mut r = req.clone();
                r.start = 0;
                r.end = None;
                r.has_range = false;
                todo.push((i, r));
            } else if let Some(i) = ix.fai.get(&req.name) {
                todo.push((i, req));
            } else {
                missing.push(String::from_utf8_lossy(&req.name).into_owned());
            }
        }
    }
    // fetched and formatted in batches on every thread, written in order
    let mut out = ctx.out()?;
    let entries = &ix.fai.entries;
    let mut next = 0usize;
    par::ordered(
        ctx.threads,
        || -> Result<Option<std::ops::Range<usize>>> {
            let from = next;
            let mut bases = 0u64;
            while next < todo.len() && next - from < 1024 && bases < 1 << 22 {
                let (i, q) = &todo[next];
                bases += clip(q, entries[*i].len, o).map_or(0, |(s, t)| t - s) + 256;
                next += 1;
            }
            Ok((next > from).then_some(from..next))
        },
        || ix.fetcher(),
        |f, batch| -> Result<(Vec<u8>, Vec<String>)> {
            let f = f.as_mut().map_err(|e| anyhow::anyhow!("{e:#}"))?;
            let (mut text, mut warnings, mut buf) = (Vec::new(), Vec::new(), Vec::new());
            for (i, req) in &todo[batch] {
                let e = &entries[*i];
                if short_tail(req, e.len) {
                    continue;
                }
                let Some((s, t)) = clip(req, e.len, o) else {
                    if !quiet {
                        warnings.push(range_warning(req, e.len));
                    }
                    continue;
                };
                buf.clear();
                f.fetch(e, s, t.min(e.len), &mut buf)?;
                if t > e.len {
                    // across the origin
                    f.fetch(e, 0, t - e.len, &mut buf)?;
                }
                if req.rc {
                    seq::revcomp(&mut buf);
                }
                let width = wrap.width.unwrap_or(e.line_bases as usize);
                let h = header(req, &e.name, s, t, e.len, o.mark);
                pieces::fasta_into(&mut text, &h, &buf, width);
            }
            Ok((text, warnings))
        },
        |r| {
            let (text, warnings) = r?;
            for w in warnings {
                eprintln!("{w}");
            }
            Ok(out.put(&text)?)
        },
    )?;
    out.finish()?;
    report_missing(&missing)
}

fn report_missing(missing: &[String]) -> Result<()> {
    if missing.is_empty() {
        return Ok(());
    }
    let mut m = missing.to_vec();
    m.sort();
    m.dedup();
    let shown: Vec<&str> = m.iter().take(10).map(|s| s.as_str()).collect();
    bail!(
        "{} sequence name(s) not in the file: {}{}",
        m.len(),
        shown.join(", "),
        if m.len() > 10 { ", ..." } else { "" }
    )
}

/// A region cut out of a record: header, sequence, qualities (FASTQ), width.
type Piece = (Vec<u8>, Vec<u8>, Option<Vec<u8>>, usize);

/// Cuts `q` from a record (clean sequence `seq`, FASTQ qualities `qual`);
/// None if it is out of range.
fn cut_record(
    q: &Req,
    id: &[u8],
    seq: &[u8],
    qual: Option<&[u8]>,
    width: usize,
    o: Opts,
) -> Option<Piece> {
    let len = seq.len() as u64;
    let (s, t) = clip(q, len, o)?;
    let mut p = Vec::with_capacity((t - s) as usize);
    cut(seq, s, t, &mut p);
    let mut qp = qual.map(|qs| {
        let mut v = Vec::with_capacity(p.len());
        cut(qs, s, t, &mut v);
        v
    });
    if q.rc {
        seq::revcomp(&mut p);
        if let Some(v) = &mut qp {
            v.reverse();
        }
    }
    Some((header(q, id, s, t, len, o.mark), p, qp, width))
}

fn put_piece(out: &mut crate::io::output::Out, p: &Piece) -> std::io::Result<()> {
    match &p.2 {
        Some(q) => out.fastq(&p.0, &p.1, q),
        None => out.fasta(&p.0, &p.1, p.3),
    }
}

fn run_stream(
    ctx: &Ctx,
    fasta: &Path,
    reqs: Vec<Req>,
    every: Vec<Req>,
    wrap: &Wrap,
    o: Opts,
) -> Result<()> {
    let path = (fasta.as_os_str() != "-").then_some(fasta);
    let mut r = ctx.reader(path)?;
    let mut out = ctx.out()?;
    let mut w = Width::new(wrap, 80);
    let mut buf = Vec::new();

    if !every.is_empty() {
        while let Some(rec) = r.next()? {
            let width = w.for_raw(rec.seq);
            rec.clean_seq(&mut buf);
            let len = buf.len() as u64;
            for q in &every {
                if short_tail(q, len) {
                    continue;
                }
                if let Some(p) = cut_record(q, rec.id(), &buf, rec.qual, width, o) {
                    put_piece(&mut out, &p)?;
                }
            }
        }
        return Ok(out.finish()?);
    }

    // name -> (request index, whole-name match?)
    let mut want: HashMap<Vec<u8>, Vec<(usize, bool)>> = HashMap::new();
    for (i, q) in reqs.iter().enumerate() {
        want.entry(q.name.clone()).or_default().push((i, false));
        if let Some(wh) = &q.whole {
            want.entry(wh.clone()).or_default().push((i, true));
        }
    }
    // finished output per request
    let mut slots: Vec<Option<Piece>> = vec![None; reqs.len()];
    let mut done = vec![false; reqs.len()];
    // which reading of a NAME:RANGE request matched: the whole string as a name?
    let mut matched_whole: Vec<Option<bool>> = vec![None; reqs.len()];
    let mut n_done = 0;
    let mut next = 0;
    while let Some(rec) = r.next()? {
        let Some(hits) = want.get(rec.id()) else {
            continue;
        };
        let width = w.for_raw(rec.seq);
        rec.clean_seq(&mut buf);
        let len = buf.len() as u64;
        for &(i, whole) in hits {
            if done[i] {
                if matched_whole[i] != Some(whole) {
                    // both "chr:1-5" and "chr" exist (samtools also refuses)
                    return Err(ambiguous(&reqs[i]));
                }
                continue;
            }
            matched_whole[i] = Some(whole);
            let mut q = reqs[i].clone();
            if whole {
                q.start = 0;
                q.end = None;
                q.has_range = false;
            }
            done[i] = true;
            n_done += 1;
            if short_tail(&q, len) {
                continue;
            }
            match cut_record(&q, rec.id(), &buf, rec.qual, width, o) {
                None => eprintln!("{}", range_warning(&q, len)),
                p => slots[i] = p,
            }
        }
        // write out everything that is ready, in request order
        while next < reqs.len() && done[next] {
            if let Some(p) = slots[next].take() {
                put_piece(&mut out, &p)?;
            }
            next += 1;
        }
        if n_done == reqs.len() {
            // Every region is found. A NAME:RANGE request is ambiguous if a
            // later sequence is literally named NAME:RANGE, so check the rest
            // of the headers (cheaply: sequences are skipped, not copied).
            if reqs.iter().any(|q| q.whole.is_some()) {
                let mut head = Vec::new();
                while r.next_len(&mut head)?.is_some() {
                    if let Some(hits) = want.get(crate::io::fasta::id_of(&head)) {
                        for &(i, whole) in hits {
                            if matched_whole[i].is_some_and(|m| m != whole) {
                                out.finish()?;
                                return Err(ambiguous(&reqs[i]));
                            }
                        }
                    }
                }
            }
            break;
        }
    }
    for p in slots.into_iter().flatten() {
        put_piece(&mut out, &p)?;
    }
    out.finish()?;
    let missing: Vec<String> = reqs
        .iter()
        .zip(&done)
        .filter(|(_, d)| !**d)
        .map(|(q, _)| String::from_utf8_lossy(&q.name).into_owned())
        .collect();
    report_missing(&missing)
}

pub fn faidx(ctx: &Ctx, a: &FaidxArgs) -> Result<()> {
    if !a.regions.is_empty() {
        let reqs = a
            .regions
            .iter()
            .map(|r| parse_region(r, a.rc, false))
            .collect::<Result<Vec<_>>>()?;
        let o = Opts {
            mark: a.mark_strand,
            ..Opts::default()
        };
        return run(ctx, &a.fasta, reqs, Vec::new(), &a.wrap, o);
    }
    let entries = fai::build(&a.fasta, ctx.threads)?;
    if a.stdout {
        let mut out = ctx.out()?;
        fai::write_fai(&mut out, &entries)?;
        return Ok(out.finish()?);
    }
    // the blocks first: a file that can't have a .gzi gets no .fai either
    let blocks = if input::file_compression(&a.fasta)? == Compression::Bgzf {
        Some(crate::io::bgzf::scan_blocks(&a.fasta)?)
    } else {
        None
    };
    let fp = fai::fai_path(&a.fasta);
    let mut w = BufWriter::new(
        File::create(&fp)
            .with_context(|| format!("cannot write {} (use --stdout?)", fp.display()))?,
    );
    fai::write_fai(&mut w, &entries)?;
    w.flush()?;
    if let Some(blocks) = blocks {
        let gp = fai::gzi_path(&a.fasta);
        let mut w = BufWriter::new(
            File::create(&gp).with_context(|| format!("cannot write {}", gp.display()))?,
        );
        crate::io::bgzf::write_gzi(&mut w, &blocks)?;
        w.flush()?;
        eprintln!("mmft faidx: wrote {} and {}", fp.display(), gp.display());
    } else {
        eprintln!("mmft faidx: wrote {}", fp.display());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regions() {
        let r = parse_region("chr1:1,000-2,000", false, false).unwrap();
        assert_eq!(
            (r.name.as_slice(), r.start, r.end),
            (&b"chr1"[..], 999, Some(2000))
        );
        let r = parse_region("chr1", false, false).unwrap();
        assert!(!r.has_range && r.whole.is_none());
        let r = parse_region("chr1:500", false, false).unwrap();
        assert_eq!((r.start, r.end), (499, None));
        let r = parse_region("HLA-A*01:01", false, false).unwrap();
        assert_eq!(r.name, b"HLA-A*01");
        assert_eq!(r.whole.as_deref(), Some(&b"HLA-A*01:01"[..]));
        let r = parse_region("weird:name", false, false).unwrap();
        assert_eq!(r.name, b"weird:name");
        assert!(!r.has_range);
        assert!(parse_region("c:8-3", false, false).is_err());
        let r = parse_region("c:8-3", false, true).unwrap();
        assert!(r.wrap && r.start == 7 && r.end == Some(3));
    }

    #[test]
    fn clipping() {
        let lin = Opts::default();
        let q = parse_region("x:5-100", false, false).unwrap();
        assert_eq!(clip(&q, 50, lin), Some((4, 50)));
        assert_eq!(clip(&q, 3, lin), None);
        let w = parse_region("x", false, false).unwrap();
        assert_eq!(clip(&w, 0, lin), Some((0, 0)));
        // flanks are clipped at the ends; a whole sequence gets none
        let fl = Opts {
            flank: 3,
            circular: false,
            ..Opts::default()
        };
        let q = parse_region("x:5-10", false, false).unwrap();
        assert_eq!(clip(&q, 50, fl), Some((1, 13)));
        assert_eq!(clip(&q, 11, fl), Some((1, 11)));
        assert_eq!(clip(&w, 50, fl), Some((0, 50)));
        // circular: across the origin, end past the length, wrapped flanks
        let c = Opts {
            flank: 0,
            circular: true,
            ..Opts::default()
        };
        let q = parse_region("x:8-3", false, true).unwrap();
        assert_eq!(clip(&q, 10, c), Some((7, 13)));
        let q = parse_region("x:9-12", false, true).unwrap();
        assert_eq!(clip(&q, 10, c), Some((8, 12)));
        let q = parse_region("x:2-4", false, true).unwrap();
        let cf = Opts {
            flank: 3,
            circular: true,
            ..Opts::default()
        };
        assert_eq!(clip(&q, 10, cf), Some((8, 17)));
        // flanks that meet give the whole circle once
        assert_eq!(clip(&q, 6, cf), Some((4, 10)));
        // a full turn: 6-5 is every base, from 6
        let q = parse_region("x:6-5", false, true).unwrap();
        assert_eq!(clip(&q, 10, c), Some((5, 15)));
        let mut s = Vec::new();
        cut(b"ABCDEFGHIJ", 7, 13, &mut s);
        assert_eq!(s, b"HIJABC");
        // --ends
        let [h, t] = ends_of(&whole_req("x", false), 4);
        assert_eq!(clip(&h, 10, lin), Some((0, 4)));
        assert_eq!(clip(&t, 10, lin), Some((6, 10)));
        assert!(short_tail(&t, 4) && !short_tail(&t, 5));
    }

    #[test]
    fn strand_marks() {
        let f = parse_region("x:2-4", false, false).unwrap();
        let r = parse_region("x:2-4", true, false).unwrap();
        let h = |q: &Req, m| String::from_utf8(header(q, b"x", 1, 4, 10, m)).unwrap();
        assert_eq!(h(&r, MarkStrand::Rc), "x:2-4/rc");
        assert_eq!(h(&f, MarkStrand::Rc), "x:2-4");
        assert_eq!(h(&r, MarkStrand::No), "x:2-4");
        assert_eq!(h(&r, MarkStrand::Sign), "x:2-4(-)");
        assert_eq!(h(&f, MarkStrand::Sign), "x:2-4(+)");
    }
}
