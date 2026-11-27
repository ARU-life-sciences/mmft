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

Examples:
  mmft extract genome.fa.gz chr1:1-1000 chrM
  mmft extract -b peaks.bed -N genome.fa
  mmft extract -R regions.txt genome.fa
  mmft extract -r 1-100 reads.fa        first 100 bases of every record"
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
    /// Reverse-complement every extracted sequence, whatever its BED strand (header gets '/rc')
    #[arg(short = 'i', long = "rc")]
    pub rc: bool,
    /// Name BED records by column 4 instead of NAME:START-END
    #[arg(short = 'N', long)]
    pub bed_names: bool,
    #[command(flatten)]
    pub wrap: Wrap,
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
    }
}

/// Could `r` be meant as a range (digits, commas, k/m/g, '-')?
fn looks_like_range(r: &str) -> bool {
    r.chars().any(|c| c.is_ascii_digit())
        && r.chars().all(|c| {
            c.is_ascii_digit()
                || matches!(c, ',' | '_' | '-' | '.' | 'k' | 'K' | 'm' | 'M' | 'g' | 'G')
        })
}

fn parse_range_or_pos(r: &str) -> Result<(Option<u64>, Option<u64>)> {
    if r.contains('-') {
        parse_range(r)
    } else {
        match parse_pos(r)? {
            0 => bail!("positions are 1-based"),
            p => Ok((Some(p), None)),
        }
    }
}

fn ranged(name: &str, whole: Option<&str>, range: &str, rc: bool) -> Result<Req> {
    let (a, b) = parse_range_or_pos(range)?;
    Ok(Req {
        name: name.as_bytes().to_vec(),
        whole: whole.map(|w| w.as_bytes().to_vec()),
        start: a.unwrap_or(1) - 1,
        end: b,
        has_range: true,
        rc,
        label: None,
    })
}

/// NAME | NAME:START-END | NAME:START- | NAME:START, or {NAME}[:RANGE] for
/// names that contain ':'.
fn parse_region(s: &str, rc: bool) -> Result<Req> {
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
        return ranged(name, None, range, rc).with_context(|| format!("bad region '{s}'"));
    }
    if let Some((name, range)) = s.rsplit_once(':') {
        if !name.is_empty() && looks_like_range(range) {
            return ranged(name, Some(s), range, rc).with_context(|| format!("bad region '{s}'"));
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

fn parse_bed(path: &Path, rc_all: bool, names: bool) -> Result<Vec<Req>> {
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
        if e < s {
            bail!("{}:{}: end before start", path.display(), i + 1);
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
        });
    }
    Ok(v)
}

fn header(req: &Req, name: &[u8], start: u64, end: u64) -> Vec<u8> {
    let mut h = match &req.label {
        Some(l) => l.clone(),
        None if req.has_range => {
            let mut h = name.to_vec();
            h.extend_from_slice(format!(":{}-{}", start + 1, end).as_bytes());
            h
        }
        None => name.to_vec(),
    };
    if req.rc {
        h.extend_from_slice(b"/rc");
    }
    h
}

/// Cuts `req` out of a clean sequence of `len` bases; None if out of range.
fn clip(req: &Req, len: u64) -> Option<(u64, u64)> {
    let end = req.end.unwrap_or(len).min(len);
    if req.start >= end && !(len == 0 && !req.has_range) {
        return None;
    }
    Some((req.start, end.max(req.start)))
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
        reqs.push(parse_region(r, a.rc)?);
    }
    if let Some(p) = &a.region_file {
        let f = File::open(p).with_context(|| format!("cannot open {}", p.display()))?;
        for line in BufReader::new(f).lines() {
            let line = line?;
            if !line.trim().is_empty() {
                reqs.push(parse_region(&line, a.rc)?);
            }
        }
    }
    if let Some(p) = &a.bed {
        reqs.extend(parse_bed(p, a.rc, a.bed_names)?);
    }
    Ok(reqs)
}

pub fn extract(ctx: &Ctx, a: &ExtractArgs) -> Result<()> {
    let range = a
        .range
        .as_deref()
        .map(|r| -> Result<Req> {
            let (s, e) = parse_range(r)?;
            Ok(Req {
                name: vec![],
                whole: None,
                start: s.unwrap_or(1) - 1,
                end: e,
                has_range: true,
                rc: a.rc,
                label: None,
            })
        })
        .transpose()?;
    let reqs = collect_requests(a)?;
    if range.is_some() && !reqs.is_empty() {
        bail!("use either --range or regions/-R/-b, not both");
    }
    if range.is_none() && reqs.is_empty() {
        bail!("no regions given (REGION arguments, -R FILE, -b BED or -r START-END)");
    }
    run(ctx, &a.fasta, reqs, range, &a.wrap)
}

fn run(ctx: &Ctx, fasta: &Path, reqs: Vec<Req>, range: Option<Req>, wrap: &Wrap) -> Result<()> {
    let stdin = fasta.as_os_str() == "-";
    if !stdin && !ctx.no_index {
        if let Some(ix) = Indexed::open(fasta)? {
            if !ix.is_bgzf() || random_access_pays(ctx, &ix, &reqs, range.as_ref()) {
                return run_indexed(ctx, ix, reqs, range, wrap);
            }
        }
    }
    run_stream(ctx, fasta, reqs, range, wrap)
}

/// For BGZF, each region costs at least one 64 KiB block inflation; with
/// thousands of regions one parallel pass over the whole file is faster.
fn random_access_pays(ctx: &Ctx, ix: &Indexed, reqs: &[Req], range: Option<&Req>) -> bool {
    const BLOCK: u64 = 1 << 16;
    let total: u64 = ix.fai.entries.iter().map(|e| e.len).sum();
    let cost: u64 = match range {
        Some(q) => ix
            .fai
            .entries
            .iter()
            .map(|e| BLOCK + clip(q, e.len).map_or(0, |(s, t)| t - s))
            .sum(),
        None => reqs
            .iter()
            .map(|q| {
                let len = ix.fai.get(&q.name).map_or(0, |i| ix.fai.entries[i].len);
                BLOCK + clip(q, len).map_or(0, |(s, t)| t - s)
            })
            .sum(),
    };
    // both ways run on every thread now: compare the bytes inflated
    let _ = ctx;
    cost <= total
}

fn run_indexed(
    ctx: &Ctx,
    ix: Indexed,
    reqs: Vec<Req>,
    range: Option<Req>,
    wrap: &Wrap,
) -> Result<()> {
    // with --range, records shorter than the range are skipped quietly
    let quiet = range.is_some();
    // the regions to cut, in order: (sequence, request)
    let mut todo: Vec<(usize, Req)> = Vec::new();
    let mut missing = Vec::new();
    if let Some(rq) = range {
        todo.extend((0..ix.fai.entries.len()).map(|i| (i, rq.clone())));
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
                bases += clip(q, entries[*i].len).map_or(0, |(s, t)| t - s) + 256;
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
                let Some((s, t)) = clip(req, e.len) else {
                    if !quiet {
                        warnings.push(range_warning(req, e.len));
                    }
                    continue;
                };
                buf.clear();
                f.fetch(e, s, t, &mut buf)?;
                if req.rc {
                    seq::revcomp(&mut buf);
                }
                let width = wrap.width.unwrap_or(e.line_bases as usize);
                pieces::fasta_into(&mut text, &header(req, &e.name, s, t), &buf, width);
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

fn run_stream(
    ctx: &Ctx,
    fasta: &Path,
    reqs: Vec<Req>,
    range: Option<Req>,
    wrap: &Wrap,
) -> Result<()> {
    let path = (fasta.as_os_str() != "-").then_some(fasta);
    let mut r = ctx.reader(path)?;
    let mut out = ctx.out()?;
    let mut w = Width::new(wrap, 80);
    let mut buf = Vec::new();
    let mut piece = Vec::new();

    if let Some(rq) = range {
        while let Some(rec) = r.next()? {
            let width = w.for_raw(rec.seq);
            rec.clean_seq(&mut buf);
            let len = buf.len() as u64;
            let Some((s, t)) = clip(&rq, len) else {
                continue;
            };
            piece.clear();
            piece.extend_from_slice(&buf[s as usize..t as usize]);
            if rq.rc {
                seq::revcomp(&mut piece);
            }
            out.fasta(&header(&rq, rec.id(), s, t), &piece, width)?;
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
    // finished output per request: (header, sequence, width)
    type Slot = Option<(Vec<u8>, Vec<u8>, usize)>;
    let mut slots: Vec<Slot> = vec![None; reqs.len()];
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
            match clip(&q, len) {
                None => eprintln!("{}", range_warning(&q, len)),
                Some((s, t)) => {
                    let mut p = buf[s as usize..t as usize].to_vec();
                    if q.rc {
                        seq::revcomp(&mut p);
                    }
                    slots[i] = Some((header(&q, rec.id(), s, t), p, width));
                }
            }
        }
        // write out everything that is ready, in request order
        while next < reqs.len() && done[next] {
            if let Some((h, p, wd)) = slots[next].take() {
                out.fasta(&h, &p, wd)?;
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
    for (h, p, wd) in slots.into_iter().flatten() {
        out.fasta(&h, &p, wd)?;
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
            .map(|r| parse_region(r, a.rc))
            .collect::<Result<Vec<_>>>()?;
        return run(ctx, &a.fasta, reqs, None, &a.wrap);
    }
    let entries = fai::build(&a.fasta, ctx.threads)?;
    if a.stdout {
        let mut out = ctx.out()?;
        fai::write_fai(&mut out, &entries)?;
        return Ok(out.finish()?);
    }
    let fp = fai::fai_path(&a.fasta);
    let mut w = BufWriter::new(
        File::create(&fp)
            .with_context(|| format!("cannot write {} (use --stdout?)", fp.display()))?,
    );
    fai::write_fai(&mut w, &entries)?;
    w.flush()?;
    if input::file_compression(&a.fasta)? == Compression::Bgzf {
        let gp = fai::gzi_path(&a.fasta);
        let blocks = crate::io::bgzf::scan_blocks(&a.fasta)?;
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
        let r = parse_region("chr1:1,000-2,000", false).unwrap();
        assert_eq!(
            (r.name.as_slice(), r.start, r.end),
            (&b"chr1"[..], 999, Some(2000))
        );
        let r = parse_region("chr1", false).unwrap();
        assert!(!r.has_range && r.whole.is_none());
        let r = parse_region("chr1:500", false).unwrap();
        assert_eq!((r.start, r.end), (499, None));
        let r = parse_region("HLA-A*01:01", false).unwrap();
        assert_eq!(r.name, b"HLA-A*01");
        assert_eq!(r.whole.as_deref(), Some(&b"HLA-A*01:01"[..]));
        let r = parse_region("weird:name", false).unwrap();
        assert_eq!(r.name, b"weird:name");
        assert!(!r.has_range);
    }

    #[test]
    fn clipping() {
        let q = parse_region("x:5-100", false).unwrap();
        assert_eq!(clip(&q, 50), Some((4, 50)));
        assert_eq!(clip(&q, 3), None);
        let w = parse_region("x", false).unwrap();
        assert_eq!(clip(&w, 0), Some((0, 0)));
    }
}
