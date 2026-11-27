//! Record selection and per-record transforms: grep, filter, regex, seq,
//! reverse, translate, head, rename, min.

use super::pieces::{self, Plan, Pool};
use super::{Ctx, Files, Width, Wrap};
use crate::io::fasta::Record;
use crate::io::output::{Out, Wrapping};
use crate::seq;
use crate::translate::{Code, TABLES};
use anyhow::{bail, Context, Result};
use clap::Args;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
pub struct WrapFiles {
    #[command(flatten)]
    pub input: Files,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "IDs are the header up to the first space/tab. With -p/-f, reading a \
file stops once every ID has been found (IDs are assumed unique)."
)]
pub struct GrepArgs {
    #[command(flatten)]
    pub input: Files,
    /// ID(s) to keep; repeat or comma-separate (-p chr1,chr2)
    #[arg(
        short = 'p',
        long = "pattern",
        value_name = "ID",
        value_delimiter = ','
    )]
    pub ids: Vec<String>,
    /// File of IDs, one per line (first word; a leading '>' is ignored, so a
    /// .fai or `mmft len` output works)
    #[arg(short = 'f', long = "file", value_name = "FILE")]
    pub id_file: Option<PathBuf>,
    /// Regex matched against the header (ID + description)
    #[arg(short = 'r', long, value_name = "REGEX")]
    pub regex: Option<String>,
    /// Match the regex against the ID only
    #[arg(long)]
    pub id_only: bool,
    /// Keep records that do NOT match
    #[arg(short = 'v', long)]
    pub invert: bool,
    /// Print the number of matching records per file instead of records
    #[arg(short = 'c', long)]
    pub count: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
pub struct FilterArgs {
    #[command(flatten)]
    pub input: Files,
    /// File of IDs, one per line
    #[arg(short = 'f', long = "file", value_name = "FILE", required = true)]
    pub id_file: PathBuf,
    /// Keep records that are NOT listed
    #[arg(short = 'v', long)]
    pub invert: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
pub struct RegexArgs {
    #[command(flatten)]
    pub input: Files,
    /// Regex matched against the header (ID + description)
    #[arg(short = 'r', long, value_name = "REGEX", required = true)]
    pub regex: String,
    /// Keep records that do NOT match
    #[arg(short = 'i', long = "inverse", visible_short_alias = 'v')]
    pub invert: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
pub struct SeqArgs {
    #[command(flatten)]
    pub input: Files,
    /// Keep sequences at least this long
    #[arg(short = 'm', long, value_name = "N")]
    pub min_len: Option<u64>,
    /// Keep sequences at most this long
    #[arg(short = 'M', long, value_name = "N")]
    pub max_len: Option<u64>,
    /// Uppercase sequences
    #[arg(short = 'u', long, conflicts_with = "lower")]
    pub upper: bool,
    /// Lowercase sequences
    #[arg(short = 'l', long)]
    pub lower: bool,
    /// Reverse-complement sequences
    #[arg(short = 'r', long)]
    pub revcomp: bool,
    /// Drop descriptions: keep only the ID in headers
    #[arg(short = 'i', long)]
    pub id_only: bool,
    /// Remove alignment gaps ('-' and '.')
    #[arg(short = 'g', long)]
    pub remove_gaps: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Frames: 1,2,3 forward; -1,-2,-3 on the reverse complement \
(-1 starts at the last base); 6 = all six. With several frames, '_frame=F' is appended to each ID."
)]
pub struct TranslateArgs {
    #[command(flatten)]
    pub input: Files,
    /// Frame(s) to translate: e.g. 1 | 1,2,3 | -1 | 6 (all six) [default: 1]
    #[arg(short = 'f', long, value_name = "LIST", allow_hyphen_values = true)]
    pub frames: Option<String>,
    /// NCBI genetic code (1 standard, 2 vertebrate mito, 5 invertebrate mito, 11 bacterial...)
    #[arg(short = 'T', long, value_name = "ID", default_value_t = 1)]
    pub table: u8,
    /// Remove a trailing stop codon ('*') from each translation
    #[arg(short = 'x', long)]
    pub trim_stop: bool,
    /// List the genetic codes and exit
    #[arg(long)]
    pub list_tables: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
pub struct HeadArgs {
    #[command(flatten)]
    pub input: Files,
    /// Number of records
    #[arg(short = 'n', long, value_name = "N", default_value_t = 10)]
    pub number: u64,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Examples:\n  mmft rename -m old2new.tsv asm.fa      IDs from a two-column map\n  \
mmft rename -N -p ctg_ -i asm.fa        ctg_1, ctg_2, ... without descriptions\n  \
mmft rename -p hap1_ asm.fa             prefix every ID"
)]
pub struct RenameArgs {
    #[command(flatten)]
    pub input: Files,
    /// Two-column (whitespace-separated) map: old ID, new ID. Unlisted IDs are kept
    #[arg(short = 'm', long, value_name = "FILE")]
    pub map: Option<PathBuf>,
    /// Prefix added to every (new) ID
    #[arg(short = 'p', long, value_name = "STR")]
    pub prefix: Option<String>,
    /// Replace IDs with a running number (1, 2, ...), after any --prefix
    #[arg(short = 'N', long)]
    pub number: bool,
    /// Drop descriptions
    #[arg(short = 'i', long)]
    pub id_only: bool,
    /// Error if an ID is missing from the map
    #[arg(long, requires = "map")]
    pub strict: bool,
}

/// Writes `rec` unchanged (raw lines), or rewrapped if a width was given.
fn write_rec(out: &mut Out, rec: &Record, w: &mut Width, buf: &mut Vec<u8>) -> std::io::Result<()> {
    if w.is_fixed() {
        rec.clean_seq(buf);
        out.fasta(rec.head, buf, w.get())
    } else {
        out.fasta_raw(rec.head, rec.seq)
    }
}

fn read_ids(path: &Path) -> Result<HashSet<Vec<u8>>> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut ids = HashSet::new();
    for line in BufReader::new(f).split(b'\n') {
        let line = line?;
        let line = line.strip_prefix(b">").unwrap_or(&line);
        if let Some(tok) = line
            .split(|b| b.is_ascii_whitespace())
            .find(|t| !t.is_empty())
        {
            ids.insert(tok.to_vec());
        }
    }
    Ok(ids)
}

struct Select {
    ids: HashSet<Vec<u8>>,
    re: Option<regex::bytes::Regex>,
    id_only: bool,
    invert: bool,
}

impl Select {
    #[inline]
    fn hit(&self, rec: &Record) -> bool {
        let id = rec.id();
        let m = self.ids.contains(id)
            || self
                .re
                .as_ref()
                .is_some_and(|r| r.is_match(if self.id_only { id } else { rec.head }));
        m != self.invert
    }

    /// Can stop reading once every listed ID was seen.
    fn can_stop_early(&self) -> bool {
        !self.invert && self.re.is_none() && !self.ids.is_empty()
    }
}

fn run_select(ctx: &Ctx, files: &[PathBuf], sel: &Select, wrap: &Wrap, count: bool) -> Result<()> {
    let mut out = ctx.out()?;
    let mut buf = Vec::new();
    let mut w = Width::new(wrap, 80);
    let show = files.len() > 1;
    ctx.each_input(files, |lab, _, r| {
        let mut n = 0u64;
        let mut found: HashSet<Vec<u8>> = HashSet::new();
        r.skip_counts();
        while let Some(rec) = r.next()? {
            if !sel.hit(&rec) {
                continue;
            }
            n += 1;
            if !count {
                write_rec(&mut out, &rec, &mut w, &mut buf)?;
            }
            if sel.can_stop_early() {
                found.insert(rec.id().to_vec());
                if found.len() == sel.ids.len() {
                    break;
                }
            }
        }
        if count {
            if show {
                out.put(lab.as_bytes())?;
                out.byte(b'\t')?;
            }
            out.num(n)?;
            out.byte(b'\n')?;
        }
        Ok(())
    })?;
    Ok(out.finish()?)
}

fn compile(re: &str) -> Result<regex::bytes::Regex> {
    regex::bytes::Regex::new(re).with_context(|| format!("bad regex '{re}'"))
}

pub fn grep(ctx: &Ctx, a: &GrepArgs) -> Result<()> {
    let mut ids: HashSet<Vec<u8>> = a
        .ids
        .iter()
        .filter(|s| !s.is_empty())
        .map(|s| s.as_bytes().to_vec())
        .collect();
    if let Some(p) = &a.id_file {
        ids.extend(read_ids(p)?);
    }
    if ids.is_empty() && a.regex.is_none() {
        if a.id_file.is_some() {
            bail!("the ID file is empty");
        }
        bail!("nothing to match: give -p ID, -f FILE and/or -r REGEX");
    }
    let sel = Select {
        ids,
        re: a.regex.as_deref().map(compile).transpose()?,
        id_only: a.id_only,
        invert: a.invert,
    };
    run_select(ctx, &a.input.files, &sel, &a.wrap, a.count)
}

pub fn filter(ctx: &Ctx, a: &FilterArgs) -> Result<()> {
    let sel = Select {
        ids: read_ids(&a.id_file)?,
        re: None,
        id_only: false,
        invert: a.invert,
    };
    run_select(ctx, &a.input.files, &sel, &a.wrap, false)
}

pub fn regex(ctx: &Ctx, a: &RegexArgs) -> Result<()> {
    let sel = Select {
        ids: HashSet::new(),
        re: Some(compile(&a.regex)?),
        id_only: false,
        invert: a.invert,
    };
    run_select(ctx, &a.input.files, &sel, &a.wrap, false)
}

pub fn seq(ctx: &Ctx, a: &SeqArgs) -> Result<()> {
    let transform = a.upper || a.lower || a.revcomp || a.remove_gaps;
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    // length as written out: gaps removed first if asked
    let passes = |rec: &Record| {
        if a.min_len.is_none() && a.max_len.is_none() {
            return true;
        }
        let mut len = rec.seq_len() as u64;
        if a.remove_gaps {
            len -= (seq::count_byte(rec.seq, b'-') + seq::count_byte(rec.seq, b'.')) as u64;
        }
        !(a.min_len.is_some_and(|m| len < m) || a.max_len.is_some_and(|m| len > m))
    };
    let head_of = |rec: &Record| if a.id_only { rec.id() } else { rec.head }.to_vec();
    ctx.each_input(&a.input.files, |_, _, r| {
        if !transform && !w.is_fixed() {
            // records copied through as they are
            while let Some(rec) = r.next()? {
                if passes(&rec) {
                    out.fasta_raw(&head_of(&rec), rec.seq)?;
                }
            }
            return Ok(());
        }
        // without gap removal a piece's output position is known up front,
        // so workers can wrap it too
        let plan = Plan {
            reverse: a.revcomp,
            count: !a.remove_gaps,
            ..Plan::default()
        };
        let mut wrap = Wrapping::new(0);
        let pool = Pool::default();
        pieces::run(
            r,
            ctx.threads,
            plan,
            |rec| passes(rec).then(|| (head_of(rec), w.for_raw(rec.seq))),
            || (Vec::new(), Vec::new()),
            |(buf, o): &mut (Vec<u8>, Vec<u8>), v| {
                // cache-sized pieces: strip, transform, collect
                o.clear();
                let f = |p: &mut Vec<u8>| -> Result<(), std::convert::Infallible> {
                    if a.remove_gaps {
                        p.retain(|&b| b != b'-' && b != b'.');
                    }
                    if a.upper {
                        p.make_ascii_uppercase();
                    } else if a.lower {
                        p.make_ascii_lowercase();
                    }
                    o.extend_from_slice(p);
                    Ok(())
                };
                let _ = if a.revcomp {
                    seq::revcomp_pieces(v.raw, buf, f)
                } else {
                    seq::clean_pieces(v.raw, buf, f)
                };
                let p = v.piece;
                let m = &p.meta;
                let mut t = pool.get();
                if p.first() && p.last() {
                    // a whole record: format it here too
                    pieces::fasta_into(&mut t, &m.head, o, m.width);
                    (true, t)
                } else if plan.count {
                    let n = o.len() as u64;
                    let at = if a.revcomp {
                        m.len - p.base - n
                    } else {
                        p.base
                    };
                    pieces::wrap_piece(&mut t, o, m.width, at, m.len, p.last());
                    (true, t)
                } else {
                    t.extend_from_slice(o);
                    (false, t)
                }
            },
            |p, (done, o)| {
                if done {
                    if p.first() && !p.last() {
                        out.header_line(&p.meta.head)?;
                    }
                    out.put(&o)?;
                } else {
                    if p.first() {
                        out.header_line(&p.meta.head)?;
                        wrap = Wrapping::new(p.meta.width);
                    }
                    out.put_wrapped(&o, &mut wrap)?;
                    if p.last() {
                        out.end_wrapped(&mut wrap)?;
                    }
                }
                pool.put(o);
                Ok(())
            },
        )
    })?;
    Ok(out.finish()?)
}

pub fn reverse(ctx: &Ctx, a: &WrapFiles) -> Result<()> {
    seq(
        ctx,
        &SeqArgs {
            input: a.input.clone(),
            min_len: None,
            max_len: None,
            upper: false,
            lower: false,
            revcomp: true,
            id_only: false,
            remove_gaps: false,
            wrap: a.wrap.clone(),
        },
    )
}

fn parse_frames(s: &str) -> Result<Vec<i8>> {
    if s.trim() == "6" {
        return Ok(vec![1, 2, 3, -1, -2, -3]);
    }
    let mut v = Vec::new();
    for t in s.split(',') {
        let f: i8 = t
            .trim()
            .parse()
            .ok()
            .filter(|f: &i8| (1..=3).contains(&f.abs()))
            .with_context(|| format!("bad frame '{t}': use 1,2,3,-1,-2,-3 or 6"))?;
        if !v.contains(&f) {
            v.push(f);
        }
    }
    Ok(v)
}

pub fn translate(ctx: &Ctx, a: &TranslateArgs, default_frames: &str) -> Result<()> {
    if a.list_tables {
        let mut out = ctx.out()?;
        for (id, name, _) in TABLES {
            out.num(*id)?;
            out.byte(b'\t')?;
            out.put(name.as_bytes())?;
            out.byte(b'\n')?;
        }
        return Ok(out.finish()?);
    }
    let code = Code::new(a.table)?;
    let frames = parse_frames(a.frames.as_deref().unwrap_or(default_frames))?;
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let need_rc = frames.iter().any(|&f| f < 0);
    let need_fwd = frames.iter().any(|&f| f > 0);
    // per record, per frame: forward proteins in order; reverse-frame
    // proteins piece by piece (they are joined from the last piece back)
    let mut prots: Vec<Vec<u8>> = vec![Vec::new(); frames.len()];
    let mut rev_parts: Vec<Vec<Vec<u8>>> = vec![Vec::new(); frames.len()];
    let mut head = Vec::new();
    let plan = Plan {
        before: 2,
        after: 2,
        count: true,
        ..Plan::default()
    };
    ctx.each_input(&a.input.files, |_, _, r| {
        pieces::run(
            r,
            ctx.threads,
            plan,
            |rec| Some((rec.head.to_vec(), w.for_raw(rec.seq))),
            || (Vec::new(), Vec::new()),
            |(fwd, rc): &mut (Vec<u8>, Vec<u8>), v| {
                let p = v.piece;
                let (len, b) = (p.meta.len, p.base);
                fwd.clear();
                seq::strip_newlines(v.raw, fwd);
                let n = fwd.len() as u64;
                rc.clear();
                if need_rc {
                    seq::strip_newlines(v.before, rc);
                    rc.extend_from_slice(fwd);
                    seq::revcomp(rc);
                }
                if need_fwd {
                    seq::strip_newlines(v.after, fwd);
                }
                frames
                    .iter()
                    .map(|&f| {
                        let o = f.unsigned_abs() as u64 - 1;
                        // codons owned by this piece: those whose first base
                        // (in the strand's own order) is in it
                        let (buf, first) = if f > 0 {
                            (&*fwd, b)
                        } else {
                            (&*rc, len - b - n)
                        };
                        let r0 = ((o + 3 - first % 3) % 3) as usize;
                        let mut prot = Vec::new();
                        if (r0 as u64) < n {
                            let owned = (n as usize - r0).div_ceil(3);
                            let cnt = owned.min((buf.len() - r0) / 3);
                            code.translate(&buf[r0..r0 + 3 * cnt], &mut prot);
                        }
                        prot
                    })
                    .collect::<Vec<Vec<u8>>>()
            },
            |p, parts| {
                for (i, part) in parts.into_iter().enumerate() {
                    if frames[i] > 0 {
                        prots[i].extend_from_slice(&part);
                    } else {
                        rev_parts[i].push(part);
                    }
                }
                if !p.last() {
                    return Ok(());
                }
                let full = &p.meta.head;
                for (i, &f) in frames.iter().enumerate() {
                    let mut prot = std::mem::take(&mut prots[i]);
                    if f < 0 {
                        for part in rev_parts[i].drain(..).rev() {
                            prot.extend_from_slice(&part);
                        }
                    }
                    if a.trim_stop && prot.last() == Some(&b'*') {
                        prot.pop();
                    }
                    head.clear();
                    head.extend_from_slice(crate::io::fasta::id_of(full));
                    if frames.len() > 1 {
                        head.extend_from_slice(format!("_frame={f}").as_bytes());
                    }
                    if let Some(d) = crate::io::fasta::desc_of(full) {
                        head.push(b' ');
                        head.extend_from_slice(d);
                    }
                    out.fasta(&head, &prot, p.meta.width)?;
                    prot.clear();
                    prots[i] = prot;
                }
                Ok(())
            },
        )
    })?;
    Ok(out.finish()?)
}

pub fn head(ctx: &Ctx, a: &HeadArgs) -> Result<()> {
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let mut buf = Vec::new();
    let mut left = a.number;
    if left > 0 {
        ctx.each_input(&a.input.files, |_, _, r| {
            r.skip_counts();
            while left > 0 {
                let Some(rec) = r.next()? else { break };
                write_rec(&mut out, &rec, &mut w, &mut buf)?;
                left -= 1;
            }
            Ok(())
        })?;
    }
    Ok(out.finish()?)
}

fn read_map(path: &Path) -> Result<HashMap<Vec<u8>, Vec<u8>>> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut m = HashMap::new();
    for (i, line) in BufReader::new(f).split(b'\n').enumerate() {
        let line = line?;
        let mut toks = line
            .split(|b| b.is_ascii_whitespace())
            .filter(|t| !t.is_empty());
        match (toks.next(), toks.next()) {
            (Some(a), Some(b)) => {
                m.insert(a.to_vec(), b.to_vec());
            }
            (None, _) => {}
            (Some(_), None) => bail!("{}:{}: expected two columns", path.display(), i + 1),
        }
    }
    Ok(m)
}

pub fn rename(ctx: &Ctx, a: &RenameArgs) -> Result<()> {
    if a.map.is_none() && a.prefix.is_none() && !a.number && !a.id_only {
        bail!("nothing to do: give -m FILE, -p PREFIX, -N and/or -i");
    }
    let map = a.map.as_deref().map(read_map).transpose()?;
    let prefix = a.prefix.as_deref().unwrap_or("").as_bytes();
    let mut out = ctx.out()?;
    let mut n = 0u64;
    let mut unmapped = 0u64;
    let mut id = Vec::new();
    ctx.each_input(&a.input.files, |_, _, r| {
        r.skip_counts();
        while let Some(rec) = r.next()? {
            n += 1;
            id.clear();
            id.extend_from_slice(prefix);
            if a.number {
                id.extend_from_slice(itoa::Buffer::new().format(n).as_bytes());
            } else if let Some(m) = &map {
                match m.get(rec.id()) {
                    Some(new) => id.extend_from_slice(new),
                    None => {
                        if a.strict {
                            bail!(
                                "ID '{}' is not in the map",
                                String::from_utf8_lossy(rec.id())
                            );
                        }
                        unmapped += 1;
                        id.extend_from_slice(rec.id());
                    }
                }
            } else {
                id.extend_from_slice(rec.id());
            }
            let desc = if a.id_only { None } else { rec.desc() };
            out.header(&id, desc)?;
            if !rec.seq.is_empty() {
                out.put(rec.seq)?;
                if rec.seq.last() != Some(&b'\n') {
                    out.byte(b'\n')?;
                }
            }
        }
        Ok(())
    })?;
    if map.is_some() && unmapped > 0 {
        eprintln!("mmft rename: {unmapped} record(s) not in the map kept their IDs");
    }
    Ok(out.finish()?)
}

/// Start of the lexicographically least rotation (two-pointer algorithm, O(n)).
pub fn least_rotation(s: &[u8]) -> usize {
    let n = s.len();
    if n < 2 {
        return 0;
    }
    let (mut i, mut j, mut k) = (0usize, 1usize, 0usize);
    while i < n && j < n && k < n {
        let a = s[(i + k) % n];
        let b = s[(j + k) % n];
        if a == b {
            k += 1;
            continue;
        }
        if a > b {
            i += k + 1;
        } else {
            j += k + 1;
        }
        if i == j {
            j += 1;
        }
        k = 0;
    }
    i.min(j)
}

fn rotated(s: &[u8], at: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(s.len());
    v.extend_from_slice(&s[at..]);
    v.extend_from_slice(&s[..at]);
    v
}

/// Canonical rotation over both strands; ties prefer the forward strand.
pub fn min_rotation(s: &[u8]) -> Vec<u8> {
    let f = rotated(s, least_rotation(s));
    let rc = seq::revcomp_of(s);
    let r = rotated(&rc, least_rotation(&rc));
    if r < f {
        r
    } else {
        f
    }
}

pub fn min(ctx: &Ctx, a: &WrapFiles) -> Result<()> {
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let mut buf = Vec::new();
    ctx.each_input(&a.input.files, |_, _, r| {
        while let Some(rec) = r.next()? {
            let width = w.for_raw(rec.seq);
            rec.clean_seq(&mut buf);
            let m = min_rotation(&buf);
            out.fasta(rec.head, &m, width)?;
        }
        Ok(())
    })?;
    Ok(out.finish()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive(s: &[u8]) -> Vec<u8> {
        (0..s.len().max(1))
            .map(|i| rotated(s, i.min(s.len())))
            .min()
            .unwrap()
    }

    #[test]
    fn least_rotation_matches_naive() {
        let cases: &[&[u8]] = &[
            b"",
            b"A",
            b"BA",
            b"CABAB",
            b"AAAA",
            b"ABAB",
            b"GATTACAGATTACA",
            b"bbaab",
        ];
        for s in cases {
            assert_eq!(rotated(s, least_rotation(s)), naive(s), "{:?}", s);
        }
        let mut x = 7u32;
        for len in 1..60 {
            let s: Vec<u8> = (0..len)
                .map(|_| {
                    x = x.wrapping_mul(1103515245).wrapping_add(12345);
                    b"ACGT"[(x >> 16) as usize % 4]
                })
                .collect();
            assert_eq!(rotated(&s, least_rotation(&s)), naive(&s));
        }
    }

    #[test]
    fn frames() {
        assert_eq!(parse_frames("6").unwrap().len(), 6);
        assert_eq!(parse_frames("1,-1").unwrap(), vec![1, -1]);
        assert!(parse_frames("4").is_err());
    }
}
