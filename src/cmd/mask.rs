//! mask and dust: mask regions (from BED, or the soft-masked bases) softly
//! or hard, and find low-complexity regions by symmetric DUST, as BED or as
//! masked sequences. FASTA is masked in place, a piece at a time on every
//! core, so line layout is kept; FASTQ keeps its qualities.

use super::pieces::{self, Batch, Plan, Pool, View};
use super::{Ctx, Files, Wrap};
use crate::dust::Dust;
use crate::io::fasta::{id_of, Format};
use crate::io::output::Out;
use crate::seq;
use anyhow::{bail, Context, Result};
use clap::Args;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
#[command(
    after_help = "Regions come from a BED file (-b: 0-based, e.g. from `mmft gaps`, `mmft locate`, \
`mmft dust` or bedtools; columns after the third are ignored), or with --lower are the bases \
already soft-masked (lowercase). They are soft-masked (lowercased), or with --hard replaced by \
N (--char for another character); -v masks everything else instead. Line layout is kept (-w \
rewraps); FASTQ stays FASTQ, qualities unchanged. A region running past the end of its \
sequence is masked to the end, with a warning.

Examples:
  mmft mask -b repeats.bed genome.fa > soft.fa         soft-mask repeats
  mmft mask -b repeats.bed --hard genome.fa > hard.fa  hard-mask them (N)
  mmft mask --lower --hard genome.fa > hard.fa         soft-masked bases to N
  mmft mask -b keep.bed -v --hard genome.fa            N everywhere but keep.bed
  mmft mask -b <(mmft dust genome.fa) genome.fa        the same as mmft dust -m"
)]
pub struct MaskArgs {
    #[command(flatten)]
    pub input: Files,
    /// Regions to mask (BED)
    #[arg(
        short = 'b',
        long,
        value_name = "BED",
        required_unless_present = "lower"
    )]
    pub bed: Option<PathBuf>,
    /// Mask the soft-masked (lowercase) bases instead of BED regions; needs --hard or --char
    #[arg(short = 'l', long, conflicts_with = "bed")]
    pub lower: bool,
    /// Mask everything except the regions
    #[arg(short = 'v', long)]
    pub invert: bool,
    /// Hard-mask: replace bases with N instead of lowercasing them
    #[arg(long)]
    pub hard: bool,
    /// Hard-mask with this character instead of N
    #[arg(long, value_name = "C")]
    pub char: Option<char>,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Symmetric DUST, as sdust (minimap2) computes it, with its and dustmasker's \
defaults (window 64, threshold 20). Prints the low-complexity regions as BED (ID, start, end), \
or with -m the sequences with them soft-masked (--hard: N). On A/C/G/T the regions are sdust's \
and dustmasker's. Any other base (N, IUPAC) ends a stretch, so nothing is masked because of \
sequence across a gap (sdust's window runs on across gaps, and dustmasker counts ambiguity \
codes as bases). dustmasker -outfmt interval prints the same regions 0-based inclusive (its end \
is the BED end - 1).

Examples:
  mmft dust genome.fa > dust.bed             low-complexity regions as BED
  mmft dust -m genome.fa > masked.fa         soft-masked
  mmft dust -m --hard reads.fq.gz > out.fq   hard-masked reads (FASTQ)
  mmft dust -t 30 genome.fa                  a higher threshold masks less"
)]
pub struct DustArgs {
    #[command(flatten)]
    pub input: Files,
    /// Window, bases (sdust -w, dustmasker -window)
    #[arg(short = 'W', long, value_name = "N", default_value_t = 64)]
    pub window: usize,
    /// Score threshold: higher masks less (sdust -t, dustmasker -level)
    #[arg(short = 't', long, value_name = "T", default_value_t = 20)]
    pub threshold: u32,
    /// Write the sequences with the regions soft-masked, instead of BED
    #[arg(short = 'm', long)]
    pub mask: bool,
    /// Write the sequences with the regions hard-masked (N); implies -m
    #[arg(long)]
    pub hard: bool,
    /// Hard-mask with this character instead of N; implies -m
    #[arg(long, value_name = "C")]
    pub char: Option<char>,
    #[command(flatten)]
    pub wrap: Wrap,
}

/// How masked bases are written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum How {
    Soft,
    Hard(u8),
}

impl How {
    fn new(hard: bool, ch: Option<char>) -> Result<How> {
        match ch {
            Some(c) if !c.is_ascii_graphic() || c == '>' => {
                bail!("--char must be a printable ASCII character other than '>'")
            }
            Some(c) => Ok(How::Hard(c as u8)),
            None if hard => Ok(How::Hard(b'N')),
            None => Ok(How::Soft),
        }
    }

    fn apply(self, s: &mut [u8]) {
        match self {
            How::Soft => s.make_ascii_lowercase(),
            How::Hard(c) => s.fill(c),
        }
    }
}

/// Merged regions per sequence.
type Bed = HashMap<Vec<u8>, Vec<(u64, u64)>>;

fn read_bed(path: &Path) -> Result<Bed> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut m = Bed::new();
    for (i, line) in BufReader::new(f).split(b'\n').enumerate() {
        let line = line?;
        let line = line.strip_suffix(b"\r").unwrap_or(&line);
        if line.is_empty()
            || line.starts_with(b"#")
            || line.starts_with(b"track")
            || line.starts_with(b"browser")
        {
            continue;
        }
        let mut c = line.split(|&b| b == b'\t');
        let (Some(name), Some(s), Some(e)) = (c.next(), c.next(), c.next()) else {
            bail!("{}:{}: BED needs at least 3 columns", path.display(), i + 1);
        };
        let num = |x: &[u8]| -> Result<u64> {
            std::str::from_utf8(x)
                .ok()
                .and_then(|x| x.trim().parse().ok())
                .with_context(|| {
                    format!(
                        "{}:{}: bad coordinate '{}'",
                        path.display(),
                        i + 1,
                        String::from_utf8_lossy(x)
                    )
                })
        };
        let (s, e) = (num(s)?, num(e)?);
        if e < s {
            bail!("{}:{}: end before start", path.display(), i + 1);
        }
        if e > s {
            m.entry(name.to_vec()).or_default().push((s, e));
        }
    }
    for v in m.values_mut() {
        v.sort_unstable();
        let mut k = 0;
        for i in 1..v.len() {
            if v[i].0 <= v[k].1 {
                v[k].1 = v[k].1.max(v[i].1);
            } else {
                k += 1;
                v[k] = v[i];
            }
        }
        v.truncate(k + 1);
    }
    Ok(m)
}

/// Where the regions come from.
enum Source {
    Bed(Bed),
    /// the lowercase bases
    Lower,
    Dust {
        window: usize,
        threshold: u32,
    },
}

struct Job {
    src: Source,
    invert: bool,
    how: How,
    /// print the regions as BED instead of masked sequences
    bed_out: bool,
    /// rewrap at this width (else keep the input's lines)
    width: Option<usize>,
}

#[derive(Default)]
struct Scratch {
    dust: Option<Dust>,
    clean: Vec<u8>,
    found: Vec<(usize, usize)>,
    ivs: Vec<(usize, usize)>,
    tmp: Vec<(usize, usize)>,
    seq: Vec<u8>,
}

/// What a worker hands back for a FASTA piece.
enum Res {
    Text(Vec<u8>),
    /// regions, as record positions
    Ivs(Vec<(u64, u64)>),
}

impl Job {
    /// The regions to mask among `n` bases starting at base `base` of
    /// sequence `id`, relative to them, sorted and apart, into `sc.ivs`.
    /// For DUST `ctx` holds those bases, after `from` bases of context.
    fn regions(&self, sc: &mut Scratch, id: &[u8], base: u64, n: usize, ctx: &[u8], from: usize) {
        let Scratch {
            dust,
            found,
            ivs,
            tmp,
            ..
        } = sc;
        ivs.clear();
        match &self.src {
            Source::Bed(m) => {
                if let Some(v) = m.get(id) {
                    let end = base + n as u64;
                    let i = v.partition_point(|&(_, e)| e <= base);
                    for &(s, e) in v[i..].iter().take_while(|&&(s, _)| s < end) {
                        ivs.push(((s.max(base) - base) as usize, (e.min(end) - base) as usize));
                    }
                }
            }
            Source::Dust { .. } => {
                found.clear();
                dust.as_mut().unwrap().run(ctx, found);
                for &(s, e) in found.iter() {
                    let (s, e) = (s.max(from), e.min(from + n));
                    if s < e {
                        ivs.push((s - from, e - from));
                    }
                }
            }
            Source::Lower => {}
        }
        if self.invert && !matches!(self.src, Source::Lower) {
            tmp.clear();
            let mut at = 0;
            for &(s, e) in ivs.iter() {
                if s > at {
                    tmp.push((at, s));
                }
                at = e;
            }
            if at < n {
                tmp.push((at, n));
            }
            std::mem::swap(ivs, tmp);
        }
    }

    /// Masks raw sequence bytes (line breaks allowed): the regions `ivs`
    /// (base positions), or for --lower the (un-, with -v) soft-masked bases.
    fn mask_bytes(&self, raw: &mut [u8], ivs: &[(usize, usize)]) {
        if let Source::Lower = self.src {
            let How::Hard(c) = self.how else {
                unreachable!("--lower is hard only")
            };
            // lowercase letters are bases; other bytes may not be. Every
            // byte is stored, so the loops vectorise (as blends)
            if self.invert {
                for b in raw.iter_mut() {
                    let hit = !b.is_ascii_lowercase() && seq::is_base(*b);
                    *b = if hit { c } else { *b };
                }
            } else {
                for b in raw.iter_mut() {
                    *b = if b.is_ascii_lowercase() { c } else { *b };
                }
            }
            return;
        }
        if ivs.is_empty() {
            return;
        }
        let (mut i, mut pos, mut k) = (0usize, 0usize, 0usize);
        while i < raw.len() && k < ivs.len() {
            let end = seq::find_non_base(&raw[i..]).map_or(raw.len(), |x| i + x);
            let hi = pos + (end - i);
            while k < ivs.len() && ivs[k].0 < hi {
                let (s, e) = ivs[k];
                let (a, b) = (s.max(pos), e.min(hi));
                if a < b {
                    self.how.apply(&mut raw[i + a - pos..i + b - pos]);
                }
                if e > hi {
                    break;
                }
                k += 1;
            }
            pos = hi;
            i = end + 1;
        }
    }

    fn piece(&self, sc: &mut Scratch, v: &View, texts: &Pool) -> Res {
        let p = v.piece;
        let m = &p.meta;
        let n = v.raw.len() - seq::count_non_bases(v.raw);
        let mut clean = std::mem::take(&mut sc.clean);
        let mut from = 0;
        if let Source::Dust { .. } = self.src {
            clean.clear();
            seq::strip_non_bases(v.before, &mut clean);
            from = clean.len();
            seq::strip_non_bases(v.raw, &mut clean);
            seq::strip_non_bases(v.after, &mut clean);
        }
        self.regions(sc, id_of(&m.head), p.base, n, &clean, from);
        sc.clean = clean;
        if self.bed_out {
            let b = p.base;
            return Res::Ivs(
                sc.ivs
                    .iter()
                    .map(|&(s, e)| (b + s as u64, b + e as u64))
                    .collect(),
            );
        }
        let mut t = texts.get();
        match self.width {
            None => {
                t.extend_from_slice(v.raw);
                self.mask_bytes(&mut t, &sc.ivs);
            }
            Some(w) => {
                let mut s = std::mem::take(&mut sc.seq);
                s.clear();
                seq::strip_non_bases(v.raw, &mut s);
                self.mask_bytes(&mut s, &sc.ivs);
                if p.first() && p.last() {
                    pieces::fasta_into(&mut t, &m.head, &s, w);
                } else {
                    pieces::wrap_piece(&mut t, &s, w, p.base, m.len, p.last());
                }
                sc.seq = s;
            }
        }
        Res::Text(t)
    }

    /// A batch of FASTQ records: its text, the BED sequences it had, and
    /// how many BED regions ran past a read's end.
    fn batch(&self, sc: &mut Scratch, b: &Batch, texts: &Pool) -> (Vec<u8>, Vec<Vec<u8>>, usize) {
        let mut t = texts.get();
        let (mut seen, mut clipped) = (Vec::new(), 0);
        let mut num = itoa::Buffer::new();
        for (head, s, q) in b.records() {
            let id = id_of(head);
            if let Source::Bed(m) = &self.src {
                if let Some(v) = m.get(id) {
                    seen.push(id.to_vec());
                    clipped += v
                        .iter()
                        .rev()
                        .take_while(|&&(_, e)| e > s.len() as u64)
                        .count();
                }
            }
            self.regions(sc, id, 0, s.len(), s, 0);
            if self.bed_out {
                for &(a, e) in &sc.ivs {
                    t.extend_from_slice(id);
                    t.push(b'\t');
                    t.extend_from_slice(num.format(a).as_bytes());
                    t.push(b'\t');
                    t.extend_from_slice(num.format(e).as_bytes());
                    t.push(b'\n');
                }
                continue;
            }
            t.push(b'@');
            t.extend_from_slice(head);
            t.push(b'\n');
            let at = t.len();
            t.extend_from_slice(s);
            self.mask_bytes(&mut t[at..], &sc.ivs);
            t.extend_from_slice(b"\n+\n");
            t.extend_from_slice(q);
            t.push(b'\n');
        }
        (t, seen, clipped)
    }
}

fn put_bed(out: &mut Out, id: &[u8], (s, e): (u64, u64)) -> std::io::Result<()> {
    out.put(id)?;
    out.byte(b'\t')?;
    out.num(s)?;
    out.byte(b'\t')?;
    out.num(e)?;
    out.byte(b'\n')
}

fn run(ctx: &Ctx, input: &Files, job: &Job) -> Result<()> {
    let mut out = ctx.out()?;
    let texts = Pool::default();
    let init = || Scratch {
        dust: match job.src {
            Source::Dust { window, threshold } => Some(Dust::new(window, threshold)),
            _ => None,
        },
        ..Scratch::default()
    };
    let ctx_bases = match job.src {
        Source::Dust { window, threshold } => Dust::new(window, threshold).context(),
        _ => 0,
    };
    let plan = Plan {
        before: ctx_bases,
        after: ctx_bases,
        count: true,
        ..Plan::default()
    };
    let (mut seen, mut clipped) = (HashSet::new(), 0usize);
    ctx.each_input(&input.files, |_, _, r| {
        if r.peek_format()? == Some(Format::Fastq) {
            return pieces::fastq_batches(
                r,
                ctx.threads,
                init,
                |sc, b| job.batch(sc, b, &texts),
                |(t, s, c)| {
                    out.put(&t)?;
                    texts.put(t);
                    seen.extend(s);
                    clipped += c;
                    Ok(())
                },
            );
        }
        // the last raw byte of the record so far, and whether it had any
        let mut tail = (b'\n', false);
        let mut pending: Option<(u64, u64)> = None;
        pieces::run(
            r,
            ctx.threads,
            plan,
            |rec| {
                if let Source::Bed(m) = &job.src {
                    if let Some(v) = m.get(rec.id()) {
                        seen.insert(rec.id().to_vec());
                        let len = rec.seq_len() as u64;
                        clipped += v.iter().rev().take_while(|&&(_, e)| e > len).count();
                    }
                }
                Some((rec.head.to_vec(), job.width.unwrap_or(0)))
            },
            init,
            |sc, v| job.piece(sc, v, &texts),
            |p, res| {
                match res {
                    Res::Ivs(v) => {
                        let id = id_of(&p.meta.head);
                        for (s, e) in v {
                            match &mut pending {
                                Some(l) if l.1 >= s => l.1 = l.1.max(e),
                                _ => {
                                    if let Some(l) = pending.replace((s, e)) {
                                        put_bed(&mut out, id, l)?;
                                    }
                                }
                            }
                        }
                        if p.last() {
                            if let Some(l) = pending.take() {
                                put_bed(&mut out, id, l)?;
                            }
                        }
                    }
                    Res::Text(t) => {
                        if job.width.is_none() {
                            if p.first() {
                                out.header_line(&p.meta.head)?;
                                tail = (b'\n', false);
                            }
                            if let Some(&b) = t.last() {
                                tail = (b, true);
                            }
                            out.put(&t)?;
                            if p.last() && tail.1 && tail.0 != b'\n' {
                                out.byte(b'\n')?;
                            }
                        } else {
                            if p.first() && !p.last() {
                                out.header_line(&p.meta.head)?;
                            }
                            out.put(&t)?;
                        }
                        texts.put(t);
                    }
                }
                Ok(())
            },
        )
    })?;
    if let Source::Bed(m) = &job.src {
        if clipped > 0 {
            eprintln!(
                "mmft: warning: {clipped} BED region(s) run past the end of their sequence; masked to the end"
            );
        }
        let missing = m.keys().filter(|k| !seen.contains(*k)).count();
        if missing > 0 {
            eprintln!("mmft: warning: {missing} sequence(s) in the BED are not in the input");
        }
    }
    Ok(out.finish()?)
}

pub fn mask(ctx: &Ctx, a: &MaskArgs) -> Result<()> {
    let how = How::new(a.hard, a.char)?;
    let src = match &a.bed {
        Some(p) => Source::Bed(read_bed(p)?),
        None if how == How::Soft => {
            bail!("--lower needs --hard or --char (lowercasing soft-masked bases changes nothing)")
        }
        None => Source::Lower,
    };
    let job = Job {
        src,
        invert: a.invert,
        how,
        bed_out: false,
        width: a.wrap.width,
    };
    run(ctx, &a.input, &job)
}

pub fn dust(ctx: &Ctx, a: &DustArgs) -> Result<()> {
    if !(3..=1_000_000).contains(&a.window) {
        bail!("--window must be from 3 to 1000000");
    }
    let job = Job {
        src: Source::Dust {
            window: a.window,
            threshold: a.threshold,
        },
        invert: false,
        how: How::new(a.hard, a.char)?,
        bed_out: !(a.mask || a.hard || a.char.is_some()),
        width: a.wrap.width,
    };
    run(ctx, &a.input, &job)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn job(src: Source, invert: bool, how: How) -> Job {
        Job {
            src,
            invert,
            how,
            bed_out: false,
            width: None,
        }
    }

    #[test]
    fn masks_across_lines() {
        let j = job(Source::Lower, false, How::Soft);
        let j = Job {
            src: Source::Bed(Bed::new()),
            ..j
        };
        let mut raw = b"ACGT\nACGT\r\nACGT\n".to_vec();
        j.mask_bytes(&mut raw, &[(2, 5), (7, 8), (11, 12)]);
        assert_eq!(raw, b"ACgt\naCGt\r\nACGt\n");
        let h = job(Source::Lower, false, How::Hard(b'N'));
        let mut raw = b"ACgt\nac\nGT".to_vec();
        h.mask_bytes(&mut raw, &[]);
        assert_eq!(raw, b"ACNN\nNN\nGT");
        let v = job(Source::Lower, true, How::Hard(b'X'));
        let mut raw = b"ACgt\nac\nGT".to_vec();
        v.mask_bytes(&mut raw, &[]);
        assert_eq!(raw, b"XXgt\nac\nXX");
    }

    #[test]
    fn bed_regions_in_pieces() {
        let mut m = Bed::new();
        m.insert(b"s".to_vec(), vec![(0, 3), (10, 20), (25, 26)]);
        let mut sc = Scratch::default();
        let j = job(Source::Bed(m), false, How::Soft);
        j.regions(&mut sc, b"s", 12, 10, &[], 0);
        assert_eq!(sc.ivs, [(0, 8)]);
        j.regions(&mut sc, b"s", 0, 30, &[], 0);
        assert_eq!(sc.ivs, [(0, 3), (10, 20), (25, 26)]);
        j.regions(&mut sc, b"t", 0, 30, &[], 0);
        assert!(sc.ivs.is_empty());
        let j = Job { invert: true, ..j };
        j.regions(&mut sc, b"s", 0, 30, &[], 0);
        assert_eq!(sc.ivs, [(3, 10), (20, 25), (26, 30)]);
        j.regions(&mut sc, b"t", 0, 5, &[], 0);
        assert_eq!(sc.ivs, [(0, 5)]);
    }
}
