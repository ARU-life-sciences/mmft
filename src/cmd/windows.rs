//! windows (sliding): fixed-size windows along every sequence, as sequences
//! or as BED.

use super::extract::cut;
use super::pieces::{self, Pool};
use super::report;
use super::{Ctx, Files, Width, Wrap};
use crate::par;
use crate::util::parse_pos;
use anyhow::{bail, Result};
use clap::Args;
use std::sync::Arc;

#[derive(Args, Debug)]
#[command(
    after_help = "Windows of --window bases start every --step bases (default: the window \
size, so they don't overlap). They are named ID:START-END (1-based, as `extract` names regions; \
FASTQ input gives FASTQ). The last window of a sequence ends at its end and may be shorter, so \
every base is in a window; windows after it, which would lie inside it, are left out (seqkit \
sliding -g and bedtools makewindows keep them). --full keeps only full-size windows. A \
sequence no longer than the window is one window.

With --circular windows run on across the origin, so all are full size. A window across the \
origin is named START-END with START after END, and in BED its end is past the sequence \
length, which `mmft extract -c -b` reads back.

Examples:
  mmft windows -W 100k -s 50k asm.fa > chunks.fa   100 kb windows starting every 50 kb
  mmft windows -W 10k --bed asm.fa.gz > win.bed    10 kb windows as BED (from the .fai)
  mmft windows -W 500 -s 100 -c mito.fa           circular: windows across the origin too
  mmft windows -W 1k -F reads.fq                  full 1 kb windows of every read"
)]
pub struct WindowsArgs {
    #[command(flatten)]
    pub input: Files,
    /// Window size in bases (k/m/g suffixes allowed)
    #[arg(short = 'W', long, value_name = "N")]
    pub window: String,
    /// Distance between window starts [default: the window size]
    #[arg(short = 's', long, value_name = "N")]
    pub step: Option<String>,
    /// Only full-size windows: drop the shorter last window of each sequence
    #[arg(short = 'F', long)]
    pub full: bool,
    /// Sequences are circular: windows run across the origin
    #[arg(short = 'c', long)]
    pub circular: bool,
    /// Print the windows as BED (ID, start, end) instead of their sequences; with a fresh .fai
    /// only the index is read
    #[arg(short = 'b', long)]
    pub bed: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

/// Window size, step and options.
#[derive(Clone, Copy, Debug)]
struct Spec {
    size: u64,
    step: u64,
    full: bool,
    circular: bool,
}

impl Spec {
    fn iter(self, len: u64) -> Iter {
        Iter {
            spec: self,
            len,
            next: Some(0),
        }
    }
}

/// The windows along one sequence of `len` bases, as `[start, end)`; `end`
/// is past `len` for a circular window across the origin.
struct Iter {
    spec: Spec,
    len: u64,
    next: Option<u64>,
}

impl Iterator for Iter {
    type Item = (u64, u64);

    fn next(&mut self) -> Option<(u64, u64)> {
        let s = self.next?;
        let Spec {
            size,
            step,
            full,
            circular,
        } = self.spec;
        let len = self.len;
        if s >= len {
            self.next = None;
            return None;
        }
        if size >= len {
            // the whole sequence, once
            self.next = None;
            return (!full || size == len).then_some((0, len));
        }
        let e = if circular {
            s + size
        } else {
            (s + size).min(len)
        };
        if full && e - s < size {
            self.next = None;
            return None;
        }
        // a window reaching the end is the last one (circular windows run on)
        self.next = if !circular && e == len {
            None
        } else {
            s.checked_add(step)
        };
        Some((s, e))
    }
}

/// A record whose windows are being cut.
struct Seq {
    id: Vec<u8>,
    seq: Vec<u8>,
    qual: Option<Vec<u8>>,
    width: usize,
}

/// Windows to format: runs of windows of records.
type Job = Vec<(Arc<Seq>, Vec<(u64, u64)>)>;

/// Bases (plus a header allowance per window) per job.
const BUDGET: u64 = 1 << 20;

pub fn windows(ctx: &Ctx, a: &WindowsArgs) -> Result<()> {
    let size = parse_pos(&a.window)?;
    let step = match &a.step {
        Some(s) => parse_pos(s)?,
        None => size,
    };
    if size == 0 || step == 0 {
        bail!("--window and --step must be at least 1");
    }
    let spec = Spec {
        size,
        step,
        full: a.full,
        circular: a.circular,
    };
    let mut out = ctx.out()?;
    if a.bed {
        ctx.each_path(&a.input.files, |_, path| {
            report::lengths(ctx, path, |id, _, len| {
                for (s, e) in spec.iter(len) {
                    out.put(id)?;
                    out.byte(b'\t')?;
                    out.num(s)?;
                    out.byte(b'\t')?;
                    out.num(e)?;
                    out.byte(b'\n')?;
                }
                Ok(())
            })
        })?;
        return Ok(out.finish()?);
    }
    // buffers go back for reuse, so big outputs don't fault in fresh pages
    let (texts, seqs) = (Pool::default(), Pool::default());
    ctx.each_input(&a.input.files, |_, _, r| {
        let mut w = Width::new(&a.wrap, 80);
        let mut cur: Option<(Arc<Seq>, Iter)> = None;
        par::ordered(
            ctx.threads,
            || -> Result<Option<Job>> {
                let mut job: Job = Vec::new();
                let mut bases = 0u64;
                while bases < BUDGET {
                    if cur.is_none() {
                        let Some(rec) = r.next()? else { break };
                        let width = w.for_raw(rec.seq);
                        let mut seq = seqs.get();
                        rec.clean_seq(&mut seq);
                        let it = spec.iter(seq.len() as u64);
                        let s = Seq {
                            id: rec.id().to_vec(),
                            seq,
                            qual: rec.qual.map(<[u8]>::to_vec),
                            width,
                        };
                        cur = Some((Arc::new(s), it));
                    }
                    let (s, it) = cur.as_mut().unwrap();
                    let mut wins = Vec::new();
                    let mut finished = false;
                    while bases < BUDGET {
                        let Some((a, b)) = it.next() else {
                            finished = true;
                            break;
                        };
                        bases += b - a + 64;
                        wins.push((a, b));
                    }
                    if !wins.is_empty() {
                        job.push((s.clone(), wins));
                    }
                    if finished {
                        cur = None;
                    }
                }
                Ok((!job.is_empty()).then_some(job))
            },
            || (),
            |_, job| {
                let mut text = texts.get();
                format(&job, &mut text);
                (text, job)
            },
            |(text, job)| {
                out.put(&text)?;
                texts.put(text);
                for (s, _) in job {
                    if let Some(s) = Arc::into_inner(s) {
                        seqs.put(s.seq);
                    }
                }
                Ok(())
            },
        )
    })?;
    Ok(out.finish()?)
}

/// Appends the FASTA (or FASTQ) text of a job's windows to `text`.
fn format(job: &Job, text: &mut Vec<u8>) {
    let (mut piece, mut qp, mut head) = (Vec::new(), Vec::new(), Vec::new());
    let mut num = itoa::Buffer::new();
    for (s, wins) in job {
        let len = s.seq.len() as u64;
        for &(a, b) in wins {
            head.clear();
            head.extend_from_slice(&s.id);
            head.push(b':');
            head.extend_from_slice(num.format(a + 1).as_bytes());
            head.push(b'-');
            head.extend_from_slice(num.format(if b > len { b - len } else { b }).as_bytes());
            let bases: &[u8] = if b <= len {
                &s.seq[a as usize..b as usize]
            } else {
                piece.clear();
                cut(&s.seq, a, b, &mut piece);
                &piece
            };
            match &s.qual {
                Some(q) => {
                    qp.clear();
                    cut(q, a, b, &mut qp);
                    text.push(b'@');
                    text.extend_from_slice(&head);
                    text.push(b'\n');
                    text.extend_from_slice(bases);
                    text.extend_from_slice(b"\n+\n");
                    text.extend_from_slice(&qp);
                    text.push(b'\n');
                }
                None => pieces::fasta_into(text, &head, bases, s.width),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wins(size: u64, step: u64, full: bool, circular: bool, len: u64) -> Vec<(u64, u64)> {
        Spec {
            size,
            step,
            full,
            circular,
        }
        .iter(len)
        .collect()
    }

    #[test]
    fn window_positions() {
        // no overlap; the last is shorter
        assert_eq!(wins(4, 4, false, false, 10), [(0, 4), (4, 8), (8, 10)]);
        assert_eq!(wins(4, 4, true, false, 10), [(0, 4), (4, 8)]);
        assert_eq!(wins(5, 5, false, false, 10), [(0, 5), (5, 10)]);
        // overlapping: stop at the first window that reaches the end
        assert_eq!(
            wins(4, 2, false, false, 9),
            [(0, 4), (2, 6), (4, 8), (6, 9)]
        );
        assert_eq!(wins(4, 2, true, false, 9), [(0, 4), (2, 6), (4, 8)]);
        assert_eq!(wins(4, 2, false, false, 8), [(0, 4), (2, 6), (4, 8)]);
        // gaps between windows
        assert_eq!(wins(2, 5, false, false, 11), [(0, 2), (5, 7), (10, 11)]);
        // short sequences: one window, unless --full
        assert_eq!(wins(20, 5, false, false, 10), [(0, 10)]);
        assert!(wins(20, 5, true, false, 10).is_empty());
        assert_eq!(wins(10, 5, true, false, 10), [(0, 10)]);
        assert!(wins(4, 4, false, false, 0).is_empty());
        // circular: every window full size, running across the origin
        assert_eq!(
            wins(4, 3, false, true, 10),
            [(0, 4), (3, 7), (6, 10), (9, 13)]
        );
        assert_eq!(wins(20, 5, false, true, 10), [(0, 10)]);
    }

    #[test]
    fn windows_text() {
        let s = Arc::new(Seq {
            id: b"c".to_vec(),
            seq: b"ACGTACGTAA".to_vec(),
            qual: None,
            width: 0,
        });
        let mut t = Vec::new();
        format(&vec![(s, vec![(0, 4), (8, 12)])], &mut t);
        assert_eq!(t, b">c:1-4\nACGT\n>c:9-2\nAAAC\n");
        let q = Arc::new(Seq {
            id: b"r".to_vec(),
            seq: b"ACGT".to_vec(),
            qual: Some(b"ABCD".to_vec()),
            width: 0,
        });
        t.clear();
        format(&vec![(q, vec![(1, 3)])], &mut t);
        assert_eq!(t, b"@r:2-3\nCG\n+\nBC\n");
    }
}
