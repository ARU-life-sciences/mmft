//! Subcommands. Each module holds the clap arguments and the implementation.

pub mod agp;
pub mod extract;
pub mod features;
pub mod gff;
pub mod hexamer;
pub mod mask;
pub mod motif;
pub mod orfs;
pub mod pieces;
pub mod reads;
pub mod records;
pub mod reorder;
pub mod report;
pub mod windows;

use crate::io::fasta::Reader;
use crate::io::input::{self, Inputs};
use crate::io::output::Out;
use crate::seq;
use anyhow::{Context, Result};
use clap::Args;
use std::path::{Path, PathBuf};

/// Global options shared by every command.
pub struct Ctx {
    pub threads: usize,
    pub output: Option<PathBuf>,
    pub no_index: bool,
}

impl Ctx {
    pub fn out(&self) -> Result<Out> {
        Out::open(crate::util::dash(self.output.as_deref()), self.threads)
    }

    pub fn reader(&self, path: Option<&Path>) -> Result<Reader> {
        input::open_reader(crate::util::dash(path), self.threads)
    }

    /// Runs `f` once per input path (`None` = stdin) with its label.
    pub fn each_path<F>(&self, files: &[PathBuf], mut f: F) -> Result<()>
    where
        F: FnMut(&str, Option<&Path>) -> Result<()>,
    {
        let inputs = Inputs::new(files)?;
        for (label, path) in inputs.list() {
            f(&label, path.as_deref()).with_context(|| format!("reading {label}"))?;
        }
        Ok(())
    }

    /// Runs `f` once per input with its label (path, or `-` for stdin).
    pub fn each_input<F>(&self, files: &[PathBuf], mut f: F) -> Result<()>
    where
        F: FnMut(&str, Option<&Path>, &mut Reader) -> Result<()>,
    {
        let inputs = Inputs::new(files)?;
        for (label, path) in inputs.list() {
            let mut r = self.reader(path.as_deref())?;
            f(&label, path.as_deref(), &mut r).with_context(|| format!("reading {label}"))?;
        }
        Ok(())
    }
}

#[derive(Args, Clone, Debug)]
pub struct Files {
    /// FASTA/FASTQ (or GenBank/EMBL) file(s): plain, gzip or BGZF. None or '-' reads stdin
    #[arg(value_name = "FASTA")]
    pub files: Vec<PathBuf>,
}

#[derive(Args, Clone, Debug)]
pub struct Wrap {
    /// Bases per output line (0 = one line) [default: same as the input]; FASTQ is
    /// always one line
    #[arg(short = 'w', long, value_name = "N")]
    pub width: Option<usize>,
}

/// Writes a record as it was read: FASTQ (`qual` given) stays FASTQ; FASTA
/// keeps its lines unless a width was given (`-w`).
pub fn write_record(
    out: &mut Out,
    head: &[u8],
    raw: &[u8],
    qual: Option<&[u8]>,
    w: &Width,
    buf: &mut Vec<u8>,
) -> std::io::Result<()> {
    if let Some(q) = qual {
        out.fastq(head, raw, q)
    } else if w.is_fixed() {
        buf.clear();
        seq::strip_non_bases(raw, buf);
        out.fasta(head, buf, w.get())
    } else {
        out.fasta_raw(head, raw)
    }
}

/// Line width of a raw multi-line sequence (bases on its first line), or 0
/// if it is on a single line.
pub fn detect_width(raw: &[u8]) -> usize {
    match memchr::memchr(b'\n', raw) {
        Some(i) if i + 1 < raw.len() && raw[i + 1..].iter().any(|&b| seq::is_base(b)) => {
            i - seq::count_non_bases(&raw[..i])
        }
        _ => 0,
    }
}

/// Tracks the line width to use for output: the user's `-w`, else the first
/// multi-line record's width seen in the input, else `fallback`.
pub struct Width {
    fixed: Option<usize>,
    seen: Option<usize>,
    fallback: usize,
}

impl Width {
    pub fn new(w: &Wrap, fallback: usize) -> Self {
        Width {
            fixed: w.width,
            seen: None,
            fallback,
        }
    }

    /// Width for a record whose raw sequence is `raw`.
    pub fn for_raw(&mut self, raw: &[u8]) -> usize {
        if let Some(w) = self.fixed {
            return w;
        }
        let d = detect_width(raw);
        if d > 0 {
            self.seen = Some(d);
            return d;
        }
        // single-line record: keep single-line output unless it's longer than
        // a known width from earlier records
        match self.seen {
            Some(w) if raw.len() > w => w,
            _ => 0,
        }
    }

    pub fn get(&self) -> usize {
        self.fixed.or(self.seen).unwrap_or(self.fallback)
    }

    pub fn is_fixed(&self) -> bool {
        self.fixed.is_some()
    }
}
