//! A minimal, fast FASTA/FASTQ toolkit, and its readers as a library.
//!
//! Possibly the fastest fasta parser out there at the moment.
//!
//! The `mmft` command is built with the default `cli` feature. For the
//! library alone (without clap and regex), depend on it with
//! `default-features = false`:
//!
//! ```toml
//! [dependencies]
//! mmft = { version = "0.6", default-features = false }
//! ```
//!
//! Every reader takes FASTA, 4-line FASTQ or GenBank/EMBL (read as FASTA),
//! plain, gzip or BGZF, detected from the bytes rather than the name, from
//! a file or `-` for stdin. Errors are `anyhow` errors; malformed input is a
//! [`ParseError`] inside, with what is wrong and where.
//!
//! # Records in order
//!
//! [`open`] gives a [`Reader`]. Plain files are memory-mapped, and a
//! [`Record`] borrows its header and sequence from the mapping (or the
//! reader's buffer), so nothing is copied unless you ask. [`Record::seq`]
//! is the raw sequence with its line breaks; [`Record::seq_len`] counts the
//! bases and [`Record::bases`] gives them without line breaks (copying only
//! a multi-line sequence). FASTQ records have [`Record::qual`] too.
//!
//! ```
//! use mmft::Reader;
//!
//! let data = b">chr1 first\nACGT\nAC\n>chr2\nGG\n".to_vec();
//! let mut r = Reader::new(std::io::Cursor::new(data));
//! let mut gc = Vec::new();
//! while let Some(rec) = r.next()? {
//!     let n = rec.bases().iter().filter(|&&b| b == b'G' || b == b'C').count();
//!     gc.push((rec.id().to_vec(), n));
//! }
//! assert_eq!(gc, [(b"chr1".to_vec(), 3), (b"chr2".to_vec(), 2)]);
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! With a file: `let mut r = mmft::open("genome.fa.gz")?;`.
//! [`Reader::next_streaming`] hands out a record's sequence in pieces
//! instead, so a chromosome never has to fit in memory.
//!
//! # Whole-file summaries on every core
//!
//! [`scan`] calls a function for every record with its length and, if
//! [`Want`] asks, its base composition and runs of N. It cuts the input
//! into chunks at arbitrary bytes and summarises them on all threads (for
//! BGZF in the threads that inflate it), FASTA or FASTQ. This is what makes
//! `mmft stats` take 0.04 s on a 600 Mb genome.
//!
//! ```no_run
//! let want = mmft::Want { comp: true, runs: true, ..Default::default() };
//! mmft::scan(Some("genome.fa.gz".as_ref()), 8, want, |r| {
//!     let gaps = r.runs.len();
//!     let gc = r.comp.gc() as f64 / r.comp.acgt().max(1) as f64;
//!     println!("{}\t{}\t{gc:.4}\t{gaps}", String::from_utf8_lossy(mmft::id_of(r.head)), r.len);
//!     Ok(())
//! })?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # FASTQ records on every core
//!
//! [`fastq_map`] runs a function on every read on all threads, and hands
//! the results back to you in input order. Here, the IDs of reads of at
//! least 8 bases:
//!
//! ```
//! let fq = b"@r1\nACGT\n+\nIIII\n@r2\nACGTACGT\n+\nIIIIIIII\n".to_vec();
//! let mut r = mmft::Reader::new(std::io::Cursor::new(fq));
//! let mut long = Vec::new();
//! mmft::fastq_map(
//!     &mut r,
//!     8,
//!     |rec| (rec.seq.len() >= 8).then(|| mmft::id_of(rec.head).to_vec()), // in parallel
//!     |id| {
//!         long.extend(id); // in order, on this thread
//!         Ok(())
//!     },
//! )?;
//! assert_eq!(long, [b"r2".to_vec()]);
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! [`fastq_records`] is the full form: each worker keeps its own state
//! (scratch buffers, say), each 4 MiB chunk of reads fills one output
//! value instead of a value per read, and you can stop early. The same,
//! with no allocation per read:
//!
//! ```
//! let fq = b"@r1\nACGT\n+\nIIII\n@r2\nACGTACGT\n+\nIIIIIIII\n".to_vec();
//! let mut r = mmft::Reader::new(std::io::Cursor::new(fq));
//! let mut long = Vec::new();
//! mmft::fastq_records(
//!     &mut r,
//!     8,
//!     || (),                    // per-worker state
//!     Vec::new,                 // a chunk's output
//!     |_, out: &mut Vec<Vec<u8>>, rec: &mmft::FqRec| {
//!         if rec.seq.len() >= 8 {
//!             out.push(mmft::id_of(rec.head).to_vec());
//!         }
//!     },
//!     |ids| {
//!         long.extend(ids);
//!         Ok(true)              // false stops reading
//!     },
//! )?;
//! assert_eq!(long, [b"r2".to_vec()]);
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! A malformed read is an error from either: the same [`ParseError`]
//! the sequential reader gives.
//!
//! # Random access
//!
//! [`Indexed`] opens a FASTA with a fresh `.fai` (plus `.gzi` for BGZF;
//! [`io::fai::build`] makes them) and reads regions without reading the
//! rest. Each thread uses its own [`Fetcher`].
//!
//! ```no_run
//! let idx = mmft::Indexed::open("genome.fa.gz".as_ref())?.expect("no fresh index");
//! let chr1 = idx.entry(b"chr1").expect("no chr1");
//! let mut bases = Vec::new();
//! idx.fetcher()?.fetch(chr1, 1_000_000, 1_001_000, &mut bases)?; // 0-based, half-open
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # Writing
//!
//! [`Out`] writes FASTA, FASTQ and tables through a large buffer; a path
//! ending `.gz` or `.bgz` is written as BGZF on several threads, so it can
//! be indexed. Call [`Out::finish`] at the end (dropping an `Out` writes
//! what it holds too, but a BGZF file is then left without its end-of-file
//! marker, and errors go unreported).
//!
//! ```no_run
//! let mut out = mmft::Out::open(Some("out.fa.gz".as_ref()), 8)?;
//! out.fasta(b"chr1 renamed", b"ACGTACGT", 60)?;
//! out.finish()?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # Sequence kernels
//!
//! [`seq`] has the SIMD kernels the commands use: reverse complement
//! ([`seq::revcomp`], IUPAC aware), base composition ([`seq::composition`]),
//! newline stripping, and motif scans. [`translate`] has the NCBI genetic
//! codes, and [`Dust`] finds low-complexity regions as sdust does.
//!
//! ```
//! let mut s = b"ACGTNRY".to_vec();
//! mmft::seq::revcomp(&mut s);
//! assert_eq!(s, b"RYNACGT");
//! let mut low = Vec::new();
//! mmft::Dust::new(64, 20).run(&[b'A'; 80], &mut low);
//! assert_eq!(low, [(0, 80)]);
//! ```
//!
//! # Also here
//!
//! [`io::bgzf`] reads and writes BGZF on several threads, and reads it at
//! random through a `.gzi`; [`io::flat`] parses GenBank and EMBL entries
//! with their features and locations; [`io::input`] opens and sniffs
//! compressed input; [`qual`] summarises and trims FASTQ base qualities
//! (Q20/Q30, mean quality as seqkit computes it, cutadapt's trimming).
//!
//! Items hidden from these pages are the command's own plumbing; they may
//! change in any release.

#![warn(missing_docs)]

#[cfg(feature = "cli")]
#[doc(hidden)]
pub mod cmd;
pub mod dust;
pub mod io;
#[doc(hidden)]
pub mod par;
pub mod qual;
pub mod seq;
pub mod translate;
pub mod util;

pub use dust::Dust;
pub use io::fai::{Entry, Fetcher, Indexed};
pub use io::fasta::{desc_of, id_of, Format, ParseError, ParseErrorKind, Reader, Record};
pub use io::output::Out;
pub use io::scan::{fastq_map, fastq_records, records as scan, FqRec, RecInfo, Want};
pub use seq::Comp;

/// Opens a FASTA, FASTQ or GenBank/EMBL file (plain, gzip or BGZF; `-` for
/// stdin) to read its records in order. BGZF is inflated on
/// [`util::default_threads`] threads, at most
/// [`io::bgzf::MAX_READER_THREADS`] (8): one reader can't take the data
/// faster than about 4 inflate. [`open_with_threads`] sets the count.
///
/// A plain file is memory-mapped, so it must not be truncated or rewritten
/// while it is read (as with any tool that maps files).
///
/// ```no_run
/// let mut r = mmft::open("genome.fa.gz")?;
/// while let Some(rec) = r.next()? {
///     println!("{}\t{}", String::from_utf8_lossy(rec.id()), rec.seq_len());
/// }
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn open(path: impl AsRef<std::path::Path>) -> anyhow::Result<Reader> {
    open_with_threads(path, util::default_threads())
}

/// [`open`] with BGZF inflated on `threads` threads (at most
/// [`io::bgzf::MAX_READER_THREADS`]). Read-ahead is two jobs of about 2 MiB
/// per thread, so memory beyond the records themselves is about 6 MiB per
/// thread. Plain files are memory-mapped and gzip is inflated on one
/// thread, whatever `threads` is; `1` suits a program that already runs a
/// reader per core.
///
/// ```no_run
/// // one reader per file, side by side: a thread each is plenty
/// let mut r = mmft::open_with_threads("genome.fa.gz", 1)?;
/// let mut bases = 0;
/// while let Some(rec) = r.next()? {
///     bases += rec.seq_len();
/// }
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn open_with_threads(
    path: impl AsRef<std::path::Path>,
    threads: usize,
) -> anyhow::Result<Reader> {
    io::input::open_reader(Some(path.as_ref()), threads)
}

#[cfg(test)]
mod tests {
    /// The `mmft = { version = "X.Y" ... }` the README and these docs tell
    /// library users to write must be this release's (0.6.0 went out
    /// saying 0.5 on docs.rs).
    #[test]
    fn docs_name_this_version() {
        let want = format!(
            "mmft = {{ version = \"{}.{}\"",
            env!("CARGO_PKG_VERSION_MAJOR"),
            env!("CARGO_PKG_VERSION_MINOR")
        );
        for (name, text) in [
            ("README.md", include_str!("../README.md")),
            ("src/lib.rs", include_str!("lib.rs")),
        ] {
            let found: Vec<&str> = text
                .lines()
                .filter(|l| {
                    l.trim_start_matches("//!")
                        .trim()
                        .starts_with("mmft = { version = \"")
                })
                .collect();
            assert!(!found.is_empty(), "{name} has no dependency line");
            for l in found {
                assert!(
                    l.contains(&want),
                    "{name} says `{}`, not `{want}`",
                    l.trim()
                );
            }
        }
    }
}
