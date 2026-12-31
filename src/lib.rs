//! A minimal, fast FASTA/FASTQ toolkit, and its readers as a library.
//!
//! The `mmft` command is built with the default `cli` feature. For the
//! library alone (without clap and regex), depend on it with
//! `default-features = false`; add `features = ["zstd"]` to read zstd
//! input too:
//!
//! ```toml
//! [dependencies]
//! mmft = { version = "0.10", default-features = false }
//! ```
//!
//! Every reader takes FASTA, 4-line FASTQ or GenBank/EMBL (read as FASTA),
//! plain, gzip, BGZF or zstd, detected from the bytes rather than the name,
//! from a file or `-` for stdin. Errors are `anyhow` errors; malformed
//! input is a [`ParseError`] inside, with what is wrong and where.
//!
//! Two conventions hold throughout. Every path argument takes anything
//! path-like (`"genome.fa"`, a `&Path`, a `PathBuf`), and `-` is stdin
//! (stdout for [`Out`]). Every `threads` argument takes 0 for
//! [`default_threads`] (the LSF allocation inside an LSF job, else the
//! cores, at most 8).
//!
//! # Records in order
//!
//! [`open`] gives a [`Reader`]. Plain files are memory-mapped, and a
//! [`Record`] borrows its header and sequence from the mapping (or the
//! reader's buffer), so nothing is copied unless you ask. [`Record::raw`]
//! is the sequence's bytes as they are in the file, line breaks and all,
//! so `rec.raw.len()` is not the length: [`Record::seq_len`] counts the
//! bases and [`Record::bases`] gives them (copying only a multi-line
//! sequence). FASTQ records have
//! [`Record::qual`] too.
//!
//! ```
//! use mmft::Reader;
//!
//! let data = b">chr1 first\nACGT\nAC\n>chr2\nGG\n".to_vec();
//! let mut r = Reader::new(std::io::Cursor::new(data));
//! let mut gc = Vec::new();
//! while let Some(rec) = r.next()? {
//!     let n = rec.bases().iter().filter(|&&b| b == b'G' || b == b'C').count();
//!     gc.push((rec.id().to_vec(), rec.seq_len(), n));
//! }
//! assert_eq!(gc, [(b"chr1".to_vec(), 6, 3), (b"chr2".to_vec(), 2, 2)]);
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
//! BGZF in the threads that inflate it), FASTA or FASTQ. `mmft stats` is
//! built on it: 0.04 s for a 600 Mb genome as plain FASTA, 0.14 s as BGZF
//! (page-cached, on 8 threads; the README has the details).
//!
//! ```no_run
//! let want = mmft::Want { comp: true, runs: true, ..Default::default() };
//! mmft::scan("genome.fa.gz", 0, want, |r| {
//!     let gaps = r.runs.len();
//!     let gc = r.comp.gc() as f64 / r.comp.acgt().max(1) as f64;
//!     println!("{}\t{}\t{gc:.4}\t{gaps}", String::from_utf8_lossy(r.id()), r.len);
//!     Ok(())
//! })?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # FASTQ records on every core
//!
//! [`fastq_map`] runs a function on every read on all threads, and hands
//! the results back to you in input order. Here, the IDs of reads of at
//! least 8 bases (a read's `seq` is one line, so its length is the read's):
//!
//! ```
//! let fq = b"@r1\nACGT\n+\nIIII\n@r2\nACGTACGT\n+\nIIIIIIII\n".to_vec();
//! let mut r = mmft::Reader::new(std::io::Cursor::new(fq));
//! let mut long = Vec::new();
//! mmft::fastq_map(
//!     &mut r,
//!     0,
//!     |rec| (rec.seq.len() >= 8).then(|| rec.id().to_vec()), // in parallel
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
//!     0,
//!     || (),                    // per-worker state
//!     Vec::new,                 // a chunk's output
//!     |_, out: &mut Vec<Vec<u8>>, rec: &mmft::FqRec| {
//!         if rec.seq.len() >= 8 {
//!             out.push(rec.id().to_vec());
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
//! the sequential reader gives. [`qual`] has the quality summaries
//! (`qual::mean` is the mean quality `mmft seq -Q` filters on).
//!
//! # FASTA records on every core
//!
//! A FASTA record can be a whole chromosome, so [`fasta_pieces`] hands
//! records to the workers in [`Piece`]s instead. The input is cut into
//! chunks of about 4 MiB at any byte, and each worker gets the pieces of
//! the records in its chunk; a short record comes whole, as one piece. A
//! record's first piece has its header, its last has `last` set, and the
//! pieces' raw bytes, joined, are the record's [`Record::raw`]. Here, each
//! record's G+C count, with the pieces' counts added up in order:
//!
//! ```no_run
//! let mut r = mmft::open("genome.fa.gz")?;
//! let mut gc: Vec<(Vec<u8>, usize)> = Vec::new();
//! mmft::fasta_pieces(
//!     &mut r,
//!     0,
//!     || (),    // per-worker state
//!     Vec::new, // a chunk's output: per piece, the ID if a record starts, and G+C
//!     |_, out: &mut Vec<(Option<Vec<u8>>, usize)>, p: &mmft::Piece| {
//!         let n = p.raw.iter().filter(|&&b| b == b'G' || b == b'C').count();
//!         out.push((p.id().map(<[u8]>::to_vec), n));
//!     },
//!     |out| {
//!         for (id, n) in out {
//!             match id {
//!                 Some(id) => gc.push((id, n)),            // a new record
//!                 None => gc.last_mut().unwrap().1 += n, // more of the last
//!             }
//!         }
//!         Ok(true)
//!     },
//! )?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # Random access
//!
//! [`Indexed`] opens a FASTA with a fresh `.fai` (plus `.gzi` for BGZF;
//! `mmft faidx` or [`io::fai::build`] makes them) and reads regions without
//! reading the rest. [`Indexed::require`] fails saying why when there's no
//! usable index; [`Indexed::open_or_build`] builds one in memory instead.
//! Each thread reads through its own [`Fetcher`], which appends to the
//! buffer it is given.
//!
//! ```no_run
//! let idx = mmft::Indexed::require("genome.fa.gz")?;
//! let mut f = idx.fetcher()?;
//! let mut bases = Vec::new();
//! f.fetch_region(&idx, "chr1:1,000,001-1,001,000", &mut bases)?; // as samtools writes it
//! bases.clear();
//! let chr1 = idx.entry(b"chr1").expect("no chr1");
//! f.fetch(chr1, 1_000_000, 1_001_000, &mut bases)?; // the same, 0-based and half-open
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # Writing
//!
//! [`Out`] writes FASTA, FASTQ and tables through a large buffer; a path
//! ending `.gz` or `.bgz` is written as BGZF on several threads, so it can
//! be indexed ([`Out::open_with_level`] sets the compression level). Call
//! [`Out::finish`] at the end (dropping an `Out` writes what it holds too,
//! but a BGZF file is then left without its end-of-file marker, and errors
//! go unreported). Here, every record reverse-complemented, at 60 bases a
//! line:
//!
//! ```no_run
//! let mut r = mmft::open("genome.fa.gz")?;
//! let mut out = mmft::Out::open("rc.fa.gz", 0)?;
//! while let Some(rec) = r.next()? {
//!     out.fasta(rec.head, &mmft::seq::revcomp_of(&rec.bases()), 60)?;
//! }
//! out.finish()?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # Features, ORFs and coding segments
//!
//! [`features`] gives the CDS (or other features) of a GenBank/EMBL file, or
//! of a genome with a GFF3/GTF annotation, spliced, as `mmft features` does:
//! each a [`features::Feature`] with its name, pieces, bases and protein.
//! Here, a hexamer table trained in-process on a genome's annotated coding
//! sequences, as `mmft features -G genome.fa annotation.gff3 | mmft
//! hextable` makes it:
//!
//! ```no_run
//! use mmft::features::{self, Options};
//! use mmft::hexamer::{Counts, Table};
//!
//! let opts = Options { genome: Some("genome.fa.gz".into()), ..Default::default() };
//! let cds = features::read("annotation.gff3.gz", &opts)?;
//! let mut counts = Counts::in_frame();
//! for f in &cds.features {
//!     counts.add(f.in_frame());
//! }
//! // stop codons of the standard code (NCBI 1) score -100, as hextable's
//! let (table, _stats) = Table::composition(&counts, Some(1))?;
//! println!("{} CDS, {} skipped", cds.features.len(), cds.skipped.len());
//! std::fs::write("species.hex", table.text())?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! [`orfs`] finds open reading frames as EMBOSS getorf does (`mmft orfs`),
//! and [`hexamer`] finds likely coding segments with a hexamer table (`mmft
//! hextable` and `mmft hexamer`, a port of Durbin's hexamer). Both take one
//! sequence at a time, give 0-based, half-open coordinates on the forward
//! strand, and can be shared by threads. Here, the ATG-to-stop ORFs of at
//! least 3 codons on the forward strand of a circular sequence, in the
//! bacterial and plastid code (NCBI 11, with its alternative starts):
//!
//! ```
//! use mmft::orfs::{Finder, Options};
//!
//! let fa = b">plasmid\nGGGTAACCCATGAAA\n".to_vec();
//! let mut r = mmft::Reader::new(std::io::Cursor::new(fa));
//! let opts = Options {
//!     start: true,
//!     min_len: 9,
//!     table: 11,
//!     circular: true,
//!     forward_only: true,
//!     ..Options::default()
//! };
//! let finder = Finder::new(opts)?;
//! let mut found = Vec::new();
//! while let Some(rec) = r.next()? {
//!     for orf in finder.find(&rec.bases()) {
//!         found.push((orf.start, orf.end, orf.reverse, orf.seq.into_owned()));
//!     }
//! }
//! // ATG AAA GGG across the origin: the end is past the length (15)
//! assert_eq!(found, [(9, 18, false, b"MKG".to_vec())]);
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! And the segments over 20 bits of a genome, with a table that `mmft
//! hextable` trained on the species' coding sequences:
//!
//! ```no_run
//! use mmft::hexamer::{Options, Scanner, Table};
//!
//! let scanner = Scanner::new(Table::read("worm.hex")?, Options::default())?;
//! let mut r = mmft::open("genome.fa.gz")?;
//! while let Some(rec) = r.next()? {
//!     for s in scanner.segments(&rec.bases()) {
//!         let strand = if s.reverse { '-' } else { '+' };
//!         println!("{}\t{}\t{}\t{strand}\t{:.1}", String::from_utf8_lossy(rec.id()), s.start, s.end, s.bits);
//!     }
//! }
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # Sequence kernels
//!
//! [`seq`] has the SIMD kernels the commands use: reverse complement
//! ([`seq::revcomp`], IUPAC aware), base composition ([`seq::composition`]),
//! removing line breaks and spaces ([`seq::strip_non_bases`]), and motif
//! scans. [`translate`] has the NCBI genetic codes, and [`Dust`] finds
//! low-complexity regions as sdust does.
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
//! random through a `.gzi` or by the virtual offsets of a tabix or CSI
//! index; [`io::flat`] parses GenBank and EMBL entries with their features
//! and locations; [`io::input`] opens and sniffs compressed input; [`qual`]
//! summarises and trims FASTQ base qualities (Q20/Q30, mean quality as
//! seqkit computes it, cutadapt's trimming).
//!
//! Items hidden from these pages are the command's own plumbing; they may
//! change in any release.

#![warn(missing_docs)]
// `as_chunks` (Rust 1.88) could replace the kernels' fixed-size
// `chunks_exact` loops; they are tuned and benchmarked as they are, so that
// waits for a measured change.
#![allow(clippy::chunks_exact_to_as_chunks)]

#[cfg(feature = "cli")]
#[doc(hidden)]
pub mod cmd;
pub mod dust;
pub mod features;
pub mod hexamer;
pub mod io;
pub mod orfs;
#[doc(hidden)]
pub mod par;
pub mod qual;
pub mod seq;
pub mod translate;
pub mod util;

pub use dust::Dust;
pub use io::fai::{Entry, Fetcher, Indexed};
pub use io::fasta::{desc_of, id_of, Format, ParseError, ParseErrorKind, Reader, Record};
pub use io::input::OpenOptions;
pub use io::output::{Out, Wrapping};
pub use io::pieces::{fasta_pieces, Piece};
pub use io::scan::{fastq_map, fastq_records, records as scan, FqRec, RecInfo, Want};
pub use seq::Comp;
pub use util::default_threads;

/// Opens a FASTA, FASTQ or GenBank/EMBL file (plain, gzip, BGZF or zstd;
/// `-` for stdin) to read its records in order. BGZF is inflated on
/// [`default_threads`] threads, at most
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

/// [`open`] with gzip and BGZF inflated on `threads` threads (0 for
/// [`default_threads`]). BGZF takes at most
/// [`io::bgzf::MAX_READER_THREADS`], reading ahead two jobs of about 2 MiB
/// per thread (about 6 MiB of memory per thread beyond the records). Plain
/// gzip takes at most 16, and needs more: about 150 MB at 8 threads, 225 MB
/// at 16. Plain files are memory-mapped, whatever `threads` is. `1` suits a
/// program that already runs a reader per core. [`OpenOptions`] also sets a
/// progress hook.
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
    io::input::open_reader(path.as_ref(), threads)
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
