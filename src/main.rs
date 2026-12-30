use clap::{CommandFactory, FromArgMatches, Parser, Subcommand};
use mmft::cmd;
use mmio::log::{self, Level};
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

const ABOUT: &str = "mmft: a minimal, fast FASTA toolkit.

Every command reads FASTA (or 4-line FASTQ, or GenBank/EMBL) from files or stdin,
plain, gzip, BGZF or zstd (detected from the bytes, not the name). gzip and BGZF
are decompressed on several threads. FASTQ in gives FASTQ out from record commands. Commands that only need names or lengths use a fresh .fai index if one
exists, and `extract` seeks through .fai/.gzi indexes instead of reading the
whole file. Tables are tab-separated; coordinates in regions are 1-based
inclusive, and BED output is 0-based half-open.

stderr is the run log: a start line, reports and warnings, a progress line while
input files are read (percent and time left; on a terminal only when the output
goes elsewhere), then a summary with wall time, CPU time and peak memory. --quiet
(or MM_LOG=quiet) leaves only warnings and errors; MM_PROGRESS=never drops the
progress line.";

const EXAMPLES: &str = "\
Examples:
  mmft stats genome.fa.gz                       assembly stats (N50, contig N50, gaps, GC...)
  mmft len genome.fa.gz | sort -k2,2nr | head   longest sequences
  mmft extract genome.fa.gz chr1:1-1000 chrM    regions (fast with .fai/.gzi)
  mmft extract -b genes.bed genome.fa           BED regions; strand '-' rows reverse-complemented
  mmft grep -p chr1,chr2 genome.fa              records by ID (-f ids.txt, -r REGEX, -v)
  mmft seq -m 1000 -i -w 0 asm.fa               length >= 1000, ID only, unwrapped
  mmft trim -q 20 -m 50 reads.fq.gz             trim 3' ends below Q20, keep reads >= 50 bp
  mmft seq --pairs -Q 25 pairs.fq.gz            interleaved pairs whose mates both have mean Q >= 25
  mmft wrap -w 60 asm.fa / mmft flatten asm.fa  multi-line / one-line FASTA
  mmft gaps asm.fa > gaps.bed                   N runs as BED
  mmft locate -p GAATTC genome.fa               motif hits (IUPAC ok, both strands) as BED
  mmft windows -W 100k -s 50k asm.fa            100 kb windows every 50 kb (--bed for BED)
  mmft contigs asm.fa > contigs.fa              split scaffolds at N runs (seqtk cutN)
  mmft agp asm.fa > asm.agp                     AGP of scaffolds (-b builds them, -c checks)
  mmft dust genome.fa > dust.bed                low-complexity regions (sdust), or -m to mask
  mmft mask -b rep.bed --hard genome.fa         hard-mask BED regions (default: soft, lowercase)
  mmft translate -T 5 mito_cds.fa               translate with genetic code 5
  mmft orfs -s -m 300 genome.fa > orfs.faa      ATG-to-stop ORFs of >= 300 nt as proteins (getorf)
  mmft hextable cds.fa > sp.hex                 coding hexamer table from CDS (Durbin's hextable)
  mmft hexamer sp.hex genome.fa > coding.gff3   likely coding segments, six frames (hexamer)
  mmft faidx genome.fa.gz                       build .fai (+ .gzi) like samtools
  mmft sort -o sorted.fa.gz asm.fa              longest first, written as BGZF
  mmft extract --ends 20k asm.fa.gz             first and last 20 kb of every sequence
  mmft rotate -m ATGACC -b mito.fa              circular sequences start at a motif
  mmft features -p -g rbcL refs/*.gb            proteins of a gene from GenBank files

Run `mmft <command> -h` for a command's options.";

#[derive(Parser)]
#[command(
    name = "mmft",
    version,
    about = "mmft: a minimal, fast FASTA toolkit",
    long_about = ABOUT,
    after_help = EXAMPLES,
    propagate_version = true,
    arg_required_else_help = true,
    max_term_width = 100
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,

    /// Threads for scanning, transforming and BGZF [default: $LSB_DJOB_NUMPROC, else min(8, cores)]
    #[arg(short = 'j', long, global = true, value_name = "N")]
    threads: Option<usize>,

    /// Write output to FILE instead of stdout; a .gz/.bgz name writes BGZF (indexable)
    #[arg(short = 'o', long, global = true, value_name = "FILE")]
    output: Option<PathBuf>,

    /// Ignore .fai/.gzi indexes even when present and fresh
    #[arg(long, global = true)]
    no_index: bool,

    /// More on stderr: details, or with --verbose --verbose debug lines too [default: $MM_LOG, else normal]
    #[arg(long, global = true, action = clap::ArgAction::Count)]
    verbose: u8,

    /// Only warnings and errors on stderr: no start line, steps or summary
    #[arg(long, global = true, conflicts_with = "verbose")]
    quiet: bool,

    /// Also write the run log, with clock times and at the debug level, to FILE
    #[arg(long = "log", global = true, value_name = "FILE")]
    log: Option<PathBuf>,
}

#[derive(Subcommand)]
enum Cmd {
    /// Sequence lengths: ID, length (per record)
    #[command(visible_alias = "lengths")]
    Len(cmd::report::LenArgs),
    /// Sequence IDs, or full headers with -f
    Names(cmd::report::NamesArgs),
    /// Record count and total bases per file
    #[command(visible_alias = "count")]
    Num(cmd::report::NumArgs),
    /// N50 per file
    N50(cmd::report::NumArgs),
    /// Assembly statistics per file: N50/L50/N90, auN, contig N50, gaps, GC%, N%, soft-masked %
    Stats(cmd::report::StatsArgs),
    /// GC fraction per record (G+C over A+C+G+T; N excluded)
    Gc(cmd::report::PerRecordArgs),
    /// Base composition per record: A C G T N other, GC%, soft-masked %
    Comp(cmd::report::PerRecordArgs),
    /// N runs (assembly gaps) as BED: ID, start, end, length
    Gaps(cmd::report::GapsArgs),
    /// Find motif occurrences (exact or IUPAC, both strands) as BED
    Locate(cmd::motif::LocateArgs),
    /// Fixed-size windows along every sequence (sliding, overlapping or not), or as BED
    #[command(visible_alias = "sliding")]
    Windows(cmd::windows::WindowsArgs),
    /// Split sequences into contigs at runs of Ns (seqtk cutN), as sequences or BED
    #[command(visible_aliases = ["cutn", "cutN"])]
    Contigs(cmd::windows::ContigsArgs),
    /// AGP 2.1 of a scaffolded FASTA (contigs between gaps); -b builds scaffolds, -c checks
    Agp(cmd::agp::AgpArgs),
    /// Low-complexity regions (symmetric DUST, as sdust/dustmasker) as BED, or masked (-m)
    Dust(cmd::mask::DustArgs),
    /// Mask regions (BED) or soft-masked bases: soft (lowercase) or hard (N); -v the rest
    Mask(cmd::mask::MaskArgs),
    /// Extract regions: NAME, NAME:START-END, BED, region file; random access via .fai/.gzi
    #[command(visible_alias = "subseq")]
    Extract(cmd::extract::ExtractArgs),
    /// Build a samtools-compatible .fai (+ .gzi for BGZF); with regions, extract them
    #[command(visible_alias = "index")]
    Faidx(cmd::extract::FaidxArgs),
    /// Select records by ID (-p, -f) and/or header regex (-r); -v inverts
    Grep(cmd::records::GrepArgs),
    /// Select records whose ID is listed in a file (same as grep -f)
    Filter(cmd::records::FilterArgs),
    /// Select records whose header matches a regex (same as grep -r)
    Regex(cmd::records::RegexArgs),
    /// Transform records: rewrap, case, reverse-complement, length filter, ID only, degap
    Seq(cmd::records::SeqArgs),
    /// Wrap sequences at a fixed line width (default 60 bases)
    Wrap(cmd::records::WrapArgs),
    /// Put every sequence on one line
    #[command(visible_alias = "unwrap")]
    Flatten(cmd::records::FlattenArgs),
    /// Reverse-complement every record (IUPAC aware)
    #[command(visible_aliases = ["revcomp", "rc"])]
    Reverse(cmd::records::WrapFiles),
    /// Translate DNA to protein (NCBI genetic codes, IUPAC aware, any frames)
    Translate(cmd::records::TranslateArgs),
    /// Six-frame translation (translate -f 6)
    #[command(hide = true)]
    Trans(cmd::records::TranslateArgs),
    /// Open reading frames on both strands (EMBOSS getorf): proteins, nucleotides or BED
    Orfs(cmd::orfs::OrfsArgs),
    /// Composition-normalised coding hexamer table from coding sequences (Durbin's hextable)
    Hextable(cmd::hexamer::HextableArgs),
    /// Likely coding segments in six frames, scored with a hexamer table, as GFF3 (hexamer)
    Hexamer(cmd::hexamer::HexamerArgs),
    /// First N records
    Head(cmd::records::HeadArgs),
    /// Trim reads: low-quality ends (BWA/cutadapt -q), fixed bases; drop short reads
    Trim(cmd::reads::TrimArgs),
    /// Interleave two files of mates (R1, R2) into one: R1, R2, R1, R2, ...
    Interleave(cmd::reads::InterleaveArgs),
    /// Split interleaved pairs into two files of mates (-1, -2)
    Deinterleave(cmd::reads::DeinterleaveArgs),
    /// Random sample of records: a number, a fraction, or a total size (seeded)
    Sample(cmd::reorder::SampleArgs),
    /// Sort records by length (longest first) or by name (natural order)
    Sort(cmd::reorder::SortArgs),
    /// Drop duplicate records, by sequence (default) or by ID
    Dedup(cmd::reorder::DedupArgs),
    /// Rename records: map file, prefix, or numbering
    Rename(cmd::records::RenameArgs),
    /// Concatenate all records into one sequence (optional N padding)
    Merge(cmd::reorder::MergeArgs),
    /// Split into files: N records each, P parts, or one file per record
    Split(cmd::reorder::SplitArgs),
    /// Rotate each circular sequence to its minimal rotation over both strands
    Min(cmd::records::WrapFiles),
    /// Rotate circular sequences to start at a position, a motif, or per-sequence starts
    Rotate(cmd::records::RotateArgs),
    /// Feature sequences or proteins from GenBank/EMBL (CDS, genes, tRNAs...), or a table
    #[command(visible_alias = "feat")]
    Features(cmd::features::FeaturesArgs),
    /// Telomeric repeat counts at each sequence end
    Telomere(cmd::motif::TelomereArgs),
    /// GC skew (G-C)/(G+C) in windows, with cumulative skew
    Skew(cmd::motif::SkewArgs),
}

fn main() {
    let matches = Cli::command().get_matches();
    let cli = Cli::from_arg_matches(&matches).unwrap_or_else(|e| e.exit());
    let threads = cli
        .threads
        .unwrap_or_else(mmft::util::default_threads)
        .max(1);
    // stderr: the start line now, the summary when `run` ends (mmio's run log)
    let (name, sub) = matches.subcommand().expect("clap requires a subcommand");
    let inputs = input_files(name, sub);
    let run = log::init(
        log::config!()
            .command(name)
            .level(Level::from_flags(cli.verbose, cli.quiet))
            .log_file(cli.log.as_deref())
            .threads(threads)
            .data_to_stdout(cli.output.is_none())
            .inputs(&inputs),
    )
    .unwrap_or_else(|e| {
        eprintln!("mmft: error: --log: {e}");
        std::process::exit(1)
    });
    // one progress line over the input files, fed as mmft reads them
    let reading = std::sync::Arc::new(ReadBar::new(&inputs));
    let rb = std::sync::Arc::clone(&reading);
    mmft::io::progress::set_default(move |p| rb.hook(p));
    let ctx = cmd::Ctx {
        threads,
        output: cli.output,
        no_index: cli.no_index,
    };
    use cmd::*;
    let res = match &cli.cmd {
        Cmd::Len(a) => report::len(&ctx, a),
        Cmd::Names(a) => report::names(&ctx, a),
        Cmd::Num(a) => report::num(&ctx, a),
        Cmd::N50(a) => report::n50(&ctx, a),
        Cmd::Stats(a) => report::stats(&ctx, a),
        Cmd::Gc(a) => report::gc(&ctx, a),
        Cmd::Comp(a) => report::comp(&ctx, a),
        Cmd::Gaps(a) => report::gaps(&ctx, a),
        Cmd::Locate(a) => motif::locate(&ctx, a),
        Cmd::Windows(a) => windows::windows(&ctx, a),
        Cmd::Contigs(a) => windows::contigs(&ctx, a),
        Cmd::Agp(a) => agp::agp(&ctx, a),
        Cmd::Dust(a) => mask::dust(&ctx, a),
        Cmd::Mask(a) => mask::mask(&ctx, a),
        Cmd::Extract(a) => extract::extract(&ctx, a),
        Cmd::Faidx(a) => extract::faidx(&ctx, a),
        Cmd::Grep(a) => records::grep(&ctx, a),
        Cmd::Filter(a) => records::filter(&ctx, a),
        Cmd::Regex(a) => records::regex(&ctx, a),
        Cmd::Seq(a) => records::seq(&ctx, a),
        Cmd::Wrap(a) => records::wrap(&ctx, &a.input, a.width),
        Cmd::Flatten(a) => records::wrap(&ctx, &a.input, 0),
        Cmd::Reverse(a) => records::reverse(&ctx, a),
        Cmd::Translate(a) => records::translate(&ctx, a, "1"),
        Cmd::Trans(a) => records::translate(&ctx, a, "6"),
        Cmd::Orfs(a) => orfs::orfs(&ctx, a),
        Cmd::Hextable(a) => hexamer::hextable(&ctx, a),
        Cmd::Hexamer(a) => hexamer::hexamer(&ctx, a),
        Cmd::Head(a) => records::head(&ctx, a),
        Cmd::Trim(a) => reads::trim(&ctx, a),
        Cmd::Interleave(a) => reads::interleave(&ctx, a),
        Cmd::Deinterleave(a) => reads::deinterleave(&ctx, a),
        Cmd::Sample(a) => reorder::sample(&ctx, a),
        Cmd::Sort(a) => reorder::sort(&ctx, a),
        Cmd::Dedup(a) => reorder::dedup(&ctx, a),
        Cmd::Rename(a) => records::rename(&ctx, a),
        Cmd::Merge(a) => reorder::merge(&ctx, a),
        Cmd::Split(a) => reorder::split(&ctx, a),
        Cmd::Min(a) => records::min(&ctx, a),
        Cmd::Rotate(a) => records::rotate(&ctx, a),
        Cmd::Features(a) => features::features(&ctx, a),
        Cmd::Telomere(a) => motif::telomere(&ctx, a),
        Cmd::Skew(a) => motif::skew(&ctx, a),
    };
    reading.finish();
    match res {
        Ok(()) => drop(run), // "mmft done in ..."
        // `mmft ... | head` closing the pipe early is not an error
        Err(e) if is_broken_pipe(&e) => run.exit(0),
        // "mmft failed after ...", then "mmft: error: ..."; exit status 1
        Err(e) => run.fail(e),
    }
}

/// The progress line of a run: over the command's input files, each counted
/// once however often it is opened (compressed bytes for compressed files).
/// It is made when one is first read, so a command that only reads through
/// an index shows none; with no file arguments it is for stdin, if read.
struct ReadBar {
    pending: Mutex<Vec<PathBuf>>,
    total: Option<u64>,
    bar: OnceLock<log::Progress>,
}

impl ReadBar {
    fn new(inputs: &[PathBuf]) -> Self {
        let mut pending = if inputs.is_empty() {
            vec![PathBuf::from("-")]
        } else {
            inputs.to_vec()
        };
        // a file named twice is read twice but counted once
        pending.sort();
        pending.dedup();
        // unknown if any is stdin
        let total = pending
            .iter()
            .map(|p| match p.as_os_str() == "-" {
                true => None,
                false => std::fs::metadata(p).ok().map(|m| m.len()),
            })
            .sum();
        ReadBar {
            pending: Mutex::new(pending),
            total,
            bar: OnceLock::new(),
        }
    }

    /// What to count `path`'s bytes with, the first time it is opened.
    fn hook(&self, path: &Path) -> Option<impl Fn(u64) + Send + Sync + 'static> {
        let mut pending = self.pending.lock().unwrap();
        let i = pending.iter().position(|p| p == path)?;
        pending.swap_remove(i);
        let bar = self
            .bar
            .get_or_init(|| log::progress("reading", self.total, log::Unit::Bytes))
            .clone();
        Some(move |n| bar.add(n))
    }

    fn finish(&self) {
        if let Some(bar) = self.bar.get() {
            bar.clone().finish();
        }
    }
}

fn is_broken_pipe(e: &anyhow::Error) -> bool {
    e.chain().any(|c| {
        c.downcast_ref::<std::io::Error>()
            .is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe)
    })
}

/// The command's input files, for the start line and the run log: those of
/// its positional arguments that name files, or `-` (stdin).
fn input_files(name: &str, sub: &clap::ArgMatches) -> Vec<PathBuf> {
    let cmd = Cli::command();
    let Some(c) = cmd.find_subcommand(name) else {
        return Vec::new();
    };
    c.get_positionals()
        .filter_map(|a| sub.try_get_raw(a.get_id().as_str()).ok().flatten())
        .flatten()
        .map(PathBuf::from)
        .filter(|p| p.as_os_str() == "-" || p.is_file())
        .collect()
}
