//! Features and their sequences: CDS and other features cut out of
//! GenBank/EMBL entries, or out of a genome along a GFF3 or GTF annotation,
//! spliced, as `mmft features` finds them.
//!
//! [`read`] gives every [`Feature`] of a file that [`Options`] selects (by
//! default the CDS), in file order, and the features it had to skip, each
//! with the reason ([`Skipped`]); [`each`] hands the features to a function
//! one at a time instead. The format is recognised from the content:
//! GenBank/EMBL, or GFF3/GTF, whose sequences come from the genome in
//! [`Options::genome`] (or the annotation's `##FASTA` section).
//!
//! A feature's [`bases`](Feature::bases) are its pieces joined 5' to 3',
//! those on the minus strand reverse-complemented, as `mmft features`
//! writes them:
//!
//! - **GenBank/EMBL:** along the location: `join()` and `order()` pieces
//!   in order, `complement()` reverse-complemented, pieces across the
//!   origin of a circular genome included. [`Feature::frame`] says how many
//!   bases come before the first whole codon (`/codon_start` − 1), and
//!   [`Feature::in_frame`] leaves them out.
//! - **GFF3/GTF**, as gffread does: CDS lines are joined per transcript
//!   along its strand, with the first piece's phase dropped so the CDS
//!   starts on a codon (`gffread -x`); type `exon` gives every transcript
//!   spliced from its exons, or its CDS if it has no exons (`gffread -w`);
//!   another transcript type (`mRNA`, `tRNA`, ...) gives those transcripts
//!   the same way; genes and other types are their own span.
//!
//! [`Feature::protein`] gives the protein `mmft features -p` writes, and
//! [`Feature::translate`] translates the bases in any genetic code.
//!
//! ```
//! use mmft::features::{self, Options};
//!
//! // a 24 bp circular plastid: orfA runs across the origin, orfB is on the
//! // minus strand
//! let gb = "\
//! LOCUS       TEST1                     24 bp    DNA     circular PLN 01-JAN-2000
//! ACCESSION   TEST1
//! VERSION     TEST1.2
//! FEATURES             Location/Qualifiers
//!      CDS             join(22..24,1..6)
//!                      /gene=\"orfA\"
//!                      /translation=\"MMK\"
//!      CDS             complement(7..12)
//!                      /gene=\"orfB\"
//!      tRNA            13..15
//!                      /product=\"tRNA-Gly\"
//! ORIGIN
//!         1 aaatgaccca tgaaaaaaaa aatg
//! //
//! ";
//! # let dir = std::env::temp_dir().join(format!("mmft-doc-features-{}", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! let path = dir.join("plastid.gb");
//! std::fs::write(&path, gb)?;
//!
//! let cds = features::read(&path, &Options::default())?.features;
//! let got: Vec<(&str, &[u8])> = cds.iter().map(|f| (f.id.as_str(), &f.bases[..])).collect();
//! assert_eq!(got, [("TEST1.2_orfA", &b"ATGAAATGA"[..]), ("TEST1.2_orfB", &b"CATGGG"[..])]);
//! assert_eq!(cds[0].description, "CDS join(22..24,1..6)");
//! // the /translation qualifier, else the bases translated
//! assert_eq!((cds[0].protein()?, cds[1].protein()?), (b"MMK".to_vec(), b"HG".to_vec()));
//!
//! // any type, and a gene filter (by /gene or /locus_tag, any case)
//! let opts = Options { types: vec!["tRNA".into()], ..Default::default() };
//! let trna = &features::read(&path, &opts)?.features[0];
//! assert_eq!((trna.id.as_str(), trna.product.as_str()), ("TEST1.2_tRNA-Gly", "tRNA-Gly"));
//! let opts = Options { genes: vec!["ORFB".into()], ..Default::default() };
//! assert_eq!(features::read(&path, &opts)?.features.len(), 1);
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! GFF3 or GTF takes the genome as well. With a fresh `.fai` (and `.gzi`
//! for BGZF) only the bases needed are read; otherwise the genome is read
//! once, start to end.
//!
//! ```
//! use mmft::features::{self, Options};
//!
//! # let dir = std::env::temp_dir().join(format!("mmft-doc-features-gff-{}", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! let (genome, gff) = (dir.join("genome.fa"), dir.join("genes.gff3"));
//! // a CDS split by an intron, with a codon across it
//! std::fs::write(&genome, ">chr1\nCCATGAAAGTAAGTTTTAGTTTGGGTAACC\n")?;
//! std::fs::write(&gff, "##gff-version 3
//! chr1\t.\tgene\t1\t30\t.\t+\t.\tID=g1;Name=abc
//! chr1\t.\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1
//! chr1\t.\tCDS\t3\t8\t.\t+\t0\tParent=t1
//! chr1\t.\tCDS\t20\t28\t.\t+\t0\tParent=t1
//! ")?;
//! let opts = Options { genome: Some(genome), ..Default::default() };
//! let f = &features::read(&gff, &opts)?.features[0];
//! assert_eq!((f.id.as_str(), f.name.as_str(), &f.bases[..]), ("t1", "abc", &b"ATGAAATTTGGGTAA"[..]));
//! assert_eq!(f.description, "CDS chr1:3-28(+) gene=g1 name=abc");
//! assert_eq!(f.location, "join(3..8,20..28)");
//! assert_eq!(f.protein()?, b"MKFG");
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # Names and order
//!
//! A feature from GenBank/EMBL is named `ACCESSION_NAME`, NAME being its
//! `/gene`, else `/locus_tag`, `/product`, `/label` or its type, with
//! spaces as `_`; a name repeated within an entry gets `_2`, `_3`, ...
//! One from GFF3/GTF is named by its transcript (CDS, `exon`) or its own ID
//! (else its `Name`, else `SEQ:START-END`); a name repeated within the
//! file gets `_2`, `_3`, .... Features come in file order: GenBank/EMBL
//! entries in turn, each in the order of its feature table; GFF3/GTF by the
//! first line of each feature.
//!
//! # What is skipped
//!
//! GenBank/EMBL features whose location can't be read or lies on another
//! entry (`AB123.1:5..9`), features that run past the end of the sequence
//! (and every feature of an entry without one), GFF3/GTF features on a
//! sequence the genome doesn't have, pieces past the end of a sequence not
//! marked `Is_circular=true`, and GFF lines whose start is after their end
//! (NCBI writes some trans-spliced transcripts so). None of these stops
//! the reading; each is a [`Skipped`] in the result.

use crate::io::fai::Indexed;
use crate::io::flat::{self, Entry, Span};
use crate::io::input;
use crate::seq;
use crate::translate::Code;
use anyhow::{bail, Context, Result};
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{BufReader, Cursor, Read};
use std::path::{Path, PathBuf};

/// Which features [`read`] and [`each`] give, and where GFF3/GTF input
/// takes its sequences from.
///
/// The fields are public; start from [`Options::default`] (the CDS, with
/// their sequences) and change what you need:
///
/// ```
/// use mmft::features::Options;
///
/// let opts = Options {
///     types: vec!["tRNA".into(), "rRNA".into()],
///     genome: Some("genome.fa.gz".into()),
///     ..Default::default()
/// };
/// assert!(opts.sequences && opts.genes.is_empty());
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    /// Feature types to keep, in any case (`CDS`, `tRNA`, `rRNA`, `mRNA`,
    /// `exon`, `gene`, ...); empty, or `all` among them, keeps every type.
    /// Default `["CDS"]` (`mmft features -t`).
    pub types: Vec<String>,
    /// Keep only the features with one of these names, in any case; empty
    /// keeps them all (`-g`). GenBank/EMBL: the feature's `/gene` or
    /// `/locus_tag`. GFF3/GTF: the ID of the feature or its gene (with or
    /// without prefixes such as `gene:` or `rna-`), or the `Name`, `gene`,
    /// `gene_name`, `gene_id`, `locus_tag`, `protein_id` or
    /// `transcript_id` of the feature, its parent or its gene.
    pub genes: Vec<String>,
    /// The genome FASTA (plain, gzip, BGZF or zstd) that GFF3/GTF input
    /// takes its sequences from (`-G`). None: the annotation's `##FASTA`
    /// section. GenBank/EMBL input ignores it.
    pub genome: Option<PathBuf>,
    /// Cut out each feature's bases (default true). False leaves
    /// [`Feature::bases`] empty and needs no genome: the features are only
    /// listed (`-l`), and those past the end of a GenBank/EMBL sequence
    /// are kept.
    pub sequences: bool,
    /// Threads that decompress the input (0 = [`crate::default_threads`]).
    pub threads: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            types: vec!["CDS".into()],
            genes: Vec::new(),
            genome: None,
            sequences: true,
            threads: 0,
        }
    }
}

/// One feature: its names, where it lies, and its spliced sequence.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Feature {
    /// The name `mmft features` gives it (see the [module docs](self)):
    /// `TEST1.2_rbcL` (GenBank/EMBL), or a transcript or feature ID
    /// (GFF3/GTF).
    pub id: String,
    /// The type, as the file writes it: `CDS`, `tRNA`, `mRNA`, ...
    pub kind: String,
    /// The sequence it lies on: the entry's accession with its version
    /// (GenBank/EMBL), or the first column (GFF3/GTF).
    pub seq_id: String,
    /// Its gene's name. GenBank/EMBL: NAME in [`Feature::id`]. GFF3/GTF:
    /// the gene's `Name` (else `gene`, `gene_name`, else its ID), else the
    /// feature's `Name`, else [`Feature::id`].
    pub name: String,
    /// The `/product` qualifier (GFF3/GTF: the `product`, else
    /// `description`, of the feature, its parent or its gene); empty if
    /// none.
    pub product: String,
    /// The pieces, 5' to 3' along the feature: 0-based, half-open, on the
    /// forward strand, `minus` for those read reverse-complemented. A
    /// GenBank piece across the origin of a circular genome is two pieces;
    /// a GFF3 piece across it (on a sequence marked `Is_circular=true`)
    /// ends past the sequence's length.
    pub spans: Vec<Span>,
    /// The location in GenBank notation: as the entry writes it
    /// (GenBank/EMBL), or made from the pieces (GFF3/GTF:
    /// `join(3..8,20..28)`, `complement(join(1..4,12..16))`).
    pub location: String,
    /// The bases, uppercase as the input has them, 5' to 3' (see the
    /// [module docs](self)); empty when [`Options::sequences`] is false.
    pub bases: Vec<u8>,
    /// Bases at the start of [`Feature::bases`] before the first whole
    /// codon: `/codon_start` − 1, 0 to 2 (GenBank/EMBL); always 0 for
    /// GFF3/GTF, whose CDS phase is already left out of the bases.
    pub frame: usize,
    /// The genetic code to translate it with: `/transl_table` (GFF3/GTF:
    /// the `transl_table` attribute), else 1.
    pub table: u8,
    /// The `/translation` qualifier (GenBank/EMBL), if there is one.
    pub translation: Option<String>,
    /// The description `mmft features` writes after the ID in a FASTA
    /// header: type, location and product (GenBank/EMBL:
    /// `CDS join(22..24,1..6) ribosomal protein S12`), or type,
    /// `SEQ:START-END(STRAND)`, gene ID and name, where the CDS lies in a
    /// transcript (`CDS=START-END`, 1-based) and product (GFF3/GTF).
    pub description: String,
}

impl Feature {
    /// The strand: `+` or `-` when every piece is on it, else `.` (pieces
    /// on both strands, or none).
    pub fn strand(&self) -> char {
        if self.spans.is_empty() {
            '.'
        } else if self.spans.iter().all(|s| !s.minus) {
            '+'
        } else if self.spans.iter().all(|s| s.minus) {
            '-'
        } else {
            '.'
        }
    }

    /// The bases from the first whole codon: [`Feature::bases`] less its
    /// first [`Feature::frame`] bases.
    pub fn in_frame(&self) -> &[u8] {
        &self.bases[self.frame.min(self.bases.len())..]
    }

    /// The bases from the first whole codon ([`Feature::in_frame`])
    /// translated in `code`, less a final stop (`*`), as
    /// `mmft features --translate` writes them. The first codon is
    /// translated as it reads (GTG is V).
    ///
    /// ```
    /// use mmft::features::Feature;
    /// use mmft::translate::Code;
    ///
    /// let f = Feature {
    ///     id: "x".into(), kind: "CDS".into(), seq_id: "s".into(), name: "x".into(),
    ///     product: String::new(), spans: Vec::new(), location: "1..10".into(),
    ///     bases: b"CATGTGGTAA".to_vec(), frame: 1, table: 11, translation: None,
    ///     description: String::new(),
    /// };
    /// assert_eq!(f.translate(&Code::new(f.table)?), b"MW");
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn translate(&self, code: &Code) -> Vec<u8> {
        let mut p = Vec::with_capacity(self.bases.len() / 3);
        code.translate(self.in_frame(), &mut p);
        if p.last() == Some(&b'*') {
            p.pop();
        }
        p
    }

    /// The protein `mmft features -p` writes: [`Feature::translation`] if
    /// there is one, else [`Feature::translate`] in the code of
    /// [`Feature::table`]. That builds the code's 32 KB lookup table on
    /// each call; for many features, keep a [`Code`] per table and call
    /// [`Feature::translate`].
    ///
    /// # Errors
    ///
    /// When [`Feature::table`] is not an NCBI genetic code
    /// ([`crate::translate::TABLES`]).
    pub fn protein(&self) -> Result<Vec<u8>> {
        if let Some(t) = &self.translation {
            return Ok(t.as_bytes().to_vec());
        }
        Ok(self.translate(&Code::new(self.table)?))
    }
}

/// A feature that [`read`] or [`each`] left out, and why.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Skipped {
    /// The sequence: the entry's accession with its version, or the
    /// GFF3/GTF first column.
    pub seq_id: String,
    /// The feature: its type and location (GenBank/EMBL; the type alone
    /// when the location can't be read), its name (GFF3/GTF), or `line N`
    /// for a GFF line whose start is after its end.
    pub feature: String,
    /// Why, such as `it runs past the end (154478 bases)` or `not in the
    /// genome`.
    pub reason: String,
}

impl std::fmt::Display for Skipped {
    /// `SEQ: FEATURE: REASON`.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}: {}", self.seq_id, self.feature, self.reason)
    }
}

/// What [`read`] found in a file.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Features {
    /// The features, in file order (see the [module docs](self)).
    pub features: Vec<Feature>,
    /// The features left out, and why: GenBank/EMBL in file order, GFF3/GTF
    /// in annotation order after the lines whose start is after their end.
    pub skipped: Vec<Skipped>,
}

/// The features of a GenBank/EMBL or GFF3/GTF file (`-` for stdin; plain,
/// gzip, BGZF or zstd) that `opts` selects, with their sequences, as
/// `mmft features` writes them; see the [module docs](self).
///
/// Every feature is held in memory; [`each`] hands them out one at a time.
///
/// # Errors
///
/// When the file can't be opened or read, is malformed (a GFF line without
/// 9 tab-separated columns, a bad start, end or strand, a broken GenBank
/// entry), or is GFF3/GTF without [`Options::genome`] or a `##FASTA`
/// section when [`Options::sequences`] is true; when the genome can't be
/// read.
pub fn read(path: impl AsRef<Path>, opts: &Options) -> Result<Features> {
    let mut features = Vec::new();
    let skipped = each(path, opts, |f| {
        features.push(f);
        Ok(())
    })?;
    Ok(Features { features, skipped })
}

/// Calls `f` on each feature of a GenBank/EMBL or GFF3/GTF file that
/// `opts` selects, in file order, and returns the features left out; as
/// [`read`], without holding the features.
///
/// GenBank/EMBL is read an entry at a time. A GFF3/GTF annotation is read
/// whole; with a fresh index for the genome only the bases needed are read,
/// in annotation order, and otherwise the genome is read once and the
/// sequences are held until it ends.
///
/// ```no_run
/// use mmft::features::{self, Options};
///
/// // protein lengths of a genome's CDS
/// let opts = Options { genome: Some("genome.fa.gz".into()), ..Default::default() };
/// let skipped = features::each("annotation.gff3.gz", &opts, |f| {
///     println!("{}\t{}", f.id, f.in_frame().len() / 3);
///     Ok(())
/// })?;
/// for s in skipped {
///     eprintln!("skipped {s}");
/// }
/// # Ok::<(), anyhow::Error>(())
/// ```
///
/// # Errors
///
/// As [`read`], and the first error `f` returns.
pub fn each(
    path: impl AsRef<Path>,
    opts: &Options,
    mut f: impl FnMut(Feature) -> Result<()>,
) -> Result<Vec<Skipped>> {
    let path = path.as_ref();
    let label = path.display().to_string();
    let sel = Sel::new(&opts.types, &opts.genes);
    let (mut src, _) = input::open(path, opts.threads)?;
    // enough of the start to tell GFF3/GTF from GenBank/EMBL
    let mut head = Vec::new();
    src.by_ref()
        .take(1 << 16)
        .read_to_end(&mut head)
        .with_context(|| format!("reading {label}"))?;
    let is_gff = sniff(&head);
    let mut src = Cursor::new(head).chain(src);
    let mut skipped = Vec::new();
    if is_gff {
        let mut text = Vec::new();
        src.read_to_end(&mut text)
            .with_context(|| format!("reading {label}"))?;
        let g = Gff::parse(text, &label)?;
        gff_features(&g, &sel, opts, &label, &mut f, &mut skipped)?;
    } else {
        flat::entries(BufReader::with_capacity(1 << 20, src), |e| {
            entry_features(&e, &sel, opts.sequences, &mut |got| match got {
                Got::Feature(x) => f(x),
                Got::Skipped(s) => {
                    skipped.push(s);
                    Ok(())
                }
            })
        })?;
    }
    Ok(skipped)
}

/// The types and names a run keeps, lowercased.
pub(crate) struct Sel {
    /// every type
    pub(crate) all: bool,
    pub(crate) types: Vec<String>,
    pub(crate) genes: Vec<String>,
}

impl Sel {
    pub(crate) fn new(types: &[String], genes: &[String]) -> Sel {
        Sel {
            all: types.is_empty() || types.iter().any(|t| t.eq_ignore_ascii_case("all")),
            types: types.iter().map(|t| t.to_ascii_lowercase()).collect(),
            genes: genes.iter().map(|g| g.to_ascii_lowercase()).collect(),
        }
    }

    fn has(&self, t: &str) -> bool {
        self.types.iter().any(|x| x == t)
    }

    /// A GenBank/EMBL feature of a wanted type and gene.
    fn keeps(&self, f: &flat::Feature) -> bool {
        (self.all || self.has(&f.kind.to_ascii_lowercase()))
            && (self.genes.is_empty()
                || ["gene", "locus_tag"].iter().any(|k| {
                    f.qual(k)
                        .is_some_and(|v| self.genes.contains(&v.to_ascii_lowercase()))
                }))
    }
}

/// A feature found, or one left out.
pub(crate) enum Got {
    Feature(Feature),
    Skipped(Skipped),
}

/// NAME in a GenBank/EMBL feature's `ACCESSION_NAME`.
fn name_of(f: &flat::Feature) -> String {
    ["gene", "locus_tag", "product", "label"]
        .iter()
        .find_map(|k| f.qual(k).filter(|v| !v.is_empty()))
        .unwrap_or(&f.kind)
        .chars()
        .map(|c| if c.is_whitespace() { '_' } else { c })
        .collect()
}

/// The features of entry `e` that `sel` keeps, with their bases if
/// `sequences` (and then those past the end of the sequence are left out),
/// in the order of its feature table.
pub(crate) fn entry_features(
    e: &Entry,
    sel: &Sel,
    sequences: bool,
    each: &mut dyn FnMut(Got) -> Result<()>,
) -> Result<()> {
    let acc = String::from_utf8_lossy(&e.id).into_owned();
    let len = e.seq.len() as u64;
    let mut seen: HashMap<String, usize> = HashMap::new();
    for f in e.features.iter().filter(|f| sel.keeps(f)) {
        let spans = match flat::location(&f.location) {
            Ok(s) => s,
            Err(err) => {
                each(Got::Skipped(Skipped {
                    seq_id: acc.clone(),
                    feature: f.kind.clone(),
                    reason: format!("{err:#}"),
                }))?;
                continue;
            }
        };
        if sequences && spans.iter().any(|s| s.end > len) {
            let reason = if e.seq.is_empty() {
                "the entry has no sequence".to_string()
            } else {
                format!("it runs past the end ({len} bases)")
            };
            each(Got::Skipped(Skipped {
                seq_id: acc.clone(),
                feature: format!("{} {}", f.kind, f.location),
                reason,
            }))?;
            continue;
        }
        let name = name_of(f);
        let k = seen.entry(name.clone()).or_insert(0);
        *k += 1;
        let mut id = format!("{acc}_{name}");
        if *k > 1 {
            id.push_str(&format!("_{k}"));
        }
        let product = f.qual("product").unwrap_or("").to_string();
        let mut bases = Vec::new();
        if sequences {
            for s in &spans {
                let at = bases.len();
                bases.extend_from_slice(&e.seq[s.start as usize..s.end as usize]);
                if s.minus {
                    seq::revcomp(&mut bases[at..]);
                }
            }
        }
        let mut description = format!("{} {}", f.kind, f.location);
        if !product.is_empty() {
            description.push(' ');
            description.push_str(&product);
        }
        each(Got::Feature(Feature {
            id,
            kind: f.kind.clone(),
            seq_id: acc.clone(),
            name,
            product,
            spans,
            location: f.location.clone(),
            bases,
            frame: f
                .qual("codon_start")
                .and_then(|c| c.trim().parse::<usize>().ok())
                .map_or(0, |c| c.clamp(1, 3) - 1),
            table: f
                .qual("transl_table")
                .and_then(|t| t.trim().parse().ok())
                .unwrap_or(1),
            translation: f
                .qual("translation")
                .filter(|t| !t.is_empty())
                .map(str::to_string),
            description,
        }))?;
    }
    Ok(())
}

/// The GFF3/GTF features of `g` that `sel` keeps, as [`each`] gives them.
fn gff_features(
    g: &Gff,
    sel: &Sel,
    opts: &Options,
    label: &str,
    f: &mut dyn FnMut(Feature) -> Result<()>,
    skipped: &mut Vec<Skipped>,
) -> Result<()> {
    for (n, seq) in &g.backwards {
        skipped.push(Skipped {
            seq_id: seq.clone(),
            feature: format!("line {n}"),
            reason: "its start is after its end".into(),
        });
    }
    let recs = select(g, sel);
    let feature = |r: &Rec, bases: Vec<u8>| Feature {
        id: r.label.clone(),
        kind: g.kinds.str(r.kind).into_owned(),
        seq_id: g.seqs.str(r.seq).into_owned(),
        name: list_name(g, r),
        product: product(g, r),
        spans: r.segs.clone(),
        location: location(r),
        bases,
        frame: 0,
        table: table_of(g, r),
        translation: None,
        description: describe(g, r),
    };
    if !opts.sequences {
        for r in &recs {
            f(feature(r, Vec::new()))?;
        }
        return Ok(());
    }
    if opts.genome.is_none() && g.fasta.is_none() {
        bail!("{label}: GFF3/GTF input needs the genome (Options::genome) or a ##FASTA section");
    }
    let mut left = Vec::new();
    let skip = |r: &Rec, reason: String| Skipped {
        seq_id: g.seqs.str(r.seq).into_owned(),
        feature: r.label.clone(),
        reason,
    };
    fetch(
        g,
        &recs,
        opts.genome.as_deref(),
        opts.threads,
        true,
        &mut |i, cut| {
            let r = &recs[i];
            match cut {
                Cut::Bases(d) => f(feature(r, d.to_vec()))?,
                Cut::Past(why) => left.push((i, skip(r, why))),
                Cut::Missing => left.push((i, skip(r, "not in the genome".into()))),
            }
            Ok(())
        },
    )?;
    left.sort_by_key(|x| x.0);
    skipped.extend(left.into_iter().map(|x| x.1));
    Ok(())
}

// GFF3 and GTF, shared with the command

const NONE: u32 = u32::MAX;
const NO_PHASE: u8 = 3;

/// True if `head` (the start of a file) looks like GFF3 or GTF rather than
/// GenBank/EMBL: a `##gff-version` line, or a first feature line of 9
/// tab-separated columns with numeric start and end.
pub(crate) fn sniff(head: &[u8]) -> bool {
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
pub(crate) struct Names {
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

    pub(crate) fn str(&self, i: u32) -> Cow<'_, str> {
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
pub(crate) struct Gff {
    text: Vec<u8>,
    gtf: bool,
    lines: Vec<Line>,
    parents: Vec<u32>,
    pub(crate) ids: Names,
    pub(crate) seqs: Names,
    pub(crate) kinds: Names,
    /// sequences marked `Is_circular=true`
    circular: HashSet<u32>,
    /// where a `##FASTA` section starts in `text`
    pub(crate) fasta: Option<usize>,
    /// line numbers (and sequences) of features with start after end
    /// (left out)
    pub(crate) backwards: Vec<(usize, String)>,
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
    pub(crate) fn parse(text: Vec<u8>, label: &str) -> Result<Gff> {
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
                g.backwards
                    .push((n, String::from_utf8_lossy(f[0]).into_owned()));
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

/// One sequence to write.
pub(crate) struct Rec {
    pub(crate) label: String,
    pub(crate) kind: u32,
    pub(crate) seq: u32,
    /// pieces, 5' to 3'
    pub(crate) segs: Vec<Span>,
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
fn order(g: &Gff, lines: &[u32]) -> (Vec<Span>, bool, u32) {
    let segs: Vec<(Span, u32)> = lines
        .iter()
        .map(|&i| {
            let l = g.line(i);
            (
                Span {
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
fn tx_offset(segs: &[Span], g: u64) -> Option<u64> {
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
fn cds_in(tx: &[Span], cds: &[Span], trim: u64) -> Option<(u64, u64)> {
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

fn records(g: &Gff, sel: &Sel) -> Vec<Rec> {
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

pub(crate) fn product(g: &Gff, r: &Rec) -> String {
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

pub(crate) fn span(r: &Rec) -> (u64, u64, char) {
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
pub(crate) fn location(r: &Rec) -> String {
    let piece = |s: &Span| format!("{}..{}", s.start + 1, s.end);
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

/// The records `sel` keeps, repeated names given `_2`, `_3`, ...
pub(crate) fn select(g: &Gff, sel: &Sel) -> Vec<Rec> {
    let mut recs = records(g, sel);
    if !sel.genes.is_empty() {
        recs.retain(|r| names_of(g, r).iter().any(|n| sel.genes.contains(n)));
    }
    let mut seen: HashMap<String, usize> = HashMap::new();
    for r in &mut recs {
        let k = seen.entry(r.label.clone()).or_insert(0);
        *k += 1;
        if *k > 1 {
            r.label = format!("{}_{k}", r.label);
        }
    }
    recs
}

/// The FASTA description of `r` (after its name).
pub(crate) fn describe(g: &Gff, r: &Rec) -> String {
    let (start, end, strand) = span(r);
    let mut head = format!(
        "{} {}:{start}-{end}({strand})",
        g.kinds.str(r.kind),
        g.seqs.str(r.seq)
    );
    if r.gene != NONE && r.gene != r.key {
        head.push_str(&format!(" gene={}", g.ids.str(r.gene)));
        if let Some(n) = gene_name(g, r.gene) {
            if n != *g.ids.str(r.gene) {
                head.push_str(&format!(" name={n}"));
            }
        }
    }
    if let Some((a, b)) = r.cds {
        head.push_str(&format!(" CDS={a}-{b}"));
    }
    let p = product(g, r);
    if !p.is_empty() {
        head.push(' ');
        head.push_str(&p);
    }
    head
}

/// The name column of `-l`: the gene's name, else its ID, else the
/// record's `Name`, else its own name.
pub(crate) fn list_name(g: &Gff, r: &Rec) -> String {
    (r.gene != NONE)
        .then(|| gene_name(g, r.gene).unwrap_or_else(|| g.ids.str(r.gene).into_owned()))
        .or_else(|| {
            g.attr(r.main, "Name")
                .map(|v| String::from_utf8_lossy(&v).into_owned())
        })
        .unwrap_or_else(|| r.label.clone())
}

/// The record's `transl_table`, else 1.
pub(crate) fn table_of(g: &Gff, r: &Rec) -> u8 {
    g.attr(r.main, "transl_table")
        .and_then(|t| std::str::from_utf8(&t).ok()?.trim().parse().ok())
        .unwrap_or(1)
}

/// What [`fetch`] got for a record.
pub(crate) enum Cut<'a> {
    /// its bases, 5' to 3', phase trimmed
    Bases(&'a [u8]),
    /// a piece runs past the end of the sequence (why)
    Past(String),
    /// its sequence is not in the genome
    Missing,
}

/// Cuts out the sequence of each record from `genome` (else the
/// annotation's `##FASTA` section): through its index when `index` and the
/// index is fresh (only the bases needed, in annotation order), else in one
/// pass through the genome. Calls `each(i, Cut::Bases)` for record `i` in
/// annotation order, and `Cut::Past` or `Cut::Missing` as found.
pub(crate) fn fetch(
    g: &Gff,
    recs: &[Rec],
    genome: Option<&Path>,
    threads: usize,
    index: bool,
    each: &mut dyn FnMut(usize, Cut) -> Result<()>,
) -> Result<()> {
    let mut dna = Vec::new();
    let indexed = match genome {
        Some(p) if index => Indexed::open(p)?,
        _ => None,
    };
    if let Some(ix) = indexed {
        let mut f = ix.fetcher()?;
        for (i, r) in recs.iter().enumerate() {
            let name = &g.seqs.list[r.seq as usize];
            let Some(e) = ix.entry(name) else {
                each(i, Cut::Missing)?;
                continue;
            };
            let circ = g.circular.contains(&r.seq);
            let mut get = |a: u64, b: u64, out: &mut Vec<u8>| f.fetch(e, a, b, out);
            match cut(r, e.len, circ, &mut get, &mut dna)? {
                Ok(()) => each(i, Cut::Bases(&dna))?,
                Err(why) => each(i, Cut::Past(why))?,
            }
        }
        return Ok(());
    }
    // one pass through the genome (or the ##FASTA section), the sequences
    // held until it ends
    let mut on: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, r) in recs.iter().enumerate() {
        on.entry(r.seq).or_default().push(i);
    }
    let mut done: Vec<Option<Vec<u8>>> = (0..recs.len()).map(|_| None).collect();
    let mut seen_seq: HashSet<u32> = HashSet::new();
    let mut reader = match (genome, g.fasta) {
        (Some(p), _) => input::open_reader(p, threads)?,
        (None, Some(at)) => crate::io::fasta::Reader::new(Cursor::new(g.text[at..].to_vec())),
        (None, None) => bail!("no genome, and no ##FASTA section in the annotation"),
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
                Ok(()) => done[i] = Some(dna.clone()),
                Err(why) => each(i, Cut::Past(why))?,
            }
        }
    }
    for (i, r) in recs.iter().enumerate() {
        match &done[i] {
            Some(d) => each(i, Cut::Bases(d))?,
            None if !seen_seq.contains(&r.seq) => each(i, Cut::Missing)?,
            None => {}
        }
    }
    Ok(())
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

    fn sel(types: &[&str]) -> Sel {
        let t: Vec<String> = types.iter().map(|t| t.to_string()).collect();
        Sel::new(&t, &[])
    }

    /// Records of `types` with their sequences, cut from GENOME.
    fn cut_all(g: &Gff, types: &[&str]) -> Vec<(String, String)> {
        let recs = records(g, &sel(types));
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
        let recs = records(&g, &sel(&["exon"]));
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
        let recs = records(&g, &sel(&["cds"]));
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
            segs: vec![Span {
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
        let recs = records(&g, &sel(&["cds"]));
        let t1 = recs.iter().find(|r| r.label == "t1").unwrap();
        let n = names_of(&g, t1);
        assert!(n.contains(&"g1".to_string()) && n.contains(&"nac,1".to_string()));
    }

    #[test]
    fn genbank_features_and_skips_say_why() {
        let gb = b"LOCUS       X1                        12 bp    DNA     linear BCT 01-JAN-2000
ACCESSION   X1
VERSION     X1.1
FEATURES             Location/Qualifiers
     CDS             1..6
                     /gene=\"a\"
     CDS             AB123.1:5..9
     CDS             10..15
                     /gene=\"far\"
     CDS             complement(4..9)
                     /gene=\"a\"
                     /codon_start=2
                     /transl_table=11
ORIGIN
        1 atgcatgcat gc
//
";
        let run = |sequences: bool| {
            let mut got = Vec::new();
            let sel = Sel::new(&["cds".into()], &[]);
            flat::entries(&gb[..], |e| {
                entry_features(&e, &sel, sequences, &mut |x| {
                    got.push(match x {
                        Got::Feature(f) => format!(
                            "{} {} {} {}",
                            f.id,
                            String::from_utf8_lossy(f.in_frame()),
                            f.table,
                            f.strand()
                        ),
                        Got::Skipped(s) => format!("skipped {s}"),
                    });
                    Ok(())
                })
            })
            .unwrap();
            got
        };
        let got = run(true);
        assert_eq!(got.len(), 4, "{got:?}");
        assert_eq!(got[0], "X1.1_a ATGCAT 1 +");
        assert!(
            got[1].starts_with("skipped X1.1: CDS: bad location"),
            "{got:?}"
        );
        assert_eq!(
            got[2],
            "skipped X1.1: CDS 10..15: it runs past the end (12 bases)"
        );
        // a repeated name, /codon_start 2 and /transl_table 11
        assert_eq!(got[3], "X1.1_a_2 GCATG 11 -");
        // listed only: the feature past the end is kept, without bases
        let got = run(false);
        assert_eq!(got[2], "X1.1_far  1 +");
    }

    #[test]
    fn gff_features_and_skips_say_why() {
        let opts = Options {
            sequences: false,
            ..Default::default()
        };
        let sel = Sel::new(&opts.types, &opts.genes);
        let run = |g: &Gff, opts: &Options| {
            let (mut found, mut skipped) = (Vec::new(), Vec::new());
            gff_features(
                g,
                &sel,
                opts,
                "t.gff",
                &mut |f| {
                    found.push(f);
                    Ok(())
                },
                &mut skipped,
            )
            .map(|()| (found, skipped))
        };
        // listed without the genome
        let (found, skipped) = run(&parsed(), &opts).unwrap();
        let ids: Vec<&str> = found.iter().map(|f| f.id.as_str()).collect();
        assert_eq!(ids, ["t1", "t1b", "t2", "t3", "c4"]);
        let t1 = &found[0];
        assert_eq!(
            t1.spans,
            [
                Span {
                    start: 2,
                    end: 8,
                    minus: false
                },
                Span {
                    start: 19,
                    end: 28,
                    minus: false
                }
            ]
        );
        assert_eq!(
            (t1.name.as_str(), t1.location.as_str()),
            ("NAC,1", "join(3..8,20..28)")
        );
        assert_eq!(t1.description, "CDS chr1:3-28(+) gene=g1 name=NAC,1");
        assert!(found.iter().all(|f| f.bases.is_empty() && f.frame == 0));
        assert_eq!(skipped.len(), 1);
        assert_eq!(
            skipped[0].to_string(),
            "chr3: line 20: its start is after its end"
        );
        // sequences, but no genome
        let opts = Options::default();
        let err = run(&parsed(), &opts).unwrap_err();
        assert!(format!("{err}").contains("needs the genome"), "{err}");
        // a ##FASTA section without chr2
        let text = format!(
            "{GFF}##FASTA\n>{}\n{}\n>{}\n{}\n",
            GENOME[0].0, GENOME[0].1, GENOME[2].0, GENOME[2].1
        );
        let g = Gff::parse(text.into_bytes(), "t.gff").unwrap();
        let (found, skipped) = run(&g, &opts).unwrap();
        let got: Vec<(&str, &[u8])> = found
            .iter()
            .map(|f| (f.id.as_str(), &f.bases[..]))
            .collect();
        assert_eq!(
            got,
            [
                ("t1", &b"ATGAAATTTGGGTAA"[..]),
                ("t1b", &b"ATGAAA"[..]),
                ("c4", &b"ATGTAG"[..])
            ]
        );
        assert_eq!(found[0].protein().unwrap(), b"MKFG");
        let why: Vec<String> = skipped.iter().map(|s| s.to_string()).collect();
        assert_eq!(
            why,
            [
                "chr3: line 20: its start is after its end",
                "chr2: t2: not in the genome",
                "chr2: t3: not in the genome"
            ]
        );
    }
}
