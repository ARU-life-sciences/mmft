//! features: sequences (or proteins) of GenBank/EMBL features, or of GFF3
//! features cut from a genome; [`crate::features`] finds them, this writes
//! them and the warnings.

use super::gff;
use super::Wrap;
use super::{Ctx, Files};
use crate::features::{self, Got, Sel};
use crate::io::flat;
use crate::io::input;
use crate::translate::Code;
use anyhow::Result;
use clap::Args;
use std::collections::HashMap;
use std::io::{BufReader, Cursor, Read};
use std::path::PathBuf;

#[derive(Args, Debug)]
#[command(
    after_help = "Reads GenBank or EMBL (plain, gzip or BGZF). Each feature's sequence is \
cut out along its location: join() and order() pieces in order, complement() reverse-\
complemented, pieces across the origin of a circular genome included. Records are named \
ACCESSION_NAME (NAME from /gene, else /locus_tag, /product or the type; repeats get _2, \
_3, ...), described by type, location and product. Locations on other entries, and \
features past the end of the sequence, are skipped with a warning.

-p writes the /translation qualifier (or, without one, the translated sequence, honouring \
/codon_start and /transl_table); --translate always translates the sequence, so the two can \
be compared (RNA editing, frameshifts). The first codon is translated as it reads (GTG = V).

GFF3 (or GTF) input, recognised from its content, takes the sequences from the genome given \
with -G (plain, gzip or BGZF; with a fresh .fai/.gzi only the bases needed are read), or \
from the file's ##FASTA section. As gffread does: -t CDS (the default) joins each \
transcript's CDS lines along its strand, dropping the first piece's phase so the CDS starts \
on a codon (gffread -x); -p or --translate translate it (gffread -y; -T or a transl_table \
attribute sets the code, a final stop is dropped); -t exon gives every transcript spliced \
from its exons, or its CDS if it has no exons, with CDS=START-END in the description \
(gffread -w); a transcript type (-t mRNA, tRNA, ...) gives those transcripts the same way; \
genes and other types are their own span. Records are named by the transcript (or feature) \
ID; the description has the type, SEQ:START-END(STRAND), the gene ID and name, and a \
product or description. -g matches IDs (with or without prefixes such as gene: or rna-), \
Name, gene, gene_id or locus_tag of the record or its gene. Pieces on the minus strand are \
reverse-complemented; pieces on both strands (trans-splicing) are joined in file order. A \
piece may run past the end of a sequence marked Is_circular=true (across the origin).

Examples:
  mmft features -g rbcL,matK *.gb                 CDS sequences of two genes
  mmft features -p -g clpP refs/*.gb > clpP.faa  their proteins
  mmft features -t tRNA,rRNA -l NC_000932.gb     list tRNA and rRNA features as a table
  mmft features -t all -l ref.gb.gz | cut -f3 | sort | uniq -c
  mmft features -G genome.fa.gz ann.gff3 > cds.fa          spliced CDS (gffread -x)
  mmft features -G genome.fa.gz -p ann.gff3 > prot.faa     proteins (gffread -y)
  mmft features -G genome.fa.gz -t exon ann.gff3 > tx.fa   transcripts (gffread -w)
  mmft features -G genome.fa -t gene -g AT1G01010 ann.gff3  one gene's span"
)]
pub struct FeaturesArgs {
    #[command(flatten)]
    pub input: Files,
    /// Feature types to keep, comma-separated (CDS, gene, tRNA, rRNA, mRNA, ...); 'all' for every type
    #[arg(
        short = 't',
        long = "type",
        value_name = "TYPE",
        value_delimiter = ',',
        default_value = "CDS"
    )]
    pub types: Vec<String>,
    /// Keep features whose /gene or /locus_tag is one of these (comma-separated, any case)
    #[arg(short = 'g', long, value_name = "NAME", value_delimiter = ',')]
    pub gene: Vec<String>,
    /// Write proteins: the /translation qualifier, else the translated sequence
    #[arg(short = 'p', long)]
    pub protein: bool,
    /// Write proteins translated from the sequence, ignoring /translation
    #[arg(long, conflicts_with = "protein")]
    pub translate: bool,
    /// Genetic code for translating [default: the feature's /transl_table, else 1]
    #[arg(short = 'T', long, value_name = "ID")]
    pub table: Option<u8>,
    /// List the features as a table (ID, name, type, start, end, strand, length,
    /// location, product) instead of writing sequences
    #[arg(short = 'l', long)]
    pub list: bool,
    /// Genome FASTA for GFF3/GTF input (plain, gzip or BGZF)
    #[arg(short = 'G', long, value_name = "FASTA")]
    pub genome: Option<PathBuf>,
    #[command(flatten)]
    pub wrap: Wrap,
}

pub fn features(ctx: &Ctx, a: &FeaturesArgs) -> Result<()> {
    let sel = Sel::new(&a.types, &a.gene);
    let width = a.wrap.width.unwrap_or(60);
    let mut out = ctx.out()?;
    if a.list {
        out.put(b"id\tname\ttype\tstart\tend\tstrand\tlength\tlocation\tproduct\n")?;
    }
    let mut codes: HashMap<u8, Code> = HashMap::new();
    let (mut skipped, mut written) = (0u64, 0u64);
    let opts = gff::Opts {
        sel: &sel,
        protein: a.protein || a.translate,
        table: a.table,
        list: a.list,
        width,
        genome: a.genome.as_deref(),
    };
    ctx.each_path(&a.input.files, |label, path| {
        let (mut src, _) = input::open(crate::util::dash(path), ctx.threads)?;
        // enough of the start to tell GFF3/GTF from GenBank/EMBL
        let mut head = Vec::new();
        src.by_ref().take(1 << 16).read_to_end(&mut head)?;
        let is_gff = features::sniff(&head);
        let src = Cursor::new(head).chain(src);
        if is_gff {
            let (w, s) = gff::run(ctx, &opts, label, src, &mut out, &mut codes)?;
            written += w;
            skipped += s;
            return Ok(());
        }
        flat::entries(BufReader::with_capacity(1 << 20, src), |e| {
            features::entry_features(&e, &sel, !a.list, &mut |got| {
                let f = match got {
                    Got::Skipped(s) => {
                        mmio::log::warn!(
                            "{label}: {}: skipped {}: {}",
                            s.seq_id,
                            s.feature,
                            s.reason
                        );
                        skipped += 1;
                        return Ok(());
                    }
                    Got::Feature(f) => f,
                };
                written += 1;
                if a.list {
                    let start = f.spans.iter().map(|s| s.start).min().map_or(0, |s| s + 1);
                    let end = f.spans.iter().map(|s| s.end).max().unwrap_or(0);
                    let bases: u64 = f.spans.iter().map(|s| s.end - s.start).sum();
                    use std::io::Write;
                    writeln!(
                        out,
                        "{}\t{}\t{}\t{start}\t{end}\t{}\t{bases}\t{}\t{}",
                        f.id,
                        f.name,
                        f.kind,
                        f.strand(),
                        f.location,
                        f.product
                    )?;
                    return Ok(());
                }
                let head = format!("{} {}", f.id, f.description);
                match &f.translation {
                    Some(t) if a.protein => out.fasta(head.as_bytes(), t.as_bytes(), width)?,
                    _ if a.protein || a.translate => {
                        let table = a.table.unwrap_or(f.table);
                        let code = match codes.entry(table) {
                            std::collections::hash_map::Entry::Occupied(c) => c.into_mut(),
                            std::collections::hash_map::Entry::Vacant(v) => {
                                v.insert(Code::new(table)?)
                            }
                        };
                        out.fasta(head.as_bytes(), &f.translate(code), width)?;
                    }
                    _ => out.fasta(head.as_bytes(), &f.bases, width)?,
                }
                Ok(())
            })
        })
    })?;
    out.finish()?;
    if written == 0 {
        mmio::log::warn!("no features matched");
    }
    if skipped > 0 {
        mmio::log::warn!("{skipped} feature(s) skipped");
    }
    Ok(())
}
