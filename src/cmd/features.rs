//! features: sequences (or proteins) of GenBank/EMBL features.

use super::Wrap;
use super::{Ctx, Files};
use crate::io::flat::{self, Feature};
use crate::io::input;
use crate::seq;
use crate::translate::Code;
use anyhow::Result;
use clap::Args;
use std::collections::HashMap;
use std::io::BufReader;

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

Examples:
  mmft features -g rbcL,matK *.gb                 CDS sequences of two genes
  mmft features -p -g clpP refs/*.gb > clpP.faa  their proteins
  mmft features -t tRNA,rRNA -l NC_000932.gb     list tRNA and rRNA features as a table
  mmft features -t all -l ref.gb.gz | cut -f3 | sort | uniq -c"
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
    #[command(flatten)]
    pub wrap: Wrap,
}

fn name_of(f: &Feature) -> String {
    ["gene", "locus_tag", "product", "label"]
        .iter()
        .find_map(|k| f.qual(k).filter(|v| !v.is_empty()))
        .unwrap_or(&f.kind)
        .chars()
        .map(|c| if c.is_whitespace() { '_' } else { c })
        .collect()
}

pub fn features(ctx: &Ctx, a: &FeaturesArgs) -> Result<()> {
    let all = a.types.iter().any(|t| t.eq_ignore_ascii_case("all"));
    let types: Vec<String> = a.types.iter().map(|t| t.to_ascii_lowercase()).collect();
    let genes: Vec<String> = a.gene.iter().map(|g| g.to_ascii_lowercase()).collect();
    let keep = |f: &Feature| {
        (all || types.contains(&f.kind.to_ascii_lowercase()))
            && (genes.is_empty()
                || ["gene", "locus_tag"].iter().any(|k| {
                    f.qual(k)
                        .is_some_and(|v| genes.contains(&v.to_ascii_lowercase()))
                }))
    };
    let width = a.wrap.width.unwrap_or(60);
    let mut out = ctx.out()?;
    if a.list {
        out.put(b"id\tname\ttype\tstart\tend\tstrand\tlength\tlocation\tproduct\n")?;
    }
    let mut codes: HashMap<u8, Code> = HashMap::new();
    let (mut skipped, mut written) = (0u64, 0u64);
    let mut dna = Vec::new();
    let mut prot = Vec::new();
    ctx.each_path(&a.input.files, |label, path| {
        let (src, _) = input::open(path, ctx.threads)?;
        flat::entries(BufReader::with_capacity(1 << 20, src), |e| {
            let acc = String::from_utf8_lossy(&e.id).into_owned();
            let mut seen: HashMap<String, usize> = HashMap::new();
            for f in e.features.iter().filter(|f| keep(f)) {
                let spans = match flat::location(&f.location) {
                    Ok(s) => s,
                    Err(err) => {
                        eprintln!("mmft features: {label}: {acc}: skipped {}: {err:#}", f.kind);
                        skipped += 1;
                        continue;
                    }
                };
                let len = e.seq.len() as u64;
                if !a.list && spans.iter().any(|s| s.end > len) {
                    let why = if e.seq.is_empty() {
                        "the entry has no sequence".to_string()
                    } else {
                        format!("it runs past the end ({len} bases)")
                    };
                    eprintln!(
                        "mmft features: {label}: {acc}: skipped {} {}: {why}",
                        f.kind, f.location
                    );
                    skipped += 1;
                    continue;
                }
                let name = name_of(f);
                let k = seen.entry(name.clone()).or_insert(0);
                *k += 1;
                let mut id = format!("{acc}_{name}");
                if *k > 1 {
                    id.push_str(&format!("_{k}"));
                }
                let product = f.qual("product").unwrap_or("");
                if a.list {
                    let start = spans.iter().map(|s| s.start).min().map_or(0, |s| s + 1);
                    let end = spans.iter().map(|s| s.end).max().unwrap_or(0);
                    let strand = match (
                        spans.iter().all(|s| !s.minus),
                        spans.iter().all(|s| s.minus),
                    ) {
                        _ if spans.is_empty() => ".",
                        (true, _) => "+",
                        (_, true) => "-",
                        _ => ".",
                    };
                    let bases: u64 = spans.iter().map(|s| s.end - s.start).sum();
                    use std::io::Write;
                    writeln!(
                        out,
                        "{id}\t{name}\t{}\t{start}\t{end}\t{strand}\t{bases}\t{}\t{product}",
                        f.kind, f.location
                    )?;
                    written += 1;
                    continue;
                }
                dna.clear();
                for s in &spans {
                    let at = dna.len();
                    dna.extend_from_slice(&e.seq[s.start as usize..s.end as usize]);
                    if s.minus {
                        seq::revcomp(&mut dna[at..]);
                    }
                }
                let mut head = format!("{id} {} {}", f.kind, f.location);
                if !product.is_empty() {
                    head.push(' ');
                    head.push_str(product);
                }
                let given = f.qual("translation").filter(|t| a.protein && !t.is_empty());
                if let Some(t) = given {
                    out.fasta(head.as_bytes(), t.as_bytes(), width)?;
                } else if a.protein || a.translate {
                    let table = match a.table {
                        Some(t) => t,
                        None => f
                            .qual("transl_table")
                            .and_then(|t| t.trim().parse().ok())
                            .unwrap_or(1),
                    };
                    let code = match codes.entry(table) {
                        std::collections::hash_map::Entry::Occupied(c) => c.into_mut(),
                        std::collections::hash_map::Entry::Vacant(v) => v.insert(Code::new(table)?),
                    };
                    let skip = f
                        .qual("codon_start")
                        .and_then(|c| c.trim().parse::<usize>().ok())
                        .map_or(0, |c| c.clamp(1, 3) - 1)
                        .min(dna.len());
                    prot.clear();
                    code.translate(&dna[skip..], &mut prot);
                    if prot.last() == Some(&b'*') {
                        prot.pop();
                    }
                    out.fasta(head.as_bytes(), &prot, width)?;
                } else {
                    out.fasta(head.as_bytes(), &dna, width)?;
                }
                written += 1;
            }
            Ok(())
        })
    })?;
    out.finish()?;
    if written == 0 {
        eprintln!("mmft features: no features matched");
    }
    if skipped > 0 {
        eprintln!("mmft features: {skipped} feature(s) skipped");
    }
    Ok(())
}
