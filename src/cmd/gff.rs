//! GFF3 (and GTF) input for `features`: spliced CDS, transcripts and
//! proteins cut out of a genome, as `gffread -x`, `-w` and `-y` write them.
//!
//! [`crate::features`] reads the annotation, makes the records and cuts out
//! their sequences (through the genome's `.fai`/`.gzi` when fresh, else in
//! one pass through the genome); this writes them and the warnings.

use super::Ctx;
use crate::features::{
    describe, fetch, list_name, location, product, select, span, table_of, Cut, Gff, Rec, Sel,
};
use crate::io::output::Out;
use crate::translate::Code;
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::io::{Read, Write};
use std::path::Path;

/// What `features` asked for, as far as GFF input is concerned.
pub(crate) struct Opts<'a> {
    /// the types and names to keep
    pub sel: &'a Sel,
    /// write proteins
    pub protein: bool,
    /// genetic code (`-T`)
    pub table: Option<u8>,
    /// list instead of sequences
    pub list: bool,
    /// line width for sequences
    pub width: usize,
    /// the genome (`-G`)
    pub genome: Option<&'a Path>,
}

/// Writes `features` output for one GFF3/GTF input; returns (written,
/// skipped).
pub(crate) fn run<R: Read>(
    ctx: &Ctx,
    o: &Opts,
    label: &str,
    mut src: R,
    out: &mut Out,
    codes: &mut HashMap<u8, Code>,
) -> Result<(u64, u64)> {
    let mut text = Vec::new();
    src.read_to_end(&mut text)
        .with_context(|| format!("reading {label}"))?;
    let g = Gff::parse(text, label)?;
    if let Some((first, _)) = g.backwards.first() {
        mmio::log::warn!(
            "{label}: left out {} line(s) whose start is after their end (first: line {first})",
            g.backwards.len()
        );
    }
    let recs = select(&g, o.sel);
    let mut written = 0u64;
    if o.list {
        for r in &recs {
            let (start, end, strand) = span(r);
            let bases: u64 = r.segs.iter().map(|s| s.end - s.start).sum();
            writeln!(
                out,
                "{}\t{}\t{}\t{start}\t{end}\t{strand}\t{bases}\t{}:{}\t{}",
                r.label,
                list_name(&g, r),
                g.kinds.str(r.kind),
                g.seqs.str(r.seq),
                location(r),
                product(&g, r)
            )?;
            written += 1;
        }
        return Ok((written, 0));
    }
    if o.genome.is_none() && g.fasta.is_none() {
        bail!(
            "{label}: GFF input needs the genome: give it with -G FASTA (or add a ##FASTA section)"
        );
    }

    let mut skipped = 0u64;
    let mut prot = Vec::new();
    // header and sequence of record `r`, from its bases in `dna`
    let mut emit = |r: &Rec, dna: &[u8], w: &mut Vec<u8>| -> Result<()> {
        let head = format!("{} {}", r.label, describe(&g, r));
        if o.protein {
            let table = o.table.unwrap_or_else(|| table_of(&g, r));
            let code = match codes.entry(table) {
                std::collections::hash_map::Entry::Occupied(c) => c.into_mut(),
                std::collections::hash_map::Entry::Vacant(v) => v.insert(Code::new(table)?),
            };
            prot.clear();
            code.translate(dna, &mut prot);
            if prot.last() == Some(&b'*') {
                prot.pop();
            }
            fasta_into(w, head.as_bytes(), &prot, o.width);
        } else {
            fasta_into(w, head.as_bytes(), dna, o.width);
        }
        Ok(())
    };
    let mut gone: HashMap<u32, u64> = HashMap::new();
    let mut past: Vec<String> = Vec::new();
    let mut buf = Vec::new();
    fetch(
        &g,
        &recs,
        o.genome,
        ctx.threads,
        !ctx.no_index,
        &mut |i, cut| {
            let r = &recs[i];
            match cut {
                Cut::Bases(dna) => {
                    buf.clear();
                    emit(r, dna, &mut buf)?;
                    out.put(&buf)?;
                    written += 1;
                }
                Cut::Past(why) => past.push(format!("{}: {why}", r.label)),
                Cut::Missing => *gone.entry(r.seq).or_insert(0) += 1,
            }
            Ok(())
        },
    )?;
    let mut gone: Vec<(u32, u64)> = gone.into_iter().collect();
    gone.sort();
    for (s, n) in gone {
        mmio::log::warn!(
            "{label}: skipped {n} feature(s) on {}: not in the genome",
            g.seqs.str(s)
        );
        skipped += n;
    }
    for p in past.iter().take(5) {
        mmio::log::warn!("{label}: skipped {p}");
    }
    if past.len() > 5 {
        mmio::log::warn!("{label}: ... and {} more", past.len() - 5);
    }
    skipped += past.len() as u64;
    Ok((written, skipped))
}

/// Appends a FASTA record to `w`, `width` bases per line (0 = one line).
fn fasta_into(w: &mut Vec<u8>, head: &[u8], seq: &[u8], width: usize) {
    w.push(b'>');
    w.extend_from_slice(head);
    w.push(b'\n');
    if width == 0 {
        w.extend_from_slice(seq);
        w.push(b'\n');
        return;
    }
    for line in seq.chunks(width) {
        w.extend_from_slice(line);
        w.push(b'\n');
    }
}
