//! agp: AGP 2.1 for a scaffolded FASTA (objects = its sequences, components
//! = the stretches between gaps), scaffolds built from an AGP and its
//! components, and checks of an AGP against its FASTA.

use super::windows::{n_runs, write_pieces};
use super::{Ctx, Wrap};
use crate::io::fai::{Fetcher, Indexed};
use crate::io::input;
use crate::io::output::Out;
use crate::io::scan::{self, Want};
use crate::seq;
use anyhow::{anyhow, bail, Context, Result};
use clap::Args;
use std::collections::{HashMap, HashSet};
use std::io::Read;
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
#[command(after_help = "Three modes:

  mmft agp ASM.fa              AGP 2.1 of ASM: each sequence is an object, the stretches between \
gaps its components, named ID:START-END (1-based, as `contigs` names them); --contigs FILE \
writes those components as FASTA too
  mmft agp -b X.agp COMP.fa    builds X.agp's objects from its components (+ or -, ? 0 na as +; \
N and U gaps as Ns)
  mmft agp -c X.agp ASM.fa [COMP.fa]   checks X.agp: its syntax, that its objects are ASM's \
sequences with gaps where ASM has Ns, and, with COMP.fa, that its components hold the same \
bases. Problems are listed with line numbers, and the exit code is 1 if there are any

A gap is a run of at least --gap Ns (N or n; default 10, as NCBI's table2asn -gaps-min 10 \
and the gap count of NCBI's Assembly resource). Shorter runs are ambiguous bases inside a \
component. Gap lines say scaffold, yes, paired-ends: NCBI's most common case; --evidence \
proximity_ligation suits Hi-C scaffolds. With --unknown, runs of exactly 100 Ns are gaps of \
unknown size (U lines, which AGP 2.1 requires to be 100 long). A sequence starting or ending \
with Ns gets a gap line there with a warning: AGP 2.1 objects should not start or end with a \
gap (trim them first).

-b reads components through their .fai/.gzi when fresh (only the bytes needed), else reads \
the components FASTA into memory. Output keeps the components' line width unless -w is given; \
headers are the object names.

Examples:
  mmft agp asm.fa > asm.agp                             AGP of a scaffolded assembly
  mmft agp -e proximity_ligation --contigs ctg.fa asm.fa > asm.agp   Hi-C scaffolds, and contigs
  mmft agp -b asm.agp ctg.fa > asm2.fa                  scaffolds from the AGP and contigs
  mmft agp -c asm.agp asm.fa ctg.fa                     check an AGP against both FASTAs")]
pub struct AgpArgs {
    /// Writing: the assembly FASTA(s). -b: the components FASTA. -c: the assembly FASTA, then
    /// optionally the components FASTA
    #[arg(value_name = "FASTA")]
    pub files: Vec<PathBuf>,
    /// Build the objects of this AGP from the components FASTA
    #[arg(short = 'b', long, value_name = "AGP", conflicts_with = "check")]
    pub build: Option<PathBuf>,
    /// Check this AGP against the assembly FASTA (and the components FASTA, if given)
    #[arg(short = 'c', long, value_name = "AGP")]
    pub check: Option<PathBuf>,
    /// Shortest run of Ns that is a gap; shorter runs stay inside components
    #[arg(short = 'g', long, value_name = "N", default_value_t = 10)]
    pub gap: u64,
    /// Runs of exactly 100 Ns are gaps of unknown size (U lines)
    #[arg(short = 'u', long)]
    pub unknown: bool,
    /// Gap type: scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat,
    /// contamination
    #[arg(long, value_name = "TYPE", default_value = "scaffold")]
    pub gap_type: String,
    /// Linkage across gaps: yes or no [default: yes for scaffold, repeat and contamination
    /// gaps, else no]
    #[arg(long, value_name = "yes|no")]
    pub linkage: Option<String>,
    /// Linkage evidence, ';'-separated (paired-ends, proximity_ligation, map, align_genus, ...)
    /// [default: paired-ends; na without linkage; unspecified for contamination]
    #[arg(short = 'e', long, value_name = "EVIDENCE")]
    pub evidence: Option<String>,
    /// Also write the components as FASTA to FILE (named as in the AGP; .gz gives BGZF)
    #[arg(long, value_name = "FILE")]
    pub contigs: Option<PathBuf>,
    #[command(flatten)]
    pub wrap: Wrap,
}

pub fn agp(ctx: &Ctx, a: &AgpArgs) -> Result<()> {
    match (&a.build, &a.check) {
        (Some(agp), _) => build(ctx, a, agp),
        (None, Some(agp)) => check(ctx, a, agp),
        (None, None) => write(ctx, a),
    }
}

const GAP_TYPES: &[&str] = &[
    "scaffold",
    "contig",
    "centromere",
    "short_arm",
    "heterochromatin",
    "telomere",
    "repeat",
    "contamination",
];
/// Gap types that lay scaffolds out along a chromosome: never linked, and
/// allowed at a chromosome's ends.
const BIOLOGICAL: &[&str] = &["centromere", "short_arm", "heterochromatin", "telomere"];
const EVIDENCE: &[&str] = &[
    "na",
    "paired-ends",
    "align_genus",
    "align_xgenus",
    "align_trnscpt",
    "within_clone",
    "clone_contig",
    "map",
    "pcr",
    "proximity_ligation",
    "strobe",
    "unspecified",
];
const COMPONENT_TYPES: &[&str] = &["A", "D", "F", "G", "O", "P", "W"];
const ORIENTATIONS: &[&str] = &["+", "-", "?", "0", "na"];
/// The length AGP 2.1 requires of U (unknown size) gaps.
const UNKNOWN_LEN: u64 = 100;

/// What is wrong with gap columns 7-9, if anything (AGP 2.1's rules).
fn gap_problem(gap_type: &str, linkage: &str, evidence: &str) -> Option<String> {
    if !GAP_TYPES.contains(&gap_type) {
        return Some(format!(
            "unknown gap type '{gap_type}' (one of {})",
            GAP_TYPES.join(", ")
        ));
    }
    let linked = match linkage {
        "yes" => true,
        "no" => false,
        x => return Some(format!("linkage is '{x}', not yes or no")),
    };
    let ev: Vec<&str> = evidence.split(';').collect();
    if let Some(x) = ev.iter().find(|e| !EVIDENCE.contains(e)) {
        return Some(format!(
            "unknown linkage evidence '{x}' (one of {})",
            EVIDENCE.join(", ")
        ));
    }
    let na = ev.contains(&"na");
    if na && ev.len() > 1 {
        return Some(format!(
            "linkage evidence '{evidence}' mixes na with evidence"
        ));
    }
    if linked && na {
        return Some("linkage yes needs evidence, not na".into());
    }
    if !linked && !na {
        return Some(format!("linkage no takes evidence na, not '{evidence}'"));
    }
    if linked && (gap_type == "contig" || BIOLOGICAL.contains(&gap_type)) {
        return Some(format!("a {gap_type} gap can't have linkage yes"));
    }
    if !linked && gap_type == "scaffold" {
        return Some(
            "a scaffold gap has linkage yes (a gap without linkage is a contig gap)".into(),
        );
    }
    None
}

/// How `agp` writes gaps.
#[derive(Clone, Debug)]
struct GapSpec {
    min: u64,
    unknown: bool,
    gap_type: String,
    linkage: &'static str,
    evidence: String,
}

impl GapSpec {
    fn new(a: &AgpArgs) -> Result<Self> {
        let t = a.gap_type.as_str();
        let linkage = match a.linkage.as_deref() {
            Some("yes") => "yes",
            Some("no") => "no",
            Some(x) => bail!("--linkage is yes or no, not '{x}'"),
            None if matches!(t, "scaffold" | "repeat" | "contamination") => "yes",
            None => "no",
        };
        let evidence = match &a.evidence {
            Some(e) => e.clone(),
            None if linkage == "no" => "na".into(),
            None if t == "contamination" => "unspecified".into(),
            None => "paired-ends".into(),
        };
        if let Some(p) = gap_problem(t, linkage, &evidence) {
            bail!("{p}");
        }
        Ok(GapSpec {
            min: a.gap.max(1),
            unknown: a.unknown,
            gap_type: t.to_string(),
            linkage,
            evidence,
        })
    }

    fn is_gap(&self, len: u64) -> bool {
        len >= self.min || (self.unknown && len == UNKNOWN_LEN)
    }
}

/// The components of a sequence of `len` bases whose N runs are `runs`:
/// the stretches between runs that are gaps.
fn component_spans(
    runs: impl Iterator<Item = (u64, u64)>,
    len: u64,
    is_gap: impl Fn(u64) -> bool,
) -> Vec<(u64, u64)> {
    let mut v = Vec::new();
    let mut at = 0;
    for (s, e) in runs.filter(|&(s, e)| is_gap(e - s)) {
        if s > at {
            v.push((at, s));
        }
        at = e;
    }
    if len > at {
        v.push((at, len));
    }
    v
}

/// Writes the AGP lines of one object; warns about gaps at its ends.
fn write_object(
    out: &mut Out,
    id: &[u8],
    len: u64,
    runs: &[(u64, u64)],
    g: &GapSpec,
) -> std::io::Result<()> {
    let name = String::from_utf8_lossy(id);
    if len == 0 {
        eprintln!("mmft: warning: {name} is empty; AGP can't describe it, left out");
        return Ok(());
    }
    let mut part = 0u64;
    let mut at = 0u64;
    let mut line = |out: &mut Out, s: u64, e: u64, gap: bool| -> std::io::Result<()> {
        part += 1;
        out.put(id)?;
        for v in [s + 1, e, part] {
            out.byte(b'\t')?;
            out.num(v)?;
        }
        if gap {
            let unknown = g.unknown && e - s == UNKNOWN_LEN;
            out.put(if unknown { b"\tU\t" } else { b"\tN\t" })?;
            out.num(e - s)?;
            for c in [
                g.gap_type.as_bytes(),
                g.linkage.as_bytes(),
                g.evidence.as_bytes(),
            ] {
                out.byte(b'\t')?;
                out.put(c)?;
            }
        } else {
            out.put(b"\tW\t")?;
            out.put(id)?;
            out.byte(b':')?;
            out.num(s + 1)?;
            out.byte(b'-')?;
            out.num(e)?;
            out.put(b"\t1\t")?;
            out.num(e - s)?;
            out.put(b"\t+")?;
        }
        out.byte(b'\n')
    };
    let gaps: Vec<(u64, u64)> = runs
        .iter()
        .copied()
        .filter(|&(s, e)| g.is_gap(e - s))
        .collect();
    for &(s, e) in &gaps {
        if s > at {
            line(out, at, s, false)?;
        }
        line(out, s, e, true)?;
        at = e;
    }
    if len > at {
        line(out, at, len, false)?;
    }
    match (gaps.first(), gaps.last()) {
        (Some(&(0, e)), _) if e == len => {
            eprintln!("mmft: warning: {name} is all N; its AGP is a single gap line")
        }
        (Some(&(0, e)), Some(&(_, end))) => {
            eprintln!(
                "mmft: warning: {name} starts with {e} Ns{}; AGP objects should not start or end \
                 with a gap",
                if end == len { " and ends with Ns" } else { "" }
            )
        }
        (_, Some(&(s, e))) if e == len => eprintln!(
            "mmft: warning: {name} ends with {} Ns; AGP objects should not start or end with a gap",
            e - s
        ),
        _ => {}
    }
    Ok(())
}

fn write(ctx: &Ctx, a: &AgpArgs) -> Result<()> {
    let g = GapSpec::new(a)?;
    if a.contigs.is_some() && (a.files.is_empty() || a.files.iter().any(|f| f.as_os_str() == "-")) {
        bail!("--contigs reads the input twice, so it needs FASTA files, not stdin");
    }
    let mut out = ctx.out()?;
    out.put(b"##agp-version 2.1\n")?;
    let want = Want {
        runs: true,
        ..Want::default()
    };
    ctx.each_path(&a.files, |_, path| {
        scan::records(crate::util::dash(path), ctx.threads, want, |r| {
            write_object(&mut out, crate::io::fasta::id_of(r.head), r.len, r.runs, &g)?;
            Ok(())
        })
    })?;
    out.finish()?;
    if let Some(cf) = &a.contigs {
        let out = Out::open(cf, ctx.threads)?;
        write_pieces(ctx, &a.files, &a.wrap, out, move |seq| {
            component_spans(n_runs(seq), seq.len() as u64, |l| g.is_gap(l)).into_iter()
        })
        .with_context(|| format!("writing {}", cf.display()))?;
    }
    Ok(())
}

// ---- reading AGP ----

/// One line of an AGP's body.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Line {
    no: usize,
    /// object coordinates, 1-based inclusive
    beg: u64,
    end: u64,
    kind: Kind,
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum Kind {
    /// a component's bases `beg..=end` (1-based), reverse-complemented if `minus`
    Comp {
        id: String,
        beg: u64,
        end: u64,
        minus: bool,
    },
    /// `len` Ns
    Gap { len: u64, gap_type: String },
}

#[derive(Debug, Default)]
struct Object {
    name: String,
    /// the lines that parsed (a line with a structural problem is left out)
    lines: Vec<Line>,
    first_line: usize,
}

impl Object {
    /// The object's length by its last line.
    fn len(&self) -> u64 {
        self.lines.last().map_or(0, |l| l.end)
    }
}

/// Something wrong with an AGP. `line` 0 is the file as a whole.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Problem {
    line: usize,
    msg: String,
    /// stops building: coordinates, lengths or values the sequence depends on
    structural: bool,
}

/// Parses an AGP, listing every problem with it: `structural` ones make its
/// sequences ambiguous; the others break AGP 2.1's rules without changing
/// what it builds (an 8-column AGP 1.1 gap line, say).
fn parse(text: &str) -> (Vec<Object>, Vec<Problem>) {
    let mut objs: Vec<Object> = Vec::new();
    let mut probs = Vec::new();
    let mut seen: HashMap<String, usize> = HashMap::new();
    let mut body = false;
    let mut crlf = false;
    // the previous line's object, end and part number
    let mut prev: Option<(String, u64, u64)> = None;
    let n_lines = text.lines().count();
    for (i, raw) in text.split('\n').enumerate() {
        let no = i + 1;
        if i == n_lines && raw.is_empty() {
            break; // after the last newline
        }
        let mut p = |msg: String, structural: bool| {
            probs.push(Problem {
                line: no,
                msg,
                structural,
            })
        };
        let line = match raw.strip_suffix('\r') {
            Some(l) => {
                if !crlf {
                    p(
                        "lines end in \\r\\n (Windows); AGP lines end in \\n".into(),
                        false,
                    );
                    crlf = true;
                }
                l
            }
            None => raw,
        };
        if line.starts_with('#') {
            if body {
                p(
                    "comment inside the body (comments belong at the head)".into(),
                    false,
                );
            }
            continue;
        }
        if line.trim().is_empty() {
            p("empty line".into(), false);
            continue;
        }
        body = true;
        let mut cols: Vec<&str> = line.split('\t').collect();
        let mut trailing = 0;
        while cols.len() > 9 && cols.last() == Some(&"") {
            cols.pop();
            trailing += 1;
        }
        if trailing > 0 {
            p(format!("{} columns: a trailing tab", 9 + trailing), false);
        }
        if cols.len() < 8 {
            p(
                format!("{} column(s); AGP lines have 9, tab-separated", cols.len()),
                true,
            );
            continue;
        }
        if cols.len() > 9 {
            let extra: Vec<String> = cols[9..].iter().map(|c| format!("'{c}'")).collect();
            p(
                format!(
                    "{} columns; AGP lines have 9 (extra: {})",
                    cols.len(),
                    extra.join(" ")
                ),
                false,
            );
        }
        if let Some(c) = cols.iter().find(|c| c.trim() != **c) {
            p(format!("spaces around '{}'", c.trim()), false);
        }
        let cols: Vec<&str> = cols.iter().map(|c| c.trim()).collect();
        let obj = cols[0];
        if obj.is_empty() || obj.contains(char::is_whitespace) {
            p(
                format!("object name '{obj}' is empty or contains spaces"),
                true,
            );
            continue;
        }
        let num = |k: usize, what: &str| -> std::result::Result<u64, String> {
            match cols[k].parse::<u64>() {
                Ok(v) if v > 0 => Ok(v),
                _ => Err(format!(
                    "column {}: {what} '{}' is not a positive number",
                    k + 1,
                    cols[k]
                )),
            }
        };
        let (beg, end, part) = match (
            num(1, "object_beg"),
            num(2, "object_end"),
            num(3, "part_number"),
        ) {
            (Ok(b), Ok(e), Ok(n)) => (b, e, n),
            (b, e, n) => {
                for m in [b.err(), e.err(), n.err()].into_iter().flatten() {
                    p(m, true);
                }
                continue;
            }
        };
        // grouping, numbering and coordinates
        let same = prev.as_ref().is_some_and(|(o, _, _)| o == obj);
        if !same {
            if let Some(&k) = seen.get(obj) {
                p(
                    format!(
                        "object {obj} continues here after other objects (it began on line {}); \
                         an object's lines must be together",
                        objs[k].first_line
                    ),
                    true,
                );
            } else {
                if beg != 1 {
                    p(format!("object {obj} starts at {beg}, not 1"), true);
                }
                if part != 1 {
                    p(
                        format!("object {obj}'s first part number is {part}, not 1"),
                        false,
                    );
                }
            }
            seen.entry(obj.to_string()).or_insert(objs.len());
            objs.push(Object {
                name: obj.to_string(),
                lines: Vec::new(),
                first_line: no,
            });
        } else if let Some((_, pend, ppart)) = &prev {
            if beg != pend + 1 {
                p(
                    format!(
                        "starts at {beg}, but the line before ends at {pend} (expected {})",
                        pend + 1
                    ),
                    true,
                );
            }
            if part != ppart + 1 {
                p(format!("part number {part}, expected {}", ppart + 1), false);
            }
        }
        prev = Some((obj.to_string(), end, part));
        if beg > end {
            p(format!("object_beg {beg} is after object_end {end}"), true);
            continue;
        }
        let span = end - beg + 1;
        let ctype = cols[4];
        let kind = match ctype {
            "N" | "U" => {
                let len = match cols[5].parse::<u64>() {
                    Ok(v) if v > 0 => v,
                    _ => {
                        p(
                            format!("gap length '{}' is not a positive number", cols[5]),
                            true,
                        );
                        continue;
                    }
                };
                if len != span {
                    p(
                        format!("gap length {len}, but the line spans {span} bases ({beg}-{end})"),
                        true,
                    );
                    continue;
                }
                if ctype == "U" && len != UNKNOWN_LEN {
                    p(
                        format!("U gaps (unknown size) are 100 long in AGP 2.1; this one is {len}"),
                        false,
                    );
                }
                let evidence = cols.get(8).copied().unwrap_or("");
                if cols.len() == 8 {
                    p(
                        "8 columns: no linkage evidence (an AGP 1.1 gap line?)".into(),
                        false,
                    );
                } else if let Some(m) = gap_problem(cols[6], cols[7], evidence) {
                    p(m, false);
                }
                Kind::Gap {
                    len,
                    gap_type: cols[6].to_string(),
                }
            }
            t if COMPONENT_TYPES.contains(&t) => {
                if cols.len() < 9 {
                    p("8 columns; component lines have 9".into(), true);
                    continue;
                }
                let id = cols[5];
                if id.is_empty() || id.contains(char::is_whitespace) {
                    p(
                        format!("component name '{id}' is empty or contains spaces"),
                        true,
                    );
                    continue;
                }
                let (cb, ce) = match (num(6, "component_beg"), num(7, "component_end")) {
                    (Ok(b), Ok(e)) => (b, e),
                    (b, e) => {
                        for m in [b.err(), e.err()].into_iter().flatten() {
                            p(m, true);
                        }
                        continue;
                    }
                };
                if cb > ce {
                    p(
                        format!("component_beg {cb} is after component_end {ce}"),
                        true,
                    );
                    continue;
                }
                if ce - cb + 1 != span {
                    p(
                        format!(
                            "component {id}:{cb}-{ce} is {} bases, but the line spans {span} \
                             ({beg}-{end})",
                            ce - cb + 1
                        ),
                        true,
                    );
                    continue;
                }
                let o = cols[8];
                if !ORIENTATIONS.contains(&o) {
                    p(
                        format!("orientation '{o}' (one of {})", ORIENTATIONS.join(" ")),
                        true,
                    );
                    continue;
                }
                Kind::Comp {
                    id: id.to_string(),
                    beg: cb,
                    end: ce,
                    minus: o == "-",
                }
            }
            t => {
                p(
                    format!(
                        "component type '{t}' (one of {} N U)",
                        COMPONENT_TYPES.join(" ")
                    ),
                    true,
                );
                continue;
            }
        };
        objs.last_mut()
            .unwrap()
            .lines
            .push(Line { no, beg, end, kind });
    }
    // contigs and scaffolds don't start or end with a gap; chromosomes may,
    // with a biological one
    for o in &objs {
        let ends = [o.lines.first(), o.lines.last()];
        for (k, l) in ends.into_iter().enumerate() {
            if let Some(Line {
                no,
                kind: Kind::Gap { gap_type, .. },
                ..
            }) = l
            {
                if k == 1 && o.lines.len() == 1 {
                    break;
                }
                if !BIOLOGICAL.contains(&gap_type.as_str()) {
                    probs.push(Problem {
                        line: *no,
                        msg: format!(
                            "object {} {} with a {gap_type} gap (only a chromosome's telomere, \
                             short_arm, centromere or heterochromatin gap may)",
                            o.name,
                            if k == 0 { "starts" } else { "ends" }
                        ),
                        structural: false,
                    });
                }
            }
        }
    }
    (objs, probs)
}

fn read_agp(path: &Path) -> Result<String> {
    let (mut r, _) = input::open(path, 1)?;
    let mut text = String::new();
    r.read_to_string(&mut text)
        .with_context(|| format!("reading {} (AGP is text)", path.display()))?;
    Ok(text)
}

// ---- component sequences ----

/// The components FASTA: through its index, or in memory.
enum Source {
    Indexed(Box<(Indexed, Fetcher)>),
    Map(HashMap<Vec<u8>, Vec<u8>>),
}

impl Source {
    /// Opens the components in `files` (stdin if none): one plain or BGZF
    /// file through its index (its `.fai`, or one built in memory if that
    /// is missing or stale), anything else by keeping only `needed` in
    /// memory. Also returns the line width of the first multi-line
    /// component used (0 if none).
    fn open(ctx: &Ctx, files: &[PathBuf], needed: &[&str]) -> Result<(Source, usize)> {
        if let [path] = files {
            if !ctx.no_index && path.as_os_str() != "-" {
                if let Some(ix) = Indexed::open_or_build(path, ctx.threads)? {
                    let width = needed
                        .iter()
                        .filter_map(|id| ix.entry(id.as_bytes()))
                        .find(|e| e.len > e.line_bases)
                        .map_or(0, |e| e.line_bases as usize);
                    let f = ix.fetcher()?;
                    return Ok((Source::Indexed(Box::new((ix, f))), width));
                }
            }
        }
        let want: HashSet<&[u8]> = needed.iter().map(|s| s.as_bytes()).collect();
        let mut map = HashMap::new();
        let mut width = 0;
        ctx.each_input(files, |_, _, r| {
            while let Some(rec) = r.next()? {
                if want.contains(rec.id()) {
                    if width == 0 {
                        width = super::detect_width(rec.raw);
                    }
                    map.insert(rec.id().to_vec(), rec.bases().into_owned());
                }
            }
            Ok(())
        })?;
        Ok((Source::Map(map), width))
    }

    fn len(&self, id: &str) -> Option<u64> {
        match self {
            Source::Indexed(b) => b.0.entry(id.as_bytes()).map(|e| e.len),
            Source::Map(m) => m.get(id.as_bytes()).map(|s| s.len() as u64),
        }
    }

    /// Appends bases `beg..=end` (1-based) of component `id`, reverse-
    /// complemented if `minus`.
    fn append(
        &mut self,
        id: &str,
        beg: u64,
        end: u64,
        minus: bool,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        let len = self
            .len(id)
            .ok_or_else(|| anyhow!("component {id} is not in the components FASTA"))?;
        if end > len {
            bail!("component {id} is {len} bases, but the line asks for {beg}-{end}");
        }
        let at = out.len();
        match self {
            Source::Indexed(b) => {
                let (ix, f) = &mut **b;
                let e = ix.entry(id.as_bytes()).expect("has a length");
                f.fetch(e, beg - 1, end, out)?;
            }
            Source::Map(m) => {
                out.extend_from_slice(&m[id.as_bytes()][beg as usize - 1..end as usize])
            }
        }
        if minus {
            seq::revcomp(&mut out[at..]);
        }
        Ok(())
    }
}

fn component_ids(objs: &[Object]) -> Vec<&str> {
    let mut seen = HashSet::new();
    let mut v = Vec::new();
    for l in objs.iter().flat_map(|o| &o.lines) {
        if let Kind::Comp { id, .. } = &l.kind {
            if seen.insert(id.as_str()) {
                v.push(id.as_str());
            }
        }
    }
    v
}

// ---- building ----

fn build(ctx: &Ctx, a: &AgpArgs, agp: &Path) -> Result<()> {
    let (objs, probs) = parse(&read_agp(agp)?);
    let bad: Vec<&Problem> = probs.iter().filter(|p| p.structural).collect();
    if !bad.is_empty() {
        let list: Vec<String> = bad
            .iter()
            .take(5)
            .map(|p| format!("  {}:{}: {}", agp.display(), p.line, p.msg))
            .collect();
        bail!(
            "{} can't be built ({} problem(s); `mmft agp -c` lists them all):\n{}",
            agp.display(),
            bad.len(),
            list.join("\n")
        );
    }
    let needed = component_ids(&objs);
    let (mut src, width) = Source::open(ctx, &a.files, &needed)?;
    let width = a.wrap.width.unwrap_or(width);
    let mut out = ctx.out()?;
    let mut s = Vec::new();
    for o in &objs {
        s.clear();
        for l in &o.lines {
            match &l.kind {
                Kind::Comp {
                    id,
                    beg,
                    end,
                    minus,
                } => src
                    .append(id, *beg, *end, *minus, &mut s)
                    .with_context(|| format!("{}:{}", agp.display(), l.no))?,
                Kind::Gap { len, .. } => s.resize(s.len() + *len as usize, b'N'),
            }
        }
        out.fasta(o.name.as_bytes(), &s, width)?;
    }
    Ok(out.finish()?)
}

// ---- checking ----

/// Where `s` first has a base that isn't N, if anywhere.
fn first_not_n(s: &[u8]) -> Option<usize> {
    s.iter().position(|&b| !seq::is_n(b))
}

/// Checks one object's lines against its sequence in the assembly.
fn check_object(
    o: &Object,
    asm: &[u8],
    comps: &mut Option<Source>,
    buf: &mut Vec<u8>,
    probs: &mut Vec<Problem>,
) {
    let mut p = |line: usize, msg: String| {
        probs.push(Problem {
            line,
            msg,
            structural: false,
        })
    };
    let n = asm.len() as u64;
    if o.len() != n {
        p(
            o.first_line,
            format!(
                "object {} is {} bases here but {n} in the FASTA",
                o.name,
                o.len()
            ),
        );
    }
    for l in &o.lines {
        if l.end > n {
            continue;
        }
        let got = &asm[l.beg as usize - 1..l.end as usize];
        let at = |i: usize| l.beg + i as u64;
        match &l.kind {
            Kind::Gap { .. } => {
                if let Some(i) = first_not_n(got) {
                    p(
                        l.no,
                        format!(
                            "gap {}:{}-{} isn't all N in the FASTA: '{}' at {}",
                            o.name,
                            l.beg,
                            l.end,
                            got[i] as char,
                            at(i)
                        ),
                    );
                }
            }
            Kind::Comp {
                id,
                beg,
                end,
                minus,
            } => {
                if first_not_n(got).is_none() {
                    p(
                        l.no,
                        format!(
                            "{}:{}-{} is all N in the FASTA, but a component",
                            o.name, l.beg, l.end
                        ),
                    );
                    continue;
                }
                let (first, last) = (got[0], got[got.len() - 1]);
                if seq::is_n(first) || seq::is_n(last) {
                    p(
                        l.no,
                        format!(
                            "component {id} {} with N in the FASTA (at {}): a gap next to it is \
                             shorter than the N run?",
                            if seq::is_n(first) { "starts" } else { "ends" },
                            if seq::is_n(first) { l.beg } else { l.end }
                        ),
                    );
                }
                if let Some(src) = comps.as_mut() {
                    buf.clear();
                    if let Err(e) = src.append(id, *beg, *end, *minus, buf) {
                        p(l.no, format!("{e:#}"));
                        continue;
                    }
                    if let Some(i) = buf
                        .iter()
                        .zip(got)
                        .position(|(x, y)| !x.eq_ignore_ascii_case(y))
                    {
                        let cpos = if *minus {
                            end - i as u64
                        } else {
                            beg + i as u64
                        };
                        p(
                            l.no,
                            format!(
                                "component {id}:{beg}-{end} ({}) differs from the FASTA: at {} \
                                 {} has '{}', {id}:{cpos} gives '{}'",
                                if *minus { '-' } else { '+' },
                                at(i),
                                o.name,
                                got[i] as char,
                                buf[i] as char
                            ),
                        );
                    }
                }
            }
        }
    }
}

/// Problems printed before the rest are only counted.
const SHOW: usize = 1000;

fn check(ctx: &Ctx, a: &AgpArgs, agp: &Path) -> Result<()> {
    let (asm, comp_files) = match a.files.as_slice() {
        [] => bail!("-c needs the assembly FASTA (and optionally the components FASTA)"),
        [asm, rest @ ..] if rest.len() <= 1 => (asm, rest),
        _ => bail!("-c takes the assembly FASTA and at most one components FASTA"),
    };
    let (objs, mut probs) = parse(&read_agp(agp)?);
    let needed = component_ids(&objs);
    let mut comps = if comp_files.is_empty() {
        None
    } else {
        Some(Source::open(ctx, comp_files, &needed)?.0)
    };
    let index: HashMap<&[u8], usize> = objs
        .iter()
        .enumerate()
        .rev()
        .map(|(i, o)| (o.name.as_bytes(), i))
        .collect();
    let mut seen = vec![false; objs.len()];
    let mut buf = Vec::new();
    let mut r = ctx.reader(Some(asm))?;
    while let Some(rec) = r.next()? {
        let s = rec.bases();
        match index.get(rec.id()) {
            Some(&i) if !seen[i] => {
                seen[i] = true;
                check_object(&objs[i], &s, &mut comps, &mut buf, &mut probs);
            }
            Some(_) => probs.push(Problem {
                line: 0,
                msg: format!(
                    "{} is in {} twice",
                    String::from_utf8_lossy(rec.id()),
                    asm.display()
                ),
                structural: false,
            }),
            None => probs.push(Problem {
                line: 0,
                msg: format!(
                    "{} ({} bases) is in {} but not in the AGP",
                    String::from_utf8_lossy(rec.id()),
                    s.len(),
                    asm.display()
                ),
                structural: false,
            }),
        }
    }
    for (o, _) in objs.iter().zip(&seen).filter(|(_, s)| !**s) {
        if seen[index[o.name.as_bytes()]] {
            continue; // a second block of an object found (reported already)
        }
        probs.push(Problem {
            line: o.first_line,
            msg: format!("object {} is not in {}", o.name, asm.display()),
            structural: false,
        });
    }
    probs.sort_by_key(|p| p.line);
    let mut out = ctx.out()?;
    for p in probs.iter().take(SHOW) {
        out.put(agp.display().to_string().as_bytes())?;
        if p.line > 0 {
            out.byte(b':')?;
            out.num(p.line)?;
        }
        out.put(b": ")?;
        out.put(p.msg.as_bytes())?;
        out.byte(b'\n')?;
    }
    if probs.len() > SHOW {
        out.put(format!("... and {} more\n", probs.len() - SHOW).as_bytes())?;
    }
    out.finish()?;
    let lines = objs.iter().flat_map(|o| &o.lines);
    let comps_n = lines
        .clone()
        .filter(|l| matches!(l.kind, Kind::Comp { .. }))
        .count();
    let gaps_n = lines.count() - comps_n;
    let what = format!(
        "{}: {} objects, {comps_n} components, {gaps_n} gaps",
        agp.display(),
        objs.len()
    );
    if probs.is_empty() {
        eprintln!("{what}: no problems");
        Ok(())
    } else {
        bail!("{what}: {} problem(s)", probs.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(min: u64, unknown: bool) -> GapSpec {
        GapSpec {
            min,
            unknown,
            gap_type: "scaffold".into(),
            linkage: "yes",
            evidence: "paired-ends".into(),
        }
    }

    #[test]
    fn gap_rules() {
        assert_eq!(gap_problem("scaffold", "yes", "paired-ends"), None);
        assert_eq!(
            gap_problem("scaffold", "yes", "proximity_ligation;map"),
            None
        );
        assert_eq!(gap_problem("contig", "no", "na"), None);
        assert_eq!(gap_problem("telomere", "no", "na"), None);
        assert_eq!(gap_problem("contamination", "yes", "unspecified"), None);
        for (t, l, e) in [
            ("scaffold", "yes", "na"),
            ("scaffold", "no", "na"),
            ("contig", "yes", "paired-ends"),
            ("centromere", "yes", "map"),
            ("contig", "no", "paired-ends"),
            ("scaffold", "yes", "na;map"),
            ("scaffold", "yes", "hic"),
            ("gap", "yes", "map"),
            ("scaffold", "maybe", "map"),
        ] {
            assert!(gap_problem(t, l, e).is_some(), "{t} {l} {e}");
        }
    }

    #[test]
    fn spans_skip_short_runs_and_keep_unknown_ones() {
        let runs = [(2, 5), (10, 110), (120, 135)];
        assert_eq!(
            component_spans(runs.iter().copied(), 140, |l| spec(10, false).is_gap(l)),
            vec![(0, 10), (110, 120), (135, 140)]
        );
        // -g 200: only the 100 run, and only with --unknown
        assert_eq!(
            component_spans(runs.iter().copied(), 140, |l| spec(200, true).is_gap(l)),
            vec![(0, 10), (110, 140)]
        );
        assert_eq!(
            component_spans(runs.iter().copied(), 140, |l| spec(200, false).is_gap(l)),
            vec![(0, 140)]
        );
        // gaps at the ends leave no empty components
        assert_eq!(
            component_spans([(0, 20), (30, 50)].into_iter(), 50, |l| l >= 10),
            vec![(20, 30)]
        );
    }

    const GOOD: &str = "##agp-version 2.1\n\
        # a comment\n\
        s1\t1\t10\t1\tW\tc1\t1\t10\t+\n\
        s1\t11\t110\t2\tU\t100\tscaffold\tyes\tproximity_ligation\n\
        s1\t111\t130\t3\tW\tc2\t5\t24\t-\n\
        s2\t1\t7\t1\tW\tc3\t1\t7\t?\n";

    #[test]
    fn parses_a_good_agp() {
        let (objs, probs) = parse(GOOD);
        assert_eq!(probs, vec![]);
        assert_eq!(objs.len(), 2);
        assert_eq!(objs[0].len(), 130);
        assert_eq!(objs[0].first_line, 3);
        assert_eq!(
            objs[0].lines[2].kind,
            Kind::Comp {
                id: "c2".into(),
                beg: 5,
                end: 24,
                minus: true
            }
        );
        assert_eq!(objs[1].lines[0].no, 6);
    }

    fn problems(agp: &str) -> Vec<(usize, bool)> {
        parse(agp)
            .1
            .iter()
            .map(|p| (p.line, p.structural))
            .collect()
    }

    #[test]
    fn finds_problems_by_line() {
        let base = "s1\t1\t10\t1\tW\tc1\t1\t10\t+\n";
        let cases: &[(&str, Vec<(usize, bool)>)] = &[
            // coordinates not contiguous: structural
            ("s1\t12\t20\t2\tW\tc2\t1\t9\t+\n", vec![(2, true)]),
            // part number skipped: not structural
            ("s1\t11\t20\t3\tW\tc2\t1\t10\t+\n", vec![(2, false)]),
            // component length differs from the span
            ("s1\t11\t20\t2\tW\tc2\t1\t9\t+\n", vec![(2, true)]),
            // gap length differs from the span
            (
                "s1\t11\t20\t2\tN\t9\tscaffold\tyes\tmap\ns1\t21\t22\t3\tW\tc\t1\t2\t+\n",
                vec![(2, true)],
            ),
            // U gap not 100; linkage yes with na
            (
                "s1\t11\t210\t2\tU\t200\tscaffold\tyes\tna\ns1\t211\t212\t3\tW\tc\t1\t2\t+\n",
                vec![(2, false), (2, false)],
            ),
            // a scaffold ending with a gap
            (
                "s1\t11\t20\t2\tN\t10\tscaffold\tyes\tmap\n",
                vec![(2, false)],
            ),
            // a chromosome may end with a telomere gap
            ("s1\t11\t20\t2\tN\t10\ttelomere\tno\tna\n", vec![]),
            // bad orientation, bad type, too few columns
            ("s1\t11\t20\t2\tW\tc2\t1\t10\t*\n", vec![(2, true)]),
            ("s1\t11\t20\t2\tX\tc2\t1\t10\t+\n", vec![(2, true)]),
            ("s1\t11\t20\t2\tW\n", vec![(2, true)]),
            // a trailing tab (SALSA), an AGP 1.1 gap line
            ("s1\t11\t20\t2\tW\tc2\t1\t10\t+\t\n", vec![(2, false)]),
            (
                "s1\t11\t20\t2\tN\t10\tscaffold\tyes\ns1\t21\t22\t3\tW\tc\t1\t2\t+\n",
                vec![(2, false)],
            ),
            // a comment and an empty line in the body
            (
                "# late\n\ns2\t1\t5\t1\tW\tc2\t1\t5\t+\n",
                vec![(2, false), (3, false)],
            ),
            // an object that resumes after another
            (
                "s2\t1\t5\t1\tW\tc2\t1\t5\t+\ns1\t11\t15\t2\tW\tc3\t1\t5\t+\n",
                vec![(3, true)],
            ),
        ];
        for (rest, want) in cases {
            let text = format!("{base}{rest}");
            assert_eq!(&problems(&text), want, "{text}");
        }
        // Windows line ends are reported once
        assert_eq!(problems(&GOOD.replace('\n', "\r\n")), vec![(1, false)]);
    }

    #[test]
    fn gap_spec_defaults_follow_the_gap_type() {
        let mut a = AgpArgs {
            files: vec![],
            build: None,
            check: None,
            gap: 10,
            unknown: false,
            gap_type: "scaffold".into(),
            linkage: None,
            evidence: None,
            contigs: None,
            wrap: Wrap { width: None },
        };
        let g = GapSpec::new(&a).unwrap();
        assert_eq!((g.linkage, g.evidence.as_str()), ("yes", "paired-ends"));
        a.gap_type = "contig".into();
        let g = GapSpec::new(&a).unwrap();
        assert_eq!((g.linkage, g.evidence.as_str()), ("no", "na"));
        a.gap_type = "contamination".into();
        assert_eq!(GapSpec::new(&a).unwrap().evidence, "unspecified");
        a.gap_type = "scaffold".into();
        a.linkage = Some("no".into());
        assert!(GapSpec::new(&a).is_err());
    }
}
