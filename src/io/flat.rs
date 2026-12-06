//! GenBank and EMBL flat files.
//!
//! [`crate::Reader`] reads them as FASTA, converted as they are read: the
//! ID is the accession with its version (`VERSION` line; EMBL `AC` + `SV`),
//! the description is the `DEFINITION`/`DE` text, and the sequence comes
//! from `ORIGIN`/`SQ`, uppercased, as Biopython writes it. [`entries`]
//! parses whole entries with their feature tables, and [`location`] turns a
//! feature's location into stretches of sequence.
//!
//! ```
//! use mmft::io::flat::{self, Span};
//!
//! let gb = b"\
//! LOCUS       X1                        12 bp    DNA     circular BCT 01-JAN-2000
//! DEFINITION  A test.
//! ACCESSION   X1
//! VERSION     X1.1
//! FEATURES             Location/Qualifiers
//!      CDS             complement(join(2..4,8..10))
//!                      /gene=\"abc\"
//!                      /pseudo
//! ORIGIN
//!         1 atgcatgcat gc
//! //
//! ";
//! let mut entries = Vec::new();
//! flat::entries(&gb[..], |e| {
//!     entries.push(e);
//!     Ok(())
//! })?;
//! let e = &entries[0];
//! assert_eq!((&e.id[..], &e.definition[..], e.circular), (&b"X1.1"[..], &b"A test."[..], true));
//! assert_eq!(e.seq, b"ATGCATGCATGC");
//!
//! let cds = &e.features[0];
//! assert_eq!((cds.kind.as_str(), cds.qual("gene"), cds.qual("pseudo")), ("CDS", Some("abc"), Some("")));
//! // in reading order along the CDS: the second stretch first
//! assert_eq!(
//!     flat::location(&cds.location)?,
//!     [Span { start: 7, end: 10, minus: true }, Span { start: 1, end: 4, minus: true }]
//! );
//! # Ok::<(), anyhow::Error>(())
//! ```

use anyhow::{bail, Context, Result};
use std::io::{self, BufRead, Read};
use std::sync::Arc;

/// Which flat-file format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Kind {
    /// GenBank (`LOCUS` first)
    GenBank,
    /// EMBL (`ID` first)
    Embl,
}

/// Recognises the first line of a GenBank (`LOCUS`) or EMBL (`ID`) file.
pub fn sniff(d: &[u8]) -> Option<Kind> {
    if d.starts_with(b"LOCUS ") || d.starts_with(b"LOCUS\t") {
        Some(Kind::GenBank)
    } else if d.starts_with(b"ID   ") {
        Some(Kind::Embl)
    } else {
        None
    }
}

/// Reads a memory-mapped file from an offset.
#[doc(hidden)]
pub struct MapRead {
    map: Arc<memmap2::Mmap>,
    pos: usize,
}

impl MapRead {
    pub fn new(map: Arc<memmap2::Mmap>, pos: usize) -> Self {
        MapRead { map, pos }
    }
}

impl Read for MapRead {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let rest = &self.map[self.pos.min(self.map.len())..];
        let n = rest.len().min(out.len());
        out[..n].copy_from_slice(&rest[..n]);
        self.pos += n;
        Ok(n)
    }
}

/// Header fields of an entry, gathered before its sequence.
#[derive(Default)]
struct Head {
    locus: Vec<u8>,
    accession: Vec<u8>,
    version: Vec<u8>,
    /// EMBL sequence version (`SV n` on the ID line)
    sv: Vec<u8>,
    definition: Vec<u8>,
    in_definition: bool,
    circular: bool,
}

impl Head {
    fn id(&self, kind: Kind) -> Vec<u8> {
        let pick = |v: &[u8]| (!v.is_empty()).then(|| v.to_vec());
        match kind {
            Kind::GenBank => pick(&self.version)
                .or_else(|| pick(&self.accession))
                .unwrap_or_else(|| self.locus.clone()),
            Kind::Embl => match (pick(&self.accession), self.sv.is_empty()) {
                (Some(mut a), false) => {
                    a.push(b'.');
                    a.extend_from_slice(&self.sv);
                    a
                }
                (Some(a), true) => a,
                (None, _) => self.locus.clone(),
            },
        }
    }

    /// Takes a header line; true if it starts the sequence.
    fn line(&mut self, kind: Kind, l: &[u8]) -> bool {
        let first_word = |s: &[u8]| -> Vec<u8> {
            s.split(|b| b.is_ascii_whitespace() || *b == b';')
                .find(|t| !t.is_empty())
                .unwrap_or_default()
                .to_vec()
        };
        let rest = |k: usize| trim(l.get(k..).unwrap_or_default());
        match kind {
            Kind::GenBank => {
                if l.starts_with(b"ORIGIN") {
                    return true;
                }
                let cont = l.first() == Some(&b' ');
                if cont {
                    if self.in_definition {
                        self.definition.push(b' ');
                        self.definition.extend_from_slice(trim(l));
                    }
                    return false;
                }
                self.in_definition = false;
                if l.starts_with(b"LOCUS") {
                    *self = Head::default();
                    self.locus = first_word(rest(5));
                    self.circular = contains_word(l, b"circular");
                } else if l.starts_with(b"DEFINITION") {
                    self.definition = rest(10).to_vec();
                    self.in_definition = true;
                } else if l.starts_with(b"ACCESSION") {
                    self.accession = first_word(rest(9));
                } else if l.starts_with(b"VERSION") {
                    self.version = first_word(rest(7));
                }
            }
            Kind::Embl => {
                if l.starts_with(b"SQ") {
                    return true;
                }
                if l.starts_with(b"ID   ") {
                    *self = Head::default();
                    self.locus = first_word(rest(5));
                    self.circular = contains_word(l, b"circular");
                    let toks: Vec<&[u8]> = l
                        .split(|b| b.is_ascii_whitespace() || *b == b';')
                        .filter(|t| !t.is_empty())
                        .collect();
                    if let Some(i) = toks.iter().position(|t| *t == b"SV") {
                        if let Some(v) = toks.get(i + 1) {
                            self.sv = v.to_vec();
                        }
                    }
                } else if l.starts_with(b"AC   ") && self.accession.is_empty() {
                    self.accession = first_word(rest(5));
                } else if l.starts_with(b"DE   ") {
                    if !self.definition.is_empty() {
                        self.definition.push(b' ');
                    }
                    self.definition.extend_from_slice(rest(5));
                }
            }
        }
        false
    }

    fn fasta_header(&self, kind: Kind, out: &mut Vec<u8>) {
        out.push(b'>');
        out.extend_from_slice(&self.id(kind));
        // without the closing period, as NCBI and Biopython write it
        let d = self
            .definition
            .strip_suffix(b".")
            .unwrap_or(&self.definition);
        if !d.is_empty() {
            out.push(b' ');
            out.extend_from_slice(d);
        }
        out.push(b'\n');
    }
}

fn contains_word(l: &[u8], w: &[u8]) -> bool {
    l.split(|b| b.is_ascii_whitespace() || *b == b';')
        .any(|t| t.eq_ignore_ascii_case(w))
}

fn trim(s: &[u8]) -> &[u8] {
    let a = s
        .iter()
        .position(|b| !b.is_ascii_whitespace())
        .unwrap_or(s.len());
    let b = s
        .iter()
        .rposition(|b| !b.is_ascii_whitespace())
        .map_or(a, |i| i + 1);
    &s[a..b]
}

fn strip_eol(l: &mut Vec<u8>) {
    while matches!(l.last(), Some(b'\n' | b'\r')) {
        l.pop();
    }
}

/// Appends the sequence letters of an `ORIGIN`/`SQ` line (no numbers or
/// spaces), uppercased.
fn seq_line(l: &[u8], out: &mut Vec<u8>) {
    out.extend(
        l.iter()
            .filter(|b| b.is_ascii_alphabetic() || matches!(b, b'-' | b'*'))
            .map(|b| b.to_ascii_uppercase()),
    );
}

/// A GenBank/EMBL stream, read as FASTA.
#[doc(hidden)]
pub struct ToFasta<R> {
    r: R,
    kind: Kind,
    head: Head,
    in_seq: bool,
    /// an entry has started (a header line was seen) and isn't written yet
    open: bool,
    line: Vec<u8>,
    out: Vec<u8>,
    opos: usize,
    done: bool,
}

impl<R: BufRead> ToFasta<R> {
    pub fn new(r: R, kind: Kind) -> Self {
        ToFasta {
            r,
            kind,
            head: Head::default(),
            in_seq: false,
            open: false,
            line: Vec::new(),
            out: Vec::with_capacity(1 << 16),
            opos: 0,
            done: false,
        }
    }

    /// Converts input lines until some output is ready (or EOF).
    fn produce(&mut self) -> io::Result<()> {
        self.out.clear();
        self.opos = 0;
        while self.out.len() < 1 << 16 && !self.done {
            self.line.clear();
            if self.r.read_until(b'\n', &mut self.line)? == 0 {
                self.done = true;
                if self.open {
                    // last entry without `//`
                    self.finish_entry();
                }
                break;
            }
            strip_eol(&mut self.line);
            let l = &self.line[..];
            if l.starts_with(b"//") {
                self.finish_entry();
                continue;
            }
            if self.in_seq {
                let n = self.out.len();
                seq_line(l, &mut self.out);
                if self.out.len() > n {
                    self.out.push(b'\n');
                }
                continue;
            }
            if l.iter().all(|b| b.is_ascii_whitespace()) {
                continue;
            }
            self.open = true;
            if self.head.line(self.kind, l) {
                self.head.fasta_header(self.kind, &mut self.out);
                self.in_seq = true;
            }
        }
        Ok(())
    }

    fn finish_entry(&mut self) {
        if self.open && !self.in_seq {
            // an entry with no sequence (CONTIG / WGS master): an empty record
            self.head.fasta_header(self.kind, &mut self.out);
        }
        self.in_seq = false;
        self.open = false;
        self.head = Head::default();
    }
}

impl<R: BufRead> Read for ToFasta<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        while self.opos == self.out.len() {
            if self.done {
                return Ok(0);
            }
            self.produce()?;
        }
        let n = buf.len().min(self.out.len() - self.opos);
        buf[..n].copy_from_slice(&self.out[self.opos..self.opos + n]);
        self.opos += n;
        Ok(n)
    }
}

/// One annotated feature.
#[derive(Clone, Debug, Default)]
pub struct Feature {
    /// the feature key: `gene`, `CDS`, `tRNA`, ...
    pub kind: String,
    /// the location as written, line breaks removed (see [`location`])
    pub location: String,
    /// qualifiers in file order, values unquoted (`/pseudo` has "")
    pub quals: Vec<(String, String)>,
}

impl Feature {
    /// The value of the first qualifier `key` (no `/`), if there is one.
    pub fn qual(&self, key: &str) -> Option<&str> {
        self.quals
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }
}

/// A whole entry.
pub struct Entry {
    /// the accession with its version, as `Reader` gives it
    pub id: Vec<u8>,
    /// the `DEFINITION` (`DE`) text, joined onto one line
    pub definition: Vec<u8>,
    /// the `LOCUS` (`ID`) line says the molecule is circular
    pub circular: bool,
    /// uppercase, no line breaks
    pub seq: Vec<u8>,
    /// the feature table, in file order
    pub features: Vec<Feature>,
}

/// Builds features from feature-table lines (prefix `     ` or `FT   `
/// already removed: key in columns 0-15, location/qualifiers from 16).
#[derive(Default)]
struct FeatureTable {
    features: Vec<Feature>,
    /// raw text of the qualifier being read, and whether its quotes are open
    qual: Option<String>,
    quoted: bool,
}

impl FeatureTable {
    fn line(&mut self, l: &str) {
        let key = l.get(..16.min(l.len())).unwrap_or("").trim();
        let body = l.get(16..).unwrap_or("").trim_end();
        let continuing = self.quoted && self.qual.is_some();
        if !key.is_empty() && !continuing {
            self.end_qual();
            self.features.push(Feature {
                kind: key.to_string(),
                location: body.trim().to_string(),
                quals: Vec::new(),
            });
            return;
        }
        let body = body.trim_start();
        let Some(f) = self.features.last_mut() else {
            return;
        };
        if body.starts_with('/') && !continuing {
            self.end_qual();
            self.quoted = body.matches('"').count() % 2 == 1;
            self.qual = Some(body[1..].to_string());
        } else if let Some(q) = &mut self.qual {
            // translations wrap without spaces; text wraps at spaces
            if !q.starts_with("translation=") {
                q.push(' ');
            }
            q.push_str(body);
            if body.matches('"').count() % 2 == 1 {
                self.quoted = !self.quoted;
            }
        } else {
            f.location.push_str(body.trim());
        }
    }

    fn end_qual(&mut self) {
        let Some(q) = self.qual.take() else {
            return;
        };
        self.quoted = false;
        let (k, v) = match q.split_once('=') {
            Some((k, v)) => (k.to_string(), v.to_string()),
            None => (q, String::new()),
        };
        let v = v.trim();
        let v = match v.strip_prefix('"') {
            Some(inner) => inner
                .strip_suffix('"')
                .unwrap_or(inner)
                .replace("\"\"", "\""),
            None => v.to_string(),
        };
        let v = if k == "translation" {
            v.chars().filter(|c| !c.is_whitespace()).collect()
        } else {
            v
        };
        if let Some(f) = self.features.last_mut() {
            f.quals.push((k, v));
        }
    }

    fn finish(mut self) -> Vec<Feature> {
        self.end_qual();
        self.features
    }
}

/// Parses every entry of a GenBank or EMBL file, calling `f` on each.
pub fn entries<R: BufRead, F: FnMut(Entry) -> Result<()>>(mut r: R, mut f: F) -> Result<()> {
    let mut line = Vec::new();
    let mut kind: Option<Kind> = None;
    let mut head = Head::default();
    let mut table: Option<FeatureTable> = None;
    let mut seq = Vec::new();
    let mut in_seq = false;
    let mut open = false;
    let mut n = 0usize;
    loop {
        line.clear();
        let eof = r.read_until(b'\n', &mut line)? == 0;
        n += 1;
        strip_eol(&mut line);
        let end = eof || line.starts_with(b"//");
        if end {
            if open {
                let k = kind.unwrap();
                f(Entry {
                    id: head.id(k),
                    definition: std::mem::take(&mut head.definition),
                    circular: head.circular,
                    seq: std::mem::take(&mut seq),
                    features: table.take().map(|t| t.finish()).unwrap_or_default(),
                })?;
            }
            if eof {
                return Ok(());
            }
            head = Head::default();
            in_seq = false;
            open = false;
            continue;
        }
        if line.iter().all(|b| b.is_ascii_whitespace()) {
            continue;
        }
        let k = match kind {
            Some(k) => k,
            None => {
                let k = sniff(&line).with_context(|| {
                    "not a GenBank or EMBL file (expected a LOCUS or ID line first)".to_string()
                })?;
                kind = Some(k);
                k
            }
        };
        open = true;
        if in_seq {
            seq_line(&line, &mut seq);
            continue;
        }
        let text = String::from_utf8_lossy(&line);
        match k {
            Kind::GenBank => {
                if line.starts_with(b"FEATURES") {
                    table = Some(FeatureTable::default());
                    continue;
                }
                if let Some(t) = &mut table {
                    if line.starts_with(b"     ") {
                        t.line(&text[5..]);
                        continue;
                    }
                }
            }
            Kind::Embl => {
                if line.starts_with(b"FT   ") {
                    table
                        .get_or_insert_with(FeatureTable::default)
                        .line(&text[5..]);
                    continue;
                }
                if line.starts_with(b"FH") {
                    continue;
                }
            }
        }
        if sniff(&line) == Some(k) && !seq.is_empty() {
            bail!("line {n}: a new entry started before `//`");
        }
        in_seq = head.line(k, &line);
    }
}

/// One stretch of a location: 0-based half-open, on the minus strand or not.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Span {
    /// first base, 0-based
    pub start: u64,
    /// one past the last base
    pub end: u64,
    /// on the minus strand: read it reverse-complemented
    pub minus: bool,
}

/// The stretches of a feature location (`join`, `order`, `complement`,
/// ranges, single bases), in the order they are read along the feature.
/// Partial-end markers (`<`, `>`) are ignored; a site between two bases
/// (`12^13`) has no stretches. Positions on other entries (`AB123.1:5..9`)
/// are an error.
pub fn location(loc: &str) -> Result<Vec<Span>> {
    let s: String = loc.chars().filter(|c| !c.is_whitespace()).collect();
    let mut p = Parser {
        s: s.as_bytes(),
        i: 0,
    };
    let v = p.loc().with_context(|| format!("bad location '{loc}'"))?;
    if p.i != p.s.len() {
        bail!("bad location '{loc}': unexpected '{}'", &s[p.i..]);
    }
    Ok(v)
}

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
}

impl Parser<'_> {
    fn eat(&mut self, t: &str) -> bool {
        if self.s[self.i..].starts_with(t.as_bytes()) {
            self.i += t.len();
            true
        } else {
            false
        }
    }

    fn loc(&mut self) -> Result<Vec<Span>> {
        if self.eat("complement(") {
            let mut v = self.loc()?;
            if !self.eat(")") {
                bail!("missing ')'");
            }
            v.reverse();
            for x in &mut v {
                x.minus = !x.minus;
            }
            return Ok(v);
        }
        if self.eat("join(") || self.eat("order(") {
            let mut v = self.loc()?;
            while self.eat(",") {
                v.extend(self.loc()?);
            }
            if !self.eat(")") {
                bail!("missing ')'");
            }
            return Ok(v);
        }
        // a remote reference ACC.V:range
        let rest = &self.s[self.i..];
        let stop = rest
            .iter()
            .position(|b| matches!(b, b',' | b')'))
            .unwrap_or(rest.len());
        if rest[..stop].contains(&b':') {
            bail!(
                "it refers to another entry ({})",
                String::from_utf8_lossy(&rest[..stop])
            );
        }
        let a = self.num()?;
        if self.eat("..") {
            let b = self.num()?;
            if b < a {
                bail!("end before start");
            }
            return Ok(vec![Span {
                start: a - 1,
                end: b,
                minus: false,
            }]);
        }
        if self.eat("^") {
            self.num()?;
            return Ok(vec![]);
        }
        if self.eat(".") {
            // (old) one base somewhere in a..b: take the whole range
            let b = self.num()?;
            return Ok(vec![Span {
                start: a - 1,
                end: b.max(a),
                minus: false,
            }]);
        }
        Ok(vec![Span {
            start: a - 1,
            end: a,
            minus: false,
        }])
    }

    fn num(&mut self) -> Result<u64> {
        while self.i < self.s.len() && matches!(self.s[self.i], b'<' | b'>') {
            self.i += 1;
        }
        let st = self.i;
        while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
            self.i += 1;
        }
        let n: u64 = std::str::from_utf8(&self.s[st..self.i])
            .unwrap()
            .parse()
            .map_err(|_| {
                anyhow::anyhow!(
                    "expected a position at '{}'",
                    String::from_utf8_lossy(&self.s[st..])
                )
            })?;
        if n == 0 {
            bail!("positions are 1-based");
        }
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const GB: &str =
        "LOCUS       TEST1                     24 bp    DNA     circular PLN 01-JAN-2000
DEFINITION  Test plastid,
            complete genome.
ACCESSION   TEST1 OTHER2
VERSION     TEST1.2
FEATURES             Location/Qualifiers
     source          1..24
                     /organism=\"Testus testus\"
     gene            complement(join(20..24,1..3))
                     /gene=\"abcX\"
     CDS             join(1..3,
                     7..12)
                     /gene=\"abcY\"
                     /note=\"a note with \"\"quotes\"\" and
                     /a slash\"
                     /translation=\"MKV
                     LL\"
                     /pseudo
ORIGIN
        1 atgaaacccg ggttttaaac cctt
//
LOCUS       TEST2                      4 bp    DNA     linear   PLN 01-JAN-2000
ACCESSION   TEST2
ORIGIN
        1 acgt
//
";

    #[test]
    fn genbank_to_fasta() {
        let mut s = String::new();
        ToFasta::new(GB.as_bytes(), Kind::GenBank)
            .read_to_string(&mut s)
            .unwrap();
        assert_eq!(
            s,
            ">TEST1.2 Test plastid, complete genome\nATGAAACCCGGGTTTTAAACCCTT\n>TEST2\nACGT\n"
        );
    }

    #[test]
    fn genbank_entries_and_features() {
        let mut v = Vec::new();
        entries(GB.as_bytes(), |e| {
            v.push(e);
            Ok(())
        })
        .unwrap();
        assert_eq!(v.len(), 2);
        let e = &v[0];
        assert!(e.circular && !v[1].circular);
        assert_eq!(e.seq, b"ATGAAACCCGGGTTTTAAACCCTT");
        assert_eq!(e.features.len(), 3);
        let cds = &e.features[2];
        assert_eq!(cds.kind, "CDS");
        assert_eq!(cds.location, "join(1..3,7..12)");
        assert_eq!(cds.qual("gene"), Some("abcY"));
        assert_eq!(
            cds.qual("note"),
            Some("a note with \"quotes\" and /a slash")
        );
        assert_eq!(cds.qual("translation"), Some("MKVLL"));
        assert_eq!(cds.qual("pseudo"), Some(""));
        assert_eq!(e.features[0].qual("organism"), Some("Testus testus"));
    }

    #[test]
    fn embl() {
        let t = "ID   X56734; SV 1; linear; mRNA; STD; PLN; 8 BP.
XX
AC   X56734; S46826;
XX
DE   Trifolium repens mRNA
DE   for beta-glucosidase
FH   Key             Location/Qualifiers
FT   CDS             2..7
FT                   /gene=\"lin\"
SQ   Sequence 8 BP; 2 A; 2 C; 2 G; 2 T; 0 other;
     acgtacgt                                                           8
//
";
        let mut s = String::new();
        ToFasta::new(t.as_bytes(), Kind::Embl)
            .read_to_string(&mut s)
            .unwrap();
        assert_eq!(
            s,
            ">X56734.1 Trifolium repens mRNA for beta-glucosidase\nACGTACGT\n"
        );
        let mut v = Vec::new();
        entries(t.as_bytes(), |e| {
            v.push(e);
            Ok(())
        })
        .unwrap();
        assert_eq!(v[0].features[0].qual("gene"), Some("lin"));
        assert_eq!(v[0].features[0].location, "2..7");
    }

    #[test]
    fn locations() {
        let sp = |a, b, m| Span {
            start: a,
            end: b,
            minus: m,
        };
        assert_eq!(location("12..20").unwrap(), vec![sp(11, 20, false)]);
        assert_eq!(location("<1..>20").unwrap(), vec![sp(0, 20, false)]);
        assert_eq!(location("5").unwrap(), vec![sp(4, 5, false)]);
        assert_eq!(
            location("complement(join(1..3, 7..9))").unwrap(),
            vec![sp(6, 9, true), sp(0, 3, true)]
        );
        assert_eq!(
            location("join(complement(7..9),complement(1..3))").unwrap(),
            vec![sp(6, 9, true), sp(0, 3, true)]
        );
        assert_eq!(
            location("order(1..2,complement(4..5))").unwrap(),
            vec![sp(0, 2, false), sp(3, 5, true)]
        );
        assert!(location("10^11").unwrap().is_empty());
        assert!(location("join(1..5,AB1.1:3..9)").is_err());
        assert!(location("join(1..5").is_err());
        assert!(location("9..3").is_err());
    }
}
