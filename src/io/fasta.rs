//! A fast FASTA (and 4-line FASTQ) parser.
//!
//! Two ways to read:
//! * [`Reader::next`] returns a [`Record`] borrowing the reader's buffer: the
//!   header and the *raw* sequence bytes (newlines still in). The buffer grows
//!   to hold the largest record. Records are found with SIMD `memchr` for
//!   `>`, and nothing is copied unless the caller asks for a clean sequence.
//! * [`Reader::next_streaming`] copies the header out and hands the sequence
//!   to a callback in raw chunks, so whole chromosomes never need to fit in
//!   memory (used by `len`, `stats`, `gc`, `comp`, `gaps`, `faidx`).
//!
//! FASTQ input is accepted too (detected from a leading `@`): records carry
//! their quality line, so record commands can write FASTQ back out. GenBank
//! and EMBL flat files (a leading `LOCUS` / `ID`) are converted to FASTA on
//! the fly (see `flat`), so every command reads them too.

use super::flat;
use crate::seq;
use anyhow::{bail, Result};
use memchr::memchr;
use std::io::{self, Read};
use std::ops::Range;
use std::sync::Arc;

const INIT_BUF: usize = 1 << 22;
/// How often (bytes) mapped input is released, and the largest chunk the
/// streaming API hands out from a mapped file.
const RELEASE_EVERY: usize = 16 << 20;
/// Largest chunk the streaming API hands out at once: small enough to still
/// be in cache when the callback processes it after the `>` search.
const STREAM_WINDOW: usize = 1 << 18;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Format {
    Fasta,
    Fastq,
}

enum Store {
    Owned(Vec<u8>),
    /// a memory-mapped plain file: records are slices of the mapping
    Mapped(Arc<memmap2::Mmap>),
}

pub struct Reader {
    src: Option<Box<dyn Read + Send>>,
    store: Store,
    pos: usize,
    end: usize,
    eof: bool,
    /// stream offset of buf[0]
    base: u64,
    format: Option<Format>,
    /// stream offset of the current record's first sequence byte
    seq_offset: u64,
    /// mapped bytes before this offset have been handed back to the kernel
    released: usize,
    /// the stream byte just before data()[0] (`\n` at the start), so a `>`
    /// can be checked to start a line even right after a refill
    prev: u8,
    /// whether mapped pages behind the read position are released (off when
    /// records are handed to other threads, which release them when done)
    releasing: bool,
    /// if non-zero, `next_span` also counts line breaks per window of this
    /// many raw bytes from the start of the sequence, into `windows`
    window: usize,
    windows: Vec<usize>,
    /// count line breaks while finding records (else `nl` is unknown)
    counting: bool,
    /// the input was a GenBank/EMBL flat file, read as converted FASTA
    flat: Option<flat::Kind>,
}

/// The unread rest of an input, for code that cuts it into chunks itself
/// (see `Reader::take_rest`).
pub enum Rest {
    /// a memory-mapped file, from this offset
    Mapped(Arc<memmap2::Mmap>, usize),
    /// bytes already read, then the rest of the stream
    Stream(Vec<u8>, Option<Box<dyn Read + Send>>),
}

/// `Record::nl` when line breaks were not counted.
const UNCOUNTED: usize = usize::MAX;

/// Where a record lies in `Reader::data()`, valid until the next read.
pub struct Span {
    pub head: Range<usize>,
    pub seq: Range<usize>,
    /// line-break bytes in `seq`
    pub nl: usize,
    /// FASTQ: the quality line
    pub qual: Option<Range<usize>>,
}

/// One record. `seq` is raw: it may contain `\n`/`\r` (multi-line FASTA).
pub struct Record<'a> {
    pub head: &'a [u8],
    pub seq: &'a [u8],
    /// line-break bytes (`\n`, `\r`) in `seq`, counted while reading
    /// (unless the reader was told not to)
    pub nl: usize,
    /// FASTQ: the quality line (then `seq` is one clean line)
    pub qual: Option<&'a [u8]>,
}

impl<'a> Record<'a> {
    /// Sequence ID: the header up to the first space or tab.
    #[inline]
    pub fn id(&self) -> &'a [u8] {
        id_of(self.head)
    }

    /// Everything after the ID (and its separator), if anything.
    #[inline]
    pub fn desc(&self) -> Option<&'a [u8]> {
        desc_of(self.head)
    }

    /// Number of sequence bases (raw length minus line breaks).
    #[inline]
    pub fn seq_len(&self) -> usize {
        if self.nl == UNCOUNTED {
            return self.seq.len() - seq::count_newlines(self.seq);
        }
        self.seq.len() - self.nl
    }

    /// Writes the sequence without line breaks into `out` (cleared first).
    #[inline]
    pub fn clean_seq(&self, out: &mut Vec<u8>) {
        out.clear();
        seq::strip_newlines(self.seq, out);
    }
}

#[inline]
pub fn id_of(head: &[u8]) -> &[u8] {
    match memchr::memchr2(b' ', b'\t', head) {
        Some(i) => &head[..i],
        None => head,
    }
}

#[inline]
pub fn desc_of(head: &[u8]) -> Option<&[u8]> {
    memchr::memchr2(b' ', b'\t', head).map(|i| &head[i + 1..])
}

fn trim_cr(s: &[u8]) -> &[u8] {
    match s.last() {
        Some(b'\r') => &s[..s.len() - 1],
        _ => s,
    }
}

impl Reader {
    pub fn new(src: Box<dyn Read + Send>) -> Self {
        Self::with_capacity(src, INIT_BUF)
    }

    pub fn with_capacity(src: Box<dyn Read + Send>, cap: usize) -> Self {
        Reader {
            src: Some(src),
            store: Store::Owned(vec![0u8; cap.max(16)]),
            pos: 0,
            end: 0,
            eof: false,
            base: 0,
            format: None,
            seq_offset: 0,
            released: 0,
            prev: b'\n',
            releasing: true,
            window: 0,
            windows: Vec::new(),
            counting: true,
            flat: None,
        }
    }

    /// Reads straight out of a memory-mapped file (no copies). A GenBank or
    /// EMBL file is converted to FASTA instead (so `share_map` gives None).
    pub fn from_mmap(map: memmap2::Mmap) -> Self {
        let start = map
            .iter()
            .position(|b| !b.is_ascii_whitespace())
            .unwrap_or(map.len());
        if let Some(kind) = flat::sniff(&map[start..]) {
            let src = flat::MapRead::new(Arc::new(map), start);
            return Self::from_flat(Box::new(src), kind);
        }
        Reader {
            src: None,
            end: map.len(),
            store: Store::Mapped(Arc::new(map)),
            pos: 0,
            eof: true,
            base: 0,
            format: None,
            seq_offset: 0,
            released: 0,
            prev: b'\n',
            releasing: true,
            window: 0,
            windows: Vec::new(),
            counting: true,
            flat: None,
        }
    }

    fn from_flat(src: Box<dyn Read + Send>, kind: flat::Kind) -> Self {
        let conv = flat::ToFasta::new(io::BufReader::with_capacity(1 << 20, src), kind);
        let mut r = Self::new(Box::new(conv));
        r.flat = Some(kind);
        r
    }

    /// Whether the input is a GenBank/EMBL flat file read as FASTA (its
    /// stream offsets are those of the converted text, so it can't be indexed).
    pub fn flat_file(&self) -> Option<flat::Kind> {
        self.flat
    }

    /// Format of the next record (and so of the input), without reading it.
    /// None at EOF.
    pub fn peek_format(&mut self) -> Result<Option<Format>> {
        self.start_record()
    }

    /// Records are only copied through: find them with a plain `>` search,
    /// without counting line breaks (a little faster).
    pub fn skip_counts(&mut self) {
        self.counting = false;
    }

    /// From now on, `next_span` counts the line breaks of each `size`-byte
    /// window of a FASTA record's raw sequence (in the same pass that finds
    /// its end); `windows` gives them.
    pub fn count_windows(&mut self, size: usize) {
        self.window = size;
    }

    /// Line breaks per window of the last record (see `count_windows`).
    pub fn windows(&self) -> &[usize] {
        &self.windows
    }

    /// The mapping, for a memory-mapped file. Stops the reader releasing
    /// pages: whoever reads records from the mapping later must do it.
    pub fn share_map(&mut self) -> Option<Arc<memmap2::Mmap>> {
        match &self.store {
            Store::Mapped(m) => {
                self.releasing = false;
                Some(Arc::clone(m))
            }
            Store::Owned(_) => None,
        }
    }

    /// Hands over the input from the read position on, and its stream
    /// offset; the reader is at EOF afterwards.
    pub fn take_rest(&mut self) -> (Rest, u64) {
        let off = self.base + self.pos as u64;
        let (pos, end) = (self.pos, self.end);
        let rest = match std::mem::replace(&mut self.store, Store::Owned(Vec::new())) {
            Store::Mapped(m) => Rest::Mapped(m, pos),
            Store::Owned(mut v) => {
                v.truncate(end);
                v.drain(..pos);
                Rest::Stream(v, self.src.take())
            }
        };
        (self.pos, self.end, self.eof) = (0, 0, true);
        (rest, off)
    }

    /// For a mapped file, drops pages behind the read position from this
    /// process (they stay in the page cache), so RSS stays small even for
    /// big uncompressed genomes, and memory limits (LSF -M) aren't hit.
    #[inline]
    fn release(&mut self) {
        if let Store::Mapped(m) = &self.store {
            if self.releasing && self.pos >= self.released + RELEASE_EVERY {
                #[cfg(unix)]
                // Safety: the mapping is read-only and file-backed, so dropped
                // pages are simply re-read from the file if touched again.
                unsafe {
                    let _ = m.unchecked_advise_range(
                        memmap2::UncheckedAdvice::DontNeed,
                        self.released,
                        self.pos - self.released,
                    );
                }
                #[cfg(not(unix))]
                let _ = m;
                self.released = self.pos;
            }
        }
    }

    /// Whether data()[k] is at the start of a line. Only a `>` there starts a
    /// record; elsewhere it is (odd) sequence, as in samtools and seqkit.
    #[inline]
    fn line_start(&self, k: usize) -> bool {
        if k == 0 {
            self.prev == b'\n'
        } else {
            self.data()[k - 1] == b'\n'
        }
    }

    #[inline(always)]
    fn is_mapped(&self) -> bool {
        matches!(self.store, Store::Mapped(_))
    }

    /// The buffer that `Span`s point into (a mapped file: all of it).
    #[inline(always)]
    pub fn data(&self) -> &[u8] {
        match &self.store {
            Store::Owned(v) => v,
            Store::Mapped(m) => m,
        }
    }

    /// The record at `sp`, from the last `next_span`.
    pub fn record(&self, sp: &Span) -> Record<'_> {
        let d = self.data();
        Record {
            head: &d[sp.head.clone()],
            seq: &d[sp.seq.clone()],
            nl: sp.nl,
            qual: sp.qual.clone().map(|q| &d[q]),
        }
    }

    /// Format of the input, once the first record has been read.
    pub fn format(&self) -> Option<Format> {
        self.format
    }

    /// Stream offset (decompressed) of the last record's first sequence byte.
    pub fn seq_offset(&self) -> u64 {
        self.seq_offset
    }

    /// Reads more data, keeping `buf[pos..end]` (moved to the front). Grows
    /// the buffer when it is full. Returns false at EOF.
    fn fill(&mut self) -> io::Result<bool> {
        if self.eof {
            return Ok(false);
        }
        let (Store::Owned(buf), Some(src)) = (&mut self.store, &mut self.src) else {
            self.eof = true;
            return Ok(false);
        };
        if self.pos > 0 {
            self.prev = buf[self.pos - 1];
            if self.pos < self.end {
                buf.copy_within(self.pos..self.end, 0);
            }
            self.base += self.pos as u64;
            self.end -= self.pos;
            self.pos = 0;
        }
        if self.end == buf.len() {
            let n = buf.len();
            buf.resize(n * 2, 0);
        }
        loop {
            match src.read(&mut buf[self.end..]) {
                Ok(0) => {
                    self.eof = true;
                    return Ok(false);
                }
                Ok(n) => {
                    self.end += n;
                    return Ok(true);
                }
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
    }

    /// Skips blank lines/whitespace before a record. False at EOF.
    fn skip_blank(&mut self) -> io::Result<bool> {
        loop {
            while self.pos < self.end {
                match self.data()[self.pos] {
                    b'\n' | b'\r' | b' ' | b'\t' => self.pos += 1,
                    _ => return Ok(true),
                }
            }
            if !self.fill()? {
                return Ok(false);
            }
        }
    }

    fn start_record(&mut self) -> Result<Option<Format>> {
        self.release();
        if !self.skip_blank()? {
            return Ok(None);
        }
        if self.format.is_none() && self.flat.is_none() && self.data()[self.pos] != b'>' {
            // a GenBank/EMBL stream: read it through the converter
            while self.end - self.pos < 8 && self.fill()? {}
            if let Some(kind) = flat::sniff(&self.data()[self.pos..self.end]) {
                let Store::Owned(buf) = &self.store else {
                    unreachable!("mapped flat files are converted when opened")
                };
                let rest = buf[self.pos..self.end].to_vec();
                let src: Box<dyn Read + Send> = match self.src.take() {
                    Some(s) => Box::new(io::Cursor::new(rest).chain(s)),
                    None => Box::new(io::Cursor::new(rest)),
                };
                let (counting, window) = (self.counting, self.window);
                *self = Self::from_flat(src, kind);
                self.counting = counting;
                self.window = window;
                return self.start_record();
            }
        }
        let c = self.data()[self.pos];
        let fmt = match (c, self.format) {
            (b'>', None | Some(Format::Fasta)) => Format::Fasta,
            (b'@', None | Some(Format::Fastq)) => Format::Fastq,
            _ => {
                let off = self.base + self.pos as u64;
                let what = if self.format.is_none() {
                    "input does not look like FASTA or FASTQ"
                } else {
                    "malformed record"
                };
                bail!(
                    "{what}: expected '{}' at byte {off}, found {:?}",
                    if self.format == Some(Format::Fastq) {
                        '@'
                    } else {
                        '>'
                    },
                    c as char
                );
            }
        };
        self.format = Some(fmt);
        Ok(Some(fmt))
    }

    /// Relative (to `pos`) index of the next `\n` at or after `rel`, or the
    /// end of data at EOF.
    #[inline]
    fn find_nl(&mut self, mut rel: usize) -> io::Result<(usize, bool)> {
        loop {
            if let Some(i) = memchr(b'\n', &self.data()[self.pos + rel..self.end]) {
                return Ok((rel + i, true));
            }
            rel = self.end - self.pos;
            if !self.fill()? {
                return Ok((rel, false));
            }
        }
    }

    /// Next record, borrowing the internal buffer. (A lending iterator, so
    /// it can't be `Iterator::next`.)
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Result<Option<Record<'_>>> {
        match self.next_span()? {
            Some(sp) => Ok(Some(self.record(&sp))),
            None => Ok(None),
        }
    }

    /// Next record, as a position in `data()`. One fused pass finds the
    /// end of the record and counts its line breaks.
    pub fn next_span(&mut self) -> Result<Option<Span>> {
        let Some(fmt) = self.start_record()? else {
            return Ok(None);
        };
        if fmt == Format::Fastq {
            return self.next_fastq();
        }
        let (hend, _) = self.find_nl(1)?;
        let seq_start = (hend + 1).min(self.end - self.pos);
        let mut rel = seq_start;
        if !self.counting && self.window == 0 {
            let next = loop {
                if let Some(i) = memchr(b'>', &self.data()[self.pos + rel..self.end]) {
                    let k = rel + i;
                    if self.line_start(self.pos + k) {
                        break k;
                    }
                    rel = k + 1;
                    continue;
                }
                rel = self.end - self.pos;
                if !self.fill()? {
                    break rel;
                }
            };
            return Ok(Some(self.span_at(hend, seq_start, next, UNCOUNTED)));
        }
        let mut nl = 0;
        self.windows.clear();
        let (mut wnl, mut wend) = match self.window {
            0 => (0, usize::MAX),
            w => (0, seq_start + w),
        };
        let next = loop {
            let lim = (self.end - self.pos).min(wend);
            let (hit, n) = seq::find_gt_count_nl(&self.data()[self.pos + rel..self.pos + lim]);
            nl += n;
            wnl += n;
            if let Some(i) = hit {
                let k = rel + i;
                if self.line_start(self.pos + k) {
                    break k;
                }
                rel = k + 1;
                continue;
            }
            rel = lim;
            if lim == wend {
                self.windows.push(wnl);
                wnl = 0;
                wend += self.window;
                continue;
            }
            if !self.fill()? {
                break rel;
            }
        };
        if self.window > 0 {
            self.windows.push(wnl);
        }
        Ok(Some(self.span_at(hend, seq_start, next, nl)))
    }

    /// The FASTA record at `pos` (header ending at `hend`, sequence from
    /// `seq_start` to `next`, relative to `pos`); moves past it.
    fn span_at(&mut self, hend: usize, seq_start: usize, next: usize, nl: usize) -> Span {
        let p = self.pos;
        self.seq_offset = self.base + (p + seq_start) as u64;
        self.pos = p + next;
        Span {
            head: p + 1..p + 1 + trim_cr(&self.data()[p + 1..p + hend]).len(),
            seq: p + seq_start..p + next,
            nl,
            qual: None,
        }
    }

    fn next_fastq(&mut self) -> Result<Option<Span>> {
        let truncated = |r: &Self| {
            let off = r.base + r.pos as u64;
            anyhow::anyhow!("truncated FASTQ record at byte {off}")
        };
        let (h, ok) = self.find_nl(1)?;
        if !ok {
            return Err(truncated(self));
        }
        let (s, ok) = self.find_nl(h + 1)?;
        let plus = s + 1;
        while ok && plus >= self.end - self.pos {
            if !self.fill()? {
                break;
            }
        }
        if !ok || plus >= self.end - self.pos || self.data()[self.pos + plus] != b'+' {
            let off = self.base + self.pos as u64;
            bail!("malformed FASTQ record at byte {off} (only 4-line FASTQ is supported)");
        }
        let (pl, ok) = self.find_nl(plus)?;
        if !ok {
            return Err(truncated(self));
        }
        let (q, _) = self.find_nl(pl + 1)?;
        let p = self.pos;
        let seq = trim_cr(&self.data()[p + h + 1..p + s]);
        let qual = trim_cr(&self.data()[p + (pl + 1).min(q)..p + q]);
        if qual.len() != seq.len() {
            let off = self.base + p as u64;
            bail!("FASTQ record at byte {off}: sequence and quality lengths differ");
        }
        let (slen, qlen) = (seq.len(), qual.len());
        if self.window > 0 {
            self.windows.clear();
            self.windows.resize(slen.div_ceil(self.window).max(1), 0);
        }
        let qs = p + (pl + 1).min(q);
        self.seq_offset = self.base + (p + h + 1) as u64;
        self.pos = (p + q + 1).min(self.end);
        Ok(Some(Span {
            head: p + 1..p + 1 + trim_cr(&self.data()[p + 1..p + h]).len(),
            seq: p + h + 1..p + h + 1 + slen,
            nl: 0,
            qual: Some(qs..qs + qlen),
        }))
    }

    /// Next record without buffering its sequence: the header is copied into
    /// `head`, and `f` gets the raw sequence (line breaks included) in one or
    /// more chunks. Returns false at EOF.
    pub fn next_streaming<F>(&mut self, head: &mut Vec<u8>, f: F) -> Result<bool>
    where
        F: FnMut(&[u8]) -> Result<()>,
    {
        match self.begin_streaming(head)? {
            None => Ok(false),
            Some(fmt) => self.stream_body(fmt, f),
        }
    }

    /// Starts the next record for streaming: copies its header into `head`;
    /// then `stream_seq` hands out its sequence. None at EOF.
    pub fn next_header(&mut self, head: &mut Vec<u8>) -> Result<Option<Format>> {
        self.begin_streaming(head)
    }

    /// The sequence of the record started by `next_header`, as raw chunks.
    pub fn stream_seq<F>(&mut self, fmt: Format, f: F) -> Result<bool>
    where
        F: FnMut(&[u8]) -> Result<()>,
    {
        self.stream_body(fmt, f)
    }

    /// Next record's header and sequence length, without touching the
    /// sequence more than once (one fused pass finds the next '>' and counts
    /// line breaks). None at EOF.
    pub fn next_len(&mut self, head: &mut Vec<u8>) -> Result<Option<u64>> {
        let Some(fmt) = self.begin_streaming(head)? else {
            return Ok(None);
        };
        if fmt == Format::Fastq {
            let mut n = 0u64;
            self.stream_body(fmt, |c| {
                n += (c.len() - seq::count_newlines(c)) as u64;
                Ok(())
            })?;
            return Ok(Some(n));
        }
        let mut n = 0u64;
        let mut from = self.pos;
        loop {
            let lim = if self.is_mapped() {
                self.end.min(self.pos + RELEASE_EVERY)
            } else {
                self.end
            };
            let (hit, nl) = seq::find_gt_count_nl(&self.data()[from..lim]);
            if let Some(i) = hit {
                let k = from + i;
                if !self.line_start(k) {
                    // a '>' inside a line is sequence
                    n += (i + 1 - nl) as u64;
                    from = k + 1;
                    continue;
                }
                n += (i - nl) as u64;
                self.pos = k;
                return Ok(Some(n));
            }
            n += (lim - from - nl) as u64;
            self.pos = lim;
            from = lim;
            if lim < self.end {
                self.release();
                continue;
            }
            if !self.fill()? {
                return Ok(Some(n));
            }
            from = self.pos;
        }
    }

    /// Starts a record for streaming: copies the header into `head`.
    fn begin_streaming(&mut self, head: &mut Vec<u8>) -> Result<Option<Format>> {
        let Some(fmt) = self.start_record()? else {
            return Ok(None);
        };
        head.clear();
        self.pos += 1;
        // header
        loop {
            if let Some(i) = memchr(b'\n', &self.data()[self.pos..self.end]) {
                head.extend_from_slice(&self.data()[self.pos..self.pos + i]);
                self.pos += i + 1;
                break;
            }
            head.extend_from_slice(&self.data()[self.pos..self.end]);
            self.pos = self.end;
            if !self.fill()? {
                break;
            }
        }
        if head.last() == Some(&b'\r') {
            head.pop();
        }
        self.seq_offset = self.base + self.pos as u64;
        Ok(Some(fmt))
    }

    fn stream_body<F>(&mut self, fmt: Format, mut f: F) -> Result<bool>
    where
        F: FnMut(&[u8]) -> Result<()>,
    {
        match fmt {
            Format::Fasta => {
                let mut from = self.pos;
                loop {
                    // bounded chunks: cache-hot for `f`, and mapped pages can be released
                    let lim = self.end.min(self.pos + STREAM_WINDOW);
                    if let Some(i) = memchr(b'>', &self.data()[from..lim]) {
                        let k = from + i;
                        if !self.line_start(k) {
                            from = k + 1;
                            continue;
                        }
                        if k > self.pos {
                            f(&self.data()[self.pos..k])?;
                        }
                        self.pos = k;
                        return Ok(true);
                    }
                    if lim < self.end {
                        f(&self.data()[self.pos..lim])?;
                        self.pos = lim;
                        from = lim;
                        self.release();
                        continue;
                    }
                    if self.pos < self.end {
                        f(&self.data()[self.pos..self.end])?;
                    }
                    self.pos = self.end;
                    if !self.fill()? {
                        return Ok(true);
                    }
                    from = self.pos;
                }
            }
            Format::Fastq => {
                let mut seq_len = 0usize;
                // sequence line
                loop {
                    if let Some(i) = memchr(b'\n', &self.data()[self.pos..self.end]) {
                        let s = &self.data()[self.pos..self.pos + i];
                        seq_len += s.len() - seq::count_byte(s, b'\r');
                        f(s)?;
                        self.pos += i + 1;
                        break;
                    }
                    let s = &self.data()[self.pos..self.end];
                    seq_len += s.len() - seq::count_byte(s, b'\r');
                    f(s)?;
                    self.pos = self.end;
                    if !self.fill()? {
                        bail!("truncated FASTQ record");
                    }
                }
                // '+' line
                if self.pos == self.end && !self.fill()? {
                    bail!("truncated FASTQ record");
                }
                if self.data()[self.pos] != b'+' {
                    let off = self.base + self.pos as u64;
                    bail!("malformed FASTQ at byte {off} (only 4-line FASTQ is supported)");
                }
                if !self.skip_line()?.1 {
                    bail!("truncated FASTQ record (no quality line)");
                }
                // quality line
                let (q, _) = self.skip_line()?;
                if q != seq_len {
                    bail!("FASTQ record: sequence and quality lengths differ");
                }
                Ok(true)
            }
        }
    }

    /// Skips to just past the next newline; returns the line's length (not
    /// counting `\r`) and whether a newline ended it (false at EOF).
    fn skip_line(&mut self) -> io::Result<(usize, bool)> {
        let mut n = 0;
        loop {
            if let Some(i) = memchr(b'\n', &self.data()[self.pos..self.end]) {
                let s = &self.data()[self.pos..self.pos + i];
                n += s.len() - seq::count_byte(s, b'\r');
                self.pos += i + 1;
                return Ok((n, true));
            }
            let s = &self.data()[self.pos..self.end];
            n += s.len() - seq::count_byte(s, b'\r');
            self.pos = self.end;
            if !self.fill()? {
                return Ok((n, false));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reader(data: &'static [u8], cap: usize) -> Reader {
        Reader::with_capacity(Box::new(data), cap)
    }

    fn collect(data: &'static [u8], cap: usize) -> Vec<(String, String)> {
        let mut r = reader(data, cap);
        let mut out = vec![];
        let mut s = vec![];
        while let Some(rec) = r.next().unwrap() {
            rec.clean_seq(&mut s);
            out.push((
                String::from_utf8(rec.head.to_vec()).unwrap(),
                String::from_utf8(s.clone()).unwrap(),
            ));
        }
        out
    }

    fn collect_streaming(data: &'static [u8], cap: usize) -> Vec<(String, String)> {
        let mut r = reader(data, cap);
        let mut out = vec![];
        let mut h = vec![];
        loop {
            let mut s = vec![];
            let more = r
                .next_streaming(&mut h, |c| {
                    seq::strip_newlines(c, &mut s);
                    Ok(())
                })
                .unwrap();
            if !more {
                break;
            }
            out.push((
                String::from_utf8(h.clone()).unwrap(),
                String::from_utf8(s).unwrap(),
            ));
        }
        out
    }

    const CASES: &[&[u8]] = &[
        b">a desc here\nACGT\nAC\n>b\nGG\n",
        b"\n\n>a desc here\r\nACGT\r\nAC\r\n>b\r\nGG",
        b">a desc here\nACGT\nAC\n\n>b\n\nGG\n\n",
        b">a desc here\nACGTAC\n>b\nGG",
        b"@a desc here\nACGTAC\n+\nIIIIII\n@b\nGG\n+b\nII\n",
        b"@a desc here\r\nACGTAC\r\n+\r\nIIIIII\r\n@b\r\nGG\r\n+\r\nII",
    ];

    #[test]
    fn parses_all_layouts_any_buffer_size() {
        let want = vec![
            ("a desc here".to_string(), "ACGTAC".to_string()),
            ("b".to_string(), "GG".to_string()),
        ];
        for case in CASES {
            for cap in [16, 17, 19, 23, 64, 1 << 20] {
                assert_eq!(collect(case, cap), want, "record cap={cap} {:?}", case);
                assert_eq!(
                    collect_streaming(case, cap),
                    want,
                    "stream cap={cap} {:?}",
                    case
                );
            }
        }
    }

    #[test]
    fn empty_records_and_input() {
        assert!(collect(b"", 16).is_empty());
        assert!(collect(b"\n\n", 16).is_empty());
        let r = collect(b">x\n>y\nA\n>z", 16);
        assert_eq!(
            r,
            vec![
                ("x".into(), "".into()),
                ("y".into(), "A".into()),
                ("z".into(), "".into())
            ]
        );
        assert_eq!(collect_streaming(b">x\n>y\nA\n>z", 16), r);
    }

    #[test]
    fn next_len_matches() {
        for case in CASES {
            for cap in [16, 17, 23, 1 << 20] {
                let mut r = reader(case, cap);
                let mut h = vec![];
                let mut v = vec![];
                while let Some(n) = r.next_len(&mut h).unwrap() {
                    v.push((String::from_utf8(h.clone()).unwrap(), n));
                }
                assert_eq!(
                    v,
                    vec![("a desc here".into(), 6), ("b".into(), 2)],
                    "{:?}",
                    case
                );
            }
        }
    }

    #[test]
    fn gt_inside_a_line_is_sequence() {
        for cap in [16, 17, 18, 19, 20, 1 << 20] {
            let want = vec![
                ("a".to_string(), "AC>GTTT".to_string()),
                ("b".to_string(), "G".to_string()),
            ];
            let data: &'static [u8] = b">a\nAC>GT\nTT\n>b\nG\n";
            assert_eq!(collect(data, cap), want, "cap {cap}");
            assert_eq!(collect_streaming(data, cap), want, "cap {cap}");
            let mut r = reader(data, cap);
            let mut h = vec![];
            assert_eq!(r.next_len(&mut h).unwrap(), Some(7));
            assert_eq!(r.next_len(&mut h).unwrap(), Some(1));
        }
    }

    #[test]
    fn truncated_fastq_is_an_error() {
        for data in [&b"@a"[..], b"@a\nACGT\n+", b"@a\n\n+", b"@a\nACGT\n+\n"] {
            for cap in [16, 1 << 20] {
                let mut r = Reader::with_capacity(Box::new(data), cap);
                assert!(r.next().is_err(), "{:?}", data);
                let mut r = Reader::with_capacity(Box::new(data), cap);
                let mut h = vec![];
                assert!(r.next_streaming(&mut h, |_| Ok(())).is_err(), "{:?}", data);
            }
        }
    }

    #[test]
    fn rejects_non_fasta() {
        let mut r = reader(b"hello\n", 16);
        assert!(r.next().is_err());
    }

    #[test]
    fn id_and_desc() {
        assert_eq!(id_of(b"chr1 some desc"), b"chr1");
        assert_eq!(desc_of(b"chr1 some desc"), Some(&b"some desc"[..]));
        assert_eq!(id_of(b"chr1\tx"), b"chr1");
        assert_eq!(desc_of(b"chr1"), None);
    }

    #[test]
    fn seq_offsets() {
        let mut r = reader(b">a\nAC\nGT\n>bb\nTT\n", 16);
        r.next().unwrap();
        assert_eq!(r.seq_offset(), 3);
        r.next().unwrap();
        assert_eq!(r.seq_offset(), 13);
        let mut r = reader(b">a\nAC\nGT\n>bb\nTT\n", 16);
        let mut h = vec![];
        r.next_streaming(&mut h, |_| Ok(())).unwrap();
        assert_eq!(r.seq_offset(), 3);
        r.next_streaming(&mut h, |_| Ok(())).unwrap();
        assert_eq!(r.seq_offset(), 13);
    }
}
